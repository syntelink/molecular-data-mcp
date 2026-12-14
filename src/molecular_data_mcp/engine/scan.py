"""Oligo-versus-genome matching.

A clean-room implementation of the standard published approach to in-silico
inclusivity screening: expand IUPAC ambiguity codes, find candidate sites with
short exact seeds on both strands, extend each seed without gaps, count
mismatches, and compute the melting temperature of the duplex that the oligo
would actually form at that site.

Nothing here is specific to any vendor's assay or to any customer's panel.
"""

from __future__ import annotations

from dataclasses import dataclass, field

IUPAC: dict[str, str] = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN")
UNAMBIGUOUS = frozenset("ACGT")

#: Default PCR reaction conditions, in the units primer3 expects.
#: Monovalent cation mM, divalent cation mM, dNTP mM, oligo nM.
DEFAULT_REACTION = {"mv_conc": 50.0, "dv_conc": 3.0, "dntp_conc": 0.8, "dna_conc": 250.0}

#: Caller-facing names for those same conditions.
REACTION_ALIASES = {
    "sodium_mm": "mv_conc",
    "magnesium_mm": "dv_conc",
    "dntp_mm": "dntp_conc",
    "oligo_nm": "dna_conc",
}


def reverse_complement(seq: str) -> str:
    """Reverse complement, preserving IUPAC ambiguity codes."""
    return seq.upper().translate(COMPLEMENT)[::-1]


def reaction_args(reaction: dict | None) -> dict:
    """Merge caller-supplied reaction conditions over the defaults."""
    args = dict(DEFAULT_REACTION)
    for key, value in (reaction or {}).items():
        if value is None:
            continue
        target = REACTION_ALIASES.get(key, key)
        if target in args:
            args[target] = float(value)
    return args


@dataclass(frozen=True)
class Site:
    """One place in one genome where an oligo could bind."""

    accession: str
    start: int  # 0-based, on the plus strand of the submitted record
    strand: str  # "+" or "-"
    genome_site: str  # the genome bases, in the orientation the oligo reads
    mismatches: int
    mismatch_positions: tuple[int, ...] = ()  # 1-based from the oligo's 5' end
    ambiguous_positions: tuple[int, ...] = ()
    tm_site_c: float | None = None
    tm_perfect_c: float | None = None

    @property
    def tm_drop_c(self) -> float | None:
        if self.tm_site_c is None or self.tm_perfect_c is None:
            return None
        return round(self.tm_perfect_c - self.tm_site_c, 2)

    def distance_from_three_prime(self) -> int | None:
        """How far the mismatch closest to the oligo's 3' end sits, in bases.

        0 means the terminal base itself. None when there is no mismatch.
        """
        if not self.mismatch_positions:
            return None
        length = len(self.genome_site)
        return min(length - position for position in self.mismatch_positions)


@dataclass
class OligoScan:
    """The result of scanning one oligo against one genome."""

    oligo_name: str
    role: str
    accession: str
    best_site: Site | None = None
    evaluable: bool = True
    note: str = ""
    sites_considered: int = 0
    alternatives: list[Site] = field(default_factory=list)


def _seeds(oligo: str, seed_length: int) -> list[tuple[int, list[str]]]:
    """Unambiguous seed k-mers of the oligo, each expanded over IUPAC codes.

    Returns (offset, [concrete k-mers]) for every window, skipping any window
    that would expand to an unreasonable number of possibilities.
    """
    seeds: list[tuple[int, list[str]]] = []
    for offset in range(len(oligo) - seed_length + 1):
        window = oligo[offset : offset + seed_length]
        expansions = [""]
        for base in window:
            options = IUPAC.get(base, "")
            if not options:
                expansions = []
                break
            if len(expansions) * len(options) > 256:
                expansions = []
                break
            expansions = [prefix + option for prefix in expansions for option in options]
        if expansions:
            seeds.append((offset, expansions))
    return seeds


def _compare(oligo: str, site: str) -> tuple[int, tuple[int, ...], tuple[int, ...]]:
    """Count mismatches between an oligo and a genome site of the same length.

    A genome base matches when it is among the bases the oligo position allows.
    An ambiguous genome base (anything other than A, C, G or T) is not counted
    as a mismatch; it is recorded separately, because the record does not say
    what is there.
    """
    mismatches: list[int] = []
    ambiguous: list[int] = []
    for index, (oligo_base, site_base) in enumerate(zip(oligo, site, strict=True), start=1):
        if site_base not in UNAMBIGUOUS:
            ambiguous.append(index)
            continue
        if site_base not in IUPAC.get(oligo_base, ""):
            mismatches.append(index)
    return len(mismatches), tuple(mismatches), tuple(ambiguous)


def _resolve_for_tm(oligo: str, site: str) -> str:
    """The concrete sequence to hand primer3 for a site with ambiguity codes.

    Ambiguous positions take the oligo's own first allowed base, which is the
    conservative reading: it does not invent a mismatch the record cannot show.
    """
    out: list[str] = []
    for oligo_base, site_base in zip(oligo, site, strict=True):
        if site_base in UNAMBIGUOUS:
            out.append(site_base)
        else:
            out.append(IUPAC.get(oligo_base, "N")[0])
    return "".join(out)


def _tm(oligo: str, site: str, args: dict) -> float | None:
    """Heterodimer Tm of the oligo against the genome site, in Celsius."""
    try:
        import primer3
    except ImportError:  # pragma: no cover - primer3 is a hard dependency
        return None
    probe = reverse_complement(site)
    if any(base not in UNAMBIGUOUS for base in probe):
        return None
    try:
        value = primer3.calc_heterodimer_tm(oligo, probe, **args)
    except (AttributeError, TypeError):  # pragma: no cover - older primer3 API
        try:
            value = primer3.calcHeterodimerTm(oligo, probe, **args)
        except Exception:
            return None
    except Exception:
        return None
    if value is None or value <= 0:
        return None
    return round(float(value), 2)


def scan_oligo(
    oligo: str,
    genome: str,
    *,
    accession: str = "",
    oligo_name: str = "",
    role: str = "primer",
    seed_length: int = 8,
    max_mismatches_reported: int = 6,
    reaction: dict | None = None,
) -> OligoScan:
    """Find the best binding site for one oligo in one genome.

    "Best" means fewest mismatches; ties are broken by the higher site Tm, then
    by the earlier position, so the result does not depend on dict or set order.
    """
    oligo = oligo.upper().replace("U", "T")
    plus = genome.upper().replace("U", "T")
    minus = reverse_complement(plus)
    length = len(oligo)
    args = reaction_args(reaction)

    if length < seed_length:
        return OligoScan(oligo_name, role, accession, evaluable=False, note="oligo shorter than the seed")

    perfect_tm = _tm(oligo, oligo, args)
    candidates: dict[tuple[str, int], Site] = {}

    for strand, sequence in (("+", plus), ("-", minus)):
        for offset, expansions in _seeds(oligo, seed_length):
            for seed in expansions:
                search_from = 0
                while True:
                    found = sequence.find(seed, search_from)
                    if found < 0:
                        break
                    search_from = found + 1
                    start = found - offset
                    if start < 0 or start + length > len(sequence):
                        continue
                    key = (strand, start)
                    if key in candidates:
                        continue
                    site_bases = sequence[start : start + length]
                    count, positions, ambiguous = _compare(oligo, site_bases)
                    if count > max_mismatches_reported:
                        continue
                    resolved = _resolve_for_tm(oligo, site_bases)
                    candidates[key] = Site(
                        accession=accession,
                        start=start if strand == "+" else len(sequence) - start - length,
                        strand=strand,
                        genome_site=site_bases,
                        mismatches=count,
                        mismatch_positions=positions,
                        ambiguous_positions=ambiguous,
                        tm_site_c=_tm(oligo, resolved, args),
                        tm_perfect_c=perfect_tm,
                    )

    if not candidates:
        return OligoScan(
            oligo_name,
            role,
            accession,
            evaluable=True,
            note="no binding site found within the reported mismatch limit",
            sites_considered=0,
        )

    ordered = sorted(
        candidates.values(),
        key=lambda site: (site.mismatches, -(site.tm_site_c or -999.0), site.start, site.strand),
    )
    best = ordered[0]
    scan = OligoScan(
        oligo_name,
        role,
        accession,
        best_site=best,
        sites_considered=len(ordered),
        alternatives=ordered[1:4],
    )
    if best.ambiguous_positions:
        scan.evaluable = False
        scan.note = (
            f"{len(best.ambiguous_positions)} ambiguous base(s) under the oligo; "
            "this record cannot say whether it matches"
        )
    return scan
