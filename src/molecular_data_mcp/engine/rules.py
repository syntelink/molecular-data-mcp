"""Detection rules and the per-oligo call.

A rule set says what counts as a binding site good enough to detect. Defaults
here are deliberately ordinary and are documented in the README; they are not
anyone's validated acceptance criteria, and the tools say so on every result.

The rule set carries a ``scoring_version``. Change the meaning of a rule and
that number goes up, so an answer from an earlier version can still be
reproduced.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

from .scan import OligoScan

SCORING_VERSION = 1


@dataclass(frozen=True)
class Rules:
    """Thresholds applied to a binding site.

    Attributes:
        max_mismatches: Most mismatches an oligo may have and still be called a match.
        three_prime_window: Bases at a primer's 3' end where any mismatch fails it.
            0 turns the rule off.
        probe_three_prime_window: The same window for probes. 0 by default, because
            published wet-lab cases do not report probe mismatch distance from the 3' end.
        primer_max_tm_drop_c: Most Tm a primer may lose against the site, in Celsius.
        probe_max_tm_drop_c: The same for probes.
        min_site_tm_c: Lowest acceptable site Tm. None turns the rule off.
        seed_length: Exact seed length used to find candidate sites.
        max_mismatches_reported: Sites worse than this are not considered at all.
        reaction: PCR reaction conditions for the Tm calculation.
    """

    max_mismatches: int = 1
    three_prime_window: int = 5
    probe_three_prime_window: int = 0
    primer_max_tm_drop_c: float | None = 5.0
    probe_max_tm_drop_c: float | None = 8.0
    min_site_tm_c: float | None = None
    seed_length: int = 8
    max_mismatches_reported: int = 6
    reaction: tuple[tuple[str, float], ...] = ()

    @classmethod
    def from_dict(cls, data: dict | None) -> Rules:
        data = dict(data or {})
        reaction = data.pop("reaction", None) or {}
        known = {field for field in cls.__dataclass_fields__ if field != "reaction"}
        unknown = sorted(set(data) - known)
        if unknown:
            raise ValueError(f"unknown rule(s): {', '.join(unknown)}")
        return cls(**data, reaction=tuple(sorted((k, float(v)) for k, v in reaction.items())))

    def as_dict(self) -> dict:
        data = asdict(self)
        data["reaction"] = dict(self.reaction)
        data["scoring_version"] = SCORING_VERSION
        return data

    def window_for(self, role: str) -> int:
        return self.probe_three_prime_window if role == "probe" else self.three_prime_window

    def max_tm_drop_for(self, role: str) -> float | None:
        return self.probe_max_tm_drop_c if role == "probe" else self.primer_max_tm_drop_c


def call_oligo(scan: OligoScan, rules: Rules) -> tuple[str, str]:
    """Return (verdict, reason) for one oligo at one genome.

    Verdicts are "match", "no_match" and "not_evaluable". A not_evaluable
    result is never silently counted as either of the other two.
    """
    if not scan.evaluable:
        return "not_evaluable", scan.note or "not evaluable"
    site = scan.best_site
    if site is None:
        return "no_match", scan.note or "no binding site found"

    if site.mismatches > rules.max_mismatches:
        return "no_match", f"{site.mismatches} mismatches, limit is {rules.max_mismatches}"

    window = rules.window_for(scan.role)
    distance = site.distance_from_three_prime()
    if window and distance is not None and distance < window:
        return "no_match", f"mismatch {distance} base(s) from the 3' end, window is {window}"

    limit = rules.max_tm_drop_for(scan.role)
    drop = site.tm_drop_c
    if limit is not None and drop is not None and drop > limit:
        return "no_match", f"Tm drop {drop} C, limit is {limit} C"

    floor = rules.min_site_tm_c
    if floor is not None and site.tm_site_c is not None and site.tm_site_c < floor:
        return "no_match", f"site Tm {site.tm_site_c} C, floor is {floor} C"

    if site.mismatches:
        return "match", f"{site.mismatches} mismatch(es) tolerated under these rules"
    return "match", "exact match"
