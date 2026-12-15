"""Genome sets: where the sequences to scan against come from.

Three ways in, in the order a user is likely to reach for them:

1. ``bundled:<name>`` - a small set that ships with the package, so the server
   works offline the moment it is installed.
2. ``file:<path>`` - a FASTA file or a directory of them on the caller's disk.
3. ``ncbi:<taxon>`` - genomes NCBI released in a date window. This needs
   network access and the ``datasets`` CLI, so it is the only path that cannot
   run in a sandbox.

Every path returns the same thing: a list of ``Genome`` records and a
``SourceRecord`` describing exactly what was read.
"""

from __future__ import annotations

import gzip
import json
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

from ..provenance import SourceRecord, now_iso, sha256_of

DATA_ROOT = Path(__file__).resolve().parent.parent / "_data"
BUNDLED_ROOT = DATA_ROOT / "fixtures"
if not BUNDLED_ROOT.exists():  # running from a source checkout
    BUNDLED_ROOT = Path(__file__).resolve().parents[3] / "fixtures"


@dataclass(frozen=True)
class Genome:
    accession: str
    sequence: str
    description: str = ""
    released: str = ""

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def ambiguous_fraction(self) -> float:
        if not self.sequence:
            return 1.0
        unknown = sum(1 for base in self.sequence.upper() if base not in "ACGT")
        return round(unknown / len(self.sequence), 4)


class GenomeSetError(ValueError):
    """The genome set could not be read, and the caller needs to know why."""


def parse_fasta(text: str) -> list[Genome]:
    """Parse FASTA text. The accession is the first token of the header."""
    genomes: list[Genome] = []
    accession = ""
    description = ""
    chunks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if accession:
                genomes.append(Genome(accession, "".join(chunks), description))
            header = line[1:].strip()
            accession, _, description = header.partition(" ")
            chunks = []
        else:
            chunks.append(line.upper())
    if accession:
        genomes.append(Genome(accession, "".join(chunks), description))
    return genomes


def _read_text(path: Path) -> str:
    if path.suffix == ".gz":
        return gzip.decompress(path.read_bytes()).decode()
    return path.read_text()


def _bundled_paths() -> dict[str, Path]:
    """Bundled genome sets: the demo sets, plus the pinned reference sequences.

    The reference sequences under ``fixtures/sequences`` are real records listed
    in ``fixtures/MANIFEST.json`` with their SHA-256, so a scan against one is
    reproducible.
    """
    paths: dict[str, Path] = {}
    if not BUNDLED_ROOT.exists():
        return paths
    for pattern in ("*.fasta", "sequences/*.fa", "sequences/*.fa.gz"):
        for path in sorted(BUNDLED_ROOT.glob(pattern)):
            name = path.name.split(".fa")[0]
            paths.setdefault(name, path)
    return paths


def list_bundled() -> list[str]:
    return sorted(_bundled_paths())


def _load_bundled(name: str) -> tuple[list[Genome], SourceRecord]:
    path = _bundled_paths().get(name, BUNDLED_ROOT / f"{name}.fasta")
    if not path.exists():
        raise GenomeSetError(
            f"no bundled genome set called {name!r}; available: {', '.join(list_bundled()) or 'none'}"
        )
    genomes = parse_fasta(_read_text(path))
    meta_path = path.with_suffix(".json")
    note = ""
    if meta_path.exists():
        note = json.loads(meta_path.read_text()).get("note", "")
    elif path.parent.name == "sequences":
        note = "pinned reference sequence; see fixtures/MANIFEST.json for its source and SHA-256"
    return genomes, SourceRecord(
        name=f"bundled:{name}",
        query=str(path.name),
        retrieved_at=now_iso(),
        records=len(genomes),
        sha256=sha256_of([g.accession + g.sequence for g in genomes]),
        note=note,
    )


def _load_files(spec: str) -> tuple[list[Genome], SourceRecord]:
    path = Path(spec).expanduser()
    if not path.exists():
        raise GenomeSetError(f"no such path: {path}")
    files = (
        sorted(p for p in path.iterdir() if p.suffix in {".fasta", ".fa", ".fna", ".gz"})
        if path.is_dir()
        else [path]
    )
    if not files:
        raise GenomeSetError(f"no FASTA files in {path}")
    genomes: list[Genome] = []
    for file in files:
        genomes.extend(parse_fasta(_read_text(file)))
    if not genomes:
        raise GenomeSetError(f"no sequences parsed from {path}")
    return genomes, SourceRecord(
        name="file",
        query=str(path),
        retrieved_at=now_iso(),
        records=len(genomes),
        sha256=sha256_of([g.accession + g.sequence for g in genomes]),
    )


def _load_ncbi(
    taxon: str,
    released_after: str = "",
    released_before: str = "",
    max_genomes: int = 200,
    complete_only: bool = True,
) -> tuple[list[Genome], SourceRecord]:
    """Download virus genomes with the NCBI ``datasets`` CLI.

    The CLI has no released-before flag, so the upper bound is applied here
    after the download, on each record's release date.
    """
    if shutil.which("datasets") is None:
        raise GenomeSetError(
            "the NCBI 'datasets' CLI is not installed or not on PATH. "
            "Install it from https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/ "
            "or pass a bundled: or file: genome set instead."
        )
    command = ["datasets", "download", "virus", "genome", "taxon", taxon, "--no-progressbar"]
    if released_after:
        command += ["--released-after", released_after]
    if complete_only:
        command += ["--complete-only"]

    with tempfile.TemporaryDirectory() as workdir:
        archive = Path(workdir) / "genomes.zip"
        command += ["--filename", str(archive)]
        completed = subprocess.run(command, capture_output=True, text=True, timeout=900)
        if completed.returncode != 0:
            raise GenomeSetError(f"datasets download failed: {completed.stderr.strip()[:400]}")
        import zipfile

        with zipfile.ZipFile(archive) as bundle:
            names = [n for n in bundle.namelist() if n.endswith((".fna", ".fasta"))]
            if not names:
                raise GenomeSetError("the download contained no sequence file")
            text = bundle.read(names[0]).decode()

    genomes = parse_fasta(text)
    if released_before:
        genomes = [g for g in genomes if not g.released or g.released <= released_before]
    truncated = len(genomes) > max_genomes
    genomes = genomes[:max_genomes]
    return genomes, SourceRecord(
        name="ncbi-datasets",
        url="https://www.ncbi.nlm.nih.gov/datasets/",
        query=" ".join(command[:-2]),
        retrieved_at=now_iso(),
        records=len(genomes),
        sha256=sha256_of([g.accession for g in genomes]),
        note=f"truncated to the first {max_genomes} records" if truncated else "",
    )


def load_genome_set(
    spec: str,
    *,
    released_after: str = "",
    released_before: str = "",
    max_genomes: int = 200,
) -> tuple[list[Genome], SourceRecord]:
    """Load a genome set from a ``bundled:``, ``file:`` or ``ncbi:`` spec."""
    scheme, _, rest = spec.partition(":")
    if not rest:
        scheme, rest = "bundled", spec
    if scheme == "ncbi":
        return _load_ncbi(rest, released_after, released_before, max_genomes)
    if scheme == "bundled":
        genomes, source = _load_bundled(rest)
    elif scheme == "file":
        genomes, source = _load_files(rest)
    else:
        raise GenomeSetError(f"unknown genome set scheme {scheme!r}; use bundled:, file: or ncbi:")

    if len(genomes) > max_genomes:
        genomes = genomes[:max_genomes]
        source.records = len(genomes)
        source.note = (source.note + " " if source.note else "") + (
            f"truncated to the first {max_genomes} records"
        )
    return genomes, source
