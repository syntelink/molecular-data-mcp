"""Deterministic oligo-versus-genome analysis, independent of any data source."""

from .rules import SCORING_VERSION, Rules, call_oligo
from .scan import OligoScan, Site, reverse_complement, scan_oligo
from .score import DEFAULT_MAX_AMPLICON_BP, AmpliconResult, GenomeResult, OligoResult, score_genome

__all__ = [
    "SCORING_VERSION",
    "Rules",
    "call_oligo",
    "OligoScan",
    "Site",
    "reverse_complement",
    "scan_oligo",
    "DEFAULT_MAX_AMPLICON_BP",
    "AmpliconResult",
    "GenomeResult",
    "OligoResult",
    "score_genome",
]
