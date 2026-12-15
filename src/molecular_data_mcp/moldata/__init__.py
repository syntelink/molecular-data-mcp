"""Structural and chemical tools over a pinned RCSB PDB snapshot.

Ported from the moldata-mcp prototype. Every byte these modules parse comes
from a file listed in fixtures/MANIFEST.json with its SHA-256, or from the same
pinned snapshot fetched on demand, so a result can be reproduced later.
"""

from .. import __version__

__all__ = ["__version__"]
