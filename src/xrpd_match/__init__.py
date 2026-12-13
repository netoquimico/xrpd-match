"""xrpd-match: compare a measured XRPD scan with reference patterns or CIFs."""

from .compare import MatchResult, compare, rank
from .io import Pattern, read_pattern

__all__ = ["Pattern", "read_pattern", "compare", "rank", "MatchResult"]
__version__ = "0.1.0"
