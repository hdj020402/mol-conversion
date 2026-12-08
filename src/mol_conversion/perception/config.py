"""Configuration objects for the perception subpackage.

All scoring weights and search parameters. Weight rationales are
recorded in docs/perception-notes.md.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

SanitizeTier = Literal["off", "check", "strict"]


@dataclass(frozen=True)
class ScoringConfig:
    """Scoring weights and electronegativity anchors (lower is better)."""

    violation_weight: float = 1000.0

    formal_charge_weight: float = 10.0
    charged_atoms_weight: float = 10.0
    electronegativity_weight: float = 1.0
    valence_error_weight: float = 6.0
    radical_weight: float = 20.0

    # EN window anchors: negative charge is free at chi_hi (oxygen,
    # the canonical negative-charge host), positive at chi_lo (carbon,
    # the carbocation host); the price is linear in chi between them
    chi_lo: float = 2.55
    chi_hi: float = 3.44


@dataclass(frozen=True)
class SearchConfig:
    """Search parameters: BO enumeration + electronic completion."""

    # Maximum absolute formal charge per atom: 1 admits -1, 0 and +1.
    max_atom_charge: int = 1
    # None enumerates the complete slot-capacity matching space.
    topk_starts: int | None = 8
    # None disables the exact-DP size limit and never truncates prefixes.
    electron_exact_limit: int | None = 2_000_000
    # Used only when the local option product exceeds the exact limit.
    electron_width: int = 8


@dataclass(frozen=True)
class PerceptionConfig:
    """Top-level configuration: scoring + search + acceptance tier."""

    scoring: ScoringConfig = field(default_factory=ScoringConfig)
    search: SearchConfig = field(default_factory=SearchConfig)
    # sanitize acceptance tier: "off" (default) / "check" (warn +
    # fall back) / "strict" (raise)
    sanitize_tier: SanitizeTier = "off"
