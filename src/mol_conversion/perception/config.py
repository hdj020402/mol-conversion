"""Configuration objects for the perception subpackage.

All scoring weights, penalty shapes and search parameters. Weight
rationales are recorded in docs/perception-notes.md.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Literal

ChargePenaltyShape = Literal["quadratic", "linear", "hybrid"]
SanitizeTier = Literal["off", "check", "strict"]


@dataclass(frozen=True)
class ScoringConfig:
    """Scoring weights and shapes (lower score is better)."""

    violation_weight: float = 1000.0

    formal_charge_weight: float = 10.0
    charged_atoms_weight: float = 10.0
    electronegativity_weight: float = 1.0
    valence_error_weight: float = 6.0
    radical_weight: float = 20.0

    # per-atom charge penalty: q² (default) / |q| / max(q², |q|)
    charge_penalty_shape: ChargePenaltyShape = "quadratic"

    # EN window anchors: negative charge is free at chi_hi (oxygen,
    # the canonical negative-charge host), positive at chi_lo (carbon,
    # the carbocation host); the price is linear in chi between them
    chi_lo: float = 2.55
    chi_hi: float = 3.44


@dataclass(frozen=True)
class SearchConfig:
    """Search parameters: top-k seeded starts + beam refinement."""

    topk_starts: int = 8
    beam_width: int = 3
    beam_max_iterations: int = 50
    beam_edges_per_iteration: int = 10
    beam_min_improvement: float = 1e-6


@dataclass(frozen=True)
class PerceptionConfig:
    """Top-level configuration: scoring + search + acceptance tier."""

    scoring: ScoringConfig = field(default_factory=ScoringConfig)
    search: SearchConfig = field(default_factory=SearchConfig)
    # sanitize acceptance tier: "off" (default) / "check" (warn +
    # fall back) / "strict" (raise)
    sanitize_tier: SanitizeTier = "off"
