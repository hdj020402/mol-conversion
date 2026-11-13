"""Configuration objects for the perception subpackage.

All scoring weights, penalty shapes and search parameters.  Defaults
are the preset ``"v0"``; calibrated presets are versioned in
``PRESETS``.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Literal

ChargePenaltyShape = Literal["quadratic", "linear", "hybrid"]
SanitizeTier = Literal["off", "check", "strict"]


@dataclass(frozen=True)
class ScoringConfig:
    """Scoring weights and shapes (lower score is better).  Weights
    follow xyzgraph's cheminf defaults; deviation notes in
    docs/perception-notes.md."""

    violation_weight: float = 1000.0
    violation_exponent: float = 2.0

    formal_charge_weight: float = 10.0
    charged_atoms_weight: float = 10.0
    charge_error_weight: float = 10.0
    electronegativity_weight: float = 2.0
    valence_error_weight: float = 6.0
    geometry_weight: float = 10.0
    radical_weight: float = 2.0

    # per-atom charge penalty: q² (default) / |q| / max(q², |q|)
    charge_penalty_shape: ChargePenaltyShape = "quadratic"

    # EN window anchors: negative charge free at chi_hi, positive at chi_lo
    chi_lo: float = 2.5
    chi_hi: float = 3.5

    # expected d / vdw_sum per bond order (single/double/triple)
    geometry_reference_single: float = 0.45
    geometry_reference_double: float = 0.39
    geometry_reference_triple: float = 0.35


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
    preset: str = "v0"


# ---------------------------------------------------------------------------
# Versioned presets
# ---------------------------------------------------------------------------

PRESETS: dict[str, PerceptionConfig] = {
    "v0": PerceptionConfig(preset="v0"),
    "v1-radical-lean": PerceptionConfig(
        scoring=replace(
            ScoringConfig(),
            radical_weight=1.5,
            charge_penalty_shape="quadratic",
        ),
        preset="v1-radical-lean",
    ),
}


def get_config(config: PerceptionConfig | str | None) -> PerceptionConfig:
    """Resolve a config from a preset name or pass through an object."""
    if config is None:
        return PRESETS["v0"]
    if isinstance(config, str):
        try:
            return PRESETS[config]
        except KeyError:
            raise ValueError(
                f"Unknown perception preset {config!r}. "
                f"Available: {', '.join(sorted(PRESETS))}"
            ) from None
    return config
