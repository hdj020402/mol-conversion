"""Joint charge/radical completion for a fixed bond-order assignment."""

from __future__ import annotations

from collections.abc import Callable, Iterator

import numpy as np

from .config import SearchConfig, ScoringConfig
from .scoring import Scorer
from .state import MoleculeFacts, PerceptionState
from .utils import bo_sum, effective_valences, valence_cap

_Reading = tuple[int, int]
_Options = list[list[_Reading]]
_Assignment = tuple[tuple[int, ...], tuple[int, ...]]
_StateKey = tuple[float, int, bytes]
# A bounded-DP prefix is (heuristic cost, charges, radicals).
_Partial = tuple[float, tuple[int, ...], tuple[int, ...]]


def _local_readings(
    facts: MoleculeFacts, bo_sums: np.ndarray, max_atom_charge: int
) -> _Options:
    """Legal local (charge, radical) readings at the current bond orders.

    ``max_atom_charge`` bounds the absolute local charge, independently of
    the total molecular charge. The cap further restricts charge without
    choosing it: a neutral octet is not imposed on onium or higher-period
    centres. Radical parity follows the actual non-bonding electron count;
    at most two radicals per atom are admitted, consistently with the
    existing search-space boundary.
    """
    if max_atom_charge < 0:
        raise ValueError("max_atom_charge must be non-negative")
    options: _Options = []
    for a, ve in enumerate(facts.valence_electrons):
        b = int(bo_sums[a])
        v = int(ve)
        shell = int(facts.shells[a])
        # cap(q) >= b is necessary for at least rad=0. Unlike neutral
        # valence rules, these bounds allow charged onium readings.
        q_min = max(b + v - shell, -max_atom_charge)
        q_max = min(v - b, max_atom_charge)
        atom_options: list[_Reading] = []
        for q in range(q_min, q_max + 1):
            nb = v - q - b
            cap = int(valence_cap(v, shell, q))
            for rad in range(nb % 2, min(nb, 2) + 1, 2):
                if b + rad <= cap:
                    atom_options.append((q, rad))
        options.append(atom_options)
    return options


def _local_costs(
    facts: MoleculeFacts,
    bo_sums: np.ndarray,
    options: _Options,
    scoring: ScoringConfig,
) -> list[list[float]]:
    """Atom-local heuristic costs for bounded-prefix ordering only.

    These are the Scorer's additive atom terms. Polar-bond folding is
    deliberately omitted: it is not known until both atomic charges are
    assigned, and is evaluated by the complete Scorer on final candidates.
    """
    costs: list[list[float]] = []
    for a, atom_options in enumerate(options):
        v = int(facts.valence_electrons[a])
        shell = int(facts.shells[a])
        b = int(bo_sums[a])
        chi = float(facts.electronegativity[a])
        atom_costs: list[float] = []
        for q, rad in atom_options:
            eff = effective_valences(v, shell, q)
            gap = min(abs(b + rad - valence) for valence in eff)
            cost = (
                scoring.formal_charge_weight * q * q
                + scoring.charged_atoms_weight * (q != 0)
                + scoring.electronegativity_weight
                * (
                    max(-q, 0) * max(scoring.chi_hi - chi, 0.0)
                    + max(q, 0) * max(chi - scoring.chi_lo, 0.0)
                )
                + scoring.valence_error_weight * gap**3
                + scoring.radical_weight * ((rad + 1) // 2)
            )
            atom_costs.append(float(cost))
        costs.append(atom_costs)
    return costs


def _charge_suffix_bounds(options: _Options) -> tuple[list[int], list[int]]:
    suffix_min = [0] * (len(options) + 1)
    suffix_max = [0] * (len(options) + 1)
    for i in range(len(options) - 1, -1, -1):
        qs = [q for q, _ in options[i]]
        suffix_min[i] = suffix_min[i + 1] + min(qs)
        suffix_max[i] = suffix_max[i + 1] + max(qs)
    return suffix_min, suffix_max


def _exact_assignments(
    options: _Options, charge: int, min_radicals: int
) -> Iterator[_Assignment]:
    """Stream every globally feasible assignment, without scoring prefixes."""
    suffix_min, suffix_max = _charge_suffix_bounds(options)
    suffix_max_radicals = [0] * (len(options) + 1)
    for i in range(len(options) - 1, -1, -1):
        # Saturating addition keeps this a true upper bound when the
        # accumulated radical lower bound is capped at min_radicals.
        suffix_max_radicals[i] = min(
            max(rad for _, rad in options[i]) + suffix_max_radicals[i + 1],
            min_radicals,
        )
    qs = [0] * len(options)
    rs = [0] * len(options)

    def visit(i: int, sum_q: int, sum_r: int) -> Iterator[_Assignment]:
        if i == len(options):
            if sum_q == charge and sum_r >= min_radicals:
                yield tuple(qs), tuple(rs)
            return
        for q, rad in options[i]:
            new_q = sum_q + q
            if not (suffix_min[i + 1] <= charge - new_q <= suffix_max[i + 1]):
                continue
            new_r = min(sum_r + rad, min_radicals)
            if new_r + suffix_max_radicals[i + 1] < min_radicals:
                continue
            qs[i], rs[i] = q, rad
            yield from visit(i + 1, new_q, new_r)

    yield from visit(0, 0, 0)


def _bounded_assignments(
    options: _Options,
    costs: list[list[float]],
    charge: int,
    min_radicals: int,
    width: int,
) -> list[_Partial]:
    """Retain heuristic prefixes per (charge, capped radical sum) key."""
    prefixes: dict[tuple[int, int], list[_Partial]] = {(0, 0): [(0.0, (), ())]}
    suffix_min, suffix_max = _charge_suffix_bounds(options)

    for i, atom_options in enumerate(options):
        nxt: dict[tuple[int, int], list[_Partial]] = {}
        for (sum_q, sum_r), states in prefixes.items():
            for cost, qs, rs in states:
                for (q, rad), local_cost in zip(atom_options, costs[i]):
                    new_q = sum_q + q
                    if not (suffix_min[i + 1] <= charge - new_q <= suffix_max[i + 1]):
                        continue
                    new_r = min(sum_r + rad, min_radicals)
                    item = (cost + local_cost, qs + (q,), rs + (rad,))
                    nxt.setdefault((new_q, new_r), []).append(item)
        for states in nxt.values():
            states.sort(key=lambda item: (item[0], item[1], item[2]))
            del states[width:]
        prefixes = nxt
        if not prefixes:
            break

    return [
        item
        for (sum_q, sum_r), states in prefixes.items()
        if sum_q == charge and sum_r >= min_radicals
        for item in states
    ]


def _width_for(options: _Options, cfg: SearchConfig) -> int | None:
    if cfg.electron_exact_limit is None:
        return None
    product = 1
    for atom_options in options:
        product *= len(atom_options)
        if product > cfg.electron_exact_limit:
            return cfg.electron_width
    return None


def electronic_best(
    facts: MoleculeFacts,
    bond_orders: np.ndarray,
    cfg: SearchConfig,
    scorer: Scorer,
    state_key: Callable[[Scorer, PerceptionState], _StateKey],
) -> PerceptionState | None:
    """Return the best charge/radical completion of a BO assignment.

    Exact completion streams every globally feasible local assignment and
    scores only complete states. If the local option product exceeds the
    configured limit, atom-local costs order bounded DP prefixes instead;
    this is explicitly heuristic and excludes polar-bond folding. Every
    final candidate is ranked by the complete Scorer in either mode.
    ``electron_exact_limit=None`` always selects exact completion.
    """
    bo_sums = bo_sum(facts.edges, bond_orders, facts.n_atoms)
    options = _local_readings(facts, bo_sums, cfg.max_atom_charge)
    if any(not atom_options for atom_options in options):
        return None
    width = _width_for(options, cfg)
    candidates: Iterator[_Assignment]
    if width is None:
        candidates = _exact_assignments(options, facts.charge, facts.multiplicity - 1)
    else:
        costs = _local_costs(facts, bo_sums, options, scorer.cfg)
        candidates = iter(
            (qs, rs)
            for _, qs, rs in _bounded_assignments(
                options, costs, facts.charge, facts.multiplicity - 1, width
            )
        )

    best: PerceptionState | None = None
    best_key: _StateKey | None = None
    for qs, rs in candidates:
        state = PerceptionState(
            bond_orders.copy(),
            np.asarray(qs, dtype=np.int64),
            np.asarray(rs, dtype=np.int64),
        )
        key = state_key(scorer, state)
        if best_key is None or key < best_key:
            best = state
            best_key = key
    return best
