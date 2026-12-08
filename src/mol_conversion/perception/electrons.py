"""Joint charge/radical completion for a fixed bond-order assignment."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

from .config import SearchConfig, ScoringConfig
from .scoring import Scorer
from .state import MoleculeFacts, PerceptionState
from .utils import bo_sum, effective_valences, valence_cap

# A partial assignment is (local cost, charges, radicals).
_Partial = tuple[float, tuple[int, ...], tuple[int, ...]]


def _local_readings(
    facts: MoleculeFacts,
    bo_sums: np.ndarray,
    scoring: ScoringConfig,
    max_atom_charge: int,
) -> list[list[tuple[int, int, float]]]:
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
    ve = facts.valence_electrons.astype(np.int64)
    options: list[list[tuple[int, int, float]]] = []
    for a in range(facts.n_atoms):
        b = int(bo_sums[a])
        v = int(ve[a])
        shell = int(facts.shells[a])
        # cap(q) >= b is necessary for at least rad=0. Unlike neutral
        # valence rules, these bounds allow charged onium readings.
        q_min = max(b + v - shell, -max_atom_charge)
        q_max = min(v - b, max_atom_charge)
        atom_options: list[tuple[int, int, float]] = []
        for q in range(q_min, q_max + 1):
            nb = v - q - b
            cap = int(valence_cap(v, shell, q))
            eff = effective_valences(v, shell, q)
            for rad in range(nb % 2, min(nb, 2) + 1, 2):
                if b + rad > cap:
                    continue
                gap = min(abs(b + rad - valence) for valence in eff)
                # This local cost orders bounded DP prefixes. The complete
                # Scorer is always applied after global assembly, because
                # polar-bond folding is a pair property, not an atom property.
                cost = (
                    scoring.formal_charge_weight * q * q
                    + scoring.charged_atoms_weight * (q != 0)
                    + scoring.electronegativity_weight
                    * (
                        max(-q, 0)
                        * max(scoring.chi_hi - float(facts.electronegativity[a]), 0.0)
                        + max(q, 0)
                        * max(float(facts.electronegativity[a]) - scoring.chi_lo, 0.0)
                    )
                    + scoring.valence_error_weight * gap**3
                    + scoring.radical_weight * np.ceil(rad / 2.0)
                )
                atom_options.append((q, rad, float(cost)))
        atom_options.sort(key=lambda item: (item[2], item[0], item[1]))
        options.append(atom_options)
    return options


def _charge_suffix_bounds(
    options: list[list[tuple[int, int, float]]],
) -> tuple[list[int], list[int]]:
    suffix_min = [0] * (len(options) + 1)
    suffix_max = [0] * (len(options) + 1)
    for i in range(len(options) - 1, -1, -1):
        qs = [item[0] for item in options[i]]
        suffix_min[i] = suffix_min[i + 1] + min(qs)
        suffix_max[i] = suffix_max[i + 1] + max(qs)
    return suffix_min, suffix_max


def _complete(
    options: list[list[tuple[int, int, float]]],
    charge: int,
    min_radicals: int,
    width: int | None,
) -> dict[tuple[int, int], _Partial]:
    """DP over (charge, capped radical sum), retaining the best prefix
    per key. Exact when ``width`` is None; bounded otherwise."""
    prefixes: dict[tuple[int, int], list[_Partial]] = {(0, 0): [(0.0, (), ())]}
    suffix_min, suffix_max = _charge_suffix_bounds(options)

    for i, atom_options in enumerate(options):
        nxt: dict[tuple[int, int], list[_Partial]] = {}
        for (sum_q, sum_r), states in prefixes.items():
            for cost, qs, rs in states:
                for q, rad, local_cost in atom_options:
                    new_q = sum_q + q
                    if not (suffix_min[i + 1] <= charge - new_q <= suffix_max[i + 1]):
                        continue
                    new_r = min(sum_r + rad, min_radicals)
                    item = (cost + local_cost, qs + (q,), rs + (rad,))
                    nxt.setdefault((new_q, new_r), []).append(item)
        if width is not None:
            for states in nxt.values():
                states.sort(key=lambda item: (item[0], item[1], item[2]))
                del states[width:]
        prefixes = nxt
        if not prefixes:
            break

    best: dict[tuple[int, int], _Partial] = {}
    for (sum_q, sum_r), states in prefixes.items():
        if sum_q != charge or sum_r < min_radicals:
            continue
        previous = best.get((sum_q, sum_r))
        candidate = min(states)
        if previous is None or candidate < previous:
            best[(sum_q, sum_r)] = candidate
    return best


def electronic_best(
    facts: MoleculeFacts,
    bond_orders: np.ndarray,
    cfg: SearchConfig,
    scorer: Scorer,
    state_key: Callable[[Scorer, PerceptionState], tuple[float, int, bytes]],
) -> PerceptionState | None:
    """Return the best charge/radical completion of a BO assignment.

    The DP combines atom-local scores, including all charge, EN, valence
    and radical terms. Polar-bond folding is nonlocal but depends only on
    the complete charge vector, so it cannot reverse the ordering of two
    states sharing a charge vector. Small local products are exhaustive;
    larger products use bounded prefixes and are explicitly heuristic.
    ``electron_exact_limit=None`` disables the size limit and leaves all
    DP prefixes untruncated.
    """
    bo_sums = bo_sum(facts.edges, bond_orders, facts.n_atoms)
    options = _local_readings(facts, bo_sums, scorer.cfg, cfg.max_atom_charge)
    if any(not atom_options for atom_options in options):
        return None
    if cfg.electron_exact_limit is None:
        width = None
    else:
        product = 1
        for atom_options in options:
            product *= len(atom_options)
            if product > cfg.electron_exact_limit:
                break
        width = None if product <= cfg.electron_exact_limit else cfg.electron_width
    partials = _complete(options, facts.charge, facts.multiplicity - 1, width)
    best: PerceptionState | None = None
    best_key = None
    for _cost, qs, rs in partials.values():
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
