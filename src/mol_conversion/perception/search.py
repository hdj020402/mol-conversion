"""Seeding and beam refinement for the perception search.

Seeding: top-k pi-slot matchings (near-tied matchings all get scored).
Beam: repair pass for seeds that still carry violations — bond-order
moves, exchanges, and charge-pair moves; only runs when needed.
"""

from __future__ import annotations

import heapq
from dataclasses import dataclass

import numpy as np

from .config import PerceptionConfig
from .scoring import Scorer
from .state import MoleculeFacts, PerceptionState
from .utils import (
    bo_sum,
    degrees,
    effective_valences,
    nonbonding,
    typical_valences,
    valence_cap,
)

# ---------------------------------------------------------------------------
# Seeding: top-k maximum matchings over pi slots
# ---------------------------------------------------------------------------


@dataclass
class SearchResult:
    state: PerceptionState
    score: float
    from_beam: bool


def _bonded_pair_weights(facts: MoleculeFacts) -> np.ndarray:
    """Closeness per skeleton edge: shorter bonds are likelier pi sites."""
    return 1.0 - facts.distances / facts.vdw_sums


def _slot_count(facts: MoleculeFacts) -> np.ndarray:
    """Pi-slot count per atom: how many more electrons the atom can
    invest in bonding under the all-single-bond neutral reading —
    ``min(ve - degree, shell - ve + 1 - degree)``: the electron
    account and the shell headroom (with the +1 onium-donation
    allowance: an O⁺/N⁺ centre can host one bond beyond its neutral
    octet), whichever runs out first."""
    deg = degrees(facts.edges, facts.n_atoms)
    shell_room = facts.shells - facts.valence_electrons + 1 - deg
    nb_electrons = facts.valence_electrons - deg
    slots: np.ndarray = np.maximum(np.minimum(nb_electrons, shell_room), 0)
    return slots


def enumerate_top_matchings(
    facts: MoleculeFacts,
    pair_weights: np.ndarray,
    slots: np.ndarray,
    k: int,
) -> list[list[int]]:
    """Best-first enumeration of slot-capacity matchings, ordered by
    total weight then pair count and bounded to ``k`` results. Each atom
    can be matched ``slots[a]`` times (one slot per matched edge), and the same edge can appear twice — two matches
    on one edge are how a triple bond enters the seed space. Only edges
    with slots on both atoms are candidates (H never has slots)."""
    capacity = slots.astype(np.int64, copy=True)
    candidate_edges = np.flatnonzero(
        (pair_weights > 0.0)
        & (capacity[facts.edges[:, 0]] > 0)
        & (capacity[facts.edges[:, 1]] > 0)
    )
    candidate_edges = candidate_edges[
        np.argsort(-pair_weights[candidate_edges], kind="stable")
    ]
    results: list[list[int]] = []
    seen: set[tuple[int, ...]] = set()

    def greedy(forced: list[int], banned: int | None) -> list[int]:
        remaining = capacity.copy()
        out = list(forced)
        for e in forced:
            i, j = facts.edges[e]
            remaining[i] -= 1
            remaining[j] -= 1
        for e in candidate_edges:
            if e == banned:
                continue
            i, j = facts.edges[e]
            while remaining[i] > 0 and remaining[j] > 0:
                remaining[i] -= 1
                remaining[j] -= 1
                out.append(int(e))
        return out

    def weight(matching: list[int]) -> float:
        return float(pair_weights[matching].sum())

    first = greedy([], None)
    frontier: list[tuple[float, int, list[int]]] = []
    if first:
        frontier.append((-weight(first), -len(first), first))
    else:
        return results

    while frontier and len(results) < k:
        _, _, matching = heapq.heappop(frontier)
        key = tuple(sorted(matching))
        if key in seen:
            continue
        seen.add(key)
        results.append(matching)
        # Drop one occurrence at a time: a duplicated edge must be
        # droppable singly, or C=C=O cannot reach double/double from the
        # triple-pair seed.
        for idx, drop in enumerate(matching):
            rest = matching[:idx] + matching[idx + 1 :]
            new = greedy(rest, drop)
            for cand in (new, rest):
                # The empty matching is not a seed (atomised all-single
                # readings with no pi exploration).
                if not cand:
                    continue
                newkey = tuple(sorted(cand))
                if newkey in seen or len(cand) > len(matching):
                    continue
                heapq.heappush(frontier, (-weight(cand), -len(cand), cand))

    return results


# ---------------------------------------------------------------------------
# Seeded start states
# ---------------------------------------------------------------------------


def _state_from_matching(
    facts: MoleculeFacts,
    matching: list[int],
    charge: int,
) -> PerceptionState:
    """Build a start state from a pi matching: matched edges raise the
    bond order (two matches on one edge = triple); charges and radicals
    are ledger-balanced."""
    bo = np.ones(facts.n_bonds, dtype=np.int64)
    np.add.at(bo, matching, 1)
    q, rad = _balance_charges(facts, bo, charge)

    return PerceptionState(bo, q, rad)


def _balance_charges(
    facts: MoleculeFacts,
    bo: np.ndarray,
    charge: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Assign per-atom charges so the ledger closes at the requested
    total: negative charge on high-EN atoms first, positive on low-EN
    atoms with a spare electron.  A feasible start, not an optimum —
    the scorer ranks alternatives and the beam can repair."""
    ve = facts.valence_electrons.astype(np.int64)
    bo_sums = bo_sum(facts.edges, bo, facts.n_atoms)

    q = np.zeros(facts.n_atoms, dtype=np.int64)

    chi = facts.electronegativity

    remaining = charge
    nb = nonbonding(ve, q, bo_sums)

    # negative charge first: high EN atoms
    if remaining < 0:
        for a in np.argsort(-chi):
            if remaining >= 0:
                break
            if nb[a] < 0:
                continue
            q[a] -= 1
            nb[a] += 1
            remaining += 1

    # positive charge: low EN atoms with an electron to remove
    if remaining > 0:
        for a in np.argsort(chi):
            if remaining <= 0:
                break
            if nb[a] < 1:
                continue
            q[a] += 1
            nb[a] -= 1
            remaining -= 1

    # radical level: parity class first, then the level closest to a
    # typical valence (ties -> fewest radicals), capped by the atom's
    # pi slots so valence gaps close with bonds, not radical stuffing
    slots = _slot_count(facts)
    rad_out = np.zeros(facts.n_atoms, dtype=np.int64)
    for a in range(facts.n_atoms):
        nb_a = int(nb[a])
        if nb_a < 0:
            rad_out[a] = 0
            continue
        eff = typical_valences(int(ve[a]), int(facts.shells[a]))
        best_r = None
        best_key = None
        # rad <= 2: higher per-atom radical levels are outside the
        # current seed and repair space (see multiplicity support notes)
        r = nb_a % 2
        while r <= min(nb_a, slots[a], 2):
            valence = int(bo_sums[a]) + r
            gap = min(abs(valence - v) for v in eff) if eff else 0
            key = (gap, r)
            if best_key is None or key < best_key:
                best_key = key
                best_r = r
            r += 2
        rad_out[a] = best_r if best_r is not None else nb_a % 2
    return q, rad_out


# ---------------------------------------------------------------------------
# Seed selection and beam repair
# ---------------------------------------------------------------------------


def _atom_pressure(scorer: Scorer, state: PerceptionState) -> np.ndarray:
    """Per-atom valence pressure: distance to the nearest typical
    valence plus ledger violations (drives beam edge selection)."""
    bo = state.bond_orders
    bo_sums = bo_sum(scorer.facts.edges, bo, scorer.n)
    total = bo_sums + state.radicals
    pressure = np.zeros(scorer.n, dtype=float)
    for i in range(scorer.n):
        eff = effective_valences(
            int(scorer.ve[i]), int(scorer.shells[i]), int(state.charges[i])
        )
        pressure[i] = min(abs(int(total[i]) - v) for v in eff)
    nb = nonbonding(scorer.ve, state.charges, bo_sums)
    pressure += np.abs(state.radicals - nb)  # ledger parity/nonneg proxy
    return pressure


def _ladder_excess(scorer: Scorer, state: PerceptionState) -> int:
    """Total valence above the LOWEST ladder rung (clamped at 0,
    radicals count). Tie-break metric: equal scores prefer the
    smaller excess, so ring Kekulé ties land on the lower rung (the
    form RDKit's aromatic perception accepts). Atoms forced to a high
    rung by their neighbours pay excess too, but their low-rung
    alternatives carry radicals/violations and lose on score first."""
    bo_sums = bo_sum(scorer.facts.edges, state.bond_orders, scorer.n)
    v = bo_sums + state.radicals
    lowest = np.array([t[0] for t in scorer.typical], dtype=np.int64)
    return int(np.maximum(v - lowest, 0).sum())


def beam_refine(
    scorer: Scorer,
    start: PerceptionState,
    cfg: PerceptionConfig,
) -> PerceptionState:
    """Repair pass: single-edge ±1 moves, bond-order exchanges, and
    charge-pair moves on high-pressure atoms; only improving states
    enter the (narrow) beam."""
    s = cfg.search
    beam: list[tuple[float, int, PerceptionState]] = []
    current = start.copy()
    current_score = scorer.score(current)
    counter = 0
    seen = {_key(current)}

    for _ in range(s.beam_max_iterations):
        improved = False
        pressure = _atom_pressure(scorer, current)
        edge_pressure = np.maximum(pressure[scorer.edge_u], pressure[scorer.edge_v])
        hot = np.argsort(-edge_pressure)[: s.beam_edges_per_iteration]

        candidates: list[PerceptionState] = []
        for e in hot:
            for delta in (-1, 1):
                nxt = current.copy()
                bo = nxt.bond_orders
                if bo[e] + delta < 1 or bo[e] + delta > 3:
                    continue
                bo[e] += delta
                _repair_ledger(scorer, nxt)
                candidates.append(nxt)
        # pair exchanges: lower hot edge, raise another
        for e in hot:
            if current.bond_orders[e] <= 1:
                continue
            for e2 in range(scorer.e):
                if e2 == e:
                    continue
                if current.bond_orders[e2] >= 3:
                    continue
                nxt = current.copy()
                nxt.bond_orders[e] -= 1
                nxt.bond_orders[e2] += 1
                _repair_ledger(scorer, nxt)
                candidates.append(nxt)
        # charge-pair moves on the hottest atoms (onium repair)
        hot_atoms = np.argsort(-pressure)[: max(1, s.beam_width)]
        candidates.extend(_charge_moves(scorer, current, hot_atoms))

        scored = [
            (scorer.score(c), _ladder_excess(scorer, c), i, c)
            for i, c in enumerate(candidates)
        ]
        scored.sort(key=lambda t: (t[0], t[1], t[2]))
        for sc_val, _excess, _, cand in scored[: s.beam_width]:
            k = _key(cand)
            if k in seen:
                continue
            if sc_val < current_score - s.beam_min_improvement:
                seen.add(k)
                beam.append((sc_val, counter, cand))
                improved = True
        counter += 1
        if not improved or not beam:
            break
        beam.sort(key=lambda t: (t[0], t[1]))  # (score, counter)
        current_score, _, current = beam[0]
        beam = beam[: s.beam_width]

    return current


def _charge_moves(
    scorer: Scorer, current: PerceptionState, hot: np.ndarray
) -> list[PerceptionState]:
    """Charge-pair moves (+1/-1 across a bond, total charge fixed) on
    high-pressure atoms — the onium repair."""
    out: list[PerceptionState] = []
    for a in hot.tolist() if hasattr(hot, "tolist") else list(hot):
        if a < 0 or a >= scorer.n:
            continue
        nbrs: set[int] = set()
        for e, (u, v) in zip(range(scorer.e), scorer.facts.edges):
            u, v = int(u), int(v)
            if u == a:
                nbrs.add(v)
            if v == a:
                nbrs.add(u)
        for b in nbrs:
            for qa, qb in ((1, -1), (-1, 1)):
                nxt = current.copy()
                nxt.charges[a] += qa
                nxt.charges[b] += qb
                _repair_ledger(scorer, nxt)
                out.append(nxt)
    return out


def _key(state: PerceptionState) -> bytes:
    return (
        state.bond_orders.tobytes() + state.charges.tobytes() + state.radicals.tobytes()
    )


def _repair_ledger(scorer: Scorer, state: PerceptionState) -> None:
    """Reset per-atom radicals to the parity-legal level (0/1, or +2
    when that closes a valence gap within the cap)."""
    bo = state.bond_orders
    bo_sums = bo_sum(scorer.facts.edges, bo, scorer.n)
    nb = nonbonding(scorer.ve, state.charges, bo_sums)
    rad = np.where(nb >= 0, np.mod(nb, 2), 0)
    caps = np.asarray(valence_cap(scorer.ve, scorer.shells, state.charges))
    over = (bo_sums + rad) - caps
    rad = np.where(over > 0, np.maximum(rad - over, 0), rad)

    for i in range(scorer.n):
        if nb[i] < 0:
            continue
        r = int(rad[i])
        if r + 2 <= 2 and nb[i] >= r + 2:
            eff = effective_valences(
                int(scorer.ve[i]), int(scorer.shells[i]), int(state.charges[i])
            )
            v_low = int(bo_sums[i]) + r
            v_high = v_low + 2
            gap_low = min(abs(v_low - a) for a in eff)
            gap_high = min(abs(v_high - a) for a in eff)
            if (bo_sums[i] + r + 2 <= caps[i]) and gap_high < gap_low:
                rad[i] = r + 2
    state.radicals = rad.astype(np.int64)


# ---------------------------------------------------------------------------
# Top-level search
# ---------------------------------------------------------------------------


def search(facts: MoleculeFacts, cfg: PerceptionConfig, scorer: Scorer) -> SearchResult:
    """Top-k seeded starts, scored; beam-repair the best if it still
    carries violations; return the overall best state."""
    if facts.n_bonds == 0:
        bo = np.zeros(0, dtype=np.int64)
        q, rad = _balance_charges(facts, bo, facts.charge)
        state = PerceptionState(bo, q, rad)
        return SearchResult(state, scorer.score(state), from_beam=False)

    pair_weights = _bonded_pair_weights(facts)
    slots = _slot_count(facts)
    matchings = enumerate_top_matchings(
        facts, pair_weights, slots, cfg.search.topk_starts
    )
    if not matchings:
        matchings = [[]]  # all-single-bond seed

    starts = [_state_from_matching(facts, m, facts.charge) for m in matchings]

    # (score, ladder-excess) lexicographic comparison everywhere a
    # state is preferred — the excess tie-break is an explicit policy
    # (same status as the ceil placement rule), not a score term
    best = SearchResult(starts[0], scorer.score(starts[0]), from_beam=False)
    for st in starts[1:]:
        sc_val = scorer.score(st)
        if sc_val < best.score or (
            sc_val == best.score
            and _ladder_excess(scorer, st) < _ladder_excess(scorer, best.state)
        ):
            best = SearchResult(st, sc_val, from_beam=False)

    atom_units, global_units = scorer._violation_units(best.state)
    if atom_units + global_units > 0:
        repaired = beam_refine(scorer, best.state, cfg)
        rep_score = scorer.score(repaired)
        if rep_score < best.score or (
            rep_score == best.score
            and _ladder_excess(scorer, repaired) < _ladder_excess(scorer, best.state)
        ):
            best = SearchResult(repaired, rep_score, from_beam=True)

    return best
