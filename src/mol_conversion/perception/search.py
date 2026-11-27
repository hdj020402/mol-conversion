"""Seeding and beam refinement for the perception search.

Seeding: top-k pi-slot matchings (near-tied matchings all get scored).
Beam: repair pass for seeds that still carry violations — bond-order
moves, exchanges, and charge-pair moves; only runs when needed.
"""

from __future__ import annotations

import heapq
from dataclasses import dataclass

import numpy as np

from . import tables
from .config import PerceptionConfig
from .scoring import Scorer
from .state import MoleculeFacts, PerceptionState

Pair = tuple[int, int]  # (atom_i, atom_j) with i < j


# ---------------------------------------------------------------------------
# Seeding: top-k maximum matchings over pi slots
# ---------------------------------------------------------------------------


def _bonded_pair_weights(
    facts: MoleculeFacts,
) -> dict[Pair, float]:
    """Closeness weight per bonded pair: 1 - d / vdw_sum (shorter bonds
    are likelier pi sites)."""
    weights: dict[Pair, float] = {}
    for (i, j), d, v in zip(facts.edges, facts.distances, facts.vdw_sums):
        i, j = int(i), int(j)
        if i > j:
            i, j = j, i
        if v > 0:
            weights[(i, j)] = 1.0 - float(d) / float(v)
    return weights


def _slot_count(facts: MoleculeFacts) -> np.ndarray:
    """Pi-slot count per atom: how many more electrons the atom can
    invest in bonding under the all-single-bond neutral reading —
    ``min(ve - degree, shell - ve + 1 - degree)``: the electron
    account and the shell headroom (with the +1 onium-donation
    allowance: an O⁺/N⁺ centre can host one bond beyond its neutral
    octet), whichever runs out first."""
    deg = np.zeros(facts.n_atoms, dtype=np.int64)
    for i, j in facts.edges:
        deg[i] += 1
        deg[j] += 1
    shell_room = facts.shells - facts.valence_electrons + 1 - deg
    nb_electrons = facts.valence_electrons - deg
    return np.maximum(np.minimum(nb_electrons, shell_room), 0)


def enumerate_top_matchings(
    pair_weights: dict[Pair, float],
    slots: np.ndarray,
    k: int,
) -> list[list[Pair]]:
    """Best-first enumeration of slot-capacity matchings over the bonded
    pairs, maximum total pairs first then by total weight, bounded to
    ``k`` results.  Each atom can be matched ``slots[a]`` times (one
    slot per matched pair), and the same pair can appear twice — two
    pairs on one edge are how a triple bond enters the seed space.
    Only pairs with slots on both atoms are candidates (H never has
    slots)."""
    capacity = {int(a): int(s) for a, s in enumerate(slots) if s > 0}
    candidates = sorted(
        ((i, j), w)
        for (i, j), w in pair_weights.items()
        if i in capacity and j in capacity and w > 0.0
    )
    candidates.sort(key=lambda kv: -kv[1])
    results: list[list[Pair]] = []
    seen: set[tuple[Pair, ...]] = set()

    def greedy(forced: list[Pair], banned: Pair | None) -> list[Pair]:
        remaining = dict(capacity)
        out: list[Pair] = []
        for i, j in forced:
            remaining[i] -= 1
            remaining[j] -= 1
            out.append((i, j))
        for (i, j), _w in candidates:
            if (i, j) == banned:
                continue
            while remaining.get(i, 0) > 0 and remaining.get(j, 0) > 0:
                remaining[i] -= 1
                remaining[j] -= 1
                out.append((i, j))
        return out

    def weight(matching: list[Pair]) -> float:
        return sum(pair_weights.get(p, 0.0) for p in matching)

    first = greedy([], None)
    frontier: list[tuple[float, int, list[Pair]]] = []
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
        # drop one occurrence at a time (a duplicated pair must be
        # droppable singly, or the C=C=O -> drop-one-triple-pair path
        # to the double/double matching never generates)
        for idx in range(len(matching)):
            rest = matching[:idx] + matching[idx + 1 :]
            drop = matching[idx]
            new = greedy(rest, drop)
            for cand in (new, rest):
                # the empty matching is not a seed (atomised
                # all-single readings with no pi exploration)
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
    matching: list[Pair],
    charge: int | None,
) -> PerceptionState:
    """Build a start state from a pi matching: matched pairs raise the
    edge's bond order (two pairs on one edge = triple); charges and
    radicals are ledger-balanced when charge is given, parity-legal
    otherwise."""
    edge_index = {
        (int(min(i, j)), int(max(i, j))): e for e, (i, j) in enumerate(facts.edges)
    }
    bo = np.ones(facts.n_bonds, dtype=np.int64)
    for i, j in matching:
        key = (min(i, j), max(i, j))
        e = edge_index.get(key)
        if e is None:
            continue  # defensive: pairs only come from bonded pairs
        bo[e] += 1
    if charge is not None:
        q, rad = _balance_charges(facts, bo, charge)
    else:
        q = np.zeros(facts.n_atoms, dtype=np.int64)
        rad = np.zeros(facts.n_atoms, dtype=np.int64)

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
    bo_sum = np.zeros(facts.n_atoms, dtype=np.int64)
    for e, (i, j) in enumerate(facts.edges):
        bo_sum[i] += bo[e]
        bo_sum[j] += bo[e]

    q = np.zeros(facts.n_atoms, dtype=np.int64)

    chi = np.where(np.isnan(facts.electronegativity), -1.0, facts.electronegativity)

    remaining = charge

    # negative charge first: high EN atoms
    if remaining < 0:
        for a in np.argsort(-chi):
            if remaining >= 0:
                break
            if int(ve[a] - q[a] - bo_sum[a]) < 0:
                continue
            q[a] -= 1
            remaining += 1

    # positive charge: low EN atoms with an electron to remove
    if remaining > 0:
        for a in np.argsort(chi):
            if remaining <= 0:
                break
            if int(ve[a] - q[a] - bo_sum[a]) < 1:
                continue
            q[a] += 1
            remaining -= 1

    # radical level: parity class first, then the level closest to a
    # typical valence (ties -> fewest radicals), capped by the atom's
    # pi slots so valence gaps close with bonds, not radical stuffing
    slots = _slot_count(facts)
    rad_out = np.zeros(facts.n_atoms, dtype=np.int64)
    for a in range(facts.n_atoms):
        nb = int(ve[a] - q[a] - bo_sum[a])
        if nb < 0:
            rad_out[a] = 0
            continue
        eff = tables.typical_valences(int(ve[a]), int(facts.shells[a]))
        best_r = None
        best_key = None
        # rad <= 2: quartet readings (rad 3+) need an explicit
        # multiplicity request, not silent seed selection
        r = nb % 2
        while r <= min(nb, slots[a], 2):
            valence = int(bo_sum[a]) + r
            gap = min(abs(valence - v) for v in eff) if eff else 0
            key = (gap, r)
            if best_key is None or key < best_key:
                best_key = key
                best_r = r
            r += 2
        rad_out[a] = best_r if best_r is not None else nb % 2
    return q, rad_out


# ---------------------------------------------------------------------------
# Charge/radical readings of leftover electrons (no-charge mode)
# ---------------------------------------------------------------------------


def _leftover_readings(facts: MoleculeFacts, bo: np.ndarray) -> list[np.ndarray]:
    """Minimal-parity radical vector for the q=0 reading: rad per atom
    = (VE - bo_sum) mod 2."""
    ve = facts.valence_electrons.astype(np.int64)
    bo_sum = np.zeros(facts.n_atoms, dtype=np.int64)
    for e, (i, j) in enumerate(facts.edges):
        bo_sum[i] += bo[e]
        bo_sum[j] += bo[e]
    nb = ve - bo_sum
    rad = np.maximum(nb % 2, 0)
    rad = np.minimum(rad, np.maximum(nb, 0))
    return rad


# ---------------------------------------------------------------------------
# Beam refinement
# ---------------------------------------------------------------------------


@dataclass
class SearchResult:
    state: PerceptionState
    score: float
    from_beam: bool


def _atom_pressure(scorer: Scorer, state: PerceptionState) -> np.ndarray:
    """Per-atom valence pressure: distance to the nearest typical
    valence plus ledger violations (drives beam edge selection)."""
    bo = state.bond_orders
    bo_sum = np.zeros(scorer.n, dtype=np.int64)
    np.add.at(bo_sum, scorer.edge_u, bo)
    np.add.at(bo_sum, scorer.edge_v, bo)
    total = bo_sum + state.radicals
    pressure = np.zeros(scorer.n, dtype=float)
    for i in range(scorer.n):
        eff = scorer._eff_valences(i, int(state.charges[i]))
        if not eff:
            continue
        pressure[i] = min(abs(int(total[i]) - v) for v in eff)
    nb = scorer.ve - state.charges - bo_sum
    pressure += np.abs(state.radicals - nb)  # ledger parity/nonneg proxy
    return pressure


def _ladder_excess(scorer: Scorer, state: PerceptionState) -> int:
    """Total valence above the LOWEST ladder rung (clamped at 0,
    radicals count). Tie-break metric: equal scores prefer the
    smaller excess, so ring Kekulé ties land on the lower rung (the
    form RDKit's aromatic perception accepts). Atoms forced to a high
    rung by their neighbours pay excess too, but their low-rung
    alternatives carry radicals/violations and lose on score first."""
    bo_sum = np.zeros(scorer.n, dtype=np.int64)
    np.add.at(bo_sum, scorer.edge_u, state.bond_orders)
    np.add.at(bo_sum, scorer.edge_v, state.bond_orders)
    v = bo_sum + state.radicals
    lowest = np.array([t[0] if t else 0 for t in scorer.typical], dtype=np.int64)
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
        edge_pressure = (
            np.maximum(pressure[scorer.edge_u], pressure[scorer.edge_v])
            if scorer.e
            else np.zeros(0)
        )
        if scorer.e == 0:
            break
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
    bo_sum = np.zeros(scorer.n, dtype=np.int64)
    np.add.at(bo_sum, scorer.edge_u, bo)
    np.add.at(bo_sum, scorer.edge_v, bo)
    nb = scorer.ve - state.charges - bo_sum
    rad = np.where(nb >= 0, np.mod(nb, 2), 0)
    caps = tables.valence_cap(scorer.ve, scorer.shells, state.charges)
    over = (bo_sum + rad) - caps
    rad = np.where(over > 0, np.maximum(rad - over, 0), rad)

    for i in range(scorer.n):
        if nb[i] < 0:
            continue
        r = int(rad[i])
        if r + 2 <= 2 and nb[i] >= r + 2:
            eff = scorer._eff_valences(i, int(state.charges[i]))
            if not eff:
                continue
            v_low = int(bo_sum[i]) + r
            v_high = v_low + 2
            gap_low = min(abs(v_low - a) for a in eff)
            gap_high = min(abs(v_high - a) for a in eff)
            if (bo_sum[i] + r + 2 <= caps[i]) and gap_high < gap_low:
                rad[i] = r + 2
    state.radicals = rad.astype(np.int64)


# ---------------------------------------------------------------------------
# Top-level search
# ---------------------------------------------------------------------------


def search(facts: MoleculeFacts, cfg: PerceptionConfig, scorer: Scorer) -> SearchResult:
    """Top-k seeded starts, scored; beam-repair the best if it still
    carries violations; return the overall best state."""
    pair_weights = _bonded_pair_weights(facts)
    slots = _slot_count(facts)
    matchings = enumerate_top_matchings(pair_weights, slots, cfg.search.topk_starts)
    if not matchings:
        matchings = [[]]  # all-single-bond seed

    best: SearchResult | None = None
    starts: list[PerceptionState] = []
    for m in matchings:
        if facts.charge is not None:
            st = _state_from_matching(facts, m, facts.charge)
            starts.append(st)
        else:
            st = _state_from_matching(facts, m, None)
            starts.append(st)

    # (score, ladder-excess) lexicographic comparison everywhere a
    # state is preferred — the excess tie-break is an explicit policy
    # (same status as the ceil placement rule), not a score term
    for st in starts:
        if facts.charge is None:
            st.radicals = _leftover_readings(facts, st.bond_orders)
            st.charges = _onium_charges(facts, st.bond_orders)
            st.radicals = np.minimum(
                st.radicals,
                np.maximum(
                    facts.valence_electrons - st.charges - _bo_sum(scorer, st), 0
                ),
            )
        sc_val = scorer.score(st)
        if best is None:
            best = SearchResult(st, sc_val, from_beam=False)
            continue
        if sc_val < best.score or (
            sc_val == best.score
            and _ladder_excess(scorer, st) < _ladder_excess(scorer, best.state)
        ):
            best = SearchResult(st, sc_val, from_beam=False)

    assert best is not None

    atom_units, global_units = scorer._violation_units(best.state)
    if float(atom_units.sum() + global_units) > 0:
        repaired = beam_refine(scorer, best.state, cfg)
        rep_score = scorer.score(repaired)
        if rep_score < best.score or (
            rep_score == best.score
            and _ladder_excess(scorer, repaired) < _ladder_excess(scorer, best.state)
        ):
            best = SearchResult(repaired, rep_score, from_beam=True)

    return best


def _bo_sum(scorer: Scorer, state: PerceptionState) -> np.ndarray:
    bo_sum = np.zeros(scorer.n, dtype=np.int64)
    np.add.at(bo_sum, scorer.edge_u, state.bond_orders)
    np.add.at(bo_sum, scorer.edge_v, state.bond_orders)
    return bo_sum


def _onium_charges(facts: MoleculeFacts, bo: np.ndarray) -> np.ndarray:
    """+1 per excess valence over the neutral cap (over-valent atoms
    carry onium charges)."""
    bo_sum = np.zeros(facts.n_atoms, dtype=np.int64)
    for e, (i, j) in enumerate(facts.edges):
        bo_sum[i] += bo[e]
        bo_sum[j] += bo[e]
    cap = tables.valence_cap(
        facts.valence_electrons, facts.shells, np.zeros(facts.n_atoms)
    )
    excess = bo_sum - cap
    return np.where(excess > 0, excess, 0).astype(np.int64)
