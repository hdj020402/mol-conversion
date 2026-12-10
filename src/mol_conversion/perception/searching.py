"""Seeded bond-order enumeration and legal Lewis-state search."""

from __future__ import annotations

import heapq
from dataclasses import dataclass

import numpy as np

from .config import PerceptionConfig
from .electrons import electronic_best
from .scoring import Scorer
from .state import MoleculeFacts, PerceptionState
from .utils import bo_sum, degrees, effective_valences


@dataclass
class SearchResult:
    state: PerceptionState
    score: float


def _bonded_pair_weights(facts: MoleculeFacts) -> np.ndarray:
    """Closeness per skeleton edge: shorter bonds are likelier pi sites."""
    weights: np.ndarray = 1.0 - facts.distances / facts.vdw_sums
    return weights


def _slot_count(facts: MoleculeFacts) -> np.ndarray:
    """Pi-slot count per atom: electron account and shell headroom under
    the all-single-bond neutral reading, including one onium allowance."""
    deg = degrees(facts.edges, facts.n_atoms)
    shell_room = facts.shells - facts.valence_electrons + 1 - deg
    nb_electrons = facts.valence_electrons - deg
    slots: np.ndarray = np.maximum(np.minimum(nb_electrons, shell_room), 0)
    return slots


def enumerate_top_matchings(
    facts: MoleculeFacts,
    pair_weights: np.ndarray,
    slots: np.ndarray,
    k: int | None,
) -> list[tuple[int, ...]]:
    """Enumerate slot-capacity matchings by weight, then pair count.

    An edge occurs at most twice: the initial sigma bond plus two pi bonds
    gives the maximum supported bond order of three. Atomic slot counts are
    otherwise unrestricted by this per-edge limit.

    ``k=None`` exhausts the matching space. An integer returns at most k
    weighted results, with the empty all-single-bond matching additionally
    retained when the weighted prefix does not reach it.
    """
    capacity = slots.astype(np.int64, copy=True)
    candidate_edges = np.flatnonzero(
        (pair_weights > 0.0)
        & (capacity[facts.edges[:, 0]] > 0)
        & (capacity[facts.edges[:, 1]] > 0)
    )
    candidate_edges = candidate_edges[
        np.argsort(-pair_weights[candidate_edges], kind="stable")
    ]

    def greedy(forced: tuple[int, ...], banned: int | None) -> tuple[int, ...]:
        remaining = capacity.copy()
        out = list(forced)
        used = np.zeros(facts.n_bonds, dtype=np.int64)
        for e in forced:
            i, j = facts.edges[e]
            remaining[i] -= 1
            remaining[j] -= 1
            used[e] += 1
        for edge in candidate_edges:
            e = int(edge)
            if e == banned:
                continue
            i, j = facts.edges[e]
            count = min(2 - used[e], remaining[i], remaining[j])
            if count <= 0:
                continue
            remaining[i] -= count
            remaining[j] -= count
            out.extend([e] * count)
        return tuple(sorted(out))

    def weight(matching: tuple[int, ...]) -> float:
        return float(pair_weights[list(matching)].sum())

    def push(matching: tuple[int, ...]) -> None:
        if matching in discovered:
            return
        discovered.add(matching)
        heapq.heappush(frontier, (-weight(matching), -len(matching), matching))

    first = greedy((), None)
    frontier: list[tuple[float, int, tuple[int, ...]]] = []
    discovered: set[tuple[int, ...]] = set()
    results: list[tuple[int, ...]] = []
    push(first)  # initial greedy matching

    while frontier and (k is None or len(results) < k):
        _, _, matching = heapq.heappop(frontier)
        results.append(matching)
        for idx, drop in enumerate(matching):
            rest = matching[:idx] + matching[idx + 1 :]
            push(rest)
            push(greedy(rest, drop))

    if k is not None and len(results) == k and () not in results:
        # Keep the all-single fallback available even when a finite k is
        # reached before the lowest-weight matching is popped.
        results.append(())
    return results


def _key(state: PerceptionState) -> bytes:
    return (
        state.bond_orders.tobytes() + state.charges.tobytes() + state.radicals.tobytes()
    )


def _state_key(scorer: Scorer, state: PerceptionState) -> tuple[float, int, bytes]:
    return (scorer.score(state), _ladder_excess(scorer, state), _key(state))


def _ladder_excess(scorer: Scorer, state: PerceptionState) -> int:
    """Valence above the lowest charge-aware ladder rung; ties only."""
    bo_sums = bo_sum(scorer.facts.edges, state.bond_orders, scorer.n)
    valence = bo_sums + state.radicals
    lowest = np.array(
        [
            effective_valences(int(v), int(shell), int(q))[0]
            for v, shell, q in zip(scorer.ve, scorer.shells, state.charges)
        ],
        dtype=np.int64,
    )
    return int(np.maximum(valence - lowest, 0).sum())


def search(
    facts: MoleculeFacts, cfg: PerceptionConfig, scorer: Scorer
) -> SearchResult | None:
    """Enumerate BO proposals, complete their electrons, and rank only
    legally completed states. No violating fallback is returned."""
    matchings = enumerate_top_matchings(
        facts, _bonded_pair_weights(facts), _slot_count(facts), cfg.search.topk_starts
    )
    best: SearchResult | None = None
    best_key: tuple[float, int, bytes] | None = None

    for matching in matchings:
        bo = np.ones(facts.n_bonds, dtype=np.int64)
        np.add.at(bo, list(matching), 1)
        state = electronic_best(facts, bo, cfg.search, scorer, _state_key)
        if state is None:
            continue
        key = _state_key(scorer, state)
        if best_key is None or key < best_key:
            best = SearchResult(state, key[0])
            best_key = key

    return best
