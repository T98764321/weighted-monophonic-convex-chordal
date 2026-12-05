"""Recursive CDM implementation for chordal graphs.

The rooted-poset relation currently uses exact induced-path enumeration.
This is a correctness-oriented prototype for small instances.
"""

import networkx as nx
from fractions import Fraction

from cdm_general_chordal import (
    clique_separator_structure,
    arc_region,
    blocking_arcs_for_dummy,
    picard_maximum_ideal,
    _build_clique_tree,
    _minimal_separators_from_clique_tree,
    rooted_poset_relations,
)


def _as_fraction(value):
    if isinstance(value, Fraction):
        return value
    if isinstance(value, float):
        return Fraction(str(value))
    return Fraction(value)



class CDMContext:
    """Shared structural, rooted-poset, and arc-label caches."""

    def __init__(self):
        self.clique_data_cache = {}
        self.structure_cache = {}
        self.rooted_poset_cache = {}
        self.label_cache = {}

        self.stats = {
            "structure_builds": 0,
            "rooted_poset_builds": 0,
            "label_cache_hits": 0,
            "label_cache_misses": 0,
            "picard_calls": 0,
            "contractions": 0,
        }

    @staticmethod
    def graph_key(G):
        nodes = frozenset(G.nodes())
        edges = frozenset(
            frozenset((u, v)) for u, v in G.edges()
        )
        dummy_flags = frozenset(
            (v, bool(G.nodes[v].get("cdm_dummy", False)))
            for v in G
        )
        return nodes, edges, dummy_flags

    def get_clique_data(self, G):
        key = self.graph_key(G)

        if key not in self.clique_data_cache:
            cliques = [set(K) for K in nx.find_cliques(G)]
            cliques, tree = _build_clique_tree(G, cliques)
            separators = _minimal_separators_from_clique_tree(
                G, cliques, tree
            )

            self.clique_data_cache[key] = (
                cliques, tree, separators
            )
            self.stats["structure_builds"] += 1

        return self.clique_data_cache[key]

    def get_structure(self, G):
        key = self.graph_key(G)

        if key not in self.structure_cache:
            data = self.get_clique_data(G)
            self.structure_cache[key] = clique_separator_structure(
                G, clique_data=data
            )

        return self.structure_cache[key]

    def get_rooted_relations(self, G, root):
        graph_key = self.graph_key(G)
        key = (graph_key, root)

        if key not in self.rooted_poset_cache:
            self.rooted_poset_cache[key] = rooted_poset_relations(
                G,
                root,
                clique_data=self.get_clique_data(G),
            )
            self.stats["rooted_poset_builds"] += 1

        return self.rooted_poset_cache[key]

    def label_key(self, G, weights, arc):
        graph_key = self.graph_key(G)
        weight_key = frozenset(
            (v, _as_fraction(weights.get(v, 0)))
            for v in G
        )
        arc_key = (frozenset(arc[0]), frozenset(arc[1]))
        return graph_key, weight_key, arc_key


def _unique_node(G, prefix):
    node = (prefix, 0)
    i = 0
    while node in G:
        i += 1
        node = (prefix, i)
    return node


def _expanded(G, vertices):
    result = set()
    for v in vertices:
        result.update(
            G.nodes[v].get("cdm_expansion", frozenset({v}))
        )
    return result


def _add_initial_dummies(G, weights):
    H = G.copy()
    w = dict(weights)

    for v in H:
        H.nodes[v]["cdm_expansion"] = frozenset({v})
        H.nodes[v]["cdm_dummy"] = False

    for i, K in enumerate(list(nx.find_cliques(H))):
        d = _unique_node(H, ("CDM_DUMMY", i))
        H.add_node(
            d,
            cdm_dummy=True,
            cdm_expansion=frozenset({d}),
        )
        H.add_edges_from((d, v) for v in K)
        w[d] = 0

    return H, w


def _dummy_in_clique(G, K):
    candidates = [
        v for v in K
        if G.nodes[v].get("cdm_dummy", False)
    ]
    if len(candidates) != 1:
        raise RuntimeError(
            f"Expected one dummy in maximal clique; found {candidates}"
        )
    return candidates[0]


def _blocking_arcs_for_root(G, root, arcs):
    return blocking_arcs_for_dummy(G, root, arcs)

def _contract_arc(G, weights, arc, label):
    S1 = set(arc[0])
    region = arc_region(G, arc)
    removed = region - S1

    if not removed:
        raise RuntimeError("Arc contraction would remove no vertices.")

    new_weight = (
        sum(weights.get(v, 0) for v in label)
        - sum(weights.get(v, 0) for v in S1)
    )

    new_expansion = _expanded(G, label) - _expanded(G, S1)

    H = G.copy()
    w = dict(weights)
    H.remove_nodes_from(removed)

    z = _unique_node(H, ("CDM_CONTRACTED", len(G)))
    H.add_node(
        z,
        cdm_dummy=False,
        cdm_contracted=True,
        cdm_expansion=frozenset(new_expansion),
    )
    H.add_edges_from((z, v) for v in S1)
    w[z] = _as_fraction(new_weight)

    # Algorithm 1 adds a dummy to the new maximal clique S1 ∪ {z}.
    d = _unique_node(H, ("CDM_CONTRACTED_DUMMY", len(G)))
    H.add_node(
        d,
        cdm_dummy=True,
        cdm_expansion=frozenset({d}),
    )
    H.add_edges_from((d, v) for v in S1 | {z})
    w[d] = 0

    if not nx.is_chordal(H):
        raise RuntimeError("Contraction unexpectedly destroyed chordality.")

    return H, w, z


def _compute_arc_label(G, weights, arc, depth=0, context=None):
    """Algorithm 2: compute the S1-rooted label of an arc."""
    if context is None:
        context = CDMContext()

    if depth > len(G) + 2:
        raise RuntimeError("Unexpected recursion depth in label computation.")

    cache_key = context.label_key(G, weights, arc)
    if cache_key in context.label_cache:
        context.stats["label_cache_hits"] += 1
        label, value = context.label_cache[cache_key]
        return set(label), value

    context.stats["label_cache_misses"] += 1

    S1 = set(arc[0])
    region = arc_region(G, arc)
    H = G.subgraph(region).copy()
    wh = {v: weights.get(v, 0) for v in H}

    best_label = set(S1)
    best_value = sum(wh[v] for v in S1)

    # Algorithm 2: maximal cliques of G containing S1
    # and entirely contained in the arc region.
    cliques = context.get_structure(G)[0]
    candidates = [
        K for K in cliques
        if S1 <= K and K <= region
    ]

    if not candidates:
        raise RuntimeError(
            "No maximal clique of G contains S1 and lies in the arc region."
        )

    # Force every vertex of S1 into the rooted solution.
    M = sum((_as_fraction(x).__abs__() for x in wh.values()), Fraction(0)) + 1
    forced = dict(wh)
    for v in S1:
        forced[v] = _as_fraction(forced.get(v, 0)) + M

    for K in candidates:
        root = _dummy_in_clique(G, K)

        candidate = _solve_rooted(
            H, forced, root,
            depth=depth + 1,
            context=context,
        )

        if not S1 <= candidate:
            raise RuntimeError("The forced separator was not selected.")

        # Compare candidates using the unmodified weights.
        candidate = set(candidate) & set(H.nodes())
        value = sum(wh[v] for v in candidate)
        if value > best_value:
            best_value = value
            best_label = set(candidate)

    context.label_cache[cache_key] = (
        frozenset(best_label), best_value
    )
    return best_label, best_value


def _solve_rooted(G, weights, root, depth=0, context=None):
    """Algorithm 1: solve a root-dummy problem by recursive contractions."""
    if context is None:
        context = CDMContext()
    if depth > 2 * len(G) + 4:
        raise RuntimeError("Unexpected recursion depth in rooted solver.")
    if root not in G:
        raise RuntimeError("Root dummy disappeared during contraction.")

    H = G.copy()
    w = dict(weights)
    contractions = []

    while True:
        # The initial graph is chordal, and every contraction is
        # checked by _contract_arc. Rechecking the unchanged graph
        # separately for every root is redundant.
        _, _, arcs, _ = context.get_structure(H)
        blocking = _blocking_arcs_for_root(H, root, arcs)

        if not blocking:
            break

        # Any blocking arc is valid; choose the smallest region first.
        blocking.sort(
            key=lambda a: (
                len(arc_region(H, a)),
                len(a[0]),
                tuple(sorted(map(repr, a[0]))),
            )
        )
        arc = blocking[0]

        label, _ = _compute_arc_label(
            H, w, arc,
            depth=depth + 1,
            context=context,
        )

        Hnew, wnew, z = _contract_arc(H, w, arc, label)
        context.stats["contractions"] += 1
        contractions.append((z, set(label)))
        H, w = Hnew, wnew

    relations = context.get_rooted_relations(H, root)
    context.stats["picard_calls"] += 1
    _, ideal = picard_maximum_ideal(
        H, w, root, relations=relations
    )

    # Undo contractions in reverse order.
    selected = set(ideal)
    for z, label in reversed(contractions):
        if z in selected:
            selected.remove(z)
            selected.update(label)

    return selected


def _solve_connected(G, weights):
    context = CDMContext()
    original_vertices = set(G.nodes())
    weights = {v: _as_fraction(weights.get(v, 0)) for v in G}
    H, w = _add_initial_dummies(G, weights)

    best_value = None
    best_set = set()
    root_results = []

    for K in nx.find_cliques(H):
        root = _dummy_in_clique(H, set(K))
        selected = _solve_rooted(
            H, w, root, context=context
        )

        selected_original = {
            v for v in selected if v in original_vertices
        }
        value = sum(weights.get(v, 0) for v in selected_original)

        root_results.append((root, value, selected_original))

        if best_value is None or value > best_value:
            best_value = value
            best_set = selected_original

    stats = dict(context.stats)
    return best_value, best_set, root_results, stats


def solve_cdm(G, weights=None):
    """Return (maximum weight, original-vertex solution, diagnostics)."""
    from math import lcm
    from fractions import Fraction

    if not nx.is_chordal(G):
        raise ValueError("Input graph must be chordal.")

    weights = weights or {}
    rational_weights = {
        v: _as_fraction(weights.get(v, 0))
        for v in G
    }

    scale = 1
    for value in rational_weights.values():
        scale = lcm(scale, value.denominator)

    integer_weights = {
        v: int(value * scale)
        for v, value in rational_weights.items()
    }

    all_selected = set()
    total_value = 0
    diagnostics = []

    for component in nx.connected_components(G):
        H = G.subgraph(component).copy()
        w = {v: integer_weights[v] for v in H}

        value, selected, roots, stats = _solve_connected(H, w)

        scaled_roots = [
            (root, Fraction(root_value, scale), root_set)
            for root, root_value, root_set in roots
        ]

        total_value += value
        all_selected.update(selected)

        diagnostics.append({
            "component": set(component),
            "value": Fraction(value, scale),
            "solution": set(selected),
            "root_results": scaled_roots,
            "stats": stats,
        })

    return Fraction(total_value, scale), all_selected, diagnostics
