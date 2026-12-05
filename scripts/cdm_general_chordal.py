#!/usr/bin/env python3
"""CDM algorithm components for chordal graphs.

The induced-path rooted-poset routine is an exact small-instance
reference implementation. It is not intended as a polynomial-time
replacement for the paper's structural relation algorithm.
"""

from itertools import combinations
from fractions import Fraction
import math
import networkx as nx


def _as_fraction(value):
    if isinstance(value, Fraction):
        return value
    if isinstance(value, float):
        return Fraction(str(value))
    return Fraction(value)


def _key(S):
    return (len(S), tuple(sorted((repr(v) for v in S))))


def _boundary(G, C):
    out = set()
    for v in C:
        out.update(G.neighbors(v))
    return out - set(C)


def _build_clique_tree(G, cliques=None):
    """Build a maximum-weight spanning tree of the maximal-clique graph."""
    if cliques is None:
        cliques = [set(K) for K in nx.find_cliques(G)]

    T = nx.Graph()
    T.add_nodes_from(range(len(cliques)))

    for i in range(len(cliques)):
        for j in range(i + 1, len(cliques)):
            weight = len(cliques[i] & cliques[j])
            if weight:
                T.add_edge(i, j, weight=weight)

    if len(cliques) > 1:
        if not nx.is_connected(T):
            raise RuntimeError("Maximal-clique intersection graph is disconnected.")
        T = nx.maximum_spanning_tree(T, weight="weight")

    return cliques, T


def _components_from_clique_tree(G, S, cliques, clique_tree):
    """Recover the components of G-S from the clique tree."""
    S = set(S)
    T = clique_tree.copy()

    for i, j in list(T.edges()):
        if cliques[i] & cliques[j] <= S:
            T.remove_edge(i, j)

    components = []
    for nodes in nx.connected_components(T):
        C = set()
        for i in nodes:
            C.update(cliques[i])
        C.difference_update(S)
        if C:
            components.append(C)

    return components


def _minimal_separators_from_clique_tree(
    G, cliques=None, clique_tree=None
):
    """Generate all minimal separators from clique-tree edge intersections."""
    if cliques is None or clique_tree is None:
        cliques, clique_tree = _build_clique_tree(G, cliques)

    candidates = {
        frozenset(cliques[i] & cliques[j])
        for i, j in clique_tree.edges()
        if cliques[i] & cliques[j]
    }

    separators = []
    for Sf in candidates:
        S = set(Sf)
        components = _components_from_clique_tree(
            G, S, cliques, clique_tree
        )
        full = [C for C in components if _boundary(G, C) == S]
        if len(full) >= 2:
            separators.append(S)

    return sorted(separators, key=_key)

def clique_separator_structure(G, clique_data=None):
    """Return maximal cliques, minimal vertex separators, cover arcs,
    and separator-to-clique cover edges.
    """
    if not nx.is_chordal(G):
        raise ValueError("Input graph must be chordal.")
    if not nx.is_connected(G):
        raise ValueError("Input graph must be connected.")

    if clique_data is None:
        cliques = [set(K) for K in nx.find_cliques(G)]
        cliques, clique_tree = _build_clique_tree(G, cliques)
        separators = _minimal_separators_from_clique_tree(
            G, cliques, clique_tree
        )
    else:
        cliques, clique_tree, separators = clique_data

    arcs = []
    for S1 in separators:
        for S2 in separators:
            if not S1 < S2:
                continue
            if not any(S1 < S < S2 for S in separators):
                arcs.append((frozenset(S1), frozenset(S2)))

    clique_edges = []
    for S in separators:
        for K in cliques:
            if not S < K:
                continue
            if not any(S < T < K for T in separators):
                clique_edges.append((frozenset(S), frozenset(K)))

    arcs.sort(key=lambda a: (_key(a[0]), _key(a[1])))
    clique_edges.sort(key=lambda e: (_key(e[0]), _key(e[1])))

    return cliques, separators, arcs, clique_edges


def arc_region(G, arc):
    """Vertex set of G ⊖ a, where a=(S1,S2)."""
    S1, S2 = map(set, arc)
    components = nx.connected_components(G.subgraph(set(G) - S1))
    target = next((set(C) for C in components if C & (S2 - S1)), None)
    if target is None:
        raise ValueError(f"No component of G-S1 meets S2-S1: {arc}")
    return S1 | target


def _is_minimal_uv_separator(G, S, u, v):
    """Test whether S is an inclusion-minimal u-v separator."""
    if u in S or v in S:
        return False
    H = G.subgraph(set(G) - S)
    if nx.has_path(H, u, v):
        return False

    # Minimality: restoring any one vertex of S reconnects u and v.
    for s in S:
        Hs = G.subgraph(set(G) - (S - {s}))
        if not nx.has_path(Hs, u, v):
            return False
    return True


def blocking_arcs_for_dummy(G, dummy, arcs):
    """Find K-blocking arcs using one component decomposition per S1."""
    if dummy not in G:
        raise ValueError("Root dummy is not in the graph.")

    result = []
    component_cache = {}

    for S1f, S2f in arcs:
        S1, S2 = set(S1f), set(S2f)
        key = frozenset(S1)

        if key not in component_cache:
            H = G.subgraph(set(G.nodes()) - S1)
            components = [
                set(C) for C in nx.connected_components(H)
            ]

            # A component is full precisely when its boundary is S1.
            full_components = [
                C for C in components
                if _boundary(G, C) == S1
            ]

            component_of = {}
            for i, C in enumerate(full_components):
                for v in C:
                    component_of[v] = i

            component_cache[key] = (
                len(full_components), component_of
            )

        number_full, component_of = component_cache[key]
        root_component = component_of.get(dummy)

        if number_full < 2 or root_component is None:
            continue

        # S1 is K-blocking iff every x in S2-S1 belongs to
        # a full component different from the root component.
        if all(
            component_of.get(x) is not None
            and component_of[x] != root_component
            for x in (S2 - S1)
        ):
            result.append((S1f, S2f))

    return result

def blocking_arcs(G, K, arcs):
    """Return K-blocking arcs using the original minimal-separator definition."""
    d = ("__CDM_DUMMY__", id(G), id(K))
    while d in G:
        d = (d,)

    H = G.copy()
    H.add_node(d)
    H.add_edges_from((d, v) for v in K)
    return blocking_arcs_for_dummy(H, d, arcs)

def _induced_path_vertices(G, source, target):
    """Union of vertices on all chordless source-target paths."""
    found = set()

    def dfs(path):
        u = path[-1]
        if u == target:
            found.update(path)
            return

        for v in G.neighbors(u):
            if v in path:
                continue
            # A path extension is chordless iff the new vertex has
            # no edge to any earlier path vertex except the endpoint.
            if any(G.has_edge(v, x) for x in path[:-1]):
                continue
            dfs(path + [v])

    dfs([source])
    return found


def rooted_poset_relations(G, dummy, clique_data=None):
    """Construct rooted-poset relations using clique-tree components."""
    if dummy not in G:
        raise ValueError("Dummy root is not in the graph.")

    if clique_data is None:
        cliques = [set(K) for K in nx.find_cliques(G)]
        cliques, clique_tree = _build_clique_tree(G, cliques)
        separators = _minimal_separators_from_clique_tree(
            G, cliques, clique_tree
        )
    else:
        cliques, clique_tree, separators = clique_data

    # Full components depend only on the graph and separator,
    # not on the chosen dummy root. Cache them on the clique tree
    # so all roots of the same graph can reuse the decomposition.
    cache_key = "_cdm_separator_full_components"

    if cache_key not in clique_tree.graph:
        full_component_cache = {}

        for S in separators:
            components = _components_from_clique_tree(
                G, S, cliques, clique_tree
            )
            full_component_cache[frozenset(S)] = tuple(
                C for C in components if _boundary(G, C) == set(S)
            )

        clique_tree.graph[cache_key] = full_component_cache

    full_component_cache = clique_tree.graph[cache_key]

    relations = {(v, v) for v in G.nodes()}

    for v in G.nodes():
        relations.add((dummy, v))

    for S in separators:
        if dummy in S:
            continue

        full_components = full_component_cache.get(
            frozenset(S), ()
        )

        root_component = next(
            (C for C in full_components if dummy in C), None
        )
        if root_component is None:
            continue

        for C in full_components:
            if C == root_component:
                continue

            for u in S:
                for v in C:
                    relations.add((u, v))

    return relations


def picard_maximum_ideal(G, weights, dummy, relations=None):
    """Maximum-weight rooted ideal, with exact rational weights."""
    if relations is None:
        relations = rooted_poset_relations(G, dummy)

    rational_weights = {
        v: _as_fraction(weights.get(v, 0))
        for v in G
    }

    scale = math.lcm(
        *(w.denominator for w in rational_weights.values())
    )
    integer_weights = {
        v: int(w * scale)
        for v, w in rational_weights.items()
    }

    source, sink = ("__CDM_SOURCE__",), ("__CDM_SINK__",)
    total_abs = sum(abs(w) for w in integer_weights.values())
    inf = total_abs + 1

    N = nx.DiGraph()
    N.add_nodes_from([source, sink])
    N.add_nodes_from(G.nodes())

    for v, w in integer_weights.items():
        if w > 0:
            N.add_edge(source, v, capacity=w)
        elif w < 0:
            N.add_edge(v, sink, capacity=-w)

    # If v is selected, every u <= v must also be selected.
    for u, v in relations:
        if u != v:
            N.add_edge(v, u, capacity=inf)

    # The root dummy must belong to the ideal.
    N.add_edge(source, dummy, capacity=inf)

    _, (reachable, _) = nx.minimum_cut(
        N, source, sink,
        capacity="capacity",
        flow_func=nx.algorithms.flow.preflow_push,
    )

    selected = set(reachable) & set(G.nodes())
    value = sum(
        (rational_weights[v] for v in selected),
        Fraction(0),
    )
    return value, selected

def add_root_dummy(G, K, weights):
    """Return an extended copy with a zero-weight dummy for clique K."""
    H = G.copy()
    d = ("__CDM_ROOT__", tuple(sorted(K, key=repr)))
    while d in H:
        d = (d,)
    H.add_node(d)
    H.add_edges_from((d, v) for v in K)

    w = dict(weights)
    w[d] = 0
    return H, w, d



if __name__ == "__main__":
    cliques = [
        {1, 2},
        {2, 3, 4},
        {2, 4, 5},
        {2, 4, 6, 7},
        {2, 4, 7, 8},
    ]
    weights = {
        1: 1, 2: 0, 3: -1, 4: -4,
        5: -1, 6: 4, 7: -2, 8: 3,
    }

    G = nx.Graph()
    G.add_nodes_from(weights)
    for K in cliques:
        G.add_edges_from(
            (u, v) for u in K for v in K if u < v
        )

    Ks, Ss, arcs, _ = clique_separator_structure(G)

    assert nx.is_chordal(G)
    assert set(arcs) == {
        (frozenset({2}), frozenset({2, 4})),
        (frozenset({2, 4}), frozenset({2, 4, 7})),
    }

    print("Structural regression: PASS")

    # Extend the graph: one zero-weight dummy per maximal clique.
    dummy = {
        frozenset(K): ("DUMMY", tuple(sorted(K)))
        for K in cliques
    }

    GE = G.copy()
    WE = dict(weights)

    for K in cliques:
        d = dummy[frozenset(K)]
        GE.add_node(d)
        GE.add_edges_from((d, v) for v in K)
        WE[d] = 0

    K2 = {2, 3, 4}
    K3 = {2, 4, 5}
    K4 = {2, 4, 6, 7}
    K5 = {2, 4, 7, 8}

    dK2 = dummy[frozenset(K2)]
    dK3 = dummy[frozenset(K3)]
    dK4 = dummy[frozenset(K4)]
    dK5 = dummy[frozenset(K5)]

    S1 = {2}
    S2 = {2, 4}

    # G ⊖ a2 and G ⊖ a1, including the corresponding clique dummies.
    region_a2 = {2, 4, 6, 7, 8, dK4, dK5}
    region_a1 = {
        2, 3, 4, 5, 6, 7, 8,
        dK2, dK3, dK4, dK5,
    }

    H2 = GE.subgraph(region_a2).copy()
    H1 = GE.subgraph(region_a1).copy()

    def solve_forced(H, base_weights, root, forced):
        ww = {
            v: int(base_weights.get(v, 0))
            for v in H.nodes()
        }
        M = sum(abs(x) for x in ww.values()) + 1
        for v in forced:
            ww[v] += M

        _, ideal = picard_maximum_ideal(H, ww, root)
        original_value = sum(
            int(base_weights.get(v, 0)) for v in ideal
        )
        return ideal, original_value

    # First compute label(a2), using K4 and K5.
    a2_candidates = []

    for root_name, root in [("K4", dK4), ("K5", dK5)]:
        ideal, value = solve_forced(H2, WE, root, S2)
        assert S2 <= ideal
        a2_candidates.append((value, ideal, root_name))
        print(
            f"a2 root={root_name}: "
            f"weight={value}, "
            f"vertices={sorted(v for v in ideal if isinstance(v, int))}"
        )

    label_value, label_a2, label_root = max(
        a2_candidates, key=lambda x: x[0]
    )
    assert label_value == 1

    print("Selected label(a2) weight:", label_value)
    print("Selected label(a2) root:", label_root)

    # The vertices collapsed when processing a2.
    collapsed_region = region_a2 - S2

    z = ("CONTRACTED", "a2")
    dnew = ("DUMMY", "CONTRACTED", "a2")

    # Build the contracted version of G ⊖ a1.
    Hc = H1.copy()
    Hc.remove_nodes_from(collapsed_region)
    Hc.add_node(z)
    Hc.add_edges_from((z, v) for v in S2)

    Hc.add_node(dnew)
    Hc.add_edges_from((dnew, v) for v in (S2 | {z}))

    # The mathematically weight-preserving value is 1 - w(S2) = 5.
    formula_weight = label_value - sum(WE[v] for v in S2)
    assert formula_weight == 5

    def run_a1(weight_z, description):
        WC = {
            v: int(WE.get(v, 0))
            for v in Hc.nodes()
        }
        WC[z] = weight_z
        WC[dnew] = 0

        results = []

        # K2 and K3: a2 is blocking, so use the contracted graph.
        for root_name, root in [("K2", dK2), ("K3", dK3)]:
            ideal, _ = solve_forced(Hc, WC, root, S1)

            mapped = set(ideal)
            if z in mapped:
                mapped.remove(z)
                mapped.discard(dnew)
                mapped.update(label_a2)

            value = sum(
                int(WE.get(v, 0)) for v in mapped
            )
            results.append((value, mapped, root_name))

            print(
                f"{description} {root_name}: "
                f"mapped_weight={value}, "
                f"selected_original_vertices={sorted(v for v in mapped if isinstance(v, int))}"
            )

        # K4 and K5: no blocking arc, so use the uncontracted graph.
        for root_name, root in [("K4", dK4), ("K5", dK5)]:
            ideal, value = solve_forced(H1, WE, root, S1)
            results.append((value, ideal, root_name))

            print(
                f"{description} {root_name}: "
                f"weight={value}, "
                f"selected_original_vertices={sorted(v for v in ideal if isinstance(v, int))}"
            )

        best = max(results, key=lambda x: x[0])
        print(
            f"{description} BEST: weight={best[0]}, "
            f"root={best[2]}, "
            f"vertices={sorted(v for v in best[1] if isinstance(v, int))}"
        )
        return best

    print("\\n=== A1 TEST: Algorithm 1 weight formula ===")
    best_formula = run_a1(
        formula_weight,
        "formula-weight=5",
    )

    print("\\n=== A1 TEST: Figure 11 reported weight ===")
    best_figure = run_a1(
        1,
        "figure-weight=1",
    )

    print("\\n=== COMPARISON ===")
    print("Formula-based a1 optimum:", best_formula[0])
    print("Figure-11-based a1 optimum:", best_figure[0])
    print("Paper-reported a1 label weight: 4")

    # Final Algorithm 1 test: contract a1 and solve at root K1.
    label_a1 = set(best_formula[1])
    assert best_formula[0] == 4

    dK1 = dummy[frozenset({1, 2})]
    collapsed_a1 = region_a1 - S1

    Hroot = GE.copy()
    Hroot.remove_nodes_from(collapsed_a1)

    za1 = ("CONTRACTED", "a1")
    Hroot.add_node(za1)
    Hroot.add_edges_from((za1, v) for v in S1)

    Wroot = {
        v: int(WE.get(v, 0))
        for v in Hroot.nodes()
    }
    Wroot[za1] = best_formula[0] - sum(WE[v] for v in S1)

    value, ideal = picard_maximum_ideal(Hroot, Wroot, dK1)

    mapped = set(ideal)
    if za1 in mapped:
        mapped.remove(za1)
        mapped.update(label_a1)

    mapped_weight = sum(int(WE.get(v, 0)) for v in mapped)

    print("\n=== FINAL ROOT K1 ===")
    print("Contracted a1 weight:", Wroot[za1])
    print("Picard contracted optimum:", value)
    print("Mapped original weight:", mapped_weight)
    print("Mapped original vertices:", sorted(
        v for v in mapped if isinstance(v, int)
    ))
    print("Mapped dummy vertices:", sorted(
        (v for v in mapped if isinstance(v, tuple)),
        key=repr
    ))

    assert value == 5
    assert mapped_weight == 5
    print("FIGURE 8 FINAL ROOT TEST: PASS")
