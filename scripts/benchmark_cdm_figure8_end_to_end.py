"""End-to-end regression test for the Figure 8 instance."""

import networkx as nx

from cdm_general_engine import solve_cdm
from verify_clique_tree_convex_dp_v2 import (
    solve_convex_set_dp_v2,
    is_monophonic_convex_bruteforce,
)


def test_figure8_cdm_matches_clique_tree_dp():
    G = nx.Graph()
    G.add_edges_from([
        (1, 2),
        (2, 3), (2, 4), (2, 5),
        (2, 6), (2, 7), (2, 8),
        (3, 4), (4, 5), (4, 6),
        (4, 7), (4, 8), (6, 7), (7, 8),
    ])

    weights = {
        1: 1,
        2: 0,
        3: -1,
        4: -4,
        5: -1,
        6: 4,
        7: -2,
        8: 3,
    }

    assert nx.is_chordal(G)

    cdm_value, cdm_set, diagnostics = solve_cdm(G, weights)
    cdm_set = set(cdm_set)

    stats = {
        key: sum(
            item["stats"].get(key, 0)
            for item in diagnostics
        )
        for key in (
            "structure_builds",
            "rooted_poset_builds",
            "label_cache_hits",
            "label_cache_misses",
            "picard_calls",
            "contractions",
        )
    }

    dp_profile = solve_convex_set_dp_v2(
        G,
        set(G.nodes()),
        vertex_weight=weights,
    )
    dp_value = max(dp_profile.values())

    convex = is_monophonic_convex_bruteforce(G, cdm_set)
    returned_weight = sum(weights[v] for v in cdm_set)

    assert cdm_value == dp_value
    assert returned_weight == cdm_value
    assert convex
    assert stats["contractions"] > 0
    assert stats["picard_calls"] > 0
