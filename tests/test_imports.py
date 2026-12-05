import importlib
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = PROJECT_ROOT / "scripts"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))


def test_core_modules_import():
    modules = [
        "cdm_general_chordal",
        "cdm_general_engine",
        "verify_clique_tree_convex_dp_v2",
        "verify_clique_tree_convex_dp_seq",
        "verify_private_vertex_compression",
    ]

    for module in modules:
        importlib.import_module(module)
