"""Exact fixed-spoke (1/2,1/2,0) calibration; requires SymPy.

The center-parity counterexample itself is checked by the independent
standard-library-only odd_flux_and_cutoff_checks.py program.
"""
from pathlib import Path
import importlib.util
import json
import time

spec = importlib.util.spec_from_file_location(
    "direct_tetra_fusion",
    Path(__file__).resolve().with_name("tetrahedral_fusion_audit.py"),
)
fusion = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fusion)

started = time.perf_counter()
result = fusion.audit((1, 1, 0), 6)
fusion.require(result["states"] == 12, "Fixed-spoke dimension")
fusion.require(result["undirected_edges"] == 16, "Fixed-spoke edge count")
fusion.require(result["positive_four_cycles"] == 5, "Positive four-cycles")
fusion.require(result["negative_four_cycles"] == 0, "No negative four-cycle at this cutoff")
print(json.dumps({
    "scope": "Exact local calibration only; not a full cubic-lattice magnetic invariance claim",
    "operator": "h_012=Tr(U01 U12 U02^-1)/2",
    "physical_spokes": ["1/2", "1/2", "0"],
    "physical_triangle_spin_cutoff": "3",
    "result": result,
    "elapsed_seconds": time.perf_counter() - started,
    "all_checks_passed": True,
}, indent=2))
