"""Runner for Exercise 01: 3D Cantilever Mesh Convergence, Shear Locking & Roache GCI.

Execute locally with CalculiX (ccx) & Gmsh available via FreeCAD 26.3:
    python cases/01_mesh_convergence_gci/run_ex01.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

CASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = CASE_DIR.parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from fea_benchmarks.ex01_mesh_convergence import run_ex01_suite, save_ex01_outputs


def main() -> None:
    metrics = run_ex01_suite()
    json_path, svg_path = save_ex01_outputs(metrics, CASE_DIR / "outputs")
    summary = {
        "metrics_json": str(json_path.relative_to(REPO_ROOT)),
        "svg_figure": str(svg_path.relative_to(REPO_ROOT)),
        "beams": {},
    }
    for bkey, bdata in metrics["beams"].items():
        summary["beams"][bkey] = {
            "w_eb_mm": bdata["analytical"]["w_eb_mm"],
            "w_tim_mm": bdata["analytical"]["w_tim_mm"],
            "fine_results": {
                etype: {
                    "w_tip_mm": min(s["meshes"], key=lambda m: m["h_eff_mm"])["w_tip_mm"],
                    "err_vs_tim_pct": min(s["meshes"], key=lambda m: m["h_eff_mm"])["err_vs_tim_pct"],
                    "gci_fine_21_pct": s["roache_gci"]["gci_fine_21_pct"],
                }
                for etype, s in bdata["element_series"].items()
            },
        }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
