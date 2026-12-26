"""Runner for Exercise 03: Hyperstatic Portal Frame [K]{d}={F} vs. CalculiX 3D C3D10.

Execute locally with CalculiX (ccx) & Gmsh available via FreeCAD 26.3:
    python cases/03_frame_stiffness_vs_fea/run_ex03.py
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

from fea_benchmarks.ex03_frame_stiffness import run_ex03_suite, save_ex03_outputs


def main() -> None:
    metrics = run_ex03_suite()
    json_path, svg_path = save_ex03_outputs(metrics, CASE_DIR / "outputs")
    print(
        json.dumps(
            {
                "metrics_json": str(json_path.relative_to(REPO_ROOT)),
                "svg_figure": str(svg_path.relative_to(REPO_ROOT)),
                "direct_stiffness_eb": metrics["direct_stiffness_eb"]["displacements"],
                "calculix_3d_c3d10": metrics["calculix_3d_c3d10"]["displacements"],
                "comparison_fea_vs_eb": metrics["comparison_fea_vs_eb"],
                "fea_equilibrium": metrics["calculix_3d_c3d10"]["equilibrium_residual"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
