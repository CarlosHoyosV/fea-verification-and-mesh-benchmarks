"""Runner for Exercise 04: Linear Elastic Buckling (*BUCKLE) of Euler Column & C-Channel.

Execute locally with CalculiX (ccx) & Gmsh available via FreeCAD 26.3:
    python cases/04_elastic_buckling/run_ex04.py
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

from fea_benchmarks.ex04_elastic_buckling import run_ex04_suite, save_ex04_outputs


def main() -> None:
    metrics = run_ex04_suite()
    json_path, svg_path = save_ex04_outputs(metrics, CASE_DIR / "outputs")
    print(
        json.dumps(
            {
                "metrics_json": str(json_path.relative_to(REPO_ROOT)),
                "svg_figure": str(svg_path.relative_to(REPO_ROOT)),
                "case_4a": {
                    "fixed_free": metrics["case_4a_euler_column"]["fixed_free"],
                    "pinned_pinned": metrics["case_4a_euler_column"]["pinned_pinned"],
                },
                "case_4b": {
                    "mode1_kN": metrics["case_4b_open_c_channel"]["mode1_kN"],
                    "err_mode1_vs_euler_y_pct": metrics["case_4b_open_c_channel"]["err_mode1_vs_euler_y_pct"],
                    "first_flexural_torsional_kN": metrics["case_4b_open_c_channel"]["first_flexural_torsional_kN"],
                    "modes": metrics["case_4b_open_c_channel"]["modes"],
                },
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
