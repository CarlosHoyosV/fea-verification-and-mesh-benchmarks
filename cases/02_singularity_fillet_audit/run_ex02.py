"""Runner for Exercise 02: 90-Degree Singularity vs. Explicit Fillets & Nodal/Interior/P99 Audit.

Execute locally with CalculiX (ccx) & Gmsh available via FreeCAD 26.3:
    python cases/02_singularity_fillet_audit/run_ex02.py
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

from fea_benchmarks.ex02_singularity_fillet import run_ex02_suite, save_ex02_outputs


def main() -> None:
    metrics = run_ex02_suite()
    json_path, svg_path = save_ex02_outputs(metrics, CASE_DIR / "outputs")
    summary = {
        "metrics_json": str(json_path.relative_to(REPO_ROOT)),
        "svg_figure": str(svg_path.relative_to(REPO_ROOT)),
        "sharp_corner_r0": {
            "fitted_alpha_vm": metrics["sharp_corner_r0"]["fitted_alpha_vm"],
            "runs": [
                {
                    "lc_mm": r["lc_corner_mm"],
                    "nodal_vm": r["nodal_max_vm_MPa"],
                    "interior_elem_vm": r["elem_mean_max_vm_MPa"],
                    "p99_vol_vm": r["p99_vol_vm_MPa"],
                }
                for r in metrics["sharp_corner_r0"]["runs"]
            ],
        },
        "explicit_fillets": [
            {
                "r_over_t": r["r_over_t"],
                "peterson_kt": r["peterson_kt"],
                "kt_fea_vm": r["kt_fea_vm"],
                "err_vm_pct": r["err_vm_vs_peterson_pct"],
                "kt_fea_s1_avg": r["kt_fea_s1_avg"],
                "err_s1_avg_pct": r["err_s1_avg_vs_peterson_pct"],
                "far_field_sxx": r["far_field_sxx_MPa"],
            }
            for r in metrics["explicit_fillets"]
        ],
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
