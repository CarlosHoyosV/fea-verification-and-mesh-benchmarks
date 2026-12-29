"""Runner for Exercise 05: Solid Base vs. BESO 2D vs. 3D ue CNC Topology Optimization.

Execute locally with CalculiX (ccx) & Gmsh available via FreeCAD 26.3:
    python cases/05_topo_ue_vs_beso/run_ex05.py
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

from fea_benchmarks.ex05_topology_ue_vs_beso import run_ex05_suite, save_ex05_outputs


def main() -> None:
    metrics = run_ex05_suite()
    json_path, svg_path = save_ex05_outputs(metrics, CASE_DIR / "outputs")
    summary = {
        "metrics_json": str(json_path.relative_to(REPO_ROOT)),
        "svg_figure": str(svg_path.relative_to(REPO_ROOT)),
        "case_5a_mbb": {
            "base_mass_kg": metrics["case_5a_mbb_beam"]["base_solid"]["mass_kg"],
            "base_lambda1": metrics["case_5a_mbb_beam"]["base_solid"]["buckle_lambda1"],
            "beso_mass_red_pct": metrics["case_5a_mbb_beam"]["beso_2d"]["mass_reduction_pct"],
            "beso_comp_ratio": metrics["case_5a_mbb_beam"]["beso_2d"]["compliance_ratio"],
            "cnc_mass_red_pct": metrics["case_5a_mbb_beam"]["ue_cnc_3d"]["mass_reduction_pct"],
            "cnc_comp_ratio": metrics["case_5a_mbb_beam"]["ue_cnc_3d"]["compliance_ratio"],
            "cnc_max_vm_MPa": metrics["case_5a_mbb_beam"]["ue_cnc_3d"]["max_vm_MPa"],
            "cnc_fos": metrics["case_5a_mbb_beam"]["ue_cnc_3d"]["fos_yield"],
            "cnc_lambda1": metrics["case_5a_mbb_beam"]["ue_cnc_3d"]["buckle_lambda1"],
            "cnc_neg_jac": metrics["case_5a_mbb_beam"]["ue_cnc_3d"]["jacobian_audit"]["negative_jacobians"],
            "cnc_ue_ratio": metrics["case_5a_mbb_beam"]["ue_cnc_3d"]["ue_removed_to_retained_ratio"],
        },
        "case_5b_bracket": {
            "base_mass_kg": metrics["case_5b_industrial_bracket"]["base_solid"]["mass_kg"],
            "base_lambda1": metrics["case_5b_industrial_bracket"]["base_solid"]["buckle_lambda1"],
            "beso_mass_red_pct": metrics["case_5b_industrial_bracket"]["beso_2d"]["mass_reduction_pct"],
            "beso_comp_ratio": metrics["case_5b_industrial_bracket"]["beso_2d"]["compliance_ratio"],
            "cnc_mass_red_pct": metrics["case_5b_industrial_bracket"]["ue_cnc_3d"]["mass_reduction_pct"],
            "cnc_comp_ratio": metrics["case_5b_industrial_bracket"]["ue_cnc_3d"]["compliance_ratio"],
            "cnc_max_vm_MPa": metrics["case_5b_industrial_bracket"]["ue_cnc_3d"]["max_vm_MPa"],
            "cnc_fos": metrics["case_5b_industrial_bracket"]["ue_cnc_3d"]["fos_yield"],
            "cnc_lambda1": metrics["case_5b_industrial_bracket"]["ue_cnc_3d"]["buckle_lambda1"],
            "cnc_neg_jac": metrics["case_5b_industrial_bracket"]["ue_cnc_3d"]["jacobian_audit"]["negative_jacobians"],
            "cnc_ue_ratio": metrics["case_5b_industrial_bracket"]["ue_cnc_3d"]["ue_removed_to_retained_ratio"],
        },
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
