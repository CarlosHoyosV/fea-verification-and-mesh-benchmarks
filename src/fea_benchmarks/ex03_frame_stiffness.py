"""Exercise 03: Hyperstatic Portal Frame — Direct Matrix Stiffness [K]{d}={F} vs. CalculiX 3D C3D10.

Solves a fixed-base industrial portal frame (H = 1200 mm, L = 1800 mm, 40x40 mm
AISI A36 section) under combined lateral (Fx = 4 kN) and midspan vertical
(Fy = -10 kN) loading using:
  1. 6-DOF planar frame Direct Matrix Stiffness ([K]{d} = {F}) in pure Python
  2. Half-symmetry 3D continuum C3D10 FEA in CalculiX (ccx 2.23 + Gmsh 4.15.2)
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import tempfile
from dataclasses import asdict, dataclass
from pathlib import Path

from .materials import AISI_A36, Material
from .palette import COLORS, DRAFTING, STROKES


def _freecad_bin_dir() -> Path:
    return Path(os.environ.get("FREECAD_BIN_DIR", r"C:\Program Files\FreeCAD 26.3\bin"))


@dataclass(frozen=True)
class FrameSpec:
    """Planar hyperstatic portal frame specification (mm, N)."""

    H_mm: float = 1200.0
    L_mm: float = 1800.0
    b_mm: float = 40.0
    h_mm: float = 40.0
    Fx_N: float = 4000.0
    Fy_N: float = -10000.0


FRAME_SPEC = FrameSpec()


def _solve_linear_system(A: list[list[float]], b: list[float]) -> list[float]:
    """Solve A*x = b via Gaussian elimination with partial pivoting."""
    n = len(b)
    mat = [row[:] + [rhs] for row, rhs in zip(A, b)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(mat[r][col]))
        if abs(mat[piv][col]) < 1e-15:
            raise ValueError("Singular stiffness matrix encountered.")
        mat[col], mat[piv] = mat[piv], mat[col]
        diag = mat[col][col]
        for r in range(col + 1, n):
            factor = mat[r][col] / diag
            if factor != 0.0:
                for c in range(col, n + 1):
                    mat[r][c] -= factor * mat[col][c]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = mat[r][n] - sum(mat[r][c] * x[c] for c in range(r + 1, n))
        x[r] = s / mat[r][r]
    return x


def solve_frame_direct_stiffness(
    spec: FrameSpec = FRAME_SPEC,
    mat: Material = AISI_A36,
    include_shear: bool = False,
) -> dict:
    """Assemble and solve [K]{d} = {F} for the 5-node, 4-element fixed portal frame."""
    area = spec.b_mm * spec.h_mm
    inertia = (spec.b_mm * (spec.h_mm ** 3)) / 12.0
    coords = [
        (0.0, 0.0),
        (0.0, spec.H_mm),
        (0.5 * spec.L_mm, spec.H_mm),
        (spec.L_mm, spec.H_mm),
        (spec.L_mm, 0.0),
    ]
    elements = [(0, 1), (1, 2), (2, 3), (3, 4)]
    ndof = 15
    K = [[0.0] * ndof for _ in range(ndof)]

    elem_data: list[tuple[list[int], list[list[float]], list[list[float]]]] = []
    for n1, n2 in elements:
        dx = coords[n2][0] - coords[n1][0]
        dy = coords[n2][1] - coords[n1][1]
        Le = math.hypot(dx, dy)
        c, s = dx / Le, dy / Le
        phi = (
            (12.0 * mat.E_MPa * inertia) / (mat.kappa * mat.G_MPa * area * (Le ** 2))
            if include_shear
            else 0.0
        )
        ea = mat.E_MPa * area / Le
        ei = mat.E_MPa * inertia / ((Le ** 3) * (1.0 + phi))
        k_loc = [
            [ea, 0.0, 0.0, -ea, 0.0, 0.0],
            [0.0, 12.0 * ei, 6.0 * Le * ei, 0.0, -12.0 * ei, 6.0 * Le * ei],
            [0.0, 6.0 * Le * ei, (4.0 + phi) * (Le ** 2) * ei, 0.0, -6.0 * Le * ei, (2.0 - phi) * (Le ** 2) * ei],
            [-ea, 0.0, 0.0, ea, 0.0, 0.0],
            [0.0, -12.0 * ei, -6.0 * Le * ei, 0.0, 12.0 * ei, -6.0 * Le * ei],
            [0.0, 6.0 * Le * ei, (2.0 - phi) * (Le ** 2) * ei, 0.0, -6.0 * Le * ei, (4.0 + phi) * (Le ** 2) * ei],
        ]
        T = [[0.0] * 6 for _ in range(6)]
        for off in (0, 3):
            T[off][off] = c
            T[off][off + 1] = s
            T[off + 1][off] = -s
            T[off + 1][off + 1] = c
            T[off + 2][off + 2] = 1.0
        tmp = [
            [sum(k_loc[i][m] * T[m][j] for m in range(6)) for j in range(6)]
            for i in range(6)
        ]
        ke = [
            [sum(T[m][i] * tmp[m][j] for m in range(6)) for j in range(6)]
            for i in range(6)
        ]
        dofs = [3 * n1, 3 * n1 + 1, 3 * n1 + 2, 3 * n2, 3 * n2 + 1, 3 * n2 + 2]
        elem_data.append((dofs, k_loc, T))
        for i in range(6):
            for j in range(6):
                K[dofs[i]][dofs[j]] += ke[i][j]

    F = [0.0] * ndof
    F[3 * 1 + 0] = spec.Fx_N
    F[3 * 2 + 1] = spec.Fy_N

    fixed_dofs = {0, 1, 2, 12, 13, 14}
    free_dofs = [i for i in range(ndof) if i not in fixed_dofs]
    Kf = [[K[i][j] for j in free_dofs] for i in free_dofs]
    Ff = [F[i] for i in free_dofs]
    uf = _solve_linear_system(Kf, Ff)

    u = [0.0] * ndof
    for idx, dof in enumerate(free_dofs):
        u[dof] = uf[idx]

    R = [sum(K[i][j] * u[j] for j in range(ndof)) - F[i] for i in range(ndof)]

    # Element end moments & max bending stress
    max_bending_stress = 0.0
    for dofs, k_loc, T in elem_data:
        u_glob = [u[d] for d in dofs]
        u_loc = [sum(T[i][j] * u_glob[j] for j in range(6)) for i in range(6)]
        f_loc = [sum(k_loc[i][j] * u_loc[j] for j in range(6)) for i in range(6)]
        axial_stress = abs(f_loc[0]) / area
        m_max = max(abs(f_loc[2]), abs(f_loc[5]))
        bend_stress = m_max * (0.5 * spec.h_mm) / inertia
        max_bending_stress = max(max_bending_stress, axial_stress + bend_stress)

    rx1, ry1, mz1 = R[0], R[1], R[2]
    rx5, ry5, mz5 = R[12], R[13], R[14]

    sum_fx = rx1 + rx5 + spec.Fx_N
    sum_fy = ry1 + ry5 + spec.Fy_N
    sum_mz = (
        mz1
        + mz5
        + spec.L_mm * ry5
        - spec.H_mm * spec.Fx_N
        + (0.5 * spec.L_mm) * spec.Fy_N
    )

    return {
        "formulation": "Timoshenko 6-DOF" if include_shear else "Euler-Bernoulli 6-DOF",
        "area_mm2": area,
        "I_mm4": round(inertia, 4),
        "displacements": {
            "N2_ux_mm": round(u[3], 6),
            "N2_uy_mm": round(u[4], 6),
            "N2_rz_rad": round(u[5], 7),
            "N3_ux_mm": round(u[6], 6),
            "N3_uy_mm": round(u[7], 6),
            "N3_rz_rad": round(u[8], 7),
            "N4_ux_mm": round(u[9], 6),
            "N4_uy_mm": round(u[10], 6),
            "N4_rz_rad": round(u[11], 7),
        },
        "reactions": {
            "Rx1_N": round(rx1, 3),
            "Ry1_N": round(ry1, 3),
            "Mz1_Nmm": round(mz1, 2),
            "Rx5_N": round(rx5, 3),
            "Ry5_N": round(ry5, 3),
            "Mz5_Nmm": round(mz5, 2),
        },
        "equilibrium_residual": {
            "sum_Fx_N": round(sum_fx, 8),
            "sum_Fy_N": round(sum_fy, 8),
            "sum_Mz_Nmm": round(sum_mz, 6),
        },
        "max_combined_stress_MPa": round(max_bending_stress, 2),
    }


def _generate_frame_c3d10(
    spec: FrameSpec, lc_mm: float = 14.0
) -> tuple[dict[int, tuple[float, float, float]], list[tuple[int, ...]]]:
    """Generate half-Z symmetry 3D C3D10 portal frame mesh via Gmsh OpenCASCADE."""
    gmsh_exe = _freecad_bin_dir() / "gmsh.exe"
    if not gmsh_exe.is_file():
        raise FileNotFoundError(f"Gmsh executable not found at {gmsh_exe}")

    hw = 0.5 * spec.h_mm
    hb = 0.5 * spec.b_mm  # half-thickness in Z
    y_bot = spec.H_mm - hw
    y_top = spec.H_mm + hw
    x_left_in = hw
    x_right_in = spec.L_mm - hw
    x_right_out = spec.L_mm + hw

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        geo_path = tmp_dir / "frame.geo"
        inp_path = tmp_dir / "frame.inp"
        geo_text = f"""SetFactory("OpenCASCADE");
Point(1) = {{- {hw}, 0, 0, {lc_mm}}};
Point(2) = {{{x_left_in}, 0, 0, {lc_mm}}};
Point(3) = {{{x_left_in}, {y_bot}, 0, {lc_mm}}};
Point(4) = {{{x_right_in}, {y_bot}, 0, {lc_mm}}};
Point(5) = {{{x_right_in}, 0, 0, {lc_mm}}};
Point(6) = {{{x_right_out}, 0, 0, {lc_mm}}};
Point(7) = {{{x_right_out}, {y_top}, 0, {lc_mm}}};
Point(8) = {{- {hw}, {y_top}, 0, {lc_mm}}};
Line(1) = {{1, 2}};
Line(2) = {{2, 3}};
Line(3) = {{3, 4}};
Line(4) = {{4, 5}};
Line(5) = {{5, 6}};
Line(6) = {{6, 7}};
Line(7) = {{7, 8}};
Line(8) = {{8, 1}};
Curve Loop(1) = {{1, 2, 3, 4, 5, 6, 7, 8}};
Plane Surface(1) = {{1}};
Extrude {{0, 0, {hb}}} {{ Surface{{1}}; }}
Mesh.CharacteristicLengthMin = {lc_mm};
Mesh.CharacteristicLengthMax = {lc_mm};
Mesh.ElementOrder = 2;
Mesh.SecondOrderIncomplete = 1;
Mesh 3;
Save "{inp_path.as_posix()}";
"""
        geo_path.write_text(geo_text, encoding="utf-8")
        proc = subprocess.run(
            [str(gmsh_exe), str(geo_path), "-"],
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
        if proc.returncode != 0 or not inp_path.is_file():
            raise RuntimeError(f"Gmsh failed (frame): {proc.stderr[-600:]}")

        nodes: dict[int, tuple[float, float, float]] = {}
        elements: list[tuple[int, ...]] = []
        mode: str | None = None
        for raw in inp_path.read_text(encoding="utf-8", errors="replace").splitlines():
            line = raw.strip()
            if not line or line.startswith("**"):
                continue
            if line.startswith("*"):
                up = line.upper()
                if up.startswith("*NODE"):
                    mode = "NODE"
                elif up.startswith("*ELEMENT") and "C3D10" in up:
                    mode = "ELEM"
                else:
                    mode = None
                continue
            parts = [p.strip() for p in line.split(",") if p.strip()]
            if mode == "NODE" and len(parts) >= 4:
                nodes[int(parts[0])] = (float(parts[1]), float(parts[2]), float(parts[3]))
            elif mode == "ELEM" and len(parts) >= 11:
                elements.append(tuple(int(v) for v in parts[1:]))

        if not elements:
            raise RuntimeError("Gmsh produced 0 C3D10 elements for portal frame.")
        return nodes, elements


def run_ccx_frame_3d(
    spec: FrameSpec = FRAME_SPEC, mat: Material = AISI_A36, lc_mm: float = 14.0
) -> dict:
    """Run CalculiX 3D C3D10 static analysis on the half-Z symmetry portal frame."""
    ccx_exe = _freecad_bin_dir() / "ccx.exe"
    if not ccx_exe.is_file():
        raise FileNotFoundError(f"CalculiX executable not found at {ccx_exe}")

    nodes, elements = _generate_frame_c3d10(spec, lc_mm=lc_mm)
    hw = 0.5 * spec.h_mm

    base1_nodes = [n for n, (_, y, _) in nodes.items() if y <= 1e-4 and nodes[n][0] <= hw + 0.1]
    base5_nodes = [
        n
        for n, (x, y, _) in nodes.items()
        if y <= 1e-4 and x >= spec.L_mm - hw - 0.1
    ]
    z_sym_nodes = [n for n, (_, _, z) in nodes.items() if z <= 1e-4]

    lat_nodes = [
        n
        for n, (x, y, _) in nodes.items()
        if x <= -hw + 1e-3 and y >= spec.H_mm - hw - 1e-3
    ]
    vert_nodes = [
        n
        for n, (x, y, _) in nodes.items()
        if abs(x - 0.5 * spec.L_mm) <= 10.0 and y >= spec.H_mm + hw - 1e-3
    ]
    if not base1_nodes or not base5_nodes or not lat_nodes or not vert_nodes:
        raise RuntimeError("Failed to locate boundary or load node sets on 3D frame.")

    bc_lines = [f"{n}, 3, 3, 0.0" for n in z_sym_nodes]
    bc_lines.append("BASE1, 1, 3, 0.0")
    bc_lines.append("BASE5, 1, 3, 0.0")

    fx_half = 0.5 * spec.Fx_N
    fy_half = 0.5 * spec.Fy_N
    cload_lines = [f"{n}, 1, {fx_half / len(lat_nodes):.8f}" for n in lat_nodes]
    cload_lines.extend(f"{n}, 2, {fy_half / len(vert_nodes):.8f}" for n in vert_nodes)

    node_lines = [f"{nid}, {x:.8f}, {y:.8f}, {z:.8f}" for nid, (x, y, z) in nodes.items()]
    elem_lines = [
        f"{eid}, " + ", ".join(str(n) for n in conn)
        for eid, conn in enumerate(elements, start=1)
    ]

    def _wrap_nset(nids: list[int]) -> str:
        return "\n".join(
            ", ".join(str(n) for n in nids[i : i + 12])
            for i in range(0, len(nids), 12)
        )

    inp_text = (
        "*NODE\n"
        + "\n".join(node_lines)
        + "\n*ELEMENT, TYPE=C3D10, ELSET=EALL\n"
        + "\n".join(elem_lines)
        + "\n*NSET, NSET=BASE1\n"
        + _wrap_nset(base1_nodes)
        + "\n*NSET, NSET=BASE5\n"
        + _wrap_nset(base5_nodes)
        + f"\n*MATERIAL, NAME={mat.key}\n*ELASTIC\n{mat.E_MPa}, {mat.nu}\n"
        + f"*SOLID SECTION, ELSET=EALL, MATERIAL={mat.key}\n"
        + "*STEP\n*STATIC\n*BOUNDARY\n"
        + "\n".join(bc_lines)
        + "\n*CLOAD\n"
        + "\n".join(cload_lines)
        + "\n*NODE FILE\nU\n*EL FILE\nS\n"
        + "*NODE PRINT, NSET=BASE1\nRF\n"
        + "*NODE PRINT, NSET=BASE5\nRF\n"
        + "*END STEP\n"
    )

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        (tmp_dir / "job.inp").write_text(inp_text, encoding="utf-8")
        proc = subprocess.run(
            [str(ccx_exe), "job"],
            cwd=str(tmp_dir),
            capture_output=True,
            text=True,
            timeout=180,
            check=False,
        )
        frd_path = tmp_dir / "job.frd"
        dat_path = tmp_dir / "job.dat"
        if proc.returncode != 0 or not frd_path.is_file() or not dat_path.is_file():
            raise RuntimeError(f"CalculiX failed (frame): {proc.stdout[-500:]} {proc.stderr[-500:]}")

        disp: dict[int, tuple[float, float, float]] = {}
        vm_max = 0.0
        section: str | None = None
        for raw in frd_path.open("r", encoding="utf-8", errors="replace"):
            if raw.startswith(" -4  DISP"):
                section = "DISP"
                continue
            if raw.startswith(" -4  STRESS"):
                section = "STRESS"
                continue
            if raw.startswith(" -3"):
                section = None
                continue
            if raw.startswith(" -1") and section in ("DISP", "STRESS"):
                nid = int(raw[3:13].strip())
                vals: list[float] = []
                for idx in range(13, len(raw.rstrip("\r\n")), 12):
                    chunk = raw[idx : idx + 12].strip()
                    if chunk:
                        try:
                            vals.append(float(chunk))
                        except ValueError:
                            pass
                if section == "DISP" and len(vals) >= 3:
                    disp[nid] = (vals[0], vals[1], vals[2])
                elif section == "STRESS" and len(vals) >= 6:
                    sxx, syy, szz, sxy, syz, szx = vals[:6]
                    vm = math.sqrt(
                        0.5
                        * (
                            (sxx - syy) ** 2
                            + (syy - szz) ** 2
                            + (szz - sxx) ** 2
                            + 6.0 * (sxy ** 2 + syz ** 2 + szx ** 2)
                        )
                    )
                    if vm > vm_max:
                        vm_max = vm

        rf_map: dict[int, tuple[float, float, float]] = {}
        in_rf = False
        for raw in dat_path.open("r", encoding="utf-8", errors="replace"):
            s = raw.strip()
            if s.startswith("forces (fx,fy,fz)"):
                in_rf = True
                continue
            if in_rf:
                if not s:
                    continue
                if s.startswith("total") or s.startswith("forces"):
                    if s.startswith("total"):
                        in_rf = False
                    continue
                parts = s.split()
                if len(parts) >= 4:
                    try:
                        nid = int(parts[0])
                        rf_map[nid] = (float(parts[1]), float(parts[2]), float(parts[3]))
                    except ValueError:
                        in_rf = False

    def mean_disp(node_ids: list[int]) -> tuple[float, float]:
        ux = sum(disp[n][0] for n in node_ids) / len(node_ids)
        uy = sum(disp[n][1] for n in node_ids) / len(node_ids)
        return ux, uy

    n2_nodes = [n for n, (x, y, _) in nodes.items() if abs(x) <= 5.0 and spec.H_mm - hw <= y <= spec.H_mm + hw]
    n3_nodes = [n for n, (x, y, _) in nodes.items() if abs(x - 0.5 * spec.L_mm) <= 10.0 and spec.H_mm - hw <= y <= spec.H_mm + 5.0]
    n4_nodes = [n for n, (x, y, _) in nodes.items() if abs(x - spec.L_mm) <= 5.0 and spec.H_mm - hw <= y <= spec.H_mm + hw]

    ux2, uy2 = mean_disp(n2_nodes)
    ux3, uy3 = mean_disp(n3_nodes)
    ux4, uy4 = mean_disp(n4_nodes)

    rx1 = 2.0 * sum(rf_map[n][0] for n in base1_nodes if n in rf_map)
    ry1 = 2.0 * sum(rf_map[n][1] for n in base1_nodes if n in rf_map)
    mz1 = 2.0 * sum(
        (nodes[n][0] - 0.0) * rf_map[n][1] - (nodes[n][1] - 0.0) * rf_map[n][0]
        for n in base1_nodes
        if n in rf_map
    )

    rx5 = 2.0 * sum(rf_map[n][0] for n in base5_nodes if n in rf_map)
    ry5 = 2.0 * sum(rf_map[n][1] for n in base5_nodes if n in rf_map)
    mz5 = 2.0 * sum(
        (nodes[n][0] - spec.L_mm) * rf_map[n][1] - (nodes[n][1] - 0.0) * rf_map[n][0]
        for n in base5_nodes
        if n in rf_map
    )

    return {
        "lc_mm": lc_mm,
        "nodes": len(nodes),
        "elements": len(elements),
        "displacements": {
            "N2_ux_mm": round(ux2, 6),
            "N2_uy_mm": round(uy2, 6),
            "N3_ux_mm": round(ux3, 6),
            "N3_uy_mm": round(uy3, 6),
            "N4_ux_mm": round(ux4, 6),
            "N4_uy_mm": round(uy4, 6),
        },
        "reactions": {
            "Rx1_N": round(rx1, 3),
            "Ry1_N": round(ry1, 3),
            "Mz1_Nmm": round(mz1, 2),
            "Rx5_N": round(rx5, 3),
            "Ry5_N": round(ry5, 3),
            "Mz5_Nmm": round(mz5, 2),
        },
        "equilibrium_residual": {
            "sum_Fx_N": round(rx1 + rx5 + spec.Fx_N, 4),
            "sum_Fy_N": round(ry1 + ry5 + spec.Fy_N, 4),
        },
        "max_nodal_vm_MPa": round(vm_max, 2),
    }


def run_ex03_suite(spec: FrameSpec = FRAME_SPEC, mat: Material = AISI_A36) -> dict:
    """Run 1D Direct Matrix Stiffness (EB & Timoshenko) vs. CalculiX 3D C3D10."""
    eb = solve_frame_direct_stiffness(spec, mat, include_shear=False)
    tim = solve_frame_direct_stiffness(spec, mat, include_shear=True)
    fea = run_ccx_frame_3d(spec, mat, lc_mm=14.0)

    def pct_diff(val_fea: float, val_ref: float) -> float:
        return round((val_fea - val_ref) / abs(val_ref) * 100.0, 3)

    d_eb = eb["displacements"]
    r_eb = eb["reactions"]
    d_fea = fea["displacements"]
    r_fea = fea["reactions"]

    comparison = {
        "N2_ux_diff_pct": pct_diff(d_fea["N2_ux_mm"], d_eb["N2_ux_mm"]),
        "N3_ux_diff_pct": pct_diff(d_fea["N3_ux_mm"], d_eb["N3_ux_mm"]),
        "N3_uy_diff_pct": pct_diff(d_fea["N3_uy_mm"], d_eb["N3_uy_mm"]),
        "N4_ux_diff_pct": pct_diff(d_fea["N4_ux_mm"], d_eb["N4_ux_mm"]),
        "Ry1_diff_pct": pct_diff(r_fea["Ry1_N"], r_eb["Ry1_N"]),
        "Ry5_diff_pct": pct_diff(r_fea["Ry5_N"], r_eb["Ry5_N"]),
        "Rx5_diff_pct": pct_diff(r_fea["Rx5_N"], r_eb["Rx5_N"]),
        "Rx1_norm_Fx_diff_pct": round(
            (r_fea["Rx1_N"] - r_eb["Rx1_N"]) / spec.Fx_N * 100.0, 3
        ),
        "Mz1_diff_pct": pct_diff(r_fea["Mz1_Nmm"], r_eb["Mz1_Nmm"]),
        "Mz5_diff_pct": pct_diff(r_fea["Mz5_Nmm"], r_eb["Mz5_Nmm"]),
    }

    return {
        "benchmark": "ex03_frame_stiffness_vs_fea",
        "material": asdict(mat),
        "spec": asdict(spec),
        "solver": "Direct Stiffness [K]{d}={F} vs. CalculiX 2.23 C3D10 + Gmsh 4.15.2",
        "direct_stiffness_eb": eb,
        "direct_stiffness_timoshenko": tim,
        "calculix_3d_c3d10": fea,
        "comparison_fea_vs_eb": comparison,
    }


def render_ex03_svg(metrics: dict, output_path: Path) -> Path:
    """Render a 2-panel CIELAB-compliant vector SVG comparing [K]{d}={F} vs. CalculiX 3D."""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    c_slate = COLORS["primary_slate"]
    c_blue = COLORS["steel_blue"]
    c_red = COLORS["accent_load"]
    c_teal = COLORS["secondary_ok"]
    c_muted = COLORS["neutral_muted"]
    c_canvas = COLORS["surface_canvas"]
    c_panel = COLORS["surface_panel"]
    c_hdr = DRAFTING["panel_header_bg"]
    c_grid = COLORS["grid_line"]

    w_svg, h_svg = 1180, 590
    spec = metrics["spec"]
    eb = metrics["direct_stiffness_eb"]
    fea = metrics["calculix_3d_c3d10"]
    cmp_m = metrics["comparison_fea_vs_eb"]

    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w_svg}" height="{h_svg}" viewBox="0 0 {w_svg} {h_svg}">',
        f'<rect x="0" y="0" width="{w_svg}" height="{h_svg}" rx="0" fill="{c_canvas}"/>',
        f'<rect x="16" y="14" width="{w_svg - 32}" height="38" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>',
        f'<text x="28" y="38" font-family="Segoe UI, Arial, sans-serif" font-size="15" font-weight="700" fill="{c_slate}">Ex. 03 — Hyperstatic Portal Frame: Direct Matrix Stiffness [K]{{d}}={{F}} vs. CalculiX 3D C3D10</text>',
    ]

    # --- Left Panel: Undeformed vs 20x Deformed Portal Frame ---
    px, py, pw, ph = 16, 62, 566, 368
    lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="0" fill="{c_canvas}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="28" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<text x="{px + 12}" y="{py + 19}" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="700" fill="{c_slate}">Deformed Shape (20× Exaggerated) &amp; Applied Loads</text>')

    def fx_map(x_mm: float) -> float:
        return px + 95 + (x_mm / spec["L_mm"]) * 340.0

    def fy_map(y_mm: float) -> float:
        return py + ph - 58 - (y_mm / spec["H_mm"]) * 210.0

    # Undeformed frame
    u_pts = [(0, 0), (0, spec["H_mm"]), (0.5 * spec["L_mm"], spec["H_mm"]), (spec["L_mm"], spec["H_mm"]), (spec["L_mm"], 0)]
    u_poly = " ".join(f"{fx_map(x):.1f},{fy_map(y):.1f}" for x, y in u_pts)
    lines.append(f'<polyline fill="none" stroke="{c_muted}" stroke-width="1.6" stroke-dasharray="6,4" points="{u_poly}"/>')

    # Fixed support symbols
    for bx in (0.0, spec["L_mm"]):
        sx_b, sy_b = fx_map(bx), fy_map(0.0)
        lines.append(f'<line x1="{sx_b - 18:.1f}" y1="{sy_b:.1f}" x2="{sx_b + 18:.1f}" y2="{sy_b:.1f}" stroke="{c_slate}" stroke-width="2.2"/>')

    # 20x deformed 1D Matrix frame
    scale = 20.0
    d_eb = eb["displacements"]
    d_pts = [
        (0.0, 0.0),
        (scale * d_eb["N2_ux_mm"], spec["H_mm"] + scale * d_eb["N2_uy_mm"]),
        (0.5 * spec["L_mm"] + scale * d_eb["N3_ux_mm"], spec["H_mm"] + scale * d_eb["N3_uy_mm"]),
        (spec["L_mm"] + scale * d_eb["N4_ux_mm"], spec["H_mm"] + scale * d_eb["N4_uy_mm"]),
        (spec["L_mm"], 0.0),
    ]
    d_poly = " ".join(f"{fx_map(x):.1f},{fy_map(y):.1f}" for x, y in d_pts)
    lines.append(f'<polyline fill="none" stroke="{c_slate}" stroke-width="2.4" points="{d_poly}"/>')

    # 3D CalculiX node markers
    d_fea = fea["displacements"]
    fea_nodes = [
        ("N2", scale * d_fea["N2_ux_mm"], spec["H_mm"] + scale * d_fea["N2_uy_mm"]),
        ("N3", 0.5 * spec["L_mm"] + scale * d_fea["N3_ux_mm"], spec["H_mm"] + scale * d_fea["N3_uy_mm"]),
        ("N4", spec["L_mm"] + scale * d_fea["N4_ux_mm"], spec["H_mm"] + scale * d_fea["N4_uy_mm"]),
    ]
    for lbl, x, y in fea_nodes:
        cx, cy = fx_map(x), fy_map(y)
        lines.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.0" fill="{c_canvas}" stroke="{c_blue}" stroke-width="2.2"/>')
        lines.append(f'<text x="{cx + 8:.1f}" y="{cy - 8:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="700" fill="{c_blue}">{lbl}</text>')

    # Load arrows
    x_n2, y_n2 = fx_map(0.0), fy_map(spec["H_mm"])
    lines.append(f'<line x1="{x_n2 - 58:.1f}" y1="{y_n2:.1f}" x2="{x_n2 - 8:.1f}" y2="{y_n2:.1f}" stroke="{c_red}" stroke-width="2.6"/>')
    lines.append(f'<polygon points="{x_n2 - 4:.1f},{y_n2:.1f} {x_n2 - 14:.1f},{y_n2 - 5:.1f} {x_n2 - 14:.1f},{y_n2 + 5:.1f}" fill="{c_red}"/>')
    lines.append(f'<text x="{x_n2 - 62:.1f}" y="{y_n2 - 8:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="700" fill="{c_red}">Fx = +4 kN</text>')

    x_n3, y_n3 = fx_map(0.5 * spec["L_mm"]), fy_map(spec["H_mm"])
    lines.append(f'<line x1="{x_n3:.1f}" y1="{y_n3 - 52:.1f}" x2="{x_n3:.1f}" y2="{y_n3 - 8:.1f}" stroke="{c_red}" stroke-width="2.6"/>')
    lines.append(f'<polygon points="{x_n3:.1f},{y_n3 - 4:.1f} {x_n3 - 5:.1f},{y_n3 - 14:.1f} {x_n3 + 5:.1f},{y_n3 - 14:.1f}" fill="{c_red}"/>')
    lines.append(f'<text x="{x_n3 + 8:.1f}" y="{y_n3 - 38:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="700" fill="{c_red}">Fy = -10 kN</text>')

    # --- Right Panel: Normalized Matrix vs 3D FEA Agreement ---
    px2, py2, pw2, ph2 = 598, 62, 566, 368
    p2x0, p2x1 = px2 + 70, px2 + pw2 - 24
    p2y0, p2y1 = py2 + 44, py2 + ph2 - 56
    lines.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" rx="0" fill="{c_canvas}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="28" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<text x="{px2 + 12}" y="{py2 + 19}" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="700" fill="{c_slate}">CalculiX 3D C3D10 vs. 1D [K]{{d}}={{F}} (% Difference)</text>')

    bars = [
        ("ux2", cmp_m["N2_ux_diff_pct"]),
        ("|uy3|", cmp_m["N3_uy_diff_pct"]),
        ("ux4", cmp_m["N4_ux_diff_pct"]),
        ("Ry1", cmp_m["Ry1_diff_pct"]),
        ("Ry5", cmp_m["Ry5_diff_pct"]),
        ("|Rx5|", cmp_m["Rx5_diff_pct"]),
    ]

    def sy_bar(pct: float) -> float:
        frac = (pct + 2.5) / 5.0
        return p2y1 - max(0.0, min(1.0, frac)) * (p2y1 - p2y0)

    for yt in (-2.0, -1.0, 0.0, 1.0, 2.0):
        yy = sy_bar(yt)
        col = c_red if abs(yt) == 2.0 else (c_slate if yt == 0.0 else c_grid)
        da = ' stroke-dasharray="5,3"' if abs(yt) == 2.0 else ""
        sw = "1.4" if abs(yt) in (0.0, 2.0) else "1.0"
        lines.append(f'<line x1="{p2x0}" y1="{yy:.1f}" x2="{p2x1}" y2="{yy:.1f}" stroke="{col}" stroke-width="{sw}"{da}/>')
        lines.append(f'<text x="{p2x0 - 8}" y="{yy + 4:.1f}" text-anchor="end" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{yt:+.1f}%</text>')

    lines.append(f'<rect x="{p2x0}" y="{p2y0}" width="{p2x1 - p2x0}" height="{p2y1 - p2y0}" rx="0" fill="none" stroke="{c_slate}" stroke-width="1.1"/>')
    lines.append(f'<text x="{p2x0 + 8}" y="{sy_bar(2.0) - 5:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_red}">±2.0% Acceptance Band</text>')

    y_zero = sy_bar(0.0)
    slot_w = (p2x1 - p2x0) / len(bars)
    for idx, (lbl, val) in enumerate(bars):
        bx = p2x0 + (idx + 0.5) * slot_w - 20
        y_val = sy_bar(val)
        top = min(y_zero, y_val)
        bh = max(2.0, abs(y_val - y_zero))
        lines.append(f'<rect x="{bx:.1f}" y="{top:.1f}" width="40" height="{bh:.1f}" rx="0" fill="{c_blue}" stroke="{c_slate}" stroke-width="1.0"/>')
        ty = top - 6 if val >= 0.0 else top + bh + 13
        lines.append(f'<text x="{bx + 20:.1f}" y="{ty:.1f}" text-anchor="middle" font-family="Consolas, monospace" font-size="10.5" font-weight="700" fill="{c_slate}">{val:+.2f}%</text>')
        lines.append(f'<text x="{bx + 20:.1f}" y="{p2y1 + 18}" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="700" fill="{c_slate}">{lbl}</text>')

    # --- Legend & ISO Summary Table ---
    lines.append(f'<rect x="16" y="442" width="{w_svg - 32}" height="134" rx="0" fill="{c_panel}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<line x1="28" y1="462" x2="60" y2="462" stroke="{c_muted}" stroke-width="1.8" stroke-dasharray="6,4"/>')
    lines.append(f'<text x="68" y="466" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="600" fill="{c_slate}">Undeformed Frame</text>')
    lines.append(f'<line x1="220" y1="462" x2="252" y2="462" stroke="{c_slate}" stroke-width="2.4"/>')
    lines.append(f'<text x="260" y="466" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="600" fill="{c_slate}">1D Direct Stiffness [K]{{d}}={{F}}</text>')
    lines.append(f'<circle cx="515" cy="462" r="4.5" fill="{c_canvas}" stroke="{c_blue}" stroke-width="2.2"/>')
    lines.append(f'<text x="528" y="466" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="600" fill="{c_slate}">CalculiX 3D C3D10 ({fea["elements"]} elems)</text>')

    lines.append(f'<line x1="16" y1="478" x2="{w_svg - 16}" y2="478" stroke="{c_slate}" stroke-width="1.0"/>')
    headers = ["Quantity", "1D Matrix (EB)", "CalculiX 3D C3D10", "Diff (%)", "Quantity", "1D Matrix (EB)", "CalculiX 3D C3D10", "Diff (%)"]
    col_x = [28, 150, 275, 425, 595, 725, 855, 1015]
    for cx, htxt in zip(col_x, headers):
        lines.append(f'<text x="{cx}" y="497" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="700" fill="{c_slate}">{htxt}</text>')

    r_eb = eb["reactions"]
    r_fea = fea["reactions"]
    rows = [
        ("N2 ux (mm)", f'{d_eb["N2_ux_mm"]:.4f}', f'{d_fea["N2_ux_mm"]:.4f}', f'{cmp_m["N2_ux_diff_pct"]:+.2f}%', "Ry1 (N)", f'{r_eb["Ry1_N"]:.1f}', f'{r_fea["Ry1_N"]:.1f}', f'{cmp_m["Ry1_diff_pct"]:+.2f}%'),
        ("N3 uy (mm)", f'{d_eb["N3_uy_mm"]:.4f}', f'{d_fea["N3_uy_mm"]:.4f}', f'{cmp_m["N3_uy_diff_pct"]:+.2f}%', "Ry5 (N)", f'{r_eb["Ry5_N"]:.1f}', f'{r_fea["Ry5_N"]:.1f}', f'{cmp_m["Ry5_diff_pct"]:+.2f}%'),
        ("N4 ux (mm)", f'{d_eb["N4_ux_mm"]:.4f}', f'{d_fea["N4_ux_mm"]:.4f}', f'{cmp_m["N4_ux_diff_pct"]:+.2f}%', "Rx5 (N)", f'{r_eb["Rx5_N"]:.1f}', f'{r_fea["Rx5_N"]:.1f}', f'{cmp_m["Rx5_diff_pct"]:+.2f}%'),
    ]
    for idx, row in enumerate(rows):
        ry = 519 + idx * 21
        for cx, val in zip(col_x, row):
            lines.append(f'<text x="{cx}" y="{ry}" font-family="Consolas, monospace" font-size="11" fill="{c_slate}">{val}</text>')

    lines.append("</svg>")
    output_path.write_text("\n".join(lines), encoding="utf-8")
    return output_path


def save_ex03_outputs(metrics: dict, out_dir: Path) -> tuple[Path, Path]:
    """Persist Ex. 03 metrics JSON and CIELAB SVG figure."""
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "ex03_metrics.json"
    svg_path = out_dir / "ex03_frame_stiffness_vs_fea.svg"
    json_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    render_ex03_svg(metrics, svg_path)
    return json_path, svg_path
