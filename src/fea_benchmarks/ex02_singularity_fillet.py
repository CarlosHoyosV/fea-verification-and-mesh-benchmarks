"""Exercise 02: 90-Degree Elastic Singularity vs. Explicit Fillets & Nodal/Interior/P99 Audit.

Benchmarks CalculiX C3D10 quarter-symmetry stepped flat-bar tension models
(AISI A36, D/d = 2.0, t = 10 mm, sigma_0 = 80 MPa) across:
  - Study 2A: Sharp 90-degree re-entrant corner (r = 0) over 4 refined meshes
  - Study 2B: Explicit fillets r/t in {0.25, 0.50, 1.00, 1.50} vs. Peterson Chart 3.1 Kt
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import tempfile
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable

from .materials import AISI_A36, Material
from .palette import COLORS, DRAFTING, STROKES

WILLIAMS_ALPHA_90DEG = 0.455516  # 1 - lambda_I for 270 deg Mode-I notch (Williams 1952)


def _freecad_bin_dir() -> Path:
    return Path(os.environ.get("FREECAD_BIN_DIR", r"C:\Program Files\FreeCAD 26.3\bin"))


@dataclass(frozen=True)
class SteppedPlateSpec:
    """Symmetric stepped flat plate in axial tension (mm, MPa)."""

    D_mm: float = 100.0
    d_mm: float = 50.0
    t_mm: float = 10.0
    L1_mm: float = 150.0
    L2_mm: float = 125.0
    sigma_0_MPa: float = 80.0
    sharp_lc_mm: tuple[float, ...] = (4.0, 2.0, 1.0, 0.5)
    fillet_rt_ratios: tuple[float, ...] = (0.25, 0.50, 1.00, 1.50)


PLATE_SPEC = SteppedPlateSpec()


def peterson_kt_stepped_flat_bar(D_mm: float, d_mm: float, r_mm: float) -> float:
    """Compute theoretical Kt for opposite shoulder fillets in a flat bar under tension.

    Source: Pilkey & Pilkey, Peterson's Stress Concentration Factors, Chart 3.1
    (also Budynas & Nisbett / Shigley Fig. A-15-5).
    """
    if r_mm <= 0.0:
        raise ValueError("Fillet radius r_mm must be strictly positive for Peterson Kt.")
    if D_mm <= d_mm or d_mm <= 0.0:
        raise ValueError("Plate widths must satisfy D_mm > d_mm > 0.")

    h = 0.5 * (D_mm - d_mm)
    hr = h / r_mm
    s = math.sqrt(hr)
    x = 2.0 * h / D_mm

    if hr <= 2.0:
        c1 = 1.006 + 1.008 * s - 0.044 * hr
        c2 = -0.115 - 0.584 * s + 0.315 * hr
        c3 = 0.245 - 1.006 * s - 0.257 * hr
        c4 = -0.135 + 0.582 * s - 0.017 * hr
    else:
        c1 = 1.020 + 1.009 * s - 0.048 * hr
        c2 = -0.065 - 0.165 * s - 0.007 * hr
        c3 = -3.459 + 1.266 * s - 0.016 * hr
        c4 = 3.505 - 2.109 * s + 0.069 * hr

    return c1 + c2 * x + c3 * (x ** 2) + c4 * (x ** 3)


def principal_stresses_3x3(
    sxx: float, syy: float, szz: float, sxy: float, syz: float, szx: float
) -> tuple[float, float, float]:
    """Return sorted principal stresses (s1 >= s2 >= s3) for a symmetric 3x3 stress tensor."""
    mean = (sxx + syy + szz) / 3.0
    a11, a22, a33 = sxx - mean, syy - mean, szz - mean
    p2 = a11 * a11 + a22 * a22 + a33 * a33 + 2.0 * (sxy * sxy + syz * syz + szx * szx)
    q = math.sqrt(p2 / 6.0)
    if q < 1e-14:
        return (mean, mean, mean)

    inv_q = 1.0 / q
    b11, b22, b33 = a11 * inv_q, a22 * inv_q, a33 * inv_q
    b12, b23, b13 = sxy * inv_q, syz * inv_q, szx * inv_q
    det_b = (
        b11 * (b22 * b33 - b23 * b23)
        - b12 * (b12 * b33 - b23 * b13)
        + b13 * (b12 * b23 - b22 * b13)
    )
    r_val = max(-1.0, min(1.0, 0.5 * det_b))
    phi = math.acos(r_val) / 3.0

    eig1 = mean + 2.0 * q * math.cos(phi)
    eig3 = mean + 2.0 * q * math.cos(phi + (2.0 * math.pi / 3.0))
    eig2 = 3.0 * mean - eig1 - eig3
    vals = sorted((eig1, eig2, eig3), reverse=True)
    return (vals[0], vals[1], vals[2])


def von_mises(sxx: float, syy: float, szz: float, sxy: float, syz: float, szx: float) -> float:
    """Compute von Mises equivalent stress from 6-component Cauchy stress."""
    return math.sqrt(
        0.5
        * (
            (sxx - syy) ** 2
            + (syy - szz) ** 2
            + (szz - sxx) ** 2
            + 6.0 * (sxy * sxy + syz * syz + szx * szx)
        )
    )


def fit_singularity_slope(h_vals: Iterable[float], stress_vals: Iterable[float]) -> float:
    """Fit power-law divergence exponent alpha in sigma ~ C * h^(-alpha) via log-log OLS."""
    xs = [math.log(h) for h in h_vals]
    ys = [math.log(s) for s in stress_vals]
    n = len(xs)
    if n < 2:
        raise ValueError("At least 2 points required to fit singularity slope.")
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den if den > 1e-15 else 0.0
    return -slope


def _tet_volume(
    p0: tuple[float, float, float],
    p1: tuple[float, float, float],
    p2: tuple[float, float, float],
    p3: tuple[float, float, float],
) -> float:
    """Compute unsigned volume of a tetrahedron from its 4 corner coordinates."""
    ax, ay, az = p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]
    bx, by, bz = p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]
    cx, cy, cz = p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]
    det = ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)
    return abs(det) / 6.0


def _volume_weighted_percentile(
    elem_stresses: list[float], elem_volumes: list[float], pct: float
) -> float:
    """Compute volume-weighted percentile stress (mesh-independent P99)."""
    pairs = sorted(zip(elem_stresses, elem_volumes), key=lambda item: item[0])
    total_vol = sum(v for _, v in pairs)
    if total_vol <= 1e-15:
        return 0.0
    target = (pct / 100.0) * total_vol
    cum_vol = 0.0
    for stress, vol in pairs:
        cum_vol += vol
        if cum_vol >= target:
            return stress
    return pairs[-1][0]


def _percentile(values: list[float], pct: float) -> float:
    """Compute linear-interpolated percentile (0..100) from a non-empty list."""
    s = sorted(values)
    if len(s) == 1:
        return s[0]
    rank = (pct / 100.0) * (len(s) - 1)
    lo = int(math.floor(rank))
    hi = int(math.ceil(rank))
    frac = rank - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def _generate_plate_c3d10(
    spec: SteppedPlateSpec, r_mm: float, lc_local_mm: float, lc_far_mm: float = 8.0
) -> tuple[dict[int, tuple[float, float, float]], list[tuple[int, ...]]]:
    """Generate quarter-symmetry 3D C3D10 mesh via Gmsh OpenCASCADE."""
    gmsh_exe = _freecad_bin_dir() / "gmsh.exe"
    if not gmsh_exe.is_file():
        raise FileNotFoundError(f"Gmsh executable not found at {gmsh_exe}")

    y_half_d = 0.5 * spec.d_mm
    y_half_D = 0.5 * spec.D_mm
    z_half_t = 0.5 * spec.t_mm

    if r_mm <= 0.0:
        profile_geo = f"""Point(1) = {{{-spec.L1_mm}, 0, 0, {lc_far_mm}}};
Point(2) = {{{spec.L2_mm}, 0, 0, {lc_far_mm}}};
Point(3) = {{{spec.L2_mm}, {y_half_d}, 0, {lc_far_mm}}};
Point(4) = {{0, {y_half_d}, 0, {lc_local_mm}}};
Point(5) = {{0, {y_half_D}, 0, {lc_far_mm}}};
Point(6) = {{{-spec.L1_mm}, {y_half_D}, 0, {lc_far_mm}}};
Line(1) = {{1, 2}};
Line(2) = {{2, 3}};
Line(3) = {{3, 4}};
Line(4) = {{4, 5}};
Line(5) = {{5, 6}};
Line(6) = {{6, 1}};
Curve Loop(1) = {{1, 2, 3, 4, 5, 6}};
Plane Surface(1) = {{1}};
"""
        box_xmin = -1.5 * lc_local_mm
        box_xmax = 1.5 * lc_local_mm
        box_ymin = y_half_d - 1.5 * lc_local_mm
        box_ymax = y_half_d + 1.5 * lc_local_mm
        box_thick = 25.0
    else:
        profile_geo = f"""Point(1) = {{{-spec.L1_mm}, 0, 0, {lc_far_mm}}};
Point(2) = {{{spec.L2_mm}, 0, 0, {lc_far_mm}}};
Point(3) = {{{spec.L2_mm}, {y_half_d}, 0, {lc_far_mm}}};
Point(4) = {{{r_mm}, {y_half_d}, 0, {lc_local_mm}}};
Point(5) = {{0, {y_half_d + r_mm}, 0, {lc_local_mm}}};
Point(6) = {{{r_mm}, {y_half_d + r_mm}, 0, {lc_local_mm}}};
Point(7) = {{0, {y_half_D}, 0, {lc_far_mm}}};
Point(8) = {{{-spec.L1_mm}, {y_half_D}, 0, {lc_far_mm}}};
Line(1) = {{1, 2}};
Line(2) = {{2, 3}};
Line(3) = {{3, 4}};
Circle(4) = {{4, 6, 5}};
Line(5) = {{5, 7}};
Line(6) = {{7, 8}};
Line(7) = {{8, 1}};
Curve Loop(1) = {{1, 2, 3, 4, 5, 6, 7}};
Plane Surface(1) = {{1}};
"""
        box_xmin = -0.5
        box_xmax = r_mm + 1.0
        box_ymin = y_half_d - 1.0
        box_ymax = y_half_d + r_mm + 0.5
        box_thick = 30.0

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        geo_path = tmp_dir / "plate.geo"
        inp_path = tmp_dir / "plate.inp"
        geo_text = f"""SetFactory("OpenCASCADE");
{profile_geo}
Extrude {{0, 0, {z_half_t}}} {{ Surface{{1}}; }}
Field[1] = Box;
Field[1].VIn = {lc_local_mm};
Field[1].VOut = {lc_far_mm};
Field[1].XMin = {box_xmin};
Field[1].XMax = {box_xmax};
Field[1].YMin = {box_ymin};
Field[1].YMax = {box_ymax};
Field[1].ZMin = -1.0;
Field[1].ZMax = {z_half_t + 1.0};
Field[1].Thickness = {box_thick};
Background Field = 1;
Mesh.CharacteristicLengthExtendFromBoundary = 0;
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
            raise RuntimeError(f"Gmsh failed (r={r_mm}, lc={lc_local_mm}): {proc.stderr[-600:]}")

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
            raise RuntimeError(f"Gmsh produced 0 C3D10 elements (r={r_mm}, lc={lc_local_mm}).")
        return nodes, elements


def _run_ccx_plate(
    spec: SteppedPlateSpec,
    nodes: dict[int, tuple[float, float, float]],
    elements: list[tuple[int, ...]],
    mat: Material = AISI_A36,
) -> dict[str, float | int]:
    """Run CalculiX static analysis with *DSLOAD traction and audit nodal/interior/P99 stresses."""
    ccx_exe = _freecad_bin_dir() / "ccx.exe"
    if not ccx_exe.is_file():
        raise FileNotFoundError(f"CalculiX executable not found at {ccx_exe}")

    bc_lines: list[str] = []
    for nid, (x, y, z) in nodes.items():
        if x <= -spec.L1_mm + 1e-4:
            bc_lines.append(f"{nid}, 1, 1, 0.0")
        if y <= 1e-4:
            bc_lines.append(f"{nid}, 2, 2, 0.0")
        if z <= 1e-4:
            bc_lines.append(f"{nid}, 3, 3, 0.0")

    # Identify C3D10 faces on x = +L2 for exact *DSLOAD traction (-sigma_0 = outward tension)
    c3d10_faces = ((0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0))
    dsload_lines: list[str] = []
    x_tol = spec.L2_mm - 1e-3
    for eid, conn in enumerate(elements, start=1):
        for f_idx, (i0, i1, i2) in enumerate(c3d10_faces, start=1):
            if (
                nodes[conn[i0]][0] >= x_tol
                and nodes[conn[i1]][0] >= x_tol
                and nodes[conn[i2]][0] >= x_tol
            ):
                dsload_lines.append(f"{eid}, P{f_idx}, {-spec.sigma_0_MPa:.6f}")

    if not dsload_lines:
        raise RuntimeError("No loaded faces found at x = L2.")

    node_lines = [f"{nid}, {x:.8f}, {y:.8f}, {z:.8f}" for nid, (x, y, z) in nodes.items()]
    elem_lines = [
        f"{eid}, " + ", ".join(str(n) for n in conn)
        for eid, conn in enumerate(elements, start=1)
    ]

    inp_text = (
        "*NODE\n"
        + "\n".join(node_lines)
        + "\n*ELEMENT, TYPE=C3D10, ELSET=EALL\n"
        + "\n".join(elem_lines)
        + f"\n*MATERIAL, NAME={mat.key}\n*ELASTIC\n{mat.E_MPa}, {mat.nu}\n"
        + f"*SOLID SECTION, ELSET=EALL, MATERIAL={mat.key}\n"
        + "*STEP\n*STATIC\n*BOUNDARY\n"
        + "\n".join(bc_lines)
        + "\n*DSLOAD\n"
        + "\n".join(dsload_lines)
        + "\n*NODE FILE\nU\n*EL FILE\nS\n*EL PRINT, ELSET=EALL\nS\n*END STEP\n"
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
            raise RuntimeError(f"CalculiX failed: {proc.stdout[-500:]} {proc.stderr[-500:]}")

        # 1. Parse nodal stresses from .frd
        nodal_vm: dict[int, float] = {}
        nodal_s1: dict[int, float] = {}
        nodal_sxx: dict[int, float] = {}
        section: str | None = None
        for raw in frd_path.open("r", encoding="utf-8", errors="replace"):
            if raw.startswith(" -4  STRESS"):
                section = "STRESS"
                continue
            if raw.startswith(" -3"):
                section = None
                continue
            if raw.startswith(" -1") and section == "STRESS":
                nid = int(raw[3:13].strip())
                vals: list[float] = []
                for idx in range(13, len(raw.rstrip("\r\n")), 12):
                    chunk = raw[idx : idx + 12].strip()
                    if chunk:
                        try:
                            vals.append(float(chunk))
                        except ValueError:
                            pass
                if len(vals) >= 6:
                    sxx, syy, szz, sxy, syz, szx = vals[:6]
                    nodal_sxx[nid] = sxx
                    nodal_vm[nid] = von_mises(sxx, syy, szz, sxy, syz, szx)
                    nodal_s1[nid] = principal_stresses_3x3(sxx, syy, szz, sxy, syz, szx)[0]

        # 2. Parse interior Gauss-point stresses from .dat
        interior_max_vm = 0.0
        interior_max_s1 = 0.0
        elem_gp_vm: dict[int, list[float]] = {}
        in_stress_table = False
        for raw in dat_path.open("r", encoding="utf-8", errors="replace"):
            s = raw.strip()
            if s.startswith("stresses (elem, integ.pnt"):
                in_stress_table = True
                continue
            if in_stress_table:
                if not s:
                    continue
                if s.startswith("total") or s.startswith("maximum") or s.startswith("minimum"):
                    in_stress_table = False
                    continue
                parts = s.split()
                if len(parts) >= 8:
                    try:
                        eid = int(parts[0])
                        _gp = int(parts[1])
                        sxx, syy, szz, sxy, sxz, syz = (float(v) for v in parts[2:8])
                    except ValueError:
                        continue
                    vm = von_mises(sxx, syy, szz, sxy, syz, sxz)
                    s1 = principal_stresses_3x3(sxx, syy, szz, sxy, syz, sxz)[0]
                    if vm > interior_max_vm:
                        interior_max_vm = vm
                    if s1 > interior_max_s1:
                        interior_max_s1 = s1
                    elem_gp_vm.setdefault(eid, []).append(vm)

    far_sxx = [
        nodal_sxx[nid]
        for nid, (x, _, _) in nodes.items()
        if 90.0 <= x <= 115.0 and nid in nodal_sxx
    ]
    far_field_sxx = sum(far_sxx) / len(far_sxx) if far_sxx else 0.0

    vm_list = list(nodal_vm.values())
    s1_list = list(nodal_s1.values())
    z_half_t = 0.5 * spec.t_mm
    surface_s1 = [
        nodal_s1[nid]
        for nid, (_, _, z) in nodes.items()
        if z >= z_half_t - 1e-3 and nid in nodal_s1
    ]
    midplane_s1 = [
        nodal_s1[nid]
        for nid, (_, _, z) in nodes.items()
        if z <= 1e-3 and nid in nodal_s1
    ]
    surface_max_s1 = max(surface_s1) if surface_s1 else max(s1_list)
    midplane_max_s1 = max(midplane_s1) if midplane_s1 else max(s1_list)
    photoelastic_avg_s1 = 0.5 * (surface_max_s1 + midplane_max_s1)

    elem_means: list[float] = []
    elem_vols: list[float] = []
    for eid, conn in enumerate(elements, start=1):
        gp_vals = elem_gp_vm.get(eid)
        if gp_vals:
            elem_means.append(sum(gp_vals) / len(gp_vals))
            elem_vols.append(
                _tet_volume(
                    nodes[conn[0]], nodes[conn[1]], nodes[conn[2]], nodes[conn[3]]
                )
            )

    elem_mean_max_vm = max(elem_means) if elem_means else 0.0
    p99_vol_vm = _volume_weighted_percentile(elem_means, elem_vols, 99.0)

    return {
        "nodes": len(nodes),
        "elements": len(elements),
        "loaded_faces": len(dsload_lines),
        "far_field_sxx_MPa": round(far_field_sxx, 3),
        "nodal_max_vm_MPa": round(max(vm_list), 2),
        "nodal_max_s1_MPa": round(max(s1_list), 2),
        "surface_max_s1_MPa": round(surface_max_s1, 2),
        "midplane_max_s1_MPa": round(midplane_max_s1, 2),
        "photoelastic_avg_s1_MPa": round(photoelastic_avg_s1, 2),
        "interior_max_vm_MPa": round(interior_max_vm, 2),
        "interior_max_s1_MPa": round(interior_max_s1, 2),
        "elem_mean_max_vm_MPa": round(elem_mean_max_vm, 2),
        "p99_vol_vm_MPa": round(p99_vol_vm, 2),
        "p99_nodal_vm_MPa": round(_percentile(vm_list, 99.0), 2),
        "p99_nodal_s1_MPa": round(_percentile(s1_list, 99.0), 2),
    }


def run_ex02_suite(
    spec: SteppedPlateSpec = PLATE_SPEC, mat: Material = AISI_A36
) -> dict:
    """Execute Study 2A (sharp 90-deg singularity) and Study 2B (explicit fillets vs Peterson Kt)."""
    sharp_runs: list[dict] = []
    for lc in spec.sharp_lc_mm:
        nodes, elements = _generate_plate_c3d10(spec, r_mm=0.0, lc_local_mm=lc)
        res = _run_ccx_plate(spec, nodes, elements, mat)
        res["lc_corner_mm"] = lc
        res["kt_nodal_s1"] = round(res["nodal_max_s1_MPa"] / spec.sigma_0_MPa, 4)
        res["kt_nodal_vm"] = round(res["nodal_max_vm_MPa"] / spec.sigma_0_MPa, 4)
        res["kt_p99_vol_vm"] = round(res["p99_vol_vm_MPa"] / spec.sigma_0_MPa, 4)
        sharp_runs.append(res)

    alpha_vm = fit_singularity_slope(
        [r["lc_corner_mm"] for r in sharp_runs],
        [r["nodal_max_vm_MPa"] for r in sharp_runs],
    )
    alpha_s1 = fit_singularity_slope(
        [r["lc_corner_mm"] for r in sharp_runs],
        [r["nodal_max_s1_MPa"] for r in sharp_runs],
    )

    fillet_runs: list[dict] = []
    for rt in spec.fillet_rt_ratios:
        r_mm = rt * spec.t_mm
        lc_fillet = min(r_mm / 5.0, 1.5)
        nodes, elements = _generate_plate_c3d10(spec, r_mm=r_mm, lc_local_mm=lc_fillet)
        res = _run_ccx_plate(spec, nodes, elements, mat)
        kt_pet = peterson_kt_stepped_flat_bar(spec.D_mm, spec.d_mm, r_mm)
        kt_fea_s1 = res["nodal_max_s1_MPa"] / spec.sigma_0_MPa
        kt_fea_s1_avg = res["photoelastic_avg_s1_MPa"] / spec.sigma_0_MPa
        kt_fea_vm = res["nodal_max_vm_MPa"] / spec.sigma_0_MPa
        err_s1_pct = (kt_fea_s1 - kt_pet) / kt_pet * 100.0
        err_s1_avg_pct = (kt_fea_s1_avg - kt_pet) / kt_pet * 100.0
        err_vm_pct = (kt_fea_vm - kt_pet) / kt_pet * 100.0
        res.update(
            {
                "r_over_t": rt,
                "r_mm": r_mm,
                "r_over_d": round(r_mm / spec.d_mm, 4),
                "lc_fillet_mm": lc_fillet,
                "peterson_kt": round(kt_pet, 4),
                "peterson_sigma_max_MPa": round(kt_pet * spec.sigma_0_MPa, 2),
                "kt_fea_s1": round(kt_fea_s1, 4),
                "kt_fea_s1_avg": round(kt_fea_s1_avg, 4),
                "kt_fea_vm": round(kt_fea_vm, 4),
                "kt_p99_vol_vm": round(res["p99_vol_vm_MPa"] / spec.sigma_0_MPa, 4),
                "err_s1_vs_peterson_pct": round(err_s1_pct, 3),
                "err_s1_avg_vs_peterson_pct": round(err_s1_avg_pct, 3),
                "err_vm_vs_peterson_pct": round(err_vm_pct, 3),
            }
        )
        fillet_runs.append(res)

    return {
        "benchmark": "ex02_singularity_fillet_audit",
        "material": asdict(mat),
        "spec": asdict(spec),
        "solver": "CalculiX 2.23 + Gmsh 4.15.2 (Quarter-Symmetry C3D10, *DSLOAD)",
        "sharp_corner_r0": {
            "runs": sharp_runs,
            "fitted_alpha_vm": round(alpha_vm, 4),
            "fitted_alpha_s1": round(alpha_s1, 4),
            "williams_alpha_theory": WILLIAMS_ALPHA_90DEG,
        },
        "explicit_fillets": fillet_runs,
    }


def render_ex02_svg(metrics: dict, output_path: Path) -> Path:
    """Render a 2-panel CIELAB-compliant vector SVG for singularity divergence & Peterson Kt."""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    c_slate = COLORS["primary_slate"]
    c_blue = COLORS["steel_blue"]
    c_red = COLORS["accent_load"]
    c_teal = COLORS["secondary_ok"]
    c_amber = COLORS["warning_amber"]
    c_muted = COLORS["neutral_muted"]
    c_canvas = COLORS["surface_canvas"]
    c_panel = COLORS["surface_panel"]
    c_hdr = DRAFTING["panel_header_bg"]
    c_grid = COLORS["grid_line"]

    w_svg, h_svg = 1180, 610

    def draw_marker(x: float, y: float, kind: str, color: str) -> str:
        if kind == "circle":
            return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.2" fill="{c_canvas}" stroke="{color}" stroke-width="2.0"/>'
        if kind == "square":
            return f'<rect x="{x-3.8:.1f}" y="{y-3.8:.1f}" width="7.6" height="7.6" rx="0" fill="{c_canvas}" stroke="{color}" stroke-width="2.0"/>'
        p1 = f"{x:.1f},{y-4.8:.1f}"
        p2 = f"{x-4.2:.1f},{y+3.6:.1f}"
        p3 = f"{x+4.2:.1f},{y+3.6:.1f}"
        return f'<polygon points="{p1} {p2} {p3}" fill="{c_canvas}" stroke="{color}" stroke-width="2.0"/>'

    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w_svg}" height="{h_svg}" viewBox="0 0 {w_svg} {h_svg}">',
        f'<rect x="0" y="0" width="{w_svg}" height="{h_svg}" rx="0" fill="{c_canvas}"/>',
        f'<rect x="16" y="14" width="{w_svg - 32}" height="38" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>',
        f'<text x="28" y="38" font-family="Segoe UI, Arial, sans-serif" font-size="15" font-weight="700" fill="{c_slate}">Ex. 02 — 90° Elastic Singularity (r = 0) vs. Explicit Fillets (r/t) &amp; Nodal / Interior / P99 Audit</text>',
    ]

    # --- Left Panel: Sharp 90 deg Corner (r = 0) ---
    px, py, pw, ph = 16, 62, 566, 368
    plot_x0, plot_x1 = px + 66, px + pw - 24
    plot_y0, plot_y1 = py + 44, py + ph - 50
    sharp_runs = sorted(metrics["sharp_corner_r0"]["runs"], key=lambda r: -r["lc_corner_mm"])
    max_stress = max(r["nodal_max_vm_MPa"] for r in sharp_runs)
    y_max_left = max(450.0, math.ceil(max_stress / 100.0) * 100.0)

    def sx_left(lc_val: float) -> float:
        # Log2 spacing from lc=4.0 (left) to lc=0.5 (right)
        frac = (math.log2(4.5) - math.log2(lc_val)) / (math.log2(4.5) - math.log2(0.42))
        return plot_x0 + max(0.0, min(1.0, frac)) * (plot_x1 - plot_x0)

    def sy_left(s_val: float) -> float:
        frac = s_val / y_max_left
        return plot_y1 - max(0.0, min(1.0, frac)) * (plot_y1 - plot_y0)

    lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="0" fill="{c_canvas}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="28" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<text x="{px + 12}" y="{py + 19}" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="700" fill="{c_slate}">Study 2A: Sharp 90° Corner (r = 0 mm) — Mesh Divergence</text>')

    step_y = 100.0 if y_max_left <= 600.0 else 200.0
    yt = 0.0
    while yt <= y_max_left + 1e-6:
        yy = sy_left(yt)
        lines.append(f'<line x1="{plot_x0}" y1="{yy:.1f}" x2="{plot_x1}" y2="{yy:.1f}" stroke="{c_grid}" stroke-width="1.0"/>')
        lines.append(f'<text x="{plot_x0 - 8}" y="{yy + 4:.1f}" text-anchor="end" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{yt:.0f}</text>')
        yt += step_y

    for lc in (4.0, 2.0, 1.0, 0.5):
        xx = sx_left(lc)
        lines.append(f'<line x1="{xx:.1f}" y1="{plot_y0}" x2="{xx:.1f}" y2="{plot_y1}" stroke="{c_grid}" stroke-width="1.0"/>')
        lines.append(f'<text x="{xx:.1f}" y="{plot_y1 + 17}" text-anchor="middle" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{lc:.1f}</text>')

    lines.append(f'<rect x="{plot_x0}" y="{plot_y0}" width="{plot_x1 - plot_x0}" height="{plot_y1 - plot_y0}" rx="0" fill="none" stroke="{c_slate}" stroke-width="1.1"/>')
    lines.append(f'<text x="{(plot_x0 + plot_x1)/2:.1f}" y="{plot_y1 + 36}" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">Local Corner Element Size h_corner (mm) — Coarse → Fine</text>')
    lines.append(f'<text x="{px + 18}" y="{(plot_y0 + plot_y1)/2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 18} {(plot_y0 + plot_y1)/2:.1f})" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">von Mises Stress (MPa)</text>')

    # Yield line Sy = 250 MPa
    y_sy = sy_left(250.0)
    lines.append(f'<line x1="{plot_x0}" y1="{y_sy:.1f}" x2="{plot_x1}" y2="{y_sy:.1f}" stroke="{c_slate}" stroke-width="1.4" stroke-dasharray="3,3"/>')
    lines.append(f'<text x="{plot_x0 + 6}" y="{y_sy - 5:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_slate}">AISI A36 Yield Sy = 250 MPa</text>')

    left_curves = [
        ("nodal_max_vm_MPa", c_red, "", "triangle", "Nodal Peak (Diverging)"),
        ("elem_mean_max_vm_MPa", c_amber, "7,4", "square", "Interior Elem Mean"),
        ("p99_vol_vm_MPa", c_teal, "10,3,2,3", "circle", "Volume P99 (Bounded)"),
    ]
    for key, col, dash, mkind, _lbl in left_curves:
        pts = [(sx_left(r["lc_corner_mm"]), sy_left(r[key])) for r in sharp_runs]
        poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="{STROKES["vector"]}"{da} points="{poly}"/>')
        for x, y in pts:
            lines.append(draw_marker(x, y, mkind, col))

    r_fin = sharp_runs[-1]
    alpha_vm = metrics["sharp_corner_r0"]["fitted_alpha_vm"]
    lines.append(f'<text x="{sx_left(r_fin["lc_corner_mm"]) - 6:.1f}" y="{sy_left(r_fin["nodal_max_vm_MPa"]) + 16:.1f}" text-anchor="end" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_red}">{r_fin["nodal_max_vm_MPa"]:.0f} MPa (slope α={alpha_vm:.2f})</text>')
    lines.append(f'<text x="{sx_left(r_fin["lc_corner_mm"]) - 6:.1f}" y="{sy_left(r_fin["p99_vol_vm_MPa"]) - 8:.1f}" text-anchor="end" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_teal}">Vol P99 = {r_fin["p99_vol_vm_MPa"]:.1f} MPa</text>')

    # --- Right Panel: Explicit Fillets vs Peterson Kt ---
    px2, py2, pw2, ph2 = 598, 62, 566, 368
    p2x0, p2x1 = px2 + 66, px2 + pw2 - 24
    p2y0, p2y1 = py2 + 44, py2 + ph2 - 50
    fillets = sorted(metrics["explicit_fillets"], key=lambda r: r["r_over_t"])

    def sx_right(rt: float) -> float:
        frac = (rt - 0.1) / (1.65 - 0.1)
        return p2x0 + max(0.0, min(1.0, frac)) * (p2x1 - p2x0)

    def sy_right(kt: float) -> float:
        frac = (kt - 1.0) / (3.6 - 1.0)
        return p2y1 - max(0.0, min(1.0, frac)) * (p2y1 - p2y0)

    lines.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" rx="0" fill="{c_canvas}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="28" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<text x="{px2 + 12}" y="{py2 + 19}" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="700" fill="{c_slate}">Study 2B: Explicit Fillets (r/t) vs. Peterson Chart 3.1 Kt</text>')

    for yt in (1.0, 1.5, 2.0, 2.5, 3.0, 3.5):
        yy = sy_right(yt)
        lines.append(f'<line x1="{p2x0}" y1="{yy:.1f}" x2="{p2x1}" y2="{yy:.1f}" stroke="{c_grid}" stroke-width="1.0"/>')
        lines.append(f'<text x="{p2x0 - 8}" y="{yy + 4:.1f}" text-anchor="end" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{yt:.1f}</text>')

    for rt in (0.25, 0.50, 1.00, 1.50):
        xx = sx_right(rt)
        lines.append(f'<line x1="{xx:.1f}" y1="{p2y0}" x2="{xx:.1f}" y2="{p2y1}" stroke="{c_grid}" stroke-width="1.0"/>')
        lines.append(f'<text x="{xx:.1f}" y="{p2y1 + 17}" text-anchor="middle" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{rt:.2f}</text>')

    lines.append(f'<rect x="{p2x0}" y="{p2y0}" width="{p2x1 - p2x0}" height="{p2y1 - p2y0}" rx="0" fill="none" stroke="{c_slate}" stroke-width="1.1"/>')
    lines.append(f'<text x="{(p2x0 + p2x1)/2:.1f}" y="{p2y1 + 36}" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">Fillet Radius-to-Thickness Ratio r/t (t = 10 mm, D/d = 2.0)</text>')
    lines.append(f'<text x="{px2 + 18}" y="{(p2y0 + p2y1)/2:.1f}" text-anchor="middle" transform="rotate(-90 {px2 + 18} {(p2y0 + p2y1)/2:.1f})" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">Stress Concentration Factor Kt = σ_max / σ_0</text>')

    # Smooth Peterson curve
    pet_pts = []
    for k in range(26):
        rt_val = 0.25 + (1.50 - 0.25) * k / 25.0
        kt_val = peterson_kt_stepped_flat_bar(100.0, 50.0, rt_val * 10.0)
        pet_pts.append(f"{sx_right(rt_val):.1f},{sy_right(kt_val):.1f}")
    lines.append(f'<polyline fill="none" stroke="{c_slate}" stroke-width="2.2" points="{" ".join(pet_pts)}"/>')

    # FEA curves (von Mises Kt vs Peterson Chart 3.1 + Volume P99)
    fea_vm_pts = [(sx_right(r["r_over_t"]), sy_right(r["kt_fea_vm"])) for r in fillets]
    lines.append(f'<polyline fill="none" stroke="{c_blue}" stroke-width="{STROKES["vector"]}" stroke-dasharray="6,3" points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in fea_vm_pts)}"/>')
    for r, (x, y) in zip(fillets, fea_vm_pts):
        lines.append(draw_marker(x, y, "circle", c_blue))
        lines.append(f'<text x="{x + 6:.1f}" y="{y - 6:.1f}" font-family="Consolas, monospace" font-size="10" font-weight="700" fill="{c_blue}">{r["err_vm_vs_peterson_pct"]:+.1f}%</text>')

    fea_p99_pts = [(sx_right(r["r_over_t"]), sy_right(r["kt_p99_vol_vm"])) for r in fillets]
    lines.append(f'<polyline fill="none" stroke="{c_teal}" stroke-width="{STROKES["medium"]}" stroke-dasharray="10,3,2,3" points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in fea_p99_pts)}"/>')
    for x, y in fea_p99_pts:
        lines.append(draw_marker(x, y, "square", c_teal))

    # --- Legend & ISO Summary Table ---
    lines.append(f'<rect x="16" y="442" width="{w_svg - 32}" height="154" rx="0" fill="{c_panel}" stroke="{c_slate}" stroke-width="1.2"/>')
    leg_items = [
        (c_red, "", "triangle", "r=0 Nodal Peak"),
        (c_amber, "7,4", "square", "r=0 Interior Elem"),
        (c_slate, "", "none", "Peterson Chart 3.1 Kt"),
        (c_blue, "6,3", "circle", "C3D10 Kt (vM / σ0)"),
        (c_teal, "10,3,2,3", "circle", "Volume P99 Audit"),
    ]
    lx = 28
    for col, dash, mkind, lbl in leg_items:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<line x1="{lx}" y1="462" x2="{lx + 30}" y2="462" stroke="{col}" stroke-width="2.2"{da}/>')
        if mkind != "none":
            lines.append(draw_marker(lx + 15, 462, mkind, col))
        lines.append(f'<text x="{lx + 36}" y="466" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="600" fill="{c_slate}">{lbl}</text>')
        lx += 225

    lines.append(f'<line x1="16" y1="478" x2="{w_svg - 16}" y2="478" stroke="{c_slate}" stroke-width="1.0"/>')
    headers = ["Case / Ratio", "Peterson Kt", "C3D10 Kt (vM)", "Err vs. Peterson", "Nodal vM (MPa)", "Interior Elem vM", "Vol P99 (MPa)"]
    col_x = [28, 195, 325, 490, 645, 815, 995]
    for cx, htxt in zip(col_x, headers):
        lines.append(f'<text x="{cx}" y="497" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="700" fill="{c_slate}">{htxt}</text>')

    for idx, r in enumerate(fillets):
        ry = 518 + idx * 20
        vals = [
            f'r/t = {r["r_over_t"]:.2f} (r={r["r_mm"]:.1f} mm)',
            f'{r["peterson_kt"]:.4f}',
            f'{r["kt_fea_vm"]:.4f}',
            f'{r["err_vm_vs_peterson_pct"]:+.2f}%',
            f'{r["nodal_max_vm_MPa"]:.1f}',
            f'{r["elem_mean_max_vm_MPa"]:.1f}',
            f'{r["p99_vol_vm_MPa"]:.1f}',
        ]
        for cx, val in zip(col_x, vals):
            lines.append(f'<text x="{cx}" y="{ry}" font-family="Consolas, monospace" font-size="11" fill="{c_slate}">{val}</text>')

    lines.append("</svg>")
    output_path.write_text("\n".join(lines), encoding="utf-8")
    return output_path


def save_ex02_outputs(metrics: dict, out_dir: Path) -> tuple[Path, Path]:
    """Persist Ex. 02 metrics JSON and CIELAB SVG figure."""
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "ex02_metrics.json"
    svg_path = out_dir / "ex02_singularity_fillet_audit.svg"
    json_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    render_ex02_svg(metrics, svg_path)
    return json_path, svg_path
