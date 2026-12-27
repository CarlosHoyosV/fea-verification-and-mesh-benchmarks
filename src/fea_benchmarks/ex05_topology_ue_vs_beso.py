"""Exercise 05: Topology Optimization — Solid Base vs. BESO 2D vs. 3D ue CNC Filter.

Compares three structural configurations on two aluminum (Al 6061-T6) benchmarks:
  - Case 5A: Half-symmetry MBB beam (240 x 80 x 10 mm, Fy = -2000 N)
  - Case 5B: Generic industrial mounting bracket (200 x 100 x 12 mm, 3x M10 bores, Fy = -3000 N)

Configurations evaluated per benchmark:
  (a) Solid Base (CalculiX 3D C3D10 *STATIC + *BUCKLE)
  (b) BESO 2D with sensitivity filter (Q4 plane-stress FEA, r_min = 8.0 mm, V* = 0.75)
  (c) 3D C3D10 material removal guided by elastic strain energy density
      ue = 0.5 * sigma : eps with CNC tool-radius filter r_min = 4.0 mm,
      frozen non-design collars (>= 2.5 D), and *BUCKLE verification.
"""

from __future__ import annotations

import json
import math
import os
import re
import subprocess
import tempfile
from dataclasses import asdict, dataclass
from pathlib import Path

from .materials import AL_6061_T6, Material
from .palette import COLORS, DRAFTING, STROKES


def _freecad_bin_dir() -> Path:
    return Path(os.environ.get("FREECAD_BIN_DIR", r"C:\Program Files\FreeCAD 26.3\bin"))


@dataclass(frozen=True)
class MBBSpec:
    """Half-symmetry MBB beam specification (mm, N)."""

    L_mm: float = 240.0
    H_mm: float = 80.0
    t_mm: float = 10.0
    Fy_N: float = -2000.0
    ref_D_mm: float = 8.0
    collar_ratio_D: float = 2.5
    r_min_cnc_mm: float = 4.0


@dataclass(frozen=True)
class BracketSpec:
    """Generic industrial 3-bore mounting bracket specification (mm, N)."""

    L_mm: float = 200.0
    H_mm: float = 100.0
    t_mm: float = 12.0
    Fy_N: float = -3000.0
    bore_D_mm: float = 10.0
    collar_ratio_D: float = 2.5
    r_min_cnc_mm: float = 4.0
    bores_xy: tuple[tuple[float, float], ...] = ((20.0, 80.0), (20.0, 20.0), (180.0, 50.0))


MBB_SPEC = MBBSpec()
BRACKET_SPEC = BracketSpec()


# ---------------------------------------------------------------------------
# Pure Python stdlib mechanics & topology primitives (CI-safe)
# ---------------------------------------------------------------------------

def strain_energy_density_isotropic(
    sxx: float,
    syy: float,
    szz: float,
    sxy: float,
    syz: float,
    szx: float,
    E_MPa: float,
    nu: float,
) -> float:
    """Compute isotropic linear-elastic strain energy density ue = 0.5 * sigma : eps (mJ/mm^3)."""
    inv_e = 1.0 / E_MPa
    exx = inv_e * (sxx - nu * (syy + szz))
    eyy = inv_e * (syy - nu * (sxx + szz))
    ezz = inv_e * (szz - nu * (sxx + syy))
    gxy = 2.0 * (1.0 + nu) * inv_e * sxy
    gyz = 2.0 * (1.0 + nu) * inv_e * syz
    gzx = 2.0 * (1.0 + nu) * inv_e * szx
    return 0.5 * (sxx * exx + syy * eyy + szz * ezz + sxy * gxy + syz * gyz + szx * gzx)


def von_mises_stress(
    sxx: float, syy: float, szz: float, sxy: float, syz: float, szx: float
) -> float:
    """Compute von Mises equivalent stress (MPa)."""
    return math.sqrt(
        0.5
        * (
            (sxx - syy) ** 2
            + (syy - szz) ** 2
            + (szz - sxx) ** 2
            + 6.0 * (sxy ** 2 + syz ** 2 + szx ** 2)
        )
    )


def q4_plane_stress_ke(
    E_MPa: float, nu: float, t_mm: float, dx: float, dy: float
) -> list[list[float]]:
    """Compute exact 8x8 Q4 bilinear plane-stress element stiffness matrix (N/mm)."""
    c = E_MPa / (1.0 - nu * nu)
    d_mat = [
        [c, c * nu, 0.0],
        [c * nu, c, 0.0],
        [0.0, 0.0, c * 0.5 * (1.0 - nu)],
    ]
    gp = 1.0 / math.sqrt(3.0)
    gauss_pts = [(-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp)]
    ke = [[0.0] * 8 for _ in range(8)]
    det_j = 0.25 * dx * dy
    inv_hx = 2.0 / dx
    inv_hy = 2.0 / dy

    for xi, eta in gauss_pts:
        dN_dxi = [
            -0.25 * (1.0 - eta),
            0.25 * (1.0 - eta),
            0.25 * (1.0 + eta),
            -0.25 * (1.0 + eta),
        ]
        dN_deta = [
            -0.25 * (1.0 - xi),
            -0.25 * (1.0 + xi),
            0.25 * (1.0 + xi),
            0.25 * (1.0 - xi),
        ]
        B = [[0.0] * 8 for _ in range(3)]
        for i in range(4):
            dN_dx = dN_dxi[i] * inv_hx
            dN_dy = dN_deta[i] * inv_hy
            B[0][2 * i] = dN_dx
            B[1][2 * i + 1] = dN_dy
            B[2][2 * i] = dN_dy
            B[2][2 * i + 1] = dN_dx

        # DB = D * B (3x8)
        db = [
            [sum(d_mat[r][k] * B[k][col] for k in range(3)) for col in range(8)]
            for r in range(3)
        ]
        scale = t_mm * det_j
        for r in range(8):
            for col in range(8):
                ke[r][col] += scale * sum(B[k][r] * db[k][col] for k in range(3))
    return ke


def apply_sensitivity_filter(
    alpha_grid: list[list[float]], r_min_cells: float
) -> list[list[float]]:
    """Apply linear cone sensitivity filter w_ij = max(0, r_min - dist(i, j))."""
    ny = len(alpha_grid)
    nx = len(alpha_grid[0]) if ny else 0
    rad = int(math.ceil(r_min_cells))
    out = [[0.0] * nx for _ in range(ny)]
    for j in range(ny):
        for i in range(nx):
            num = 0.0
            den = 0.0
            j0, j1 = max(0, j - rad), min(ny - 1, j + rad)
            i0, i1 = max(0, i - rad), min(nx - 1, i + rad)
            for jj in range(j0, j1 + 1):
                for ii in range(i0, i1 + 1):
                    w = r_min_cells - math.hypot(ii - i, jj - j)
                    if w > 0.0:
                        num += w * alpha_grid[jj][ii]
                        den += w
            out[j][i] = num / den if den > 1e-15 else alpha_grid[j][i]
    return out


def beso_bisection_update(
    alpha_filtered: list[list[float]],
    frozen_mask: list[list[bool]],
    void_mask: list[list[bool]],
    target_solid_count: int,
) -> list[list[int]]:
    """Binary BESO density update via bisection respecting frozen collars and void bores."""
    ny = len(alpha_filtered)
    nx = len(alpha_filtered[0]) if ny else 0
    design_vals: list[float] = []
    frozen_count = 0
    for j in range(ny):
        for i in range(nx):
            if void_mask[j][i]:
                continue
            if frozen_mask[j][i]:
                frozen_count += 1
            else:
                design_vals.append(alpha_filtered[j][i])

    desired_design = max(0, min(len(design_vals), target_solid_count - frozen_count))
    if desired_design == 0:
        thresh = float("inf")
    elif desired_design == len(design_vals):
        thresh = float("-inf")
    else:
        lo = min(design_vals) - 1e-9
        hi = max(design_vals) + 1e-9
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            cnt = sum(1 for v in design_vals if v > mid)
            if cnt > desired_design:
                lo = mid
            else:
                hi = mid
        thresh = 0.5 * (lo + hi)

    x_new = [[0] * nx for _ in range(ny)]
    ties: list[tuple[float, int, int]] = []
    solid_design = 0
    for j in range(ny):
        for i in range(nx):
            if void_mask[j][i]:
                x_new[j][i] = 0
            elif frozen_mask[j][i]:
                x_new[j][i] = 1
            elif alpha_filtered[j][i] > thresh:
                x_new[j][i] = 1
                solid_design += 1
            else:
                ties.append((alpha_filtered[j][i], j, i))

    if solid_design < desired_design and ties:
        ties.sort(key=lambda item: item[0], reverse=True)
        for _, j, i in ties[: desired_design - solid_design]:
            x_new[j][i] = 1
    return x_new


def rounded_polygon_arcs(
    vertices_ccw: list[tuple[float, float]], fillet_r_mm: float
) -> list[dict]:
    """Compute tangent points and arc centers for a convex CCW polygon with corner fillets."""
    n = len(vertices_ccw)
    if n < 3:
        raise ValueError("Polygon requires at least 3 vertices.")
    corners: list[dict] = []
    for k in range(n):
        p_prev = vertices_ccw[(k - 1) % n]
        p_curr = vertices_ccw[k]
        p_next = vertices_ccw[(k + 1) % n]
        u_x, u_y = p_prev[0] - p_curr[0], p_prev[1] - p_curr[1]
        v_x, v_y = p_next[0] - p_curr[0], p_next[1] - p_curr[1]
        lu = math.hypot(u_x, u_y)
        lv = math.hypot(v_x, v_y)
        u_x, u_y = u_x / lu, u_y / lu
        v_x, v_y = v_x / lv, v_y / lv
        dot = max(-0.999999, min(0.999999, u_x * v_x + u_y * v_y))
        theta = math.acos(dot)
        tan_dist = fillet_r_mm / math.tan(0.5 * theta)
        if tan_dist >= 0.48 * min(lu, lv):
            raise ValueError(
                f"Fillet radius {fillet_r_mm} mm exceeds half-edge length at vertex {p_curr}."
            )
        t1 = (p_curr[0] + tan_dist * u_x, p_curr[1] + tan_dist * u_y)
        t2 = (p_curr[0] + tan_dist * v_x, p_curr[1] + tan_dist * v_y)
        bis_x, bis_y = u_x + v_x, u_y + v_y
        lb = math.hypot(bis_x, bis_y)
        bis_x, bis_y = bis_x / lb, bis_y / lb
        c_dist = fillet_r_mm / math.sin(0.5 * theta)
        center = (p_curr[0] + c_dist * bis_x, p_curr[1] + c_dist * bis_y)
        corners.append({"t1": t1, "t2": t2, "center": center})
    return corners


def verify_tet10_jacobians(
    nodes: dict[int, tuple[float, float, float]],
    elements: list[tuple[int, ...]],
) -> dict[str, float | int]:
    """Evaluate C3D10 Jacobian determinant at 4 Gauss points for all elements."""
    a = (5.0 - math.sqrt(5.0)) / 20.0
    b = (5.0 + 3.0 * math.sqrt(5.0)) / 20.0
    gps = [
        (b, a, a, a),
        (a, b, a, a),
        (a, a, b, a),
        (a, a, a, b),
    ]
    neg_count = 0
    min_det = float("inf")
    total_vol = 0.0

    for conn in elements:
        coords = [nodes[nid] for nid in conn[:10]]
        elem_has_neg = False
        elem_vol = 0.0
        for L1, L2, L3, L4 in gps:
            # Independent coordinates (L2, L3, L4) with L1 = 1 - L2 - L3 - L4
            dN_dL2 = [
                1.0 - 4.0 * L1,
                4.0 * L2 - 1.0,
                0.0,
                0.0,
                4.0 * (L1 - L2),
                4.0 * L3,
                -4.0 * L3,
                -4.0 * L4,
                4.0 * L4,
                0.0,
            ]
            dN_dL3 = [
                1.0 - 4.0 * L1,
                0.0,
                4.0 * L3 - 1.0,
                0.0,
                -4.0 * L2,
                4.0 * L2,
                4.0 * (L1 - L3),
                -4.0 * L4,
                0.0,
                4.0 * L4,
            ]
            dN_dL4 = [
                1.0 - 4.0 * L1,
                0.0,
                0.0,
                4.0 * L4 - 1.0,
                -4.0 * L2,
                0.0,
                -4.0 * L3,
                4.0 * (L1 - L4),
                4.0 * L2,
                4.0 * L3,
            ]
            J = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
            for k in range(10):
                xk, yk, zk = coords[k]
                J[0][0] += dN_dL2[k] * xk
                J[0][1] += dN_dL2[k] * yk
                J[0][2] += dN_dL2[k] * zk
                J[1][0] += dN_dL3[k] * xk
                J[1][1] += dN_dL3[k] * yk
                J[1][2] += dN_dL3[k] * zk
                J[2][0] += dN_dL4[k] * xk
                J[2][1] += dN_dL4[k] * yk
                J[2][2] += dN_dL4[k] * zk

            det = (
                J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1])
                - J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0])
                + J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0])
            )
            if det < min_det:
                min_det = det
            if det <= 0.0:
                elem_has_neg = True
            elem_vol += det / 24.0
        if elem_has_neg:
            neg_count += 1
        total_vol += elem_vol

    return {
        "total_elements": len(elements),
        "negative_jacobians": neg_count,
        "min_det_j": round(min_det, 4) if elements else 0.0,
        "total_volume_mm3": round(total_vol, 2),
    }


def _point_in_convex_polygon(x: float, y: float, poly: list[tuple[float, float]]) -> bool:
    """Return True if (x, y) is inside or on a CCW convex polygon."""
    n = len(poly)
    for k in range(n):
        x1, y1 = poly[k]
        x2, y2 = poly[(k + 1) % n]
        if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) < -1e-9:
            return False
    return True


def _dist_point_to_segment(
    px: float, py: float, ax: float, ay: float, bx: float, by: float
) -> float:
    dx, dy = bx - ax, by - ay
    l2 = dx * dx + dy * dy
    if l2 <= 1e-15:
        return math.hypot(px - ax, py - ay)
    t = max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / l2))
    return math.hypot(px - (ax + t * dx), py - (ay + t * dy))


def audit_cnc_constraints(
    pockets: list[dict],
    r_min_mm: float = 4.0,
    circle_collars: list[tuple[float, float, float]] | None = None,
    rect_collars: list[tuple[float, float, float, float]] | None = None,
) -> dict[str, float | bool]:
    """Verify CNC minimum fillet radius >= r_min_mm and zero intrusion into frozen collars."""
    min_r = min(float(p["fillet_r_mm"]) for p in pockets)
    clearance_ok = True
    min_collar_margin = float("inf")

    for p in pockets:
        verts = [tuple(pt) for pt in p["vertices_ccw"]]
        n = len(verts)
        if circle_collars:
            for cx, cy, r_col in circle_collars:
                if _point_in_convex_polygon(cx, cy, verts):
                    clearance_ok = False
                    min_collar_margin = min(min_collar_margin, -r_col)
                for k in range(n):
                    d = _dist_point_to_segment(cx, cy, *verts[k], *verts[(k + 1) % n])
                    margin = d - r_col
                    min_collar_margin = min(min_collar_margin, margin)
                    if margin < -1e-6:
                        clearance_ok = False
        if rect_collars:
            for rx0, ry0, rx1, ry1 in rect_collars:
                for vx, vy in verts:
                    if rx0 - 1e-6 <= vx <= rx1 + 1e-6 and ry0 - 1e-6 <= vy <= ry1 + 1e-6:
                        clearance_ok = False
                # Sample polygon edges for overlap with rectangular collar
                for k in range(n):
                    ax, ay = verts[k]
                    bx, by = verts[(k + 1) % n]
                    for s in range(21):
                        t = s / 20.0
                        sx = ax + t * (bx - ax)
                        sy = ay + t * (by - ay)
                        dx = max(rx0 - sx, 0.0, sx - rx1)
                        dy = max(ry0 - sy, 0.0, sy - ry1)
                        dist = math.hypot(dx, dy)
                        min_collar_margin = min(min_collar_margin, dist)
                        if dist < 1e-6:
                            clearance_ok = False

    return {
        "min_fillet_radius_mm": round(min_r, 3),
        "r_min_cnc_mm": r_min_mm,
        "fillet_ok": min_r >= r_min_mm,
        "collar_clearance_ok": clearance_ok,
        "min_collar_margin_mm": round(min_collar_margin, 3) if min_collar_margin < 1e9 else 0.0,
    }


# ---------------------------------------------------------------------------
# Gmsh OpenCASCADE & CalculiX 3D C3D10 runners (local execution)
# ---------------------------------------------------------------------------

def _emit_rounded_pocket_geo(
    vertices_ccw: list[tuple[float, float]],
    fillet_r_mm: float,
    lc_mm: float,
    pt_start: int,
    curve_start: int,
    loop_id: int,
) -> tuple[str, int, int]:
    """Emit Gmsh OpenCASCADE Points/Lines/Circles/Curve Loop for a rounded pocket."""
    corners = rounded_polygon_arcs(vertices_ccw, fillet_r_mm)
    n = len(corners)
    lines: list[str] = []
    pt_id = pt_start
    t1_ids: list[int] = []
    t2_ids: list[int] = []
    c_ids: list[int] = []

    for c in corners:
        lines.append(f"Point({pt_id}) = {{{c['t1'][0]:.10f}, {c['t1'][1]:.10f}, 0, {lc_mm}}};")
        t1_ids.append(pt_id)
        pt_id += 1
        lines.append(f"Point({pt_id}) = {{{c['center'][0]:.10f}, {c['center'][1]:.10f}, 0, {lc_mm}}};")
        c_ids.append(pt_id)
        pt_id += 1
        lines.append(f"Point({pt_id}) = {{{c['t2'][0]:.10f}, {c['t2'][1]:.10f}, 0, {lc_mm}}};")
        t2_ids.append(pt_id)
        pt_id += 1

    cid = curve_start
    loop_curves: list[int] = []
    for k in range(n):
        lines.append(f"Circle({cid}) = {{{t1_ids[k]}, {c_ids[k]}, {t2_ids[k]}}};")
        loop_curves.append(cid)
        cid += 1
        nxt = (k + 1) % n
        lines.append(f"Line({cid}) = {{{t2_ids[k]}, {t1_ids[nxt]}}};")
        loop_curves.append(cid)
        cid += 1

    lines.append(f"Curve Loop({loop_id}) = {{{', '.join(str(x) for x in loop_curves)}}};")
    return "\n".join(lines), pt_id, cid


def _mesh_geo_c3d10(geo_text: str) -> tuple[dict[int, tuple[float, float, float]], list[tuple[int, ...]]]:
    """Run Gmsh OpenCASCADE to generate a 3D C3D10 mesh."""
    gmsh_exe = _freecad_bin_dir() / "gmsh.exe"
    if not gmsh_exe.is_file():
        raise FileNotFoundError(f"Gmsh executable not found at {gmsh_exe}")

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        geo_path = tmp_dir / "part.geo"
        inp_path = tmp_dir / "part.inp"
        geo_path.write_text(geo_text + f'\nSave "{inp_path.as_posix()}";\n', encoding="utf-8")
        proc = subprocess.run(
            [str(gmsh_exe), str(geo_path), "-"],
            capture_output=True,
            text=True,
            timeout=180,
            check=False,
        )
        if proc.returncode != 0 or not inp_path.is_file():
            raise RuntimeError(f"Gmsh failed: {proc.stderr[-600:]}")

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
            raise RuntimeError("Gmsh produced 0 C3D10 elements.")
        return nodes, elements


def _wrap_nset(nids: list[int]) -> str:
    return "\n".join(
        ", ".join(str(n) for n in nids[i : i + 12])
        for i in range(0, len(nids), 12)
    )


def _run_ccx_static_and_buckle(
    nodes: dict[int, tuple[float, float, float]],
    elements: list[tuple[int, ...]],
    extra_nodes: dict[int, tuple[float, float, float]],
    nsets: dict[str, list[int]],
    rigid_bodies: list[tuple[str, int, int]],
    bc_lines: list[str],
    cload_lines: list[str],
    mat: Material = AL_6061_T6,
    n_buckle_modes: int = 6,
) -> dict:
    """Run CalculiX *STATIC and *BUCKLE on the same C3D10 mesh and extract fields."""
    ccx_exe = _freecad_bin_dir() / "ccx.exe"
    if not ccx_exe.is_file():
        raise FileNotFoundError(f"CalculiX executable not found at {ccx_exe}")

    all_nodes = dict(nodes)
    all_nodes.update(extra_nodes)

    node_lines = [f"{nid}, {x:.8f}, {y:.8f}, {z:.8f}" for nid, (x, y, z) in all_nodes.items()]
    elem_lines = [
        f"{eid}, " + ", ".join(str(n) for n in conn)
        for eid, conn in enumerate(elements, start=1)
    ]
    nset_blocks = "\n".join(
        f"*NSET, NSET={name}\n{_wrap_nset(nids)}" for name, nids in nsets.items()
    )
    rb_blocks = "\n".join(
        f"*RIGID BODY, NSET={ns}, REF NODE={ref}, ROT NODE={rot}"
        for ns, ref, rot in rigid_bodies
    )

    header = (
        "*NODE\n"
        + "\n".join(node_lines)
        + "\n*ELEMENT, TYPE=C3D10, ELSET=EALL\n"
        + "\n".join(elem_lines)
        + ("\n" + nset_blocks if nset_blocks else "")
        + ("\n" + rb_blocks if rb_blocks else "")
        + f"\n*MATERIAL, NAME={mat.key}\n*ELASTIC\n{mat.E_MPa}, {mat.nu}\n"
        + f"*SOLID SECTION, ELSET=EALL, MATERIAL={mat.key}\n"
    )

    static_inp = (
        header
        + "*STEP\n*STATIC\n*BOUNDARY\n"
        + "\n".join(bc_lines)
        + "\n*CLOAD\n"
        + "\n".join(cload_lines)
        + "\n*NODE FILE\nU\n*EL FILE\nS\n*END STEP\n"
    )
    buckle_inp = (
        header
        + "*STEP\n*BUCKLE\n"
        + f"{n_buckle_modes}\n*BOUNDARY\n"
        + "\n".join(bc_lines)
        + "\n*CLOAD\n"
        + "\n".join(cload_lines)
        + "\n*END STEP\n"
    )

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        (tmp_dir / "static.inp").write_text(static_inp, encoding="utf-8")
        proc_s = subprocess.run(
            [str(ccx_exe), "static"],
            cwd=str(tmp_dir),
            capture_output=True,
            text=True,
            timeout=240,
            check=False,
        )
        frd_path = tmp_dir / "static.frd"
        if proc_s.returncode != 0 or not frd_path.is_file():
            raise RuntimeError(f"CalculiX *STATIC failed: {proc_s.stdout[-500:]} {proc_s.stderr[-500:]}")

        nodal_disp: dict[int, tuple[float, float, float]] = {}
        nodal_vm: dict[int, float] = {}
        nodal_ue: dict[int, float] = {}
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
                    nodal_disp[nid] = (vals[0], vals[1], vals[2])
                elif section == "STRESS" and len(vals) >= 6:
                    sxx, syy, szz, sxy, syz, szx = vals[:6]
                    nodal_vm[nid] = von_mises_stress(sxx, syy, szz, sxy, syz, szx)
                    nodal_ue[nid] = strain_energy_density_isotropic(
                        sxx, syy, szz, sxy, syz, szx, mat.E_MPa, mat.nu
                    )

        (tmp_dir / "buckle.inp").write_text(buckle_inp, encoding="utf-8")
        proc_b = subprocess.run(
            [str(ccx_exe), "buckle"],
            cwd=str(tmp_dir),
            capture_output=True,
            text=True,
            timeout=240,
            check=False,
        )
        dat_path = tmp_dir / "buckle.dat"
        if proc_b.returncode != 0 or not dat_path.is_file():
            raise RuntimeError(f"CalculiX *BUCKLE failed: {proc_b.stdout[-500:]} {proc_b.stderr[-500:]}")

        eigenvalues: list[float] = []
        in_bf = False
        for raw in dat_path.open("r", encoding="utf-8", errors="replace"):
            s = raw.strip()
            if "B U C K L I N G   F A C T O R   O U T P U T" in s:
                in_bf = True
                continue
            if in_bf:
                m = re.match(r"^(\d+)\s+([-+]?\d+\.\d+(?:[Ee][+-]?\d+)?)$", s)
                if m:
                    eigenvalues.append(float(m.group(2)))
                elif eigenvalues and s:
                    in_bf = False

    pos_eigs = [ev for ev in eigenvalues if ev > 0.0]
    lambda1 = min(pos_eigs) if pos_eigs else 0.0
    return {
        "nodal_disp": nodal_disp,
        "nodal_vm": nodal_vm,
        "nodal_ue": nodal_ue,
        "eigenvalues": eigenvalues,
        "lambda1": lambda1,
    }


def _percentile(values: list[float], pct: float) -> float:
    s = sorted(values)
    if not s:
        return 0.0
    if len(s) == 1:
        return s[0]
    rank = (pct / 100.0) * (len(s) - 1)
    lo = int(math.floor(rank))
    hi = int(math.ceil(rank))
    frac = rank - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def _project_ue_grid(
    nodes: dict[int, tuple[float, float, float]],
    nodal_ue: dict[int, float],
    L_mm: float,
    H_mm: float,
    nx: int,
    ny: int,
) -> list[list[float]]:
    """Project nodal ue onto a coarse (ny x nx) 2D grid for compact reporting and SVG."""
    buckets = [[[] for _ in range(nx)] for _ in range(ny)]
    for nid, (x, y, _) in nodes.items():
        if nid not in nodal_ue:
            continue
        ix = min(nx - 1, max(0, int(x / L_mm * nx)))
        iy = min(ny - 1, max(0, int(y / H_mm * ny)))
        buckets[iy][ix].append(nodal_ue[nid])
    return [
        [round(sum(cell) / len(cell), 6) if cell else 0.0 for cell in row]
        for row in buckets
    ]


# ---------------------------------------------------------------------------
# BESO 2D solver (lazy numpy/scipy imports — only invoked locally)
# ---------------------------------------------------------------------------

def run_beso_2d(
    L_mm: float,
    H_mm: float,
    t_mm: float,
    nx: int,
    ny: int,
    frozen_mask: list[list[bool]],
    void_mask: list[list[bool]],
    fixed_dofs: list[int],
    load_dofs_forces: list[tuple[int, float]],
    target_vf: float = 0.75,
    er: float = 0.02,
    r_min_mm: float = 8.0,
    penalty: float = 3.0,
    mat: Material = AL_6061_T6,
) -> dict:
    """Run 2D Q4 BESO with sensitivity filter and history averaging."""
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    dx = L_mm / nx
    dy = H_mm / ny
    r_min_cells = r_min_mm / dx
    ke_base = np.array(q4_plane_stress_ke(mat.E_MPa, mat.nu, t_mm, dx, dy), dtype=float)

    n_nodes = (nx + 1) * (ny + 1)
    ndof = 2 * n_nodes
    f_vec = np.zeros(ndof, dtype=float)
    for dof, val in load_dofs_forces:
        f_vec[dof] += val

    fixed_set = set(fixed_dofs)
    free_dofs = np.array([d for d in range(ndof) if d not in fixed_set], dtype=int)

    # Precompute element DOF table
    elem_dofs = np.zeros((ny * nx, 8), dtype=int)
    for j in range(ny):
        for i in range(nx):
            e = j * nx + i
            n0 = j * (nx + 1) + i
            n1 = n0 + 1
            n2 = n1 + (nx + 1)
            n3 = n0 + (nx + 1)
            elem_dofs[e] = [2*n0, 2*n0+1, 2*n1, 2*n1+1, 2*n2, 2*n2+1, 2*n3, 2*n3+1]

    rows_tpl = np.repeat(elem_dofs, 8, axis=1).ravel()
    cols_tpl = np.tile(elem_dofs, (1, 8)).ravel()
    ke_flat = ke_base.ravel()

    x_grid = [[0 if void_mask[j][i] else 1 for i in range(nx)] for j in range(ny)]
    total_domain_cells = sum(1 for j in range(ny) for i in range(nx) if not void_mask[j][i])
    target_solid = int(round(target_vf * total_domain_cells))
    vol_curr = total_domain_cells

    x_min = 1e-3
    alpha_prev: list[list[float]] | None = None
    history: list[dict[str, float | int]] = []
    compliance_base = 0.0

    for it in range(1, 60):
        x_vec = np.array([x_grid[j][i] for j in range(ny) for i in range(nx)], dtype=float)
        scale = np.where(x_vec > 0.5, 1.0, x_min ** penalty)
        vals = (scale[:, None] * ke_flat[None, :]).ravel()
        K_full = coo_matrix((vals, (rows_tpl, cols_tpl)), shape=(ndof, ndof)).tocsc()
        u_vec = np.zeros(ndof, dtype=float)
        u_free = spsolve(K_full[free_dofs, :][:, free_dofs], f_vec[free_dofs])
        u_vec[free_dofs] = u_free

        comp = 0.5 * float(np.dot(f_vec, u_vec))
        if it == 1:
            compliance_base = comp

        # Elemental strain energy sensitivity alpha_e = 0.5 * x^p * u_e^T * K_0 * u_e
        ue_vecs = u_vec[elem_dofs]
        ce = 0.5 * np.einsum("ei,ij,ej->e", ue_vecs, ke_base, ue_vecs)
        alpha_raw = [
            [
                float(ce[j * nx + i] * (1.0 if x_grid[j][i] else x_min ** (penalty - 1.0)))
                for i in range(nx)
            ]
            for j in range(ny)
        ]
        alpha_filt = apply_sensitivity_filter(alpha_raw, r_min_cells)
        if alpha_prev is not None:
            alpha_filt = [
                [0.5 * (alpha_filt[j][i] + alpha_prev[j][i]) for i in range(nx)]
                for j in range(ny)
            ]
        alpha_prev = alpha_filt

        vf_curr = vol_curr / total_domain_cells
        history.append(
            {
                "iter": it,
                "vol_frac": round(vf_curr, 4),
                "compliance_Nmm": round(comp, 3),
            }
        )

        if vol_curr <= target_solid and it >= 8:
            c_prev = history[-2]["compliance_Nmm"]
            if abs(comp - c_prev) / max(1e-9, comp) < 0.002:
                break

        vol_next = max(target_solid, int(round(vol_curr * (1.0 - er))))
        x_grid = beso_bisection_update(alpha_filt, frozen_mask, void_mask, vol_next)
        vol_curr = sum(x_grid[j][i] for j in range(ny) for i in range(nx))

    vf_final = vol_curr / total_domain_cells
    comp_final = history[-1]["compliance_Nmm"]
    mass_red_pct = (1.0 - vf_final) * 100.0
    comp_ratio = comp_final / compliance_base if compliance_base > 0 else 1.0
    spec_stiff_gain_pct = ((1.0 / (vf_final * comp_ratio)) - 1.0) * 100.0
    density_strings = ["".join(str(x_grid[j][i]) for i in range(nx)) for j in range(ny)]

    return {
        "nx": nx,
        "ny": ny,
        "dx_mm": round(dx, 3),
        "dy_mm": round(dy, 3),
        "r_min_mm": r_min_mm,
        "target_vf": target_vf,
        "final_vf": round(vf_final, 4),
        "mass_reduction_pct": round(mass_red_pct, 2),
        "compliance_base_Nmm": round(compliance_base, 3),
        "compliance_opt_Nmm": round(comp_final, 3),
        "compliance_ratio": round(comp_ratio, 4),
        "specific_stiffness_gain_pct": round(spec_stiff_gain_pct, 2),
        "iterations": len(history),
        "history": history,
        "density_grid": density_strings,
    }


# ---------------------------------------------------------------------------
# Case 5A (MBB) & Case 5B (Industrial Bracket) full suites
# ---------------------------------------------------------------------------

def _mbb_pockets() -> list[dict]:
    return [
        {
            "id": "mbb_p1_left_web",
            "vertices_ccw": [[32.0, 16.0], [98.0, 16.0], [58.0, 58.0], [32.0, 46.0]],
            "fillet_r_mm": 6.0,
        },
        {
            "id": "mbb_p2_right_web",
            "vertices_ccw": [[120.0, 16.0], [192.0, 16.0], [144.0, 58.0], [82.0, 58.0]],
            "fillet_r_mm": 6.0,
        },
        {
            "id": "mbb_p3_upper_right",
            "vertices_ccw": [[168.0, 66.0], [228.0, 30.0], [228.0, 66.0]],
            "fillet_r_mm": 6.0,
        },
    ]


def _bracket_pockets() -> list[dict]:
    return [
        {
            "id": "brk_p1_central",
            "vertices_ccw": [[42.0, 24.0], [144.0, 50.0], [42.0, 76.0]],
            "fillet_r_mm": 7.0,
        },
        {
            "id": "brk_p2_top_right",
            "vertices_ccw": [[95.0, 88.0], [185.0, 67.0], [185.0, 88.0]],
            "fillet_r_mm": 4.5,
        },
        {
            "id": "brk_p3_bot_right",
            "vertices_ccw": [[95.0, 12.0], [185.0, 12.0], [185.0, 33.0]],
            "fillet_r_mm": 4.5,
        },
    ]


def _run_mbb_3d_variant(
    spec: MBBSpec,
    pockets: list[dict],
    lc_mm: float,
    mat: Material = AL_6061_T6,
) -> dict:
    """Mesh and solve 5A MBB beam (Base if pockets=[] else 3D ue CNC)."""
    outer = f"""SetFactory("OpenCASCADE");
Point(1) = {{0, 0, 0, {lc_mm}}};
Point(2) = {{{spec.L_mm}, 0, 0, {lc_mm}}};
Point(3) = {{{spec.L_mm}, {spec.H_mm}, 0, {lc_mm}}};
Point(4) = {{0, {spec.H_mm}, 0, {lc_mm}}};
Line(1) = {{1, 2}};
Line(2) = {{2, 3}};
Line(3) = {{3, 4}};
Line(4) = {{4, 1}};
Curve Loop(1) = {{1, 2, 3, 4}};
"""
    pt_id = 5
    c_id = 5
    loop_ids = [1]
    pocket_blocks: list[str] = []
    for idx, p in enumerate(pockets, start=2):
        block, pt_id, c_id = _emit_rounded_pocket_geo(
            [tuple(pt) for pt in p["vertices_ccw"]],
            float(p["fillet_r_mm"]),
            lc_mm,
            pt_id,
            c_id,
            idx,
        )
        pocket_blocks.append(block)
        loop_ids.append(idx)

    geo = (
        outer
        + "\n".join(pocket_blocks)
        + f"\nPlane Surface(1) = {{{', '.join(str(x) for x in loop_ids)}}};\n"
        + f"Extrude {{0, 0, {spec.t_mm}}} {{ Surface{{1}}; }}\n"
        + "Mesh.ElementOrder = 2;\nMesh.SecondOrderIncomplete = 1;\nMesh 3;\n"
    )
    nodes, elements = _mesh_geo_c3d10(geo)
    jac = verify_tet10_jacobians(nodes, elements)

    sym_nodes = [n for n, (x, _, _) in nodes.items() if x <= 1e-4]
    roller_nodes = [
        n for n, (x, y, _) in nodes.items() if y <= 1e-4 and x >= spec.L_mm - 16.0 - 1e-4
    ]
    load_nodes = [
        n for n, (x, y, _) in nodes.items() if y >= spec.H_mm - 1e-4 and 2.0 <= x <= 16.0
    ]
    if not sym_nodes or not roller_nodes or not load_nodes:
        raise RuntimeError("Failed to locate MBB boundary node sets.")

    max_nid = max(nodes.keys())
    ref_load, rot_load = max_nid + 1, max_nid + 2
    extra_nodes = {
        ref_load: (9.0, spec.H_mm, 0.5 * spec.t_mm),
        rot_load: (9.0, spec.H_mm, 0.5 * spec.t_mm),
    }
    bc_lines = [f"{n}, 1, 1, 0.0\n{n}, 3, 3, 0.0" for n in sym_nodes]
    bc_lines.extend(f"{n}, 2, 3, 0.0" for n in roller_nodes)
    cload_lines = [f"{ref_load}, 2, {spec.Fy_N}"]

    res = _run_ccx_static_and_buckle(
        nodes,
        elements,
        extra_nodes,
        {"LOADPAD": load_nodes},
        [("LOADPAD", ref_load, rot_load)],
        bc_lines,
        cload_lines,
        mat=mat,
    )
    uy_load = sum(res["nodal_disp"][n][1] for n in load_nodes) / len(load_nodes)
    compliance = 0.5 * abs(spec.Fy_N * uy_load)
    vm_vals = list(res["nodal_vm"].values())
    ue_vals = list(res["nodal_ue"].values())
    vol = float(jac["total_volume_mm3"])
    mass_kg = vol * mat.rho_kg_m3 * 1e-9

    return {
        "nodes": len(nodes),
        "elements": len(elements),
        "jacobian_audit": jac,
        "volume_mm3": round(vol, 2),
        "mass_kg": round(mass_kg, 5),
        "load_uy_mm": round(uy_load, 4),
        "compliance_Nmm": round(compliance, 3),
        "max_vm_MPa": round(max(vm_vals), 2),
        "p99_nodal_vm_MPa": round(_percentile(vm_vals, 99.0), 2),
        "fos_yield": round(mat.Sy_MPa / max(vm_vals), 2),
        "max_ue_mJ_mm3": round(max(ue_vals), 5),
        "buckle_lambda1": round(res["lambda1"], 3),
        "buckle_modes": [round(ev, 3) for ev in res["eigenvalues"][:4]],
        "ue_grid_24x8": _project_ue_grid(nodes, res["nodal_ue"], spec.L_mm, spec.H_mm, 24, 8),
        "raw_nodes": nodes,
        "raw_ue": res["nodal_ue"],
    }


def _run_bracket_3d_variant(
    spec: BracketSpec,
    pockets: list[dict],
    lc_mm: float,
    mat: Material = AL_6061_T6,
) -> dict:
    """Mesh and solve 5B Industrial Bracket (Base if pockets=[] else 3D ue CNC)."""
    r_b = 0.5 * spec.bore_D_mm
    geo_lines = [
        'SetFactory("OpenCASCADE");',
        f"Rectangle(1) = {{0, 0, 0, {spec.L_mm}, {spec.H_mm}}};",
    ]
    cut_ids: list[int] = []
    surf_id = 2
    for bx, by in spec.bores_xy:
        geo_lines.append(f"Disk({surf_id}) = {{{bx}, {by}, 0, {r_b}}};")
        cut_ids.append(surf_id)
        surf_id += 1

    pt_id = 100
    c_id = 100
    loop_id = 100
    for p in pockets:
        block, pt_id, c_id = _emit_rounded_pocket_geo(
            [tuple(pt) for pt in p["vertices_ccw"]],
            float(p["fillet_r_mm"]),
            lc_mm,
            pt_id,
            c_id,
            loop_id,
        )
        geo_lines.append(block)
        geo_lines.append(f"Plane Surface({surf_id}) = {{{loop_id}}};")
        cut_ids.append(surf_id)
        surf_id += 1
        loop_id += 1

    cut_str = "; ".join(f"Surface{{{sid}}}" for sid in cut_ids)
    geo_lines.append(f"BooleanDifference({surf_id}) = {{ Surface{{1}}; Delete; }}{{ {cut_str}; Delete; }};")
    geo_lines.append(f"Extrude {{0, 0, {spec.t_mm}}} {{ Surface{{{surf_id}}}; }}")
    geo_lines.append(f"Mesh.CharacteristicLengthMin = {0.75 * lc_mm};")
    geo_lines.append(f"Mesh.CharacteristicLengthMax = {lc_mm};")
    geo_lines.append("Mesh.ElementOrder = 2;")
    geo_lines.append("Mesh.SecondOrderIncomplete = 1;")
    geo_lines.append("Mesh 3;")

    nodes, elements = _mesh_geo_c3d10("\n".join(geo_lines))
    jac = verify_tet10_jacobians(nodes, elements)

    def _bore_nodes(bx: float, by: float) -> list[int]:
        return [
            n
            for n, (x, y, _) in nodes.items()
            if math.hypot(x - bx, y - by) <= r_b + 0.15
        ]

    top_bore = _bore_nodes(*spec.bores_xy[0])
    bot_bore = _bore_nodes(*spec.bores_xy[1])
    tip_bore = _bore_nodes(*spec.bores_xy[2])
    if not top_bore or not bot_bore or not tip_bore:
        raise RuntimeError("Failed to locate bracket M10 bore node sets.")

    max_nid = max(nodes.keys())
    ref_tip, rot_tip = max_nid + 1, max_nid + 2
    tx, ty = spec.bores_xy[2]
    extra_nodes = {
        ref_tip: (tx, ty, 0.5 * spec.t_mm),
        rot_tip: (tx, ty, 0.5 * spec.t_mm),
    }
    bc_lines = [f"{n}, 1, 3, 0.0" for n in (top_bore + bot_bore)]
    cload_lines = [f"{ref_tip}, 2, {spec.Fy_N}"]

    res = _run_ccx_static_and_buckle(
        nodes,
        elements,
        extra_nodes,
        {"LOADBORE": tip_bore},
        [("LOADBORE", ref_tip, rot_tip)],
        bc_lines,
        cload_lines,
        mat=mat,
    )
    uy_load = sum(res["nodal_disp"][n][1] for n in tip_bore) / len(tip_bore)
    compliance = 0.5 * abs(spec.Fy_N * uy_load)
    vm_vals = list(res["nodal_vm"].values())
    ue_vals = list(res["nodal_ue"].values())
    vol = float(jac["total_volume_mm3"])
    mass_kg = vol * mat.rho_kg_m3 * 1e-9

    return {
        "nodes": len(nodes),
        "elements": len(elements),
        "jacobian_audit": jac,
        "volume_mm3": round(vol, 2),
        "mass_kg": round(mass_kg, 5),
        "load_uy_mm": round(uy_load, 4),
        "compliance_Nmm": round(compliance, 3),
        "max_vm_MPa": round(max(vm_vals), 2),
        "p99_nodal_vm_MPa": round(_percentile(vm_vals, 99.0), 2),
        "fos_yield": round(mat.Sy_MPa / max(vm_vals), 2),
        "max_ue_mJ_mm3": round(max(ue_vals), 5),
        "buckle_lambda1": round(res["lambda1"], 3),
        "buckle_modes": [round(ev, 3) for ev in res["eigenvalues"][:4]],
        "ue_grid_20x10": _project_ue_grid(nodes, res["nodal_ue"], spec.L_mm, spec.H_mm, 20, 10),
        "raw_nodes": nodes,
        "raw_ue": res["nodal_ue"],
    }


def _compute_ue_removal_ratio(
    raw_nodes: dict[int, tuple[float, float, float]],
    raw_ue: dict[int, float],
    pockets: list[dict],
) -> dict[str, float]:
    """Compare mean base ue in removed pocket zones vs. retained structural zones."""
    removed_ue: list[float] = []
    retained_ue: list[float] = []
    polys = [[tuple(pt) for pt in p["vertices_ccw"]] for p in pockets]
    for nid, (x, y, _) in raw_nodes.items():
        if nid not in raw_ue:
            continue
        if any(_point_in_convex_polygon(x, y, poly) for poly in polys):
            removed_ue.append(raw_ue[nid])
        else:
            retained_ue.append(raw_ue[nid])
    mean_rem = sum(removed_ue) / len(removed_ue) if removed_ue else 0.0
    mean_ret = sum(retained_ue) / len(retained_ue) if retained_ue else 1.0
    return {
        "mean_ue_removed_mJ_mm3": round(mean_rem, 6),
        "mean_ue_retained_mJ_mm3": round(mean_ret, 6),
        "ue_removed_to_retained_ratio": round(mean_rem / max(1e-12, mean_ret), 4),
    }


def run_ex05_suite(mat: Material = AL_6061_T6) -> dict:
    """Execute Case 5A (MBB) and Case 5B (Bracket) across Base, BESO 2D, and 3D ue CNC."""
    # --- Case 5A: MBB Beam (240 x 80 x 10 mm) ---
    mbb_pockets = _mbb_pockets()
    mbb_base = _run_mbb_3d_variant(MBB_SPEC, [], lc_mm=6.5, mat=mat)
    mbb_cnc = _run_mbb_3d_variant(MBB_SPEC, mbb_pockets, lc_mm=5.5, mat=mat)
    mbb_ue_ratio = _compute_ue_removal_ratio(
        mbb_base.pop("raw_nodes"), mbb_base.pop("raw_ue"), mbb_pockets
    )
    mbb_cnc.pop("raw_nodes")
    mbb_cnc.pop("raw_ue")

    mbb_cnc_audit = audit_cnc_constraints(
        mbb_pockets,
        r_min_mm=MBB_SPEC.r_min_cnc_mm,
        rect_collars=[(0.0, 60.0, 20.0, 80.0), (220.0, 0.0, 240.0, 20.0)],
    )
    mbb_mass_red = (1.0 - mbb_cnc["mass_kg"] / mbb_base["mass_kg"]) * 100.0
    mbb_comp_ratio = mbb_cnc["compliance_Nmm"] / mbb_base["compliance_Nmm"]
    mbb_cnc.update(
        {
            "mass_reduction_pct": round(mbb_mass_red, 2),
            "compliance_ratio": round(mbb_comp_ratio, 4),
            "collar_ratio_D": MBB_SPEC.collar_ratio_D,
            **mbb_cnc_audit,
            **mbb_ue_ratio,
            "pockets": mbb_pockets,
        }
    )

    # 5A BESO 2D (60 x 20 Q4 grid, dx = dy = 4.0 mm)
    nx_a, ny_a = 60, 20
    dx_a = MBB_SPEC.L_mm / nx_a
    frozen_a = [[False] * nx_a for _ in range(ny_a)]
    void_a = [[False] * nx_a for _ in range(ny_a)]
    for j in range(ny_a):
        cy = (j + 0.5) * dx_a
        for i in range(nx_a):
            cx = (i + 0.5) * dx_a
            if (cx <= 20.0 and cy >= 60.0) or (cx >= 220.0 and cy <= 20.0):
                frozen_a[j][i] = True
    fixed_a = [2 * (j * (nx_a + 1)) for j in range(ny_a + 1)]
    for i in range(nx_a - 4, nx_a + 1):
        fixed_a.append(2 * i + 1)
    load_a = [(2 * (ny_a * (nx_a + 1) + i) + 1, MBB_SPEC.Fy_N / 3.0) for i in range(3)]
    mbb_beso = run_beso_2d(
        MBB_SPEC.L_mm,
        MBB_SPEC.H_mm,
        MBB_SPEC.t_mm,
        nx_a,
        ny_a,
        frozen_a,
        void_a,
        fixed_a,
        load_a,
        target_vf=0.75,
        r_min_mm=8.0,
        mat=mat,
    )

    # --- Case 5B: Industrial Mounting Bracket (200 x 100 x 12 mm) ---
    brk_pockets = _bracket_pockets()
    brk_base = _run_bracket_3d_variant(BRACKET_SPEC, [], lc_mm=6.5, mat=mat)
    brk_cnc = _run_bracket_3d_variant(BRACKET_SPEC, brk_pockets, lc_mm=5.5, mat=mat)
    brk_ue_ratio = _compute_ue_removal_ratio(
        brk_base.pop("raw_nodes"), brk_base.pop("raw_ue"), brk_pockets
    )
    brk_cnc.pop("raw_nodes")
    brk_cnc.pop("raw_ue")

    r_col = 0.5 * BRACKET_SPEC.collar_ratio_D * BRACKET_SPEC.bore_D_mm
    brk_collars = [(bx, by, r_col) for bx, by in BRACKET_SPEC.bores_xy]
    brk_cnc_audit = audit_cnc_constraints(
        brk_pockets,
        r_min_mm=BRACKET_SPEC.r_min_cnc_mm,
        circle_collars=brk_collars,
    )
    brk_mass_red = (1.0 - brk_cnc["mass_kg"] / brk_base["mass_kg"]) * 100.0
    brk_comp_ratio = brk_cnc["compliance_Nmm"] / brk_base["compliance_Nmm"]
    brk_cnc.update(
        {
            "mass_reduction_pct": round(brk_mass_red, 2),
            "compliance_ratio": round(brk_comp_ratio, 4),
            "collar_ratio_D": BRACKET_SPEC.collar_ratio_D,
            **brk_cnc_audit,
            **brk_ue_ratio,
            "pockets": brk_pockets,
        }
    )

    # 5B BESO 2D (50 x 25 Q4 grid, dx = dy = 4.0 mm)
    nx_b, ny_b = 50, 25
    dx_b = BRACKET_SPEC.L_mm / nx_b
    r_bore = 0.5 * BRACKET_SPEC.bore_D_mm
    frozen_b = [[False] * nx_b for _ in range(ny_b)]
    void_b = [[False] * nx_b for _ in range(ny_b)]
    for j in range(ny_b):
        cy = (j + 0.5) * dx_b
        for i in range(nx_b):
            cx = (i + 0.5) * dx_b
            for bx, by in BRACKET_SPEC.bores_xy:
                d = math.hypot(cx - bx, cy - by)
                if d < r_bore:
                    void_b[j][i] = True
                elif d <= r_col:
                    frozen_b[j][i] = True

    fixed_b: list[int] = []
    for j in range(ny_b + 1):
        ny_coord = j * dx_b
        for i in range(nx_b + 1):
            nx_coord = i * dx_b
            nid = j * (nx_b + 1) + i
            for bx, by in BRACKET_SPEC.bores_xy[:2]:
                if math.hypot(nx_coord - bx, ny_coord - by) <= r_bore + 1.2:
                    fixed_b.extend([2 * nid, 2 * nid + 1])

    tip_nodes: list[int] = []
    tx, ty = BRACKET_SPEC.bores_xy[2]
    for j in range(ny_b + 1):
        ny_coord = j * dx_b
        for i in range(nx_b + 1):
            nx_coord = i * dx_b
            if math.hypot(nx_coord - tx, ny_coord - ty) <= r_bore + 1.2:
                tip_nodes.append(j * (nx_b + 1) + i)
    load_b = [(2 * nid + 1, BRACKET_SPEC.Fy_N / len(tip_nodes)) for nid in tip_nodes]

    brk_beso = run_beso_2d(
        BRACKET_SPEC.L_mm,
        BRACKET_SPEC.H_mm,
        BRACKET_SPEC.t_mm,
        nx_b,
        ny_b,
        frozen_b,
        void_b,
        fixed_b,
        load_b,
        target_vf=0.75,
        r_min_mm=8.0,
        mat=mat,
    )

    return {
        "benchmark": "ex05_topology_ue_vs_beso",
        "material": asdict(mat),
        "solver": "CalculiX 2.23 (*STATIC + *BUCKLE) + Gmsh 4.15.2 C3D10 + Q4 BESO 2D",
        "case_5a_mbb_beam": {
            "spec": asdict(MBB_SPEC),
            "base_solid": mbb_base,
            "beso_2d": mbb_beso,
            "ue_cnc_3d": mbb_cnc,
        },
        "case_5b_industrial_bracket": {
            "spec": asdict(BRACKET_SPEC),
            "base_solid": brk_base,
            "beso_2d": brk_beso,
            "ue_cnc_3d": brk_cnc,
        },
    }


# ---------------------------------------------------------------------------
# CIELAB Vector SVG generator (Inferno ue heatmap + BESO + Convergence + ISO Table)
# ---------------------------------------------------------------------------

_INFERNO_STOPS = (
    (0.0, (20, 11, 52)),
    (0.25, (101, 21, 110)),
    (0.50, (187, 55, 84)),
    (0.75, (249, 140, 10)),
    (1.0, (252, 255, 164)),
)


def _inferno_hex(t: float) -> str:
    t = max(0.0, min(1.0, t))
    for k in range(len(_INFERNO_STOPS) - 1):
        t0, c0 = _INFERNO_STOPS[k]
        t1, c1 = _INFERNO_STOPS[k + 1]
        if t <= t1:
            u = (t - t0) / (t1 - t0)
            r = int(round(c0[0] + u * (c1[0] - c0[0])))
            g = int(round(c0[1] + u * (c1[1] - c0[1])))
            b = int(round(c0[2] + u * (c1[2] - c0[2])))
            return f"#{r:02X}{g:02X}{b:02X}"
    return "#FCFFA4"


def render_ex05_svg(metrics: dict) -> str:
    """Render a 1200x840 CIELAB-compliant vector SVG comparing Base, BESO 2D, and 3D ue CNC."""
    c = COLORS
    w, h = 1200, 840
    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        "<style>"
        "text{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Arial,sans-serif;}"
        ".mono{font-family:ui-monospace,SFMono-Regular,Consolas,monospace;}"
        "</style>",
        f'<rect x="0" y="0" width="{w}" height="{h}" rx="0" fill="{c["surface_canvas"]}"/>',
        # ISO Title block
        f'<rect x="20" y="16" width="1160" height="58" rx="0" fill="{DRAFTING["panel_header_bg"]}" stroke="{c["primary_slate"]}" stroke-width="{DRAFTING["panel_border_width"]}"/>',
        f'<text x="34" y="40" font-size="17" font-weight="700" fill="{c["primary_slate"]}">Ex. 05 — Topology Optimization: Solid Base vs. BESO 2D vs. 3D ue CNC Filter (Al 6061-T6)</text>',
        f'<text x="34" y="60" font-size="12" fill="{c["neutral_muted"]}" class="mono">CalculiX C3D10 (*STATIC + *BUCKLE) | r_min = 4.0 mm CNC | Frozen Collars >= 2.5 D | Inferno ue Scale</text>',
    ]

    def _draw_ue_and_pockets(
        x0: float,
        y0: float,
        pw: float,
        ph: float,
        title: str,
        L_mm: float,
        H_mm: float,
        ue_grid: list[list[float]],
        pockets: list[dict],
        bores: list[tuple[float, float]] | None = None,
        rect_collars: list[tuple[float, float, float, float]] | None = None,
    ) -> None:
        parts.append(
            f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" rx="0" fill="{c["surface_canvas"]}" stroke="{c["primary_slate"]}" stroke-width="1.2"/>'
        )
        parts.append(
            f'<rect x="{x0}" y="{y0}" width="{pw}" height="24" rx="0" fill="{DRAFTING["panel_header_bg"]}" stroke="{c["primary_slate"]}" stroke-width="1.0"/>'
        )
        parts.append(
            f'<text x="{x0 + 10}" y="{y0 + 16}" font-size="12" font-weight="700" fill="{c["primary_slate"]}">{title}</text>'
        )
        pad_x, pad_y = 26.0, 36.0
        avail_w = pw - 2 * pad_x
        avail_h = ph - pad_y - 22.0
        scale = min(avail_w / L_mm, avail_h / H_mm)
        dw, dh = L_mm * scale, H_mm * scale
        ox = x0 + 0.5 * (pw - dw)
        oy = y0 + pad_y + 0.5 * (avail_h - dh)

        ny = len(ue_grid)
        nx = len(ue_grid[0])
        flat_vals = [v for row in ue_grid for v in row if v > 0]
        vmax = max(flat_vals) if flat_vals else 1.0
        cw, ch = dw / nx, dh / ny
        for j, row in enumerate(ue_grid):
            for i, val in enumerate(row):
                norm = math.sqrt(max(0.0, val) / vmax)
                rx = ox + i * cw
                ry = oy + dh - (j + 1) * ch
                parts.append(
                    f'<rect x="{rx:.1f}" y="{ry:.1f}" width="{cw + 0.4:.1f}" height="{ch + 0.4:.1f}" fill="{_inferno_hex(norm)}"/>'
                )

        if rect_collars:
            for rx0, ry0, rx1, ry1 in rect_collars:
                cx0 = ox + rx0 * scale
                cy0 = oy + dh - ry1 * scale
                parts.append(
                    f'<rect x="{cx0:.1f}" y="{cy0:.1f}" width="{(rx1-rx0)*scale:.1f}" height="{(ry1-ry0)*scale:.1f}" fill="none" stroke="{c["steel_blue"]}" stroke-width="1.6" stroke-dasharray="4,2"/>'
                )

        if bores:
            for bx, by in bores:
                sbx = ox + bx * scale
                sby = oy + dh - by * scale
                parts.append(
                    f'<circle cx="{sbx:.1f}" cy="{sby:.1f}" r="{12.5*scale:.1f}" fill="none" stroke="{c["steel_blue"]}" stroke-width="1.6" stroke-dasharray="4,2"/>'
                )
                parts.append(
                    f'<circle cx="{sbx:.1f}" cy="{sby:.1f}" r="{5.0*scale:.1f}" fill="{c["surface_canvas"]}" stroke="{c["primary_slate"]}" stroke-width="1.5"/>'
                )

        for p in pockets:
            pts_str = " ".join(
                f"{ox + pt[0]*scale:.1f},{oy + dh - pt[1]*scale:.1f}"
                for pt in p["vertices_ccw"]
            )
            parts.append(
                f'<polygon points="{pts_str}" fill="{c["surface_canvas"]}" fill-opacity="0.72" stroke="{c["surface_canvas"]}" stroke-width="2.4"/>'
            )
            parts.append(
                f'<polygon points="{pts_str}" fill="none" stroke="{c["accent_load"]}" stroke-width="1.5" stroke-dasharray="5,3"/>'
            )

        parts.append(
            f'<rect x="{ox:.1f}" y="{oy:.1f}" width="{dw:.1f}" height="{dh:.1f}" fill="none" stroke="{c["primary_slate"]}" stroke-width="{STROKES["structure"]}"/>'
        )

    def _draw_beso_grid(
        x0: float,
        y0: float,
        pw: float,
        ph: float,
        title: str,
        L_mm: float,
        H_mm: float,
        density_grid: list[str],
    ) -> None:
        parts.append(
            f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" rx="0" fill="{c["surface_canvas"]}" stroke="{c["primary_slate"]}" stroke-width="1.2"/>'
        )
        parts.append(
            f'<rect x="{x0}" y="{y0}" width="{pw}" height="24" rx="0" fill="{DRAFTING["panel_header_bg"]}" stroke="{c["primary_slate"]}" stroke-width="1.0"/>'
        )
        parts.append(
            f'<text x="{x0 + 10}" y="{y0 + 16}" font-size="12" font-weight="700" fill="{c["primary_slate"]}">{title}</text>'
        )
        pad_x, pad_y = 26.0, 36.0
        avail_w = pw - 2 * pad_x
        avail_h = ph - pad_y - 22.0
        scale = min(avail_w / L_mm, avail_h / H_mm)
        dw, dh = L_mm * scale, H_mm * scale
        ox = x0 + 0.5 * (pw - dw)
        oy = y0 + pad_y + 0.5 * (avail_h - dh)

        ny = len(density_grid)
        nx = len(density_grid[0])
        cw, ch = dw / nx, dh / ny
        for j, row in enumerate(density_grid):
            for i, ch_val in enumerate(row):
                fill = c["primary_slate"] if ch_val == "1" else c["fill_plate_a"]
                rx = ox + i * cw
                ry = oy + dh - (j + 1) * ch
                parts.append(
                    f'<rect x="{rx:.1f}" y="{ry:.1f}" width="{cw + 0.25:.1f}" height="{ch + 0.25:.1f}" fill="{fill}"/>'
                )
        parts.append(
            f'<rect x="{ox:.1f}" y="{oy:.1f}" width="{dw:.1f}" height="{dh:.1f}" fill="none" stroke="{c["primary_slate"]}" stroke-width="{STROKES["structure"]}"/>'
        )

    c5a = metrics["case_5a_mbb_beam"]
    c5b = metrics["case_5b_industrial_bracket"]

    _draw_ue_and_pockets(
        20, 88, 570, 235,
        f"5A MBB Beam (240x80x10 mm): Base ue Map + 3D CNC Pockets (-{c5a['ue_cnc_3d']['mass_reduction_pct']}% Mass)",
        240.0, 80.0,
        c5a["base_solid"]["ue_grid_24x8"],
        c5a["ue_cnc_3d"]["pockets"],
        rect_collars=[(0.0, 60.0, 20.0, 80.0), (220.0, 0.0, 240.0, 20.0)],
    )
    _draw_beso_grid(
        610, 88, 570, 235,
        f"5A MBB Beam: BESO 2D Q4 Topology (-{c5a['beso_2d']['mass_reduction_pct']}% Mass, r_min=8 mm)",
        240.0, 80.0,
        c5a["beso_2d"]["density_grid"],
    )

    _draw_ue_and_pockets(
        20, 338, 570, 245,
        f"5B Industrial Bracket (200x100x12 mm): Base ue Map + 3D CNC Pockets (-{c5b['ue_cnc_3d']['mass_reduction_pct']}% Mass)",
        200.0, 100.0,
        c5b["base_solid"]["ue_grid_20x10"],
        c5b["ue_cnc_3d"]["pockets"],
        bores=[(20.0, 80.0), (20.0, 20.0), (180.0, 50.0)],
    )
    _draw_beso_grid(
        610, 338, 570, 245,
        f"5B Industrial Bracket: BESO 2D Q4 Topology (-{c5b['beso_2d']['mass_reduction_pct']}% Mass, 2.5D Collars)",
        200.0, 100.0,
        c5b["beso_2d"]["density_grid"],
    )

    # Bottom-left: BESO Convergence History
    cx0, cy0, cw, ch = 20, 598, 500, 224
    parts.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}" rx="0" fill="{c["surface_canvas"]}" stroke="{c["primary_slate"]}" stroke-width="1.2"/>'
    )
    parts.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="24" rx="0" fill="{DRAFTING["panel_header_bg"]}" stroke="{c["primary_slate"]}" stroke-width="1.0"/>'
    )
    parts.append(
        f'<text x="{cx0 + 10}" y="{cy0 + 16}" font-size="12" font-weight="700" fill="{c["primary_slate"]}">BESO 2D Convergence History (Volume Fraction &amp; Normalized Compliance)</text>'
    )
    gx, gy, gw, gh = cx0 + 52, cy0 + 42, cw - 80, ch - 78
    parts.append(f'<rect x="{gx}" y="{gy}" width="{gw}" height="{gh}" fill="{c["surface_panel"]}" stroke="{c["border_subtle"]}" stroke-width="1"/>')
    max_it = max(c5a["beso_2d"]["iterations"], c5b["beso_2d"]["iterations"], 2)

    def _plot_curve(hist: list[dict], key: str, base_val: float, stroke_col: str, dash: str, marker: str) -> None:
        pts: list[str] = []
        for h_pt in hist:
            px = gx + ((h_pt["iter"] - 1) / (max_it - 1)) * gw
            val = h_pt[key] / base_val
            norm_y = max(0.0, min(1.0, (val - 0.65) / 0.70))
            py = gy + gh - norm_y * gh
            pts.append(f"{px:.1f},{py:.1f}")
        parts.append(
            f'<polyline points="{" ".join(pts)}" fill="none" stroke="{stroke_col}" stroke-width="2.0" stroke-dasharray="{dash}"/>'
        )
        for pt_s in pts[::3]:
            sx, sy = (float(v) for v in pt_s.split(","))
            if marker == "circle":
                parts.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="3.0" fill="{stroke_col}"/>')
            else:
                parts.append(f'<rect x="{sx-2.5:.1f}" y="{sy-2.5:.1f}" width="5" height="5" fill="{stroke_col}"/>')

    _plot_curve(c5a["beso_2d"]["history"], "vol_frac", 1.0, c["steel_blue"], "none", "circle")
    _plot_curve(c5a["beso_2d"]["history"], "compliance_Nmm", c5a["beso_2d"]["compliance_base_Nmm"], c["accent_load"], "5,3", "square")
    _plot_curve(c5b["beso_2d"]["history"], "vol_frac", 1.0, c["secondary_ok"], "3,2", "circle")
    parts.append(
        f'<text x="{gx}" y="{gy + gh + 18}" font-size="11" fill="{c["neutral_muted"]}" class="mono">Iter 1 .. {max_it} | Blue: 5A V/V0 | Red(dashed): 5A C/C0 | Teal: 5B V/V0</text>'
    )

    # Bottom-right: ISO Summary Table
    tx0, ty0, tw, th = 536, 598, 644, 224
    parts.append(
        f'<rect x="{tx0}" y="{ty0}" width="{tw}" height="{th}" rx="0" fill="{c["surface_canvas"]}" stroke="{c["primary_slate"]}" stroke-width="1.2"/>'
    )
    parts.append(
        f'<rect x="{tx0}" y="{ty0}" width="{tw}" height="24" rx="0" fill="{DRAFTING["panel_header_bg"]}" stroke="{c["primary_slate"]}" stroke-width="1.0"/>'
    )
    parts.append(
        f'<text x="{tx0 + 10}" y="{ty0 + 16}" font-size="12" font-weight="700" fill="{c["primary_slate"]}">ISO Verification Summary (Target: 15-30% Mass Red., lambda_1 &gt; 2.0, 0 Neg. Jac.)</text>'
    )
    rows_data = [
        ("5A MBB Base (C3D10)", "0.0 %", "1.000", f"{c5a['base_solid']['max_vm_MPa']} MPa", f"{c5a['base_solid']['fos_yield']}", f"{c5a['base_solid']['buckle_lambda1']}", f"{c5a['base_solid']['jacobian_audit']['negative_jacobians']}"),
        ("5A MBB BESO 2D (Q4)", f"-{c5a['beso_2d']['mass_reduction_pct']} %", f"{c5a['beso_2d']['compliance_ratio']}", "2D Q4", "--", "--", "N/A"),
        ("5A MBB 3D ue CNC", f"-{c5a['ue_cnc_3d']['mass_reduction_pct']} %", f"{c5a['ue_cnc_3d']['compliance_ratio']}", f"{c5a['ue_cnc_3d']['max_vm_MPa']} MPa", f"{c5a['ue_cnc_3d']['fos_yield']}", f"{c5a['ue_cnc_3d']['buckle_lambda1']}", f"{c5a['ue_cnc_3d']['jacobian_audit']['negative_jacobians']}"),
        ("5B Brk Base (C3D10)", "0.0 %", "1.000", f"{c5b['base_solid']['max_vm_MPa']} MPa", f"{c5b['base_solid']['fos_yield']}", f"{c5b['base_solid']['buckle_lambda1']}", f"{c5b['base_solid']['jacobian_audit']['negative_jacobians']}"),
        ("5B Brk BESO 2D (Q4)", f"-{c5b['beso_2d']['mass_reduction_pct']} %", f"{c5b['beso_2d']['compliance_ratio']}", "2D Q4", "--", "--", "N/A"),
        ("5B Brk 3D ue CNC", f"-{c5b['ue_cnc_3d']['mass_reduction_pct']} %", f"{c5b['ue_cnc_3d']['compliance_ratio']}", f"{c5b['ue_cnc_3d']['max_vm_MPa']} MPa", f"{c5b['ue_cnc_3d']['fos_yield']}", f"{c5b['ue_cnc_3d']['buckle_lambda1']}", f"{c5b['ue_cnc_3d']['jacobian_audit']['negative_jacobians']}"),
    ]
    col_x = [tx0 + 12, tx0 + 180, tx0 + 262, tx0 + 332, tx0 + 425, tx0 + 488, tx0 + 568]
    headers = ["Configuration", "Mass", "C/C0", "Max vM", "FoS", "lambda_1", "Neg Jac"]
    hy = ty0 + 46
    for hx, htxt in zip(col_x, headers):
        parts.append(f'<text x="{hx}" y="{hy}" font-size="11" font-weight="700" fill="{c["primary_slate"]}">{htxt}</text>')
    parts.append(f'<line x1="{tx0 + 8}" y1="{hy + 6}" x2="{tx0 + tw - 8}" y2="{hy + 6}" stroke="{c["primary_slate"]}" stroke-width="1.0"/>')
    for idx, rvals in enumerate(rows_data):
        ry = hy + 25 + idx * 25
        if idx % 2 == 1:
            parts.append(f'<rect x="{tx0 + 8}" y="{ry - 15}" width="{tw - 16}" height="22" fill="{c["surface_panel"]}"/>')
        for cx, val in zip(col_x, rvals):
            col_txt = c["secondary_ok"] if ("3D ue CNC" in rvals[0] and cx in (col_x[1], col_x[5], col_x[6])) else c["primary_slate"]
            parts.append(f'<text x="{cx}" y="{ry}" font-size="11" fill="{col_txt}" class="mono">{val}</text>')

    parts.append("</svg>")
    return "\n".join(parts)


def save_ex05_outputs(metrics: dict, out_dir: Path) -> tuple[Path, Path]:
    """Write ex05_metrics.json and ex05_topo_ue_vs_beso.svg to out_dir."""
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "ex05_metrics.json"
    svg_path = out_dir / "ex05_topo_ue_vs_beso.svg"
    json_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    svg_path.write_text(render_ex05_svg(metrics), encoding="utf-8")
    return json_path, svg_path
