"""Exercise 01: 3D Cantilever Mesh Convergence, Shear Locking & Roache GCI.

Benchmarks CalculiX 3D continuum elements (C3D4, C3D10, C3D20R) across 4 mesh
refinement levels against closed-form Euler-Bernoulli and Timoshenko beam
solutions for a slender (L/h = 20) and a short/deep (L/h = 3) cantilever,
with ASME V&V 20-2009 / Celik (2008) Roache Grid Convergence Index (GCI).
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


def _freecad_bin_dir() -> Path:
    return Path(os.environ.get("FREECAD_BIN_DIR", r"C:\Program Files\FreeCAD 26.3\bin"))


@dataclass(frozen=True)
class BeamSpec:
    """Cantilever beam geometric and loading specification (mm, N)."""

    key: str
    label: str
    L_mm: float
    b_mm: float
    h_mm: float
    P_N: float
    hex_divs: tuple[tuple[int, int, int], ...]
    tet_lc_mm: tuple[float, ...]

    @property
    def volume_mm3(self) -> float:
        return self.L_mm * self.b_mm * self.h_mm

    @property
    def slenderness(self) -> float:
        return self.L_mm / self.h_mm


BEAM_1A = BeamSpec(
    key="beam_1a",
    label="Beam 1A (Slender, L/h = 20)",
    L_mm=400.0,
    b_mm=20.0,
    h_mm=20.0,
    P_N=500.0,
    hex_divs=((20, 1, 1), (40, 2, 2), (60, 3, 3), (80, 4, 4)),
    tet_lc_mm=(20.0, 10.0, 6.6667, 5.0),
)

BEAM_1B = BeamSpec(
    key="beam_1b",
    label="Beam 1B (Short/Deep, L/h = 3)",
    L_mm=120.0,
    b_mm=20.0,
    h_mm=40.0,
    P_N=5000.0,
    hex_divs=((6, 1, 2), (12, 2, 4), (18, 3, 6), (24, 4, 8)),
    tet_lc_mm=(20.0, 10.0, 6.6667, 5.0),
)


def analytical_cantilever(spec: BeamSpec, mat: Material = AISI_A36) -> dict[str, float]:
    """Closed-form Euler-Bernoulli and Timoshenko cantilever tip deflection and root stress."""
    area = spec.b_mm * spec.h_mm
    inertia = (spec.b_mm * (spec.h_mm ** 3)) / 12.0
    w_eb = (spec.P_N * (spec.L_mm ** 3)) / (3.0 * mat.E_MPa * inertia)
    w_shear = (spec.P_N * spec.L_mm) / (mat.kappa * mat.G_MPa * area)
    w_tim = w_eb + w_shear
    sigma_max = (spec.P_N * spec.L_mm * (spec.h_mm / 2.0)) / inertia
    return {
        "area_mm2": area,
        "I_mm4": inertia,
        "w_eb_mm": round(w_eb, 6),
        "w_shear_mm": round(w_shear, 6),
        "w_tim_mm": round(w_tim, 6),
        "shear_pct_of_eb": round((w_shear / w_eb) * 100.0, 4),
        "sigma_max_MPa": round(sigma_max, 4),
    }


def compute_roache_gci(
    h_list: Iterable[float],
    phi_list: Iterable[float],
    fs: float = 1.25,
    p_formal: float = 2.0,
) -> dict[str, float | str]:
    """Compute Roache GCI (Celik et al. 2008 / ASME V&V 20-2009) from 3+ meshes.

    Inputs may be in any order; the 3 finest meshes (smallest h) are selected
    such that h_1 < h_2 < h_3.
    """
    pairs = sorted(zip(h_list, phi_list), key=lambda item: item[0])
    if len(pairs) < 3:
        raise ValueError("At least 3 mesh levels are required for Roache GCI.")
    (h1, phi1), (h2, phi2), (h3, phi3) = pairs[:3]
    if h1 <= 0.0 or h2 <= h1 or h3 <= h2:
        raise ValueError(f"Invalid mesh sizes for GCI: {(h1, h2, h3)}")

    r21 = h2 / h1
    r32 = h3 / h2
    eps21 = phi2 - phi1
    eps32 = phi3 - phi2

    if abs(phi1) < 1e-15:
        raise ValueError("Fine-mesh solution phi1 is too close to zero.")

    ea_21_pct = abs(eps21 / phi1) * 100.0

    if abs(eps21) < 1e-12:
        return {
            "h1_mm": round(h1, 4),
            "h2_mm": round(h2, 4),
            "h3_mm": round(h3, 4),
            "r21": round(r21, 4),
            "r32": round(r32, 4),
            "p_apparent": round(p_formal, 4),
            "phi_ext_21": round(phi1, 6),
            "ea_21_pct": 0.0,
            "e_ext_21_pct": 0.0,
            "gci_fine_21_pct": 0.0,
            "gci_med_32_pct": 0.0,
            "asymptotic_ratio": 1.0,
            "regime": "converged",
        }

    ratio = eps32 / eps21
    s = 1.0 if ratio > 0.0 else -1.0
    regime = "monotonic" if s > 0.0 else "oscillatory"

    p = p_formal
    converged_p = False
    if abs(ratio) > 1e-12:
        for _ in range(100):
            num = (r21 ** p) - s
            den = (r32 ** p) - s
            if num <= 0.0 or den <= 0.0:
                break
            q_p = math.log(num / den)
            rhs = math.log(abs(ratio)) + q_p
            if rhs <= 0.0:
                break
            p_next = rhs / math.log(r21)
            if not math.isfinite(p_next) or p_next <= 0.05 or p_next > 12.0:
                break
            if abs(p_next - p) < 1e-7:
                p = p_next
                converged_p = True
                break
            p = 0.5 * p + 0.5 * p_next

    if not converged_p or s < 0.0:
        p = p_formal

    denom21 = (r21 ** p) - 1.0
    denom32 = (r32 ** p) - 1.0
    phi_ext_21 = ((r21 ** p) * phi1 - phi2) / denom21
    e_ext_21_pct = abs((phi_ext_21 - phi1) / phi_ext_21) * 100.0 if abs(phi_ext_21) > 1e-15 else 0.0
    ea_32_pct = abs(eps32 / phi2) * 100.0 if abs(phi2) > 1e-15 else 0.0
    gci_fine_21_pct = (fs * ea_21_pct) / denom21
    gci_med_32_pct = (fs * ea_32_pct) / denom32
    asymp = (
        gci_med_32_pct / ((r21 ** p) * gci_fine_21_pct)
        if gci_fine_21_pct > 1e-12
        else 1.0
    )

    return {
        "h1_mm": round(h1, 4),
        "h2_mm": round(h2, 4),
        "h3_mm": round(h3, 4),
        "r21": round(r21, 4),
        "r32": round(r32, 4),
        "p_apparent": round(p, 4),
        "phi_ext_21": round(phi_ext_21, 6),
        "ea_21_pct": round(ea_21_pct, 4),
        "e_ext_21_pct": round(e_ext_21_pct, 4),
        "gci_fine_21_pct": round(gci_fine_21_pct, 4),
        "gci_med_32_pct": round(gci_med_32_pct, 4),
        "asymptotic_ratio": round(asymp, 4),
        "regime": regime,
    }


def _generate_c3d20r_mesh(
    spec: BeamSpec, nx: int, ny: int, nz: int
) -> tuple[dict[int, tuple[float, float, float]], list[tuple[int, ...]]]:
    """Generate a structured 20-node serendipity hexahedral mesh (C3D20R) in pure Python."""
    dx = spec.L_mm / (2 * nx)
    dy = spec.b_mm / (2 * ny)
    dz = spec.h_mm / (2 * nz)

    coord_to_id: dict[tuple[int, int, int], int] = {}
    nodes: dict[int, tuple[float, float, float]] = {}

    def get_node(ix: int, iy: int, iz: int) -> int:
        key = (ix, iy, iz)
        nid = coord_to_id.get(key)
        if nid is None:
            nid = len(nodes) + 1
            coord_to_id[key] = nid
            nodes[nid] = (
                ix * dx,
                -0.5 * spec.b_mm + iy * dy,
                -0.5 * spec.h_mm + iz * dz,
            )
        return nid

    elements: list[tuple[int, ...]] = []
    for ex in range(nx):
        x0, x1, x2 = 2 * ex, 2 * ex + 1, 2 * ex + 2
        for ey in range(ny):
            y0, y1, y2 = 2 * ey, 2 * ey + 1, 2 * ey + 2
            for ez in range(nz):
                z0, z1, z2 = 2 * ez, 2 * ez + 1, 2 * ez + 2
                conn = (
                    # Corners 1..8 (CalculiX C3D20R convention)
                    get_node(x0, y0, z0),
                    get_node(x2, y0, z0),
                    get_node(x2, y2, z0),
                    get_node(x0, y2, z0),
                    get_node(x0, y0, z2),
                    get_node(x2, y0, z2),
                    get_node(x2, y2, z2),
                    get_node(x0, y2, z2),
                    # Bottom mid-edges 9..12
                    get_node(x1, y0, z0),
                    get_node(x2, y1, z0),
                    get_node(x1, y2, z0),
                    get_node(x0, y1, z0),
                    # Top mid-edges 13..16
                    get_node(x1, y0, z2),
                    get_node(x2, y1, z2),
                    get_node(x1, y2, z2),
                    get_node(x0, y1, z2),
                    # Vertical mid-edges 17..20
                    get_node(x0, y0, z1),
                    get_node(x2, y0, z1),
                    get_node(x2, y2, z1),
                    get_node(x0, y2, z1),
                )
                elements.append(conn)
    return nodes, elements


def _generate_tet_mesh_gmsh(
    spec: BeamSpec, lc_mm: float, elem_type: str
) -> tuple[dict[int, tuple[float, float, float]], list[tuple[int, ...]]]:
    """Generate a C3D4 or C3D10 tetrahedral mesh using Gmsh OpenCASCADE."""
    gmsh_exe = _freecad_bin_dir() / "gmsh.exe"
    if not gmsh_exe.is_file():
        raise FileNotFoundError(f"Gmsh executable not found at {gmsh_exe}")

    order = 1 if elem_type == "C3D4" else 2
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        geo_path = tmp_dir / "beam.geo"
        inp_path = tmp_dir / "beam.inp"
        geo_text = f"""SetFactory("OpenCASCADE");
Box(1) = {{0, {-0.5 * spec.b_mm}, {-0.5 * spec.h_mm}, {spec.L_mm}, {spec.b_mm}, {spec.h_mm}}};
Mesh.CharacteristicLengthMin = {lc_mm};
Mesh.CharacteristicLengthMax = {lc_mm};
Mesh.ElementOrder = {order};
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
            raise RuntimeError(f"Gmsh failed ({elem_type}, lc={lc_mm}): {proc.stderr[-600:]}")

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
                elif up.startswith("*ELEMENT") and elem_type in up:
                    mode = "ELEM"
                else:
                    mode = None
                continue
            parts = [p.strip() for p in line.split(",") if p.strip()]
            if mode == "NODE" and len(parts) >= 4:
                nodes[int(parts[0])] = (float(parts[1]), float(parts[2]), float(parts[3]))
            elif mode == "ELEM" and len(parts) >= 5:
                elements.append(tuple(int(v) for v in parts[1:]))

        if not elements:
            raise RuntimeError(f"Gmsh produced 0 {elem_type} elements at lc={lc_mm}.")
        return nodes, elements


def _run_ccx_cantilever(
    spec: BeamSpec,
    elem_type: str,
    nodes: dict[int, tuple[float, float, float]],
    elements: list[tuple[int, ...]],
    mat: Material = AISI_A36,
) -> dict[str, float | int]:
    """Run CalculiX static analysis on a cantilever mesh and extract tip deflection & stress."""
    ccx_exe = _freecad_bin_dir() / "ccx.exe"
    if not ccx_exe.is_file():
        raise FileNotFoundError(f"CalculiX executable not found at {ccx_exe}")

    root_nodes = [nid for nid, (x, _, _) in nodes.items() if x <= 1e-4]
    tip_nodes = [nid for nid, (x, _, _) in nodes.items() if x >= spec.L_mm - 1e-4]
    if not root_nodes or not tip_nodes:
        raise RuntimeError("Failed to identify root or tip nodes for boundary conditions.")

    # Restrain UX, UZ on root plane; restrain UY only near y = 0 to avoid Poisson locking
    bc_lines = [f"{nid}, 1, 1, 0.0\n{nid}, 3, 3, 0.0" for nid in root_nodes]
    y_min_root = min(abs(nodes[nid][1]) for nid in root_nodes)
    y_lock_nodes = [nid for nid in root_nodes if abs(nodes[nid][1]) <= y_min_root + 1e-4]
    if len(y_lock_nodes) < 2:
        y_lock_nodes = sorted(root_nodes, key=lambda n: abs(nodes[n][1]))[:2]
    for nid in y_lock_nodes:
        bc_lines.append(f"{nid}, 2, 2, 0.0")

    fz_per_node = -spec.P_N / len(tip_nodes)
    cload_lines = [f"{nid}, 3, {fz_per_node:.8f}" for nid in tip_nodes]

    node_lines = [f"{nid}, {x:.8f}, {y:.8f}, {z:.8f}" for nid, (x, y, z) in nodes.items()]
    elem_lines: list[str] = []
    for eid, conn in enumerate(elements, start=1):
        if len(conn) > 15:
            first = f"{eid}, " + ", ".join(str(n) for n in conn[:15]) + ","
            second = ", ".join(str(n) for n in conn[15:])
            elem_lines.append(f"{first}\n{second}")
        else:
            elem_lines.append(f"{eid}, " + ", ".join(str(n) for n in conn))

    inp_text = (
        "*NODE\n"
        + "\n".join(node_lines)
        + f"\n*ELEMENT, TYPE={elem_type}, ELSET=EALL\n"
        + "\n".join(elem_lines)
        + f"\n*MATERIAL, NAME={mat.key}\n*ELASTIC\n{mat.E_MPa}, {mat.nu}\n"
        + f"*SOLID SECTION, ELSET=EALL, MATERIAL={mat.key}\n"
        + "*STEP\n*STATIC\n*BOUNDARY\n"
        + "\n".join(bc_lines)
        + "\n*CLOAD\n"
        + "\n".join(cload_lines)
        + "\n*NODE FILE\nU\n*EL FILE\nS\n*END STEP\n"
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
        if proc.returncode != 0 or not frd_path.is_file():
            raise RuntimeError(f"CalculiX failed ({elem_type}): {proc.stdout[-500:]} {proc.stderr[-500:]}")

        disp_z: dict[int, float] = {}
        sxx_map: dict[int, float] = {}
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
                    disp_z[nid] = vals[2]
                elif section == "STRESS" and len(vals) >= 1:
                    sxx_map[nid] = vals[0]

    w_tip_mm = abs(sum(disp_z[nid] for nid in tip_nodes) / len(tip_nodes))

    # Mid-span top-fiber bending stress (x ~ L/2, z ~ +h/2) -> projected root stress = 2 * sxx(L/2)
    mid_tol_x = max(0.08 * spec.L_mm, 8.0)
    mid_top_nodes = [
        nid
        for nid, (x, _, z) in nodes.items()
        if abs(x - 0.5 * spec.L_mm) <= mid_tol_x and z >= 0.5 * spec.h_mm - 1e-3 and nid in sxx_map
    ]
    if mid_top_nodes:
        # Weight toward exact x = L/2 by picking closest x slice
        best_dx = min(abs(nodes[n][0] - 0.5 * spec.L_mm) for n in mid_top_nodes)
        slice_nodes = [n for n in mid_top_nodes if abs(nodes[n][0] - 0.5 * spec.L_mm) <= best_dx + 1e-2]
        sxx_mid_top = sum(sxx_map[n] for n in slice_nodes) / len(slice_nodes)
        sigma_root_proj = 2.0 * sxx_mid_top
    else:
        sigma_root_proj = 0.0

    h_eff = (spec.volume_mm3 / len(elements)) ** (1.0 / 3.0)
    return {
        "nodes": len(nodes),
        "elements": len(elements),
        "dof_approx": 3 * len(nodes),
        "h_eff_mm": round(h_eff, 4),
        "w_tip_mm": round(w_tip_mm, 6),
        "sigma_root_proj_MPa": round(sigma_root_proj, 2),
    }


def run_ex01_suite(mat: Material = AISI_A36) -> dict:
    """Execute all 24 CalculiX runs (2 beams x 3 element types x 4 meshes) and Roache GCI."""
    beams_out: dict[str, dict] = {}
    for spec in (BEAM_1A, BEAM_1B):
        ana = analytical_cantilever(spec, mat)
        w_ref = ana["w_tim_mm"]
        elem_series: dict[str, dict] = {}
        for elem_type in ("C3D4", "C3D10", "C3D20R"):
            meshes: list[dict] = []
            for level_idx in range(4):
                if elem_type == "C3D20R":
                    nx, ny, nz = spec.hex_divs[level_idx]
                    nodes, elements = _generate_c3d20r_mesh(spec, nx, ny, nz)
                    lc_label = round(spec.b_mm / ny, 4)
                else:
                    lc_label = spec.tet_lc_mm[level_idx]
                    nodes, elements = _generate_tet_mesh_gmsh(spec, lc_label, elem_type)

                res = _run_ccx_cantilever(spec, elem_type, nodes, elements, mat)
                err_tim_pct = (res["w_tip_mm"] - w_ref) / w_ref * 100.0
                err_eb_pct = (res["w_tip_mm"] - ana["w_eb_mm"]) / ana["w_eb_mm"] * 100.0
                res["level"] = level_idx + 1
                res["lc_target_mm"] = lc_label
                res["err_vs_tim_pct"] = round(err_tim_pct, 3)
                res["err_vs_eb_pct"] = round(err_eb_pct, 3)
                meshes.append(res)

            gci = compute_roache_gci(
                [m["h_eff_mm"] for m in meshes],
                [m["w_tip_mm"] for m in meshes],
            )
            elem_series[elem_type] = {
                "meshes": meshes,
                "roache_gci": gci,
            }

        beams_out[spec.key] = {
            "spec": asdict(spec),
            "analytical": ana,
            "element_series": elem_series,
        }

    return {
        "benchmark": "ex01_mesh_convergence_gci",
        "material": asdict(mat),
        "solver": "CalculiX 2.23 + Gmsh 4.15.2 / Structured C3D20R",
        "beams": beams_out,
    }


def render_ex01_svg(metrics: dict, output_path: Path) -> Path:
    """Render a 2-panel CIELAB-compliant vector SVG comparing C3D4/C3D10/C3D20R convergence."""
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

    series_style = {
        "C3D4": {"color": c_red, "dash": "6,4", "marker": "triangle", "label": "C3D4 (4-node Tet, Linear)"},
        "C3D10": {"color": c_blue, "dash": "", "marker": "circle", "label": "C3D10 (10-node Tet, Quadratic)"},
        "C3D20R": {"color": c_teal, "dash": "10,3,2,3", "marker": "square", "label": "C3D20R (20-node Hex, Reduced)"},
    }

    def draw_marker(x: float, y: float, kind: str, color: str) -> str:
        if kind == "circle":
            return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.2" fill="{c_canvas}" stroke="{color}" stroke-width="2.0"/>'
        if kind == "square":
            return f'<rect x="{x-3.8:.1f}" y="{y-3.8:.1f}" width="7.6" height="7.6" rx="0" fill="{c_canvas}" stroke="{color}" stroke-width="2.0"/>'
        # triangle
        p1 = f"{x:.1f},{y-4.8:.1f}"
        p2 = f"{x-4.2:.1f},{y+3.6:.1f}"
        p3 = f"{x+4.2:.1f},{y+3.6:.1f}"
        return f'<polygon points="{p1} {p2} {p3}" fill="{c_canvas}" stroke="{color}" stroke-width="2.0"/>'

    def draw_panel(
        beam_key: str,
        px: int,
        py: int,
        pw: int,
        ph: int,
        y_min_val: float,
        y_max_val: float,
        title: str,
        y_ticks: list[float],
        show_eb_line: bool,
    ) -> list[str]:
        beam = metrics["beams"][beam_key]
        ana = beam["analytical"]
        w_tim = ana["w_tim_mm"]
        w_eb = ana["w_eb_mm"]

        plot_x0 = px + 66
        plot_x1 = px + pw - 24
        plot_y0 = py + 44
        plot_y1 = py + ph - 50

        x_min_h, x_max_h = 2.0, 21.5  # h_eff_mm plotted coarse->fine (left->right: 21.5 -> 2.0)

        def sx(h_val: float) -> float:
            frac = (x_max_h - h_val) / (x_max_h - x_min_h)
            return plot_x0 + max(0.0, min(1.0, frac)) * (plot_x1 - plot_x0)

        def sy(w_val: float) -> float:
            frac = (w_val - y_min_val) / (y_max_val - y_min_val)
            return plot_y1 - max(0.0, min(1.0, frac)) * (plot_y1 - plot_y0)

        out: list[str] = []
        out.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="0" fill="{c_canvas}" stroke="{c_slate}" stroke-width="1.2"/>')
        out.append(f'<rect x="{px}" y="{py}" width="{pw}" height="28" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>')
        out.append(f'<text x="{px + 12}" y="{py + 19}" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="700" fill="{c_slate}">{title}</text>')

        # Gridlines & Y ticks
        for yt in y_ticks:
            yy = sy(yt)
            out.append(f'<line x1="{plot_x0}" y1="{yy:.1f}" x2="{plot_x1}" y2="{yy:.1f}" stroke="{c_grid}" stroke-width="1.0"/>')
            out.append(f'<text x="{plot_x0 - 8}" y="{yy + 4:.1f}" text-anchor="end" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{yt:.2f}</text>')

        # X ticks (h_eff_mm)
        for xt in (20.0, 15.0, 10.0, 7.0, 5.0):
            xx = sx(xt)
            out.append(f'<line x1="{xx:.1f}" y1="{plot_y0}" x2="{xx:.1f}" y2="{plot_y1}" stroke="{c_grid}" stroke-width="1.0"/>')
            out.append(f'<text x="{xx:.1f}" y="{plot_y1 + 17}" text-anchor="middle" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{xt:.0f}</text>')

        # Axes box
        out.append(f'<rect x="{plot_x0}" y="{plot_y0}" width="{plot_x1 - plot_x0}" height="{plot_y1 - plot_y0}" rx="0" fill="none" stroke="{c_slate}" stroke-width="1.1"/>')
        out.append(f'<text x="{(plot_x0 + plot_x1)/2:.1f}" y="{plot_y1 + 36}" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">Effective Element Size h_eff (mm) — Coarse → Fine</text>')
        out.append(f'<text x="{px + 18}" y="{(plot_y0 + plot_y1)/2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 18} {(plot_y0 + plot_y1)/2:.1f})" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">Tip Deflection w (mm)</text>')

        # Analytical reference lines
        y_tim = sy(w_tim)
        out.append(f'<line x1="{plot_x0}" y1="{y_tim:.1f}" x2="{plot_x1}" y2="{y_tim:.1f}" stroke="{c_slate}" stroke-width="1.8" stroke-dasharray="3,3"/>')
        out.append(f'<text x="{plot_x0 + 6}" y="{y_tim - 6:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_slate}">Timoshenko w = {w_tim:.4f} mm</text>')

        if show_eb_line:
            y_eb = sy(w_eb)
            out.append(f'<line x1="{plot_x0}" y1="{y_eb:.1f}" x2="{plot_x1}" y2="{y_eb:.1f}" stroke="{c_muted}" stroke-width="1.5" stroke-dasharray="8,4"/>')
            out.append(f'<text x="{plot_x0 + 6}" y="{y_eb + 13:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="600" fill="{c_muted}">Euler-Bernoulli w = {w_eb:.4f} mm (+{ana["shear_pct_of_eb"]:.2f}% shear)</text>')

        # Element curves
        for elem_type in ("C3D4", "C3D10", "C3D20R"):
            st = series_style[elem_type]
            meshes = sorted(beam["element_series"][elem_type]["meshes"], key=lambda m: -m["h_eff_mm"])
            pts = [(sx(m["h_eff_mm"]), sy(m["w_tip_mm"])) for m in meshes]
            poly_pts = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
            dash_attr = f' stroke-dasharray="{st["dash"]}"' if st["dash"] else ""
            out.append(f'<polyline fill="none" stroke="{st["color"]}" stroke-width="{STROKES["vector"]}"{dash_attr} points="{poly_pts}"/>')
            for x, y in pts:
                out.append(draw_marker(x, y, st["marker"], st["color"]))

        # Callout for shear locking on C3D4
        c3d4_coarse = max(beam["element_series"]["C3D4"]["meshes"], key=lambda m: m["h_eff_mm"])
        cx4, cy4 = sx(c3d4_coarse["h_eff_mm"]), sy(c3d4_coarse["w_tip_mm"])
        out.append(f'<text x="{cx4 + 8:.1f}" y="{cy4 - 6:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_red}">Shear Locking ({c3d4_coarse["err_vs_tim_pct"]:+.1f}%)</text>')

        # Callout for C3D10 GCI
        c3d10_fine = min(beam["element_series"]["C3D10"]["meshes"], key=lambda m: m["h_eff_mm"])
        gci10 = beam["element_series"]["C3D10"]["roache_gci"]["gci_fine_21_pct"]
        cx10, cy10 = sx(c3d10_fine["h_eff_mm"]), sy(c3d10_fine["w_tip_mm"])
        out.append(f'<text x="{cx10 - 8:.1f}" y="{cy10 + 16:.1f}" text-anchor="end" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_blue}">C3D10: {c3d10_fine["err_vs_tim_pct"]:+.2f}% | GCI={gci10:.2f}%</text>')

        return out

    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w_svg}" height="{h_svg}" viewBox="0 0 {w_svg} {h_svg}">',
        f'<rect x="0" y="0" width="{w_svg}" height="{h_svg}" rx="0" fill="{c_canvas}"/>',
        f'<rect x="16" y="14" width="{w_svg - 32}" height="38" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>',
        f'<text x="28" y="38" font-family="Segoe UI, Arial, sans-serif" font-size="15" font-weight="700" fill="{c_slate}">Ex. 01 — 3D Cantilever Mesh Convergence, Shear Locking &amp; Roache GCI (AISI A36, CalculiX C3D4 / C3D10 / C3D20R)</text>',
    ]

    lines.extend(draw_panel("beam_1a", 16, 62, 566, 370, 0.0, 4.4, "Beam 1A: Slender Cantilever (L/h = 20, P = 500 N)", [0.0, 1.0, 2.0, 3.0, 4.0], False))
    lines.extend(draw_panel("beam_1b", 598, 62, 566, 370, 0.07, 0.16, "Beam 1B: Short/Deep Cantilever (L/h = 3, P = 5000 N)", [0.08, 0.10, 0.12, 0.14, 0.16], True))

    # Legend & ISO summary table strip
    lines.append(f'<rect x="16" y="444" width="{w_svg - 32}" height="130" rx="0" fill="{c_panel}" stroke="{c_slate}" stroke-width="1.2"/>')
    lx = 32
    for elem_type in ("C3D4", "C3D10", "C3D20R"):
        st = series_style[elem_type]
        dash_attr = f' stroke-dasharray="{st["dash"]}"' if st["dash"] else ""
        lines.append(f'<line x1="{lx}" y1="466" x2="{lx + 34}" y2="466" stroke="{st["color"]}" stroke-width="{STROKES["vector"]}"{dash_attr}/>')
        lines.append(draw_marker(lx + 17, 466, st["marker"], st["color"]))
        lines.append(f'<text x="{lx + 42}" y="470" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">{st["label"]}</text>')
        lx += 360

    # Summary table rows
    lines.append(f'<line x1="16" y1="484" x2="{w_svg - 16}" y2="484" stroke="{c_slate}" stroke-width="1.0"/>')
    headers = ["Beam / Analytical Ref.", "C3D4 Fine (Err %)", "C3D10 Fine (Err %)", "C3D10 GCI_fine", "C3D20R Fine (Err %)", "C3D20R GCI_fine"]
    col_x = [30, 315, 495, 680, 835, 1020]
    for cx, htxt in zip(col_x, headers):
        lines.append(f'<text x="{cx}" y="503" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="700" fill="{c_slate}">{htxt}</text>')

    for idx, bkey in enumerate(("beam_1a", "beam_1b")):
        ry = 527 + idx * 24
        b = metrics["beams"][bkey]
        ana = b["analytical"]
        f4 = min(b["element_series"]["C3D4"]["meshes"], key=lambda m: m["h_eff_mm"])
        f10 = min(b["element_series"]["C3D10"]["meshes"], key=lambda m: m["h_eff_mm"])
        f20 = min(b["element_series"]["C3D20R"]["meshes"], key=lambda m: m["h_eff_mm"])
        g10 = b["element_series"]["C3D10"]["roache_gci"]["gci_fine_21_pct"]
        g20 = b["element_series"]["C3D20R"]["roache_gci"]["gci_fine_21_pct"]
        row_vals = [
            f'{b["spec"]["label"]}: w_Tim = {ana["w_tim_mm"]:.4f} mm',
            f'{f4["w_tip_mm"]:.4f} mm ({f4["err_vs_tim_pct"]:+.2f}%)',
            f'{f10["w_tip_mm"]:.4f} mm ({f10["err_vs_tim_pct"]:+.2f}%)',
            f'{g10:.3f}%',
            f'{f20["w_tip_mm"]:.4f} mm ({f20["err_vs_tim_pct"]:+.2f}%)',
            f'{g20:.3f}%',
        ]
        for cx, val in zip(col_x, row_vals):
            lines.append(f'<text x="{cx}" y="{ry}" font-family="Consolas, monospace" font-size="11" fill="{c_slate}">{val}</text>')

    lines.append("</svg>")
    output_path.write_text("\n".join(lines), encoding="utf-8")
    return output_path


def save_ex01_outputs(metrics: dict, out_dir: Path) -> tuple[Path, Path]:
    """Persist Ex. 01 metrics JSON and CIELAB SVG figure."""
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "ex01_metrics.json"
    svg_path = out_dir / "ex01_mesh_convergence_gci.svg"
    json_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    render_ex01_svg(metrics, svg_path)
    return json_path, svg_path
