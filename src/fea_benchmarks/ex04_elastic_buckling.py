"""Exercise 04: Linear Elastic Buckling (*BUCKLE) — Euler Column & Open C-Channel.

Verifies CalculiX *BUCKLE 3D C3D10 eigenvalue buckling against:
  - 4A: Solid square column (20x20 mm, L = 1000 mm, AISI A36) in Fixed-Free
        (K = 2.0, Pcr = 6.580 kN) and Pinned-Pinned (K = 1.0, Pcr = 26.319 kN)
  - 4B: Open C-channel (40x20x3 mm, L = 800 mm, Pinned-Pinned) comparing weak-axis
        Euler (Pcr_y = 24.859 kN) and 3D coupled flexural-torsional buckling vs.
        Vlasov thin-walled theory and uncoupled strong-axis Euler (157.25 kN)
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

from .materials import AISI_A36, Material
from .palette import COLORS, DRAFTING, STROKES


def _freecad_bin_dir() -> Path:
    return Path(os.environ.get("FREECAD_BIN_DIR", r"C:\Program Files\FreeCAD 26.3\bin"))


@dataclass(frozen=True)
class Column4ASpec:
    """Solid square Euler column specification (mm)."""

    b_mm: float = 20.0
    h_mm: float = 20.0
    L_mm: float = 1000.0


@dataclass(frozen=True)
class Channel4BSpec:
    """Open thin-walled C-channel specification (mm)."""

    H_mm: float = 40.0
    B_mm: float = 20.0
    t_mm: float = 3.0
    L_mm: float = 800.0


COL_4A = Column4ASpec()
CHAN_4B = Channel4BSpec()


def analytical_euler_4a(
    spec: Column4ASpec = COL_4A, mat: Material = AISI_A36
) -> dict[str, dict[str, float] | float]:
    """Closed-form Euler buckling loads for Fixed-Free (K=2) and Pinned-Pinned (K=1)."""
    area = spec.b_mm * spec.h_mm
    inertia = (spec.b_mm * (spec.h_mm ** 3)) / 12.0
    pcr_ff = (math.pi ** 2) * mat.E_MPa * inertia / ((2.0 * spec.L_mm) ** 2) / 1000.0
    pcr_pp = (math.pi ** 2) * mat.E_MPa * inertia / ((1.0 * spec.L_mm) ** 2) / 1000.0
    return {
        "area_mm2": area,
        "I_mm4": round(inertia, 4),
        "fixed_free": {
            "K": 2.0,
            "Pcr_kN": round(pcr_ff, 4),
            "sigma_cr_MPa": round(pcr_ff * 1000.0 / area, 3),
        },
        "pinned_pinned": {
            "K": 1.0,
            "Pcr_kN": round(pcr_pp, 4),
            "sigma_cr_MPa": round(pcr_pp * 1000.0 / area, 3),
        },
    }


def analytical_channel_4b(
    spec: Channel4BSpec = CHAN_4B, mat: Material = AISI_A36
) -> dict[str, float]:
    """Exact cross-section properties, Euler loads, and Vlasov flexural-torsional Pcr."""
    a_web = spec.H_mm * spec.t_mm
    b_flange = spec.B_mm - spec.t_mm
    a_flange = b_flange * spec.t_mm
    area = a_web + 2.0 * a_flange

    xc_web = 0.5 * spec.t_mm
    xc_flange = spec.t_mm + 0.5 * b_flange
    xc = (a_web * xc_web + 2.0 * a_flange * xc_flange) / area
    yc = 0.5 * spec.H_mm

    iy_web = (spec.H_mm * (spec.t_mm ** 3)) / 12.0 + a_web * ((xc_web - xc) ** 2)
    iy_flange = 2.0 * (
        (spec.t_mm * (b_flange ** 3)) / 12.0 + a_flange * ((xc_flange - xc) ** 2)
    )
    iy = iy_web + iy_flange

    ix_web = (spec.t_mm * (spec.H_mm ** 3)) / 12.0
    ix_flange = 2.0 * (
        (b_flange * (spec.t_mm ** 3)) / 12.0
        + a_flange * ((0.5 * spec.H_mm - 0.5 * spec.t_mm) ** 2)
    )
    ix = ix_web + ix_flange

    pcr_y = (math.pi ** 2) * mat.E_MPa * iy / (spec.L_mm ** 2) / 1000.0
    pcr_x = (math.pi ** 2) * mat.E_MPa * ix / (spec.L_mm ** 2) / 1000.0

    # Vlasov thin-walled flexural-torsional theory (centerline dimensions)
    h_c = spec.H_mm - spec.t_mm
    b_c = spec.B_mm - 0.5 * spec.t_mm
    j_st_venant = (h_c + 2.0 * b_c) * (spec.t_mm ** 3) / 3.0
    e_sc = 3.0 * (b_c ** 2) / (6.0 * b_c + h_c)
    x0 = -((xc - 0.5 * spec.t_mm) + e_sc)
    r0_sq = (ix + iy) / area + (x0 ** 2)
    cw = (
        (spec.t_mm * (h_c ** 2) * (b_c ** 3) / 12.0)
        * (3.0 * b_c + 2.0 * h_c)
        / (6.0 * b_c + h_c)
    )

    def _coupled_ft(k_w: float) -> float:
        pcr_z = (
            (1.0 / r0_sq)
            * (mat.G_MPa * j_st_venant + ((math.pi ** 2) * mat.E_MPa * cw) / ((k_w * spec.L_mm) ** 2))
            / 1000.0
        )
        a_q = 1.0 - (x0 ** 2) / r0_sq
        b_q = -(pcr_x + pcr_z)
        c_q = pcr_x * pcr_z
        return (-b_q - math.sqrt(b_q * b_q - 4.0 * a_q * c_q)) / (2.0 * a_q)

    return {
        "area_mm2": round(area, 3),
        "xc_mm": round(xc, 4),
        "yc_mm": round(yc, 4),
        "Iy_mm4": round(iy, 2),
        "Ix_mm4": round(ix, 2),
        "Pcr_weak_y_kN": round(pcr_y, 4),
        "Pcr_strong_x_kN": round(pcr_x, 4),
        "Pcr_vlasov_ft_free_warp_kN": round(_coupled_ft(1.0), 3),
        "Pcr_vlasov_ft_fixed_warp_kN": round(_coupled_ft(0.5), 3),
    }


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
            timeout=120,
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


def _run_ccx_buckle(
    nodes: dict[int, tuple[float, float, float]],
    elements: list[tuple[int, ...]],
    L_mm: float,
    centroid_xy: tuple[float, float],
    bc_mode: str,
    n_modes: int,
    mat: Material = AISI_A36,
) -> tuple[list[float], list[dict[int, tuple[float, float, float]]]]:
    """Run CalculiX *BUCKLE with *RIGID BODY end diaphragms and 1.0 kN unit compression."""
    ccx_exe = _freecad_bin_dir() / "ccx.exe"
    if not ccx_exe.is_file():
        raise FileNotFoundError(f"CalculiX executable not found at {ccx_exe}")

    end0_nodes = [n for n, (_, _, z) in nodes.items() if z <= 1e-4]
    endl_nodes = [n for n, (_, _, z) in nodes.items() if z >= L_mm - 1e-4]
    if not end0_nodes or not endl_nodes:
        raise RuntimeError("Failed to locate end diaphragm nodes.")

    max_nid = max(nodes.keys())
    ref0, rot0 = max_nid + 1, max_nid + 2
    refl, rotl = max_nid + 3, max_nid + 4
    xc, yc = centroid_xy

    all_nodes = dict(nodes)
    all_nodes[ref0] = (xc, yc, 0.0)
    all_nodes[rot0] = (xc, yc, 0.0)
    all_nodes[refl] = (xc, yc, L_mm)
    all_nodes[rotl] = (xc, yc, L_mm)

    if bc_mode == "fixed_free":
        bc_lines = [
            f"{ref0}, 1, 3, 0.0",
            f"{rot0}, 1, 3, 0.0",
        ]
    elif bc_mode == "pinned_pinned":
        bc_lines = [
            f"{ref0}, 1, 3, 0.0",
            f"{rot0}, 3, 3, 0.0",
            f"{refl}, 1, 2, 0.0",
            f"{rotl}, 3, 3, 0.0",
        ]
    else:
        raise ValueError(f"Unknown bc_mode: {bc_mode!r}")

    def _wrap_nset(nids: list[int]) -> str:
        return "\n".join(
            ", ".join(str(n) for n in nids[i : i + 12])
            for i in range(0, len(nids), 12)
        )

    node_lines = [f"{nid}, {x:.8f}, {y:.8f}, {z:.8f}" for nid, (x, y, z) in all_nodes.items()]
    elem_lines = [
        f"{eid}, " + ", ".join(str(n) for n in conn)
        for eid, conn in enumerate(elements, start=1)
    ]

    inp_text = (
        "*NODE\n"
        + "\n".join(node_lines)
        + "\n*ELEMENT, TYPE=C3D10, ELSET=EALL\n"
        + "\n".join(elem_lines)
        + "\n*NSET, NSET=END0\n"
        + _wrap_nset(end0_nodes)
        + "\n*NSET, NSET=ENDL\n"
        + _wrap_nset(endl_nodes)
        + f"\n*RIGID BODY, NSET=END0, REF NODE={ref0}, ROT NODE={rot0}"
        + f"\n*RIGID BODY, NSET=ENDL, REF NODE={refl}, ROT NODE={rotl}"
        + f"\n*MATERIAL, NAME={mat.key}\n*ELASTIC\n{mat.E_MPa}, {mat.nu}\n"
        + f"*SOLID SECTION, ELSET=EALL, MATERIAL={mat.key}\n"
        + "*STEP\n*BUCKLE\n"
        + f"{n_modes}\n"
        + "*BOUNDARY\n"
        + "\n".join(bc_lines)
        + "\n*CLOAD\n"
        + f"{refl}, 3, -1000.0\n"
        + "*NODE FILE\nU\n*END STEP\n"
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
        dat_path = tmp_dir / "job.dat"
        frd_path = tmp_dir / "job.frd"
        if proc.returncode != 0 or not dat_path.is_file() or not frd_path.is_file():
            raise RuntimeError(f"CalculiX *BUCKLE failed ({bc_mode}): {proc.stdout[-500:]} {proc.stderr[-500:]}")

        # Parse buckling factors from .dat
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

        # Parse modal displacement shapes from .frd
        mode_shapes: list[dict[int, tuple[float, float, float]]] = []
        current_disp: dict[int, tuple[float, float, float]] | None = None
        for raw in frd_path.open("r", encoding="utf-8", errors="replace"):
            if raw.startswith(" -4  DISP"):
                current_disp = {}
                continue
            if raw.startswith(" -3") and current_disp is not None:
                mode_shapes.append(current_disp)
                current_disp = None
                continue
            if raw.startswith(" -1") and current_disp is not None:
                nid = int(raw[3:13].strip())
                vals: list[float] = []
                for idx in range(13, len(raw.rstrip("\r\n")), 12):
                    chunk = raw[idx : idx + 12].strip()
                    if chunk:
                        try:
                            vals.append(float(chunk))
                        except ValueError:
                            pass
                if len(vals) >= 3:
                    current_disp[nid] = (vals[0], vals[1], vals[2])

    if len(mode_shapes) > n_modes:
        mode_shapes = mode_shapes[-n_modes:]
    return eigenvalues, mode_shapes


def run_ex04_suite(mat: Material = AISI_A36) -> dict:
    """Execute 4A (Euler Fixed-Free & Pinned-Pinned) and 4B (Open C-Channel *BUCKLE)."""
    # --- 4A: Solid square Euler column ---
    ana_4a = analytical_euler_4a(COL_4A, mat)
    geo_4a = f"""SetFactory("OpenCASCADE");
Box(1) = {{-10.0, -10.0, 0.0, {COL_4A.b_mm}, {COL_4A.h_mm}, {COL_4A.L_mm}}};
Mesh.CharacteristicLengthMin = 10.0;
Mesh.CharacteristicLengthMax = 10.0;
Mesh.ElementOrder = 2;
Mesh.SecondOrderIncomplete = 1;
Mesh 3;
"""
    nodes_4a, elems_4a = _mesh_geo_c3d10(geo_4a)

    eigs_ff, _ = _run_ccx_buckle(
        nodes_4a, elems_4a, COL_4A.L_mm, (0.0, 0.0), "fixed_free", 4, mat
    )
    eigs_pp, _ = _run_ccx_buckle(
        nodes_4a, elems_4a, COL_4A.L_mm, (0.0, 0.0), "pinned_pinned", 4, mat
    )

    pcr_ff_ana = float(ana_4a["fixed_free"]["Pcr_kN"])  # type: ignore[index]
    pcr_pp_ana = float(ana_4a["pinned_pinned"]["Pcr_kN"])  # type: ignore[index]

    res_4a = {
        "nodes": len(nodes_4a),
        "elements": len(elems_4a),
        "analytical": ana_4a,
        "fixed_free": {
            "modes_kN": [round(v, 4) for v in eigs_ff],
            "mode1_kN": round(eigs_ff[0], 4),
            "err_mode1_pct": round((eigs_ff[0] - pcr_ff_ana) / pcr_ff_ana * 100.0, 3),
        },
        "pinned_pinned": {
            "modes_kN": [round(v, 4) for v in eigs_pp],
            "mode1_kN": round(eigs_pp[0], 4),
            "err_mode1_pct": round((eigs_pp[0] - pcr_pp_ana) / pcr_pp_ana * 100.0, 3),
        },
    }

    # --- 4B: Open C-channel (40 x 20 x 3 mm, L = 800 mm) ---
    ana_4b = analytical_channel_4b(CHAN_4B, mat)
    t = CHAN_4B.t_mm
    H = CHAN_4B.H_mm
    B = CHAN_4B.B_mm
    lc_4b = 5.0
    geo_4b = f"""SetFactory("OpenCASCADE");
Point(1) = {{0, 0, 0, {lc_4b}}};
Point(2) = {{{B}, 0, 0, {lc_4b}}};
Point(3) = {{{B}, {t}, 0, {lc_4b}}};
Point(4) = {{{t}, {t}, 0, {lc_4b}}};
Point(5) = {{{t}, {H - t}, 0, {lc_4b}}};
Point(6) = {{{B}, {H - t}, 0, {lc_4b}}};
Point(7) = {{{B}, {H}, 0, {lc_4b}}};
Point(8) = {{0, {H}, 0, {lc_4b}}};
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
Extrude {{0, 0, {CHAN_4B.L_mm}}} {{ Surface{{1}}; }}
Mesh.CharacteristicLengthMin = {lc_4b};
Mesh.CharacteristicLengthMax = {lc_4b};
Mesh.ElementOrder = 2;
Mesh.SecondOrderIncomplete = 1;
Mesh 3;
"""
    nodes_4b, elems_4b = _mesh_geo_c3d10(geo_4b)
    eigs_4b, shapes_4b = _run_ccx_buckle(
        nodes_4b,
        elems_4b,
        CHAN_4B.L_mm,
        (ana_4b["xc_mm"], ana_4b["yc_mm"]),
        "pinned_pinned",
        6,
        mat,
    )

    # Classify each mode using quarter-span + midspan (z in [180, 620]) to avoid zero-node at z=L/2
    sample_top = [
        n
        for n, (x, y, z) in nodes_4b.items()
        if abs(z - 0.5 * CHAN_4B.L_mm) <= 8.0 and y >= H - 1.0 and x <= t + 1.0
    ]
    sample_bot = [
        n
        for n, (x, y, z) in nodes_4b.items()
        if abs(z - 0.5 * CHAN_4B.L_mm) <= 8.0 and y <= 1.0 and x <= t + 1.0
    ]
    sample_all = [
        n for n, (_, _, z) in nodes_4b.items() if 180.0 <= z <= 620.0
    ]

    modes_4b: list[dict] = []
    for idx, (lam, shape) in enumerate(zip(eigs_4b, shapes_4b), start=1):
        max_ux = max(abs(shape[n][0]) for n in sample_all if n in shape)
        max_uy = max(abs(shape[n][1]) for n in sample_all if n in shape)
        ux_top = sum(shape[n][0] for n in sample_top if n in shape) / len(sample_top)
        ux_bot = sum(shape[n][0] for n in sample_bot if n in shape) / len(sample_bot)
        twist_ratio = abs(ux_top - ux_bot) / max(max_ux, max_uy, 1e-9)
        mode_class = (
            "flexural_torsional"
            if (twist_ratio > 0.20 or max_uy > 0.5 * max_ux)
            else "weak_axis_flexural"
        )
        modes_4b.append(
            {
                "mode": idx,
                "Pcr_kN": round(lam, 4),
                "midspan_ux_norm": round(max_ux, 4),
                "midspan_uy_norm": round(max_uy, 4),
                "twist_ratio": round(twist_ratio, 4),
                "classification": mode_class,
            }
        )

    ft_modes = [m for m in modes_4b if m["classification"] == "flexural_torsional"]
    first_ft_kN = ft_modes[0]["Pcr_kN"] if ft_modes else modes_4b[1]["Pcr_kN"]

    res_4b = {
        "nodes": len(nodes_4b),
        "elements": len(elems_4b),
        "analytical": ana_4b,
        "modes": modes_4b,
        "mode1_kN": round(eigs_4b[0], 4),
        "err_mode1_vs_euler_y_pct": round(
            (eigs_4b[0] - ana_4b["Pcr_weak_y_kN"]) / ana_4b["Pcr_weak_y_kN"] * 100.0, 3
        ),
        "first_flexural_torsional_kN": first_ft_kN,
    }

    return {
        "benchmark": "ex04_elastic_buckling",
        "material": asdict(mat),
        "solver": "CalculiX 2.23 *BUCKLE + Gmsh 4.15.2 (C3D10 + *RIGID BODY diaphragms)",
        "case_4a_euler_column": res_4a,
        "case_4b_open_c_channel": res_4b,
    }


def render_ex04_svg(metrics: dict, output_path: Path) -> Path:
    """Render a 2-panel CIELAB-compliant vector SVG for 4A Euler and 4B C-channel buckling."""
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
    r4a = metrics["case_4a_euler_column"]
    r4b = metrics["case_4b_open_c_channel"]
    a4a = r4a["analytical"]
    a4b = r4b["analytical"]

    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w_svg}" height="{h_svg}" viewBox="0 0 {w_svg} {h_svg}">',
        f'<rect x="0" y="0" width="{w_svg}" height="{h_svg}" rx="0" fill="{c_canvas}"/>',
        f'<rect x="16" y="14" width="{w_svg - 32}" height="38" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>',
        f'<text x="28" y="38" font-family="Segoe UI, Arial, sans-serif" font-size="15" font-weight="700" fill="{c_slate}">Ex. 04 — Linear Elastic Buckling (*BUCKLE): Euler Column (4A) &amp; Open C-Channel (4B)</text>',
    ]

    # --- Left Panel: 4A Euler Column (Fixed-Free & Pinned-Pinned) ---
    px, py, pw, ph = 16, 62, 566, 368
    p1x0, p1x1 = px + 68, px + pw - 24
    p1y0, p1y1 = py + 44, py + ph - 52
    lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="0" fill="{c_canvas}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="28" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<text x="{px + 12}" y="{py + 19}" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="700" fill="{c_slate}">Case 4A: 20×20 mm Euler Column (L = 1000 mm) — *BUCKLE vs. Theory</text>')

    def sy_4a(val_kn: float) -> float:
        frac = val_kn / 32.0
        return p1y1 - max(0.0, min(1.0, frac)) * (p1y1 - p1y0)

    for yt in (0.0, 8.0, 16.0, 24.0, 32.0):
        yy = sy_4a(yt)
        lines.append(f'<line x1="{p1x0}" y1="{yy:.1f}" x2="{p1x1}" y2="{yy:.1f}" stroke="{c_grid}" stroke-width="1.0"/>')
        lines.append(f'<text x="{p1x0 - 8}" y="{yy + 4:.1f}" text-anchor="end" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{yt:.0f}</text>')

    lines.append(f'<rect x="{p1x0}" y="{p1y0}" width="{p1x1 - p1x0}" height="{p1y1 - p1y0}" rx="0" fill="none" stroke="{c_slate}" stroke-width="1.1"/>')
    lines.append(f'<text x="{px + 18}" y="{(p1y0 + p1y1)/2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 18} {(p1y0 + p1y1)/2:.1f})" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">Critical Buckling Load P_cr (kN)</text>')

    groups_4a = [
        ("Fixed-Free (K = 2.0)", a4a["fixed_free"]["Pcr_kN"], r4a["fixed_free"]["mode1_kN"], r4a["fixed_free"]["err_mode1_pct"]),
        ("Pinned-Pinned (K = 1.0)", a4a["pinned_pinned"]["Pcr_kN"], r4a["pinned_pinned"]["mode1_kN"], r4a["pinned_pinned"]["err_mode1_pct"]),
    ]
    slot_4a = (p1x1 - p1x0) / 2.0
    for idx, (lbl, v_ana, v_fea, err) in enumerate(groups_4a):
        cx = p1x0 + (idx + 0.5) * slot_4a
        for off, val, col in ((-44, v_ana, c_slate), (4, v_fea, c_blue)):
            yy = sy_4a(val)
            lines.append(f'<rect x="{cx + off:.1f}" y="{yy:.1f}" width="40" height="{p1y1 - yy:.1f}" rx="0" fill="{col}" stroke="{c_slate}" stroke-width="1.0"/>')
            lines.append(f'<text x="{cx + off + 20:.1f}" y="{yy - 6:.1f}" text-anchor="middle" font-family="Consolas, monospace" font-size="10.5" font-weight="700" fill="{col}">{val:.3f}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{sy_4a(v_fea) - 22:.1f}" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_teal}">err {err:+.2f}%</text>')
        lines.append(f'<text x="{cx:.1f}" y="{p1y1 + 20}" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="700" fill="{c_slate}">{lbl}</text>')

    # --- Right Panel: 4B Open C-Channel Modal Spectrum ---
    px2, py2, pw2, ph2 = 598, 62, 566, 368
    p2x0, p2x1 = px2 + 72, px2 + pw2 - 24
    p2y0, p2y1 = py2 + 44, py2 + ph2 - 52
    lines.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" rx="0" fill="{c_canvas}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="28" rx="0" fill="{c_hdr}" stroke="{c_slate}" stroke-width="1.2"/>')
    lines.append(f'<text x="{px2 + 12}" y="{py2 + 19}" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="700" fill="{c_slate}">Case 4B: Open C-Channel (40×20×3, L = 800 mm) — Modal Spectrum</text>')

    def sy_4b(val_kn: float) -> float:
        frac = val_kn / 180.0
        return p2y1 - max(0.0, min(1.0, frac)) * (p2y1 - p2y0)

    for yt in (0.0, 40.0, 80.0, 120.0, 160.0):
        yy = sy_4b(yt)
        lines.append(f'<line x1="{p2x0}" y1="{yy:.1f}" x2="{p2x1}" y2="{yy:.1f}" stroke="{c_grid}" stroke-width="1.0"/>')
        lines.append(f'<text x="{p2x0 - 8}" y="{yy + 4:.1f}" text-anchor="end" font-family="Consolas, monospace" font-size="11" fill="{c_muted}">{yt:.0f}</text>')

    lines.append(f'<rect x="{p2x0}" y="{p2y0}" width="{p2x1 - p2x0}" height="{p2y1 - p2y0}" rx="0" fill="none" stroke="{c_slate}" stroke-width="1.1"/>')
    lines.append(f'<text x="{px2 + 18}" y="{(p2y0 + p2y1)/2:.1f}" text-anchor="middle" transform="rotate(-90 {px2 + 18} {(p2y0 + p2y1)/2:.1f})" font-family="Segoe UI, Arial, sans-serif" font-size="11.5" font-weight="600" fill="{c_slate}">Critical Buckling Load P_cr (kN)</text>')

    bars_4b = [
        ("Euler Weak Iy", a4b["Pcr_weak_y_kN"], c_slate),
        ("CCX Mode 1", r4b["mode1_kN"], c_blue),
        ("Vlasov FT", a4b["Pcr_vlasov_ft_free_warp_kN"], c_teal),
        ("CCX FT Mode", r4b["first_flexural_torsional_kN"], c_red),
        ("Euler Strong Ix", a4b["Pcr_strong_x_kN"], c_muted),
    ]
    slot_4b = (p2x1 - p2x0) / len(bars_4b)
    for idx, (lbl, val, col) in enumerate(bars_4b):
        bx = p2x0 + (idx + 0.5) * slot_4b - 22
        yy = sy_4b(val)
        lines.append(f'<rect x="{bx:.1f}" y="{yy:.1f}" width="44" height="{p2y1 - yy:.1f}" rx="0" fill="{col}" stroke="{c_slate}" stroke-width="1.0"/>')
        lines.append(f'<text x="{bx + 22:.1f}" y="{yy - 6:.1f}" text-anchor="middle" font-family="Consolas, monospace" font-size="10.5" font-weight="700" fill="{col}">{val:.2f}</text>')
        lines.append(f'<text x="{bx + 22:.1f}" y="{p2y1 + 18}" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="700" fill="{c_slate}">{lbl}</text>')

    # --- Legend & ISO Summary Table ---
    lines.append(f'<rect x="16" y="442" width="{w_svg - 32}" height="134" rx="0" fill="{c_panel}" stroke="{c_slate}" stroke-width="1.2"/>')
    for lx, col, txt in (
        (28, c_slate, "Analytical Euler Reference"),
        (240, c_blue, "CalculiX *BUCKLE (C3D10)"),
        (460, c_teal, "Vlasov Flexural-Torsional Theory"),
        (720, c_red, "3D Coupled Flexural-Torsional Mode"),
    ):
        lines.append(f'<rect x="{lx}" y="454" width="14" height="14" rx="0" fill="{col}" stroke="{c_slate}" stroke-width="1.0"/>')
        lines.append(f'<text x="{lx + 20}" y="465" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="600" fill="{c_slate}">{txt}</text>')

    lines.append(f'<line x1="16" y1="478" x2="{w_svg - 16}" y2="478" stroke="{c_slate}" stroke-width="1.0"/>')
    headers = ["Benchmark Case", "Analytical Ref. (kN)", "CalculiX *BUCKLE (kN)", "Error / Ratio", "Dominant Mode Physics"]
    col_x = [28, 300, 495, 695, 860]
    for cx, htxt in zip(col_x, headers):
        lines.append(f'<text x="{cx}" y="497" font-family="Segoe UI, Arial, sans-serif" font-size="11" font-weight="700" fill="{c_slate}">{htxt}</text>')

    rows = [
        ("4A Euler Fixed-Free (K=2.0)", f'{a4a["fixed_free"]["Pcr_kN"]:.4f}', f'{r4a["fixed_free"]["mode1_kN"]:.4f}', f'{r4a["fixed_free"]["err_mode1_pct"]:+.2f}%', "Quarter-cosine bending"),
        ("4A Euler Pinned-Pinned (K=1.0)", f'{a4a["pinned_pinned"]["Pcr_kN"]:.4f}', f'{r4a["pinned_pinned"]["mode1_kN"]:.4f}', f'{r4a["pinned_pinned"]["err_mode1_pct"]:+.2f}%', "Half-sine weak/strong bending"),
        ("4B Open C-Channel (40×20×3)", f'{a4b["Pcr_weak_y_kN"]:.4f} (Iy)', f'{r4b["mode1_kN"]:.4f} / FT={r4b["first_flexural_torsional_kN"]:.2f}', f'{r4b["err_mode1_vs_euler_y_pct"]:+.2f}% (M1)', "Weak-axis + coupled FT &lt; Ix Euler"),
    ]
    for idx, row in enumerate(rows):
        ry = 519 + idx * 21
        for cx, val in zip(col_x, row):
            lines.append(f'<text x="{cx}" y="{ry}" font-family="Consolas, monospace" font-size="11" fill="{c_slate}">{val}</text>')

    lines.append("</svg>")
    output_path.write_text("\n".join(lines), encoding="utf-8")
    return output_path


def save_ex04_outputs(metrics: dict, out_dir: Path) -> tuple[Path, Path]:
    """Persist Ex. 04 metrics JSON and CIELAB SVG figure."""
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "ex04_metrics.json"
    svg_path = out_dir / "ex04_elastic_buckling.svg"
    json_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    render_ex04_svg(metrics, svg_path)
    return json_path, svg_path
