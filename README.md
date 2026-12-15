# `fea-verification-and-mesh-benchmarks` — Deterministic FEA Verification & Mesh Benchmarks

[![CI — Benchmarks & CIELAB Audit](https://github.com/CarlosHoyosV/fea-verification-and-mesh-benchmarks/actions/workflows/ci.yml/badge.svg)](https://github.com/CarlosHoyosV/fea-verification-and-mesh-benchmarks/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-0F172A.svg)](LICENSE)

**Author:** Carlos Hoyos (`@CarlosHoyosV`)  
**Unit System:** SI / **NOM-008-SE-2021** ($\text{mm}$, $\text{N}$, $\text{kN}$, $\text{MPa}$, $\text{GPa}$, $\text{kg}$)  
**Engineering Stack:** Python 3.11 · FreeCAD 26.3 · Gmsh (`C3D4`, `C3D10`, `C3D20R`) · CalculiX (`ccx`) · CIELAB Vector SVG · WebGL2 (`/docs`)

---

## Overview

Deterministic Finite Element Analysis (FEA) verification suite anchoring CalculiX 3D continuum models (`C3D4`, `C3D10`, `C3D20R`) against closed-form analytical solutions, Roache Grid Convergence Index (GCI), Peterson stress-concentration charts ($K_t$), direct matrix stiffness (`[K]{d} = {F}`), linear elastic buckling (`*BUCKLE`), and manufacturable 3D topology optimization (`u_e` with CNC tool-radius filtering vs. BESO 2D).

---

## Verification Roadmap (5 Classical & Industrial Benchmarks)

| Benchmark | Title & Engineering Scope | Textbook Reference | Target Acceptance Criterion |
| :---: | :--- | :--- | :--- |
| **Ex. 01** | Mesh Convergence, *Shear Locking* & Roache GCI (`C3D4` vs. `C3D10` vs. `C3D20R` on $L/h=20$ and $L/h=3$ cantilevers) | *Öchsner (2016, 2018)*; *Shames & Dym (2018)* | `C3D10` deflection error `< 1.5 %` vs. Timoshenko; `C3D4` shear-locking documented |
| **Ex. 02** | $90^\circ$ Elastic Singularity vs. Explicit Fillets ($r/t \in \{0.25, 0.5, 1.0, 1.5\}$) & Nodal / Interior / P99 Audit | *Budynas & Nisbett / Shigley (2021)* (Peterson $K_t$) | `C3D10` vs. Peterson $K_t$ `< 5 %` for $r/t \ge 0.25$ + divergence curve at $r=0$ |
| **Ex. 03** | Hyperstatic Portal Frame: Direct Matrix Stiffness `[K]{d} = {F}` (6-DOF Euler–Bernoulli) vs. CalculiX 3D `C3D10` | *Öchsner (2018)*; *Strømmen (2020)* | Nodal displacements & reactions `< 2.0 %` |
| **Ex. 04** | Linear Elastic Buckling (`*BUCKLE`): Euler Column ($K=2.0$, $K=1.0$) & Open C-Channel Flexural-Torsional Modes | *Strømmen (2020)* | Euler $\lambda_1$ error `< 1.5 %` + 3D C-channel modal comparison |
| **Ex. 05** | Topology Optimization on MBB Beam & Generic Industrial Bracket: Solid Base vs. BESO 2D vs. 3D `u_e` with CNC Filter ($r_{\min} = 4.0\text{ mm}$) + `*BUCKLE` | *Bendsøe & Sigmund (2004)* | `15–30 %` mass reduction, $\lambda_1 > 2.0$, 0 negative Jacobians + WebGL2 `/docs` |

---

## Quick Local Execution

```powershell
# Run foundation & benchmark unit tests
python -m unittest discover -s tests -v
```

---

## Engineering Scope & Liability Disclaimer

The models, analytical scripts, Finite Element Analysis (FEA) benchmarks, CAD deliverables (`.FCStd`, `.STEP`, `.DXF`, `.STL`), and interactive visualizations in this repository are provided **strictly for educational, methodological demonstration, and technical portfolio purposes**.

* **Idealized Assumptions:** All analytical calculations and numerical simulations rely on idealized boundary conditions, isotropic linear-elastic or simplified contact/fatigue models, and nominal textbook/standard properties (ISO, ASME, AISC, ASTM, NOM).
* **No Professional Certification:** Nothing in this repository constitutes a certified structural calculation, fabrication sign-off, or Professional Engineer (PE) approval.
* **Real-World Deployment:** Any physical fabrication, load-bearing installation, or safety-critical application requires independent experimental/physical testing, verification of actual material certificates, welding/manufacturing tolerances, local building or industrial code compliance, and formal review and sign-off by a licensed engineer.
* **License & Warranty:** Provided under the **MIT License** on an **"AS IS"** basis, without warranty of any kind, express or implied.

---

<details>
<summary>Resumen en Español (Verificación FEA y Benchmarks de Malla)</summary>

<br>

Suite determinista de verificación por Elementos Finitos (FEA) en **Python + FreeCAD 26.3 + Gmsh + CalculiX (`ccx`)** que contrasta modelos 3D (`C3D4`, `C3D10`, `C3D20R`) frente a soluciones analíticas cerradas, índice GCI de Roache, factores de concentración de esfuerzos de Peterson ($K_t$), rigidez matricial directa (`[K]{d}={F}`), pandeo elástico (`*BUCKLE`) y optimización topológica manufacturable por densidad de energía elástica ($u_e$) con filtro CNC frente a BESO 2D.

**Aviso de Alcance y Responsabilidad Técnica:** Los modelos, scripts de cálculo, benchmarks FEA, entregables CAD y visualizaciones interactivas se publican estrictamente con fines educativos, de demostración metodológica y de portafolio bajo supuestos idealizados. No constituyen una memoria de cálculo certificada ni autorización de fabricación; cualquier uso real bajo carga requiere pruebas físicas independientes, verificación de materiales/tolerancias, cumplimiento normativo vigente y firma de un ingeniero responsable acreditado. Distribuido bajo Licencia MIT *"TAL CUAL"* (*AS IS*).

</details>
