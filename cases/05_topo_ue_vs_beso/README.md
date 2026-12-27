# Exercise 05 — Topology Optimization: Solid Base vs. BESO 2D vs. 3D $u_e$ CNC Filter

**Repository:** `CarlosHoyosV/fea-verification-and-mesh-benchmarks`  
**Material:** Aluminum 6061-T6 ($E = 69\text{ GPa}$, $\nu = 0.33$, $S_y = 276\text{ MPa}$, $\rho = 2700\text{ kg/m}^3$)  
**Solver Stack:** CalculiX `ccx` 2.23 (`*STATIC` + `*BUCKLE`, `C3D10`) · Gmsh 4.15.2 · 2D Q4 BESO  
**References:** *Bendsøe & Sigmund (2004)*; *Strømmen (2020)*

---

## 1. Benchmark Scope & Manufacturability Rules

This benchmark compares three structural configurations on two generic industrial Al 6061-T6 components:
1. **Case 5A — Half-Symmetry MBB Beam:** $240 \times 80 \times 10\text{ mm}$, $F_y = -2000\text{ N}$ on the top-left load pad ($x \in [2, 16]\text{ mm}$), symmetry $u_x = 0$ at $x = 0$, roller support at bottom-right.
2. **Case 5B — Generic Industrial Mounting Bracket:** $200 \times 100 \times 12\text{ mm}$, two fixed M10 wall-mount bores at $(20, 80)$ and $(20, 20)\text{ mm}$, and tip pin load $F_y = -3000\text{ N}$ at $(180, 50)\text{ mm}$.

All topology variants enforce:
- **Frozen Non-Design Collars ($\ge 2.5\,D$):** Rectangular pad/support collars ($20 \times 20\text{ mm}$) on the MBB beam and circular collars ($R = 12.5\text{ mm}$ around $D = 10\text{ mm}$ M10 bores) on the bracket.
- **Physical CNC Radius Filter ($r_{\min} = 4.0\text{ mm}$):** All 3D CNC pockets use explicit corner fillets $R \ge 4.5\text{ mm} > r_{\min}$ (compatible with $\varnothing 6.35\text{ mm}$ endmill tooling).
- **Acceptance Criteria:** `15–30 %` mass reduction, linear buckling factor $\lambda_1 > 2.0$ (`*BUCKLE`), and `0` negative `C3D10` Jacobians.

![Ex. 05 — Solid Base vs. BESO 2D vs. 3D ue CNC Topology Optimization](./outputs/ex05_topo_ue_vs_beso.svg)

---

## 2. Verification Results

| Case | Configuration | Mass Red. | $C / C_0$ | Max $\sigma_{vM}$ | Yield FoS | `*BUCKLE` $\lambda_1$ | Neg. Jacobians |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **5A** MBB Beam | (a) Solid Base (`C3D10`) | $0.0\,\%$ | $1.000$ | $89.83\text{ MPa}$ | $3.07$ | $59.26$ | **`0`** |
| **5A** MBB Beam | (b) BESO 2D (`Q4`, $r_{\min}=8\text{ mm}$) | **$25.0\,\%$** | $1.097$ | — | — | — | N/A |
| **5A** MBB Beam | (c) 3D $u_e$ CNC (`C3D10`, $R=6\text{ mm}$) | **$28.15\,\%$** | $1.767$ | $110.23\text{ MPa}$ | **$2.50$** | **$43.56$** | **`0`** |
| **5B** Bracket | (a) Solid Base (`C3D10`) | $0.0\,\%$ | $1.000$ | $55.72\text{ MPa}$ | $4.95$ | $84.71$ | **`0`** |
| **5B** Bracket | (b) BESO 2D (`Q4`, $r_{\min}=8\text{ mm}$) | **$25.0\,\%$** | $1.000$ | — | — | — | N/A |
| **5B** Bracket | (c) 3D $u_e$ CNC (`C3D10`, $R \ge 4.5\text{ mm}$) | **$20.55\,\%$** | $1.651$ | $67.50\text{ MPa}$ | **$4.09$** | **$58.18$** | **`0`** |

> **Elastic Strain Energy ($u_e$) Validation:** In both 3D CNC designs, the mean baseline $u_e$ in removed pocket zones is **$0.212\times$** (5A MBB) and **$0.425\times$** (5B Bracket) of the retained load-path $u_e$, confirming physics-guided material removal without checkerboarding or thin-wall singularities.

---

## 3. Reproducibility

```powershell
# Re-generate CalculiX *STATIC/*BUCKLE + BESO 2D metrics and CIELAB SVG
python cases/05_topo_ue_vs_beso/run_ex05.py

# Run deterministic unit tests (pure Python stdlib, CI-compatible)
python -m unittest discover -s tests -v
```

<details>
<summary>Resumen en Español (Optimización Topológica: Base vs. BESO 2D vs. Energía Elástica 3D ue CNC)</summary>

<br>

Este benchmark compara tres configuraciones en aluminio **Al 6061-T6** sobre una viga MBB de media luz ($240\times 80\times 10\text{ mm}$) y una ménsula industrial genérica ($200\times 100\times 12\text{ mm}$): (a) base sólida `C3D10`, (b) `BESO 2D` con filtro de sensibilidad ($-25\,\%$ de masa) y (c) remoción 3D guiada por densidad de energía elástica $u_e = \frac{1}{2}\boldsymbol{\sigma}:\boldsymbol{\varepsilon}$ con filtro CNC $r_{\min}=4.0\text{ mm}$ y collares congelados $\ge 2.5\,D$. Ambas geometrías 3D CNC cumplen la meta de reducción de masa (**$28.15\,\%$** y **$20.55\,\%$**), factor de pandeo `*BUCKLE` ($\lambda_1 = 43.56$ y $58.18 > 2.0$) y **0 jacobianos negativos**.

</details>
