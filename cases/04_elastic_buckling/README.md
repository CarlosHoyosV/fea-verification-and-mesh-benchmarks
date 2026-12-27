# Exercise 04 — Linear Elastic Buckling (`*BUCKLE`): Euler Column & Open C-Channel

**Repository:** `CarlosHoyosV/fea-verification-and-mesh-benchmarks`  
**Material:** AISI A36 Structural Steel ($E = 200\text{ GPa}$, $\nu = 0.30$, $G = 76.923\text{ GPa}$)  
**Solver Stack:** CalculiX `ccx` 2.23 (`*BUCKLE`, `C3D10` + `*RIGID BODY` end diaphragms) · Gmsh 4.15.2  
**References:** *Strømmen (2020 Sec. 12.1, 12.4, 12.6)*

---

## 1. Benchmark Summary

This benchmark validates CalculiX `*BUCKLE` eigenvalue buckling on two structural members:
1. **Case 4A (Solid Square Euler Column):** $20 \times 20\text{ mm}$, $L = 1000\text{ mm}$ under Fixed–Free ($K = 2.0$) and Pinned–Pinned ($K = 1.0$) end conditions.
2. **Case 4B (Open Thin-Walled C-Channel):** $40 \times 20 \times 3\text{ mm}$, $L = 800\text{ mm}$ ($A = 222.0\text{ mm}^2$, $I_y = 8060.0\text{ mm}^4$, $I_x = 50986.0\text{ mm}^4$), contrasting weak-axis Euler buckling against 3D coupled **flexural–torsional** buckling.

![Ex. 04 — Linear Elastic Buckling: Euler Column & Open C-Channel](./outputs/ex04_elastic_buckling.svg)

---

## 2. Critical Buckling Load Results

| Case | Boundary / Mode | Analytical Ref. (kN) | CalculiX `*BUCKLE` (kN) | Error vs. Euler | Classification |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **4A** Euler Column | Fixed–Free ($K = 2.0$) | $6.5797$ | $6.5702$ | **$-0.145\%$** | Pass (`< 1.5%`) |
| **4A** Euler Column | Pinned–Pinned ($K = 1.0$) | $26.3189$ | $26.1626$ | **$-0.594\%$** | Pass (`< 1.5%`) |
| **4B** Open C-Channel | Mode 1 (Weak-Axis $I_y$) | $24.8591$ | $24.6704$ | **$-0.759\%$** | `weak_axis_flexural` |
| **4B** Open C-Channel | Mode 2 (2nd Harmonic $I_y$) | $99.436$ | $97.4480$ | $-2.00\%$ | `weak_axis_flexural` |
| **4B** Open C-Channel | Mode 3 (Coupled FT) | $94.91$ (Vlasov) vs. $157.25$ ($I_x$) | **$113.3338$** | **$-27.9\%$** vs. $I_x$ | `flexural_torsional` |

### Key Physical Takeaways
1. **Exact Euler Calibration:** Both `Fixed-Free` ($-0.145\%$) and `Pinned-Pinned` ($-0.594\%$) `*BUCKLE` eigenvalues match closed-form Euler theory within `< 0.6 %`.
2. **Open-Section Flexural–Torsional Drop:** Because a C-channel's shear center does not coincide with its centroid ($x_0 = -11.53\text{ mm}$), strong-axis bending couples with torsion (`twist_ratio = 0.742` in Mode 3), causing buckling at $113.33\text{ kN}$—well below the uncoupled strong-axis Euler prediction ($157.25\text{ kN}$).

---

## 3. Reproducibility

```powershell
# Re-generate CalculiX *BUCKLE metrics and CIELAB SVG (requires Gmsh & ccx)
python cases/04_elastic_buckling/run_ex04.py

# Run deterministic unit tests (pure Python stdlib, CI-compatible)
python -m unittest discover -s tests -v
```

<details>
<summary>Resumen en Español (Pandeo Elástico Lineal *BUCKLE: Columna Euler y Canal C)</summary>

<br>

Este benchmark valida el análisis de pandeo lineal `*BUCKLE` en CalculiX sobre una columna cuadrada de acero AISI A36 ($20\times 20\text{ mm}$, $L=1000\text{ mm}$) con errores de **$-0.145\%$** (empotrada–libre) y **$-0.594\%$** (articulada–articulada) frente a Euler, y sobre un canal abierto C ($40\times 20\times 3\text{ mm}$, $L=800\text{ mm}$) donde el Modo 1 coincide con Euler eje débil ($24.67\text{ kN}$, $-0.759\%$) y el Modo 3 evidencia pandeo **flexo-torsional acoplado** ($113.33\text{ kN}$, $27.9\%$ por debajo del límite Euler de eje fuerte $157.25\text{ kN}$).

</details>
