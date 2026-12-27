# Exercise 03 — Hyperstatic Portal Frame: Direct Matrix Stiffness `[K]{d}={F}` vs. CalculiX 3D `C3D10`

**Repository:** `CarlosHoyosV/fea-verification-and-mesh-benchmarks`  
**Material:** AISI A36 Structural Steel ($E = 200\text{ GPa}$, $\nu = 0.30$, $G = 76.923\text{ GPa}$, $\kappa = 5/6$)  
**Geometry & Loads:** Fixed-base portal frame ($H = 1200\text{ mm}$, $L = 1800\text{ mm}$, $40 \times 40\text{ mm}$ solid section), $F_x = +4.0\text{ kN}$ lateral at top-left joint + $F_y = -10.0\text{ kN}$ vertical at midspan  
**Solver Stack:** Pure-Python 6-DOF Planar Frame Matrix Solver vs. CalculiX `ccx` 2.23 (`C3D10`, 9,157 elements) + Gmsh 4.15.2  
**References:** *Öchsner (2018 Sec. 3.3.3)* · *Strømmen (2020 Sec. 6.4–6.5)*

---

## 1. Benchmark Summary

This benchmark verifies a 3-times-statically-indeterminate (hyperstatic) industrial portal frame by solving the exact global stiffness system $[K]\{d\}=\{F\}$ in Python (6-DOF Euler–Bernoulli & Timoshenko beam elements) and contrasting nodal deflections and support reactions against a half-symmetry 3D continuum `C3D10` model in CalculiX.

![Ex. 03 — Hyperstatic Portal Frame: Direct Matrix Stiffness vs. CalculiX 3D](./outputs/ex03_frame_stiffness_vs_fea.svg)

---

## 2. Direct Stiffness vs. CalculiX 3D `C3D10` Comparison

| Quantity | 1D Matrix `[K]{d}={F}` | CalculiX 3D `C3D10` | Relative Difference | Acceptance (`< 2.0 %`) |
| :--- | :---: | :---: | :---: | :---: |
| Top-Left Sway $u_{x,2}$ (mm) | $10.8137$ | $10.7445$ | **$-0.640\%$** | Pass |
| Midspan Sway $u_{x,3}$ (mm) | $10.8021$ | $10.7109$ | **$-0.844\%$** | Pass |
| Midspan Sag $u_{y,3}$ (mm) | $-12.4821$ | $-12.3587$ | **$+0.988\%$** | Pass |
| Top-Right Sway $u_{x,4}$ (mm) | $10.7906$ | $10.6572$ | **$-1.236\%$** | Pass |
| Left Vertical Reaction $R_{y,1}$ (N) | $3,933.5$ | $3,921.6$ | **$-0.302\%$** | Pass |
| Right Vertical Reaction $R_{y,5}$ (N) | $6,066.5$ | $6,078.4$ | **$+0.196\%$** | Pass |
| Right Horizontal Reaction $R_{x,5}$ (N) | $-4,107.9$ | $-4,134.8$ | **$-0.654\%$** | Pass |
| Right Base Moment $M_{z,5}$ (N·m) | $2,282.6$ | $2,288.3$ | **$+0.248\%$** | Pass |

* **Global Equilibrium Check:** CalculiX reaction residuals $\sum F_x = 0.0016\text{ N}$ and $\sum F_y = -0.0001\text{ N}$.
* **Physical Interpretation:** The 3D continuum `C3D10` model is slightly stiffer ($\approx 0.6\%\text{–}1.2\%$) than the 1D centerline frame because the physical $40 \times 40\text{ mm}$ corner gusset overlaps at joints $N_2$ and $N_4$ reduce the effective clear flexural length.

---

## 3. Reproducibility

```powershell
# Re-generate 1D matrix + CalculiX 3D C3D10 metrics and CIELAB SVG (requires Gmsh & ccx)
python cases/03_frame_stiffness_vs_fea/run_ex03.py

# Run deterministic unit tests (pure Python stdlib, CI-compatible)
python -m unittest discover -s tests -v
```

<details>
<summary>Resumen en Español (Pórtico Hiperestático: Matriz de Rigidez Directa vs. CalculiX 3D)</summary>

<br>

Este benchmark resuelve un pórtico industrial hiperestático empotrado ($H = 1200\text{ mm}$, $L = 1800\text{ mm}$, sección $40\times 40\text{ mm}$ de acero AISI A36) bajo carga lateral ($F_x = 4\text{ kN}$) y vertical ($F_y = -10\text{ kN}$) mediante dos vías independientes: el sistema matricial $[K]\{d\}=\{F\}$ en Python y un modelo sólido 3D `C3D10` en CalculiX. Los desplazamientos y reacciones dominantes coinciden dentro de `0.20 % – 1.24 %` (`< 2.0 %`), verificando el equilibrio global ($\sum F_x = 0.0016\text{ N}$).

</details>
