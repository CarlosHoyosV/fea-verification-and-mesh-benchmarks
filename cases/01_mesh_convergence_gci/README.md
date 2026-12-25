# Exercise 01 — 3D Cantilever Mesh Convergence, Shear Locking & Roache GCI

**Repository:** `CarlosHoyosV/fea-verification-and-mesh-benchmarks`  
**Material:** AISI A36 Structural Steel ($E = 200\text{ GPa}$, $\nu = 0.30$, $G = 76.923\text{ GPa}$, $\kappa = 5/6$)  
**Solver Stack:** CalculiX `ccx` 2.23 · Gmsh 4.15.2 (`C3D4`, `C3D10`) · Structured Serendipity (`C3D20R`)  
**References:** *Öchsner (2016 Cap. 3–4, 7; 2018 Sec. 2.2.2–2.2.3, 3.3.1–3.3.2)* · *Shames & Dym (2018 Sec. 4.5)* · *ASME V&V 20-2009 / Celik et al. (2008)*

---

## 1. Benchmark Summary

This benchmark compares 3D linear (`C3D4`), quadratic (`C3D10`), and reduced-integration serendipity (`C3D20R`) continuum elements across 4 mesh refinement levels (24 total CalculiX runs) on two cantilever geometries:

| Case | Dimensions ($L \times b \times h$) | Tip Load $P$ | Euler–Bernoulli $w_{\text{EB}}$ | Timoshenko $w_{\text{Tim}}$ | Shear Share | Root $\sigma_{\max}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Beam 1A** ($L/h = 20$) | $400 \times 20 \times 20\text{ mm}$ | $500\text{ N}$ | $4.0000\text{ mm}$ | $4.0078\text{ mm}$ | $+0.195\%$ | $150.00\text{ MPa}$ |
| **Beam 1B** ($L/h = 3$) | $120 \times 20 \times 40\text{ mm}$ | $5000\text{ N}$ | $0.1350\text{ mm}$ | $0.1467\text{ mm}$ | $+8.67\%$ | $112.50\text{ MPa}$ |

![Ex. 01 — 3D Cantilever Mesh Convergence, Shear Locking & Roache GCI](./outputs/ex01_mesh_convergence_gci.svg)

---

## 2. Finest-Mesh Accuracy & Roache GCI Results

| Beam | Element | Fine $h_{\text{eff}}$ (mm) | Tip Deflection $w$ (mm) | Error vs. Timoshenko | Roache $\text{GCI}_{\text{fine}}^{21}$ |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **1A** ($L/h=20$) | `C3D4` | $2.8117$ | $3.365268$ | **$-16.032\%$** *(shear locking)* | $8.6318\%$ |
| **1A** ($L/h=20$) | `C3D10` | $2.8117$ | $4.000966$ | **$-0.171\%$** *(pass $<1.5\%$)* | $0.0310\%$ |
| **1A** ($L/h=20$) | `C3D20R` | $5.0000$ | $4.001040$ | **$-0.169\%$** *(pass $<1.5\%$)* | $0.0275\%$ |
| **1B** ($L/h=3$) | `C3D4` | $2.8723$ | $0.139125$ | **$-5.164\%$** | $5.2554\%$ |
| **1B** ($L/h=3$) | `C3D10` | $2.8723$ | $0.145677$ | **$-0.697\%$** *(pass $<1.5\%$)* | $0.0292\%$ |
| **1B** ($L/h=3$) | `C3D20R` | $5.0000$ | $0.145772$ | **$-0.633\%$** *(pass $<1.5\%$)* | $0.0033\%$ |

### Key Physical Takeaways
1. **Linear Tetrahedra (`C3D4`) Fail in Bending:** Even at 7,198 elements on Beam 1A, `C3D4` under-predicts deflection by $-16.03\%$ (and $-51.87\%$ on the coarsest mesh) due to parasitic shear locking.
2. **Quadratic Tetrahedra (`C3D10`) Match `C3D20R`:** Both `C3D10` and `C3D20R` converge smoothly to within `< 0.7%` of Timoshenko theory on both slender and deep beams, with Roache $\text{GCI}_{\text{fine}} < 0.04\%$.
3. **3D Elasticity Captures Transverse Shear:** On the short beam ($L/h = 3$), 3D `C3D10` ($0.1457\text{ mm}$) converges to Timoshenko ($0.1467\text{ mm}$), not Euler–Bernoulli ($0.1350\text{ mm}$).

---

## 3. Reproducibility

```powershell
# Re-generate all 24 CalculiX runs, JSON metrics, and CIELAB SVG (requires Gmsh & ccx)
python cases/01_mesh_convergence_gci/run_ex01.py

# Run deterministic unit tests (pure Python stdlib, CI-compatible)
python -m unittest discover -s tests -v
```

<details>
<summary>Resumen en Español (Convergencia de Malla, Shear Locking y Roache GCI)</summary>

<br>

Este benchmark evalúa 24 corridas reales en CalculiX (`C3D4`, `C3D10` y `C3D20R` en 4 niveles de refinamiento) para dos vigas en voladizo de acero AISI A36: una esbelta ($L/h = 20$) y una corta/alta ($L/h = 3$). Demuestra que los tetraedros lineales `C3D4` sufren bloqueo por cortante (*shear locking*, error de $-51.9\%$ en malla gruesa y $-16.0\%$ aún en malla fina), mientras que los tetraedros cuadráticos `C3D10` convergen a $< 0.7\%$ de la teoría de Timoshenko con $\text{GCI}_{\text{fine}} \le 0.031\%$, capturando además el $+8.67\%$ de deformación por cortante en la viga corta.

</details>
