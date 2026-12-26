# Exercise 02 — 90° Elastic Singularity vs. Explicit Fillets & Nodal / Interior / P99 Audit

**Repository:** `CarlosHoyosV/fea-verification-and-mesh-benchmarks`  
**Material:** AISI A36 Structural Steel ($E = 200\text{ GPa}$, $\nu = 0.30$, $S_y = 250\text{ MPa}$)  
**Geometry:** Stepped Flat Plate in Axial Tension ($D = 100\text{ mm}$, $d = 50\text{ mm}$, $D/d = 2.0$, $t = 10\text{ mm}$, $\sigma_0 = 80.0\text{ MPa}$)  
**Solver Stack:** CalculiX `ccx` 2.23 · Gmsh 4.15.2 (`C3D10` quarter-symmetry, `*DSLOAD`)  
**References:** *Budynas & Nisbett / Shigley (2021 Cap. 3, Fig. A-15-5)* · *Pilkey & Pilkey, Peterson's Stress Concentration Factors (Chart 3.1)* · *Williams (1952)*

---

## 1. Benchmark Summary

This benchmark contrasts a non-physical sharp $90^\circ$ re-entrant corner ($r = 0\text{ mm}$) across 4 local mesh refinements against explicit circular fillets ($r/t \in \{0.25, 0.50, 1.00, 1.50\}$), auditing **Nodal Peak**, **Interior Gauss-Element Mean**, and **Volume-Weighted P99** stresses.

![Ex. 02 — 90° Elastic Singularity vs. Explicit Fillets & Nodal / Interior / P99 Audit](./outputs/ex02_singularity_fillet_audit.svg)

---

## 2. Study 2A: Sharp $90^\circ$ Re-entrant Corner ($r = 0\text{ mm}$)

| Local $h_{\text{corner}}$ (mm) | Elements (`C3D10`) | Nodal Peak $\sigma_{\text{vM}}$ (MPa) | Interior Elem Mean (MPa) | Volume P99 $\sigma_{\text{vM}}$ (MPa) |
| :---: | :---: | :---: | :---: | :---: |
| $4.0$ | $1,880$ | $187.03$ | $177.00$ | $83.47$ |
| $2.0$ | $2,263$ | $235.90$ | $217.36$ | $83.29$ |
| $1.0$ | $2,906$ | $288.45$ | $281.86$ | $83.59$ |
| $0.5$ | $4,214$ | **$374.20$** *(diverging)* | $352.33$ | **$83.35$** *(mesh-independent)* |

* **Fitted Power-Law Divergence:** $\sigma_{\text{vM}} \propto h^{-0.329}$ ($\sigma_1 \propto h^{-0.393}$, approaching Williams's 2D Mode-I theoretical exponent $1 - \lambda_I = 0.4555$).
* **Mesh-Independent P99:** Volume-weighted P99 remains invariant at $83.3\text{–}83.6\text{ MPa}$ across all 4 meshes while the nodal peak doubles from $187$ to $374\text{ MPa}$ (crossing $S_y = 250\text{ MPa}$ purely as a meshing artifact).

---

## 3. Study 2B: Explicit Fillets ($r/t \ge 0.25$) vs. Peterson Chart 3.1

| $r/t$ | $r$ (mm) | $r/d$ | Peterson $K_t$ | `C3D10` $K_t$ ($\sigma_{\text{vM}}/\sigma_0$) | Error vs. Peterson | `C3D10` $K_t$ ($\bar{\sigma}_1/\sigma_0$) | Error ($\bar{\sigma}_1$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.25$ | $2.5$ | $0.05$ | $3.1892$ | $3.1616$ | **$-0.86\%$** | $3.0966$ | **$-2.90\%$** |
| $0.50$ | $5.0$ | $0.10$ | $2.5164$ | $2.4695$ | **$-1.87\%$** | $2.4380$ | **$-3.12\%$** |
| $1.00$ | $10.0$ | $0.20$ | $1.9922$ | $1.9777$ | **$-0.73\%$** | $1.9540$ | **$-1.92\%$** |
| $1.50$ | $15.0$ | $0.30$ | $1.7650$ | $1.7515$ | **$-0.77\%$** | $1.7369$ | **$-1.59\%$** |

* **3D Triaxiality Note:** At $r/t = 0.25$ ($t/r = 4.0$), plane-strain constraint at the plate midplane ($z=0$) induces positive out-of-plane $\sigma_{zz}$, elevating midplane $\sigma_1$ above 2D photoelasticity while von Mises $\sigma_{\text{vM}}$ and through-thickness-averaged $\bar{\sigma}_1$ match Peterson Chart 3.1 within `< 3.2 %`.

---

## 4. Reproducibility

```powershell
# Re-generate all 8 CalculiX runs, JSON metrics, and CIELAB SVG (requires Gmsh & ccx)
python cases/02_singularity_fillet_audit/run_ex02.py

# Run deterministic unit tests (pure Python stdlib, CI-compatible)
python -m unittest discover -s tests -v
```

<details>
<summary>Resumen en Español (Singularidad Elástica 90° vs. Radios de Redondeo y Auditoría P99)</summary>

<br>

Este benchmark contrasta un vértice reentrante agudo de $90^\circ$ ($r=0\text{ mm}$) en 4 mallas refinadas frente a radios de redondeo explícitos ($r/t \in \{0.25, 0.50, 1.00, 1.50\}$) en una placa escalonada bajo tensión ($\sigma_0 = 80\text{ MPa}$). Demuestra que en $r=0$ el esfuerzo nodal pico diverge sin límite ($187 \to 374\text{ MPa}$) al refinar la malla mientras que el percentil volumétrico P99 permanece invariante ($\approx 83.4\text{ MPa}$), y que al modelar el radio explícito $r/t \ge 0.25$ los modelos 3D `C3D10` coinciden con las cartas de Peterson ($K_t$) dentro de `< 1.9 %` en von Mises y `< 3.2 %` en $\bar{\sigma}_1$.

</details>
