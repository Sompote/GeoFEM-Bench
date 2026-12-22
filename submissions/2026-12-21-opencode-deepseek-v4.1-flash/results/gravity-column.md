# Gravity-loaded soil column: settlement and horizontal stress

## Software
- Python 3.11.15 with NumPy 2.4.6, SciPy 1.17.1 and Matplotlib 3.11.2
- Custom 2D plane-strain finite element program (`output/gravity_column_fem.py`), using 4-node bilinear quadrilaterals, 2×2 Gauss integration, and a sparse direct solver (`scipy.sparse.linalg.spsolve`). No external soil-mechanics code or pre-computed reference values were used.

## Model

**Geometry and mesh.** The column is 20 m high and analysed as a 2D plane-strain strip of width 1 m (plane strain plus zero lateral displacement represents the laterally confined, one-dimensional conditions). The domain is 0 ≤ x ≤ 1 m, 0 ≤ y ≤ 20 m. A structured mesh of uniform Q1 quadrilaterals was used; six meshes were run for convergence checking, from 1×20 to 4×320 elements.

**Boundary conditions.** The base (y = 0) is rigid and smooth: vertical displacement is fixed (u_y = 0). Both vertical sides (x = 0 and x = 1 m) are smooth rigid walls: horizontal displacement is fixed (u_x = 0) while vertical sliding is free. The top surface is free. These conditions enforce the 1D condition ε_x = ε_y = 0 (in-plane; out-of-plane strain is zero in plane strain).

**Initial state and loading.** The column starts stress-free and undeformed. Gravity is applied in a single static load step as a downward body force of γ = 18 kN/m³ on all elements. The soil is dry, so all stresses are total (effective) stresses and no pore pressure or consolidation stage is involved. The analysis is linear elastic, so the single-step response is the same as a staged application; time stepping is not required (static, one load step).

**Constitutive model and parameters.** Isotropic linear elasticity in plane strain with E = 10,000 kPa and ν = 0.3. The plane-strain constitutive matrix uses Lamé parameters λ = Eν/[(1+ν)(1−2ν)] = 5,769.23 kPa and μ = E/[2(1+ν)] = 3,846.15 kPa. For zero lateral strain the constrained (oedometer) modulus is M = E(1−ν)/[(1+ν)(1−2ν)] = 13,461.54 kPa.

## Results

| Quantity | Value |
|---|---|
| Top settlement (downward) | **0.26743 m** |
| Horizontal stress at 10 m depth (compression positive) | **77.143 kPa** |

### Mesh convergence

| Mesh (nx × ny) | Top settlement (m) | σ_h at 10 m (kPa) |
|---|---|---|
| 1 × 20 | 0.267429 | 77.1429 |
| 1 × 40 | 0.267429 | 77.1429 |
| 1 × 80 | 0.267429 | 77.1429 |
| 2 × 160 | 0.267429 | 77.1429 |
| 4 × 160 | 0.267429 | 77.1429 |
| 4 × 320 | 0.267429 | 77.1429 |

The results are mesh-independent to the printed precision: the exact solution under these boundary conditions is piecewise quadratic in displacement and linear in stress, and Q1 elements reproduce the nodal displacements and element-centroid stresses exactly for this constant-body-force problem.

### Independent analytical check

Vertical equilibrium gives σ_v(z) = γ z (z = depth), so σ_v = 180 kPa at z = 10 m and 360 kPa at the base. With ε_h = 0 and ε_v = σ_v/M, integrating the vertical strain over the 20 m column gives

- s = ∫₀ᴴ γz/M dz = γH²/(2M) = 18 × 20²/(2 × 13,461.54) = **0.26743 m**
- Plane-strain elasticity with zero lateral strain gives σ_h = [ν/(1−ν)] σ_v = 0.428571 × 180 = **77.143 kPa** at 10 m depth.

These closed-form values agree exactly with the FE solution, confirming the implementation. Note that σ_h was computed from the gravity-loaded elastic response with ε_h = 0, not imposed through a K0 initial-stress procedure; the resulting ratio ν/(1−ν) is a consequence of the confined elastic response.

### Plots

`output/stress_displacement_profiles.png` shows the (exaggerated) deformed mesh, the vertical displacement profile versus the analytical parabola, and the vertical and horizontal stress profiles versus depth. The top settles 0.267 m (1.34% of the column height), which is small-strain-consistent; stresses increase linearly with depth, with zero stress at the free surface and 360 kPa vertical / 154 kPa horizontal at the rigid base.
