# Upward seepage through a two-layer soil column

## Software
- **scikit-fem 12.0.2** (Python 3.11, NumPy/SciPy), using a custom 1D P1 finite-element script (`seepage_fem.py`).
- Analytical check computed independently from Darcy's law / continuity (not used to tune the model).

## Problem and model
A 1 m² vertical column is 5 m high, with a 3 m thick lower layer of silty clay
(k = 1×10⁻⁷ m/s, z = 0–3 m) overlain by a 2 m thick layer of sand
(k = 1×10⁻⁵ m/s, z = 3–5 m). Flow is steady, saturated, 1D vertical, and
upward because total head at the base is 5 m higher than at the top.

- **Governing equation:** ∇·(k ∇H) = 0 (Darcy flow, no sources/sinks).
- **Constitutive model:** linear Darcy law **q** = −k ∇H, with constant,
  isotropic hydraulic conductivity per layer (saturated, incompressible fluid
  and soil).
- **Geometry / mesh:** 1D line mesh from z = 0 to z = 5 m, with a node placed
  exactly at the layer interface z = 3 m; P1 (linear) elements, separate
  element groups for clay and sand.
- **Boundary conditions:** prescribed total head H = 5 m at the base (z = 0)
  and H = 0 m at the top (z = 5 m). Only the 5 m difference is physically
  meaningful; the datum is arbitrary. No-flow (zero flux) at the lateral
  boundaries, so the model is strictly 1D.
- **Initial state / stages:** not applicable — a single steady-state linear
  analysis.
- **Time stepping:** none (steady state).

## Mesh and convergence
Because k is piecewise constant and P1 elements are used on a mesh aligned
with the material interface, the exact solution is piecewise linear (constant
flux in each layer) and lies in the FE space. The discrete solution is
therefore exact to round-off for any mesh, which is confirmed by a mesh
refinement study (elements per layer, sand/clay):

| Elements sand | Elements clay | Specific discharge q (m/s) | Head at interface (m) | Head loss in sand (m) |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1.655629139073e-07 | 0.0331125827815 | 0.0331125827815 |
| 2 | 3 | 1.655629139073e-07 | 0.0331125827815 | 0.0331125827815 |
| 4 | 6 | 1.655629139073e-07 | 0.0331125827815 | 0.0331125827815 |
| 10 | 15 | 1.655629139073e-07 | 0.0331125827815 | 0.0331125827815 |
| 20 | 30 | 1.655629139073e-07 | 0.0331125827815 | 0.0331125827815 |
| 50 | 75 | 1.655629139073e-07 | 0.0331125827815 | 0.0331125827815 |

The reported values use the finest mesh (50 sand / 75 clay elements); all
meshes agree to ~14 significant digits, and element-wise fluxes are uniform
across the column (variation < 1×10⁻¹³ relative). The result also agrees with
the series-layer analytical solution q = ΔH / (L_sand/k_sand + L_clay/k_clay)
to machine precision (relative difference ~10⁻¹⁴).

## Results
| Quantity | Value | Unit |
|---|---:|---|
| Specific discharge (upward Darcy velocity) | **1.655629139×10⁻⁷** | m/s |
| Total head loss across the sand layer | **0.03311258278** | m |

Total head at the sand–clay interface (z = 3 m) is 0.03311 m, so the head
loss through the 2 m sand layer is 0.03311 − 0 = 0.03311 m; the remaining
4.96689 m of head is lost through the 3 m clay layer.

![Total head profile and specific discharge](head_profile.png)

## Discussion and plausibility
The clay has 100 times lower hydraulic conductivity than the sand, so it
controls the flow: its hydraulic resistance (L/k = 3×10⁷ s) is 150 times that
of the sand (2×10⁵ s). Consequently, almost all of the 5 m head difference is
dissipated in the clay (≈99.34 %), while the sand loses only ≈0.66 % of the
head (0.0331 m). The resulting upward Darcy velocity, 1.66×10⁻⁷ m/s
(≈14.3 mm/day), is small and typical of silty-clay-dominated seepage. The
hydraulic gradient in the clay is 4.9669/3 = 1.656. That is a high gradient,
so in practice the assumption of a rigid, linear-Darcy soil skeleton would
warrant checking against heave/boiling (critical gradient typically ≈1 for
loose silty soils), although such limit-state checks are outside the stated
steady seepage analysis. Flux is continuous across the interface as
required by mass conservation, and the head profile is linear within each
layer with a distinct slope change at z = 3 m, consistent with Darcy's law.
