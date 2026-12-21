# Radial consolidation of a vertical drain unit cell with a smear zone

## Software

- **Finite-element solver:** `scikit-fem 12.0.2` with Python 3.11, NumPy 2.4.6 and
  SciPy 1.17.1 (sparse direct solve and dense generalised eigen-solution).
- **Scripts/model files:** `output/axisymmetric_coupled_consolidation.py`
  (main coupled axisymmetric model and plots), `output/radial_1d_verification.py`
  (independent 1-D radial coupled verification), `output/convergence.csv`.
- **Figures:** `output/consolidation_curves.png`, `output/pressure_profiles.png`.

## Model

### Geometry and discretisation

The problem is axisymmetric about the vertical drain centreline. The soil is
the annular unit cell

- drain radius `r_w = 0.025 m` (drain diameter 50 mm),
- smear-zone radius `r_s = 0.050 m` (smear diameter 100 mm),
- unit-cell radius `R = 0.500 m` (unit-cell diameter 1 m),
- clay thickness `H = 10 m`.

The domain is `r_w <= r <= R`, `0 <= z <= H`. Because the geometry, loading and
drainage conditions are independent of `z` and the top and bottom are
impermeable, the solution is `z`-invariant. The 2-D axisymmetric finite-element
mesh therefore uses one quadratic/linear element through the full 10 m height
(which represents the exact linear vertical displacement and constant pressure
in `z`) and is refined radially. The final mesh has **800 radial elements**
(240 in the 25 mm smear annulus and 560 graded in the undisturbed clay),
9 606 displacement DOFs and 1 602 pressure DOFs. Nodes are placed exactly at
`r_w`, `r_s` and `R`; the smallest radial element size in the smear zone is
about 0.10 mm.

Displacement uses vector Q2 (Taylor–Hood) elements and pore pressure Q1
elements. Integrals include the axisymmetric weight `r dr dz` (the common `2π`
factor cancels in all ratios).

### Boundary and initial conditions

Hydraulic:

- `p = 0` at the drain boundary `r = r_w` (free-draining drain, no well
  resistance);
- zero radial flux at the outer unit-cell boundary `r = R`;
- zero vertical flux (impermeable) at `z = 0` and `z = H` (natural boundary
  conditions).

Mechanical:

- rigid, smooth (frictionless) top plate: all top-surface vertical displacements
  are tied to one master vertical displacement and loaded by the total force
  corresponding to a uniform 50 kPa surcharge; radial displacement at the top
  is free;
- smooth fixed base: `u_z = 0` at `z = 0`, radial slip free;
- unit-cell symmetry: `u_r = 0` at `r = R`;
- traction-free drain boundary at `r = r_w` (zero radial normal and shear
  traction).

Loading and initial state: the 50 kPa uniform surcharge is applied at `t = 0`
under undrained conditions with incompressible constituents, so the initial
excess pore pressure is `u_0 = 50 kPa` throughout the clay and the initial
displacement is zero. The load is held constant. The final drained settlement
is `q H / M = 50 kPa × 10 m / 2000 kPa = 0.250 m` (250 mm). The reported degree
of consolidation is the settlement divided by final settlement, which for the
rigid plate equals `U(t) = 1 − mean(p(t))/u_0` (area average over the soil
annulus).

### Constitutive models and parameters

- Linear elastic soil skeleton, Poisson's ratio `ν = 0`, constrained modulus
  `M = 2000 kPa`. With `ν = 0`, Young's modulus `E = M = 2000 kPa`, Lamé
  `λ = 0` and shear modulus `G = E/2 = 1000 kPa`.
- Biot consolidation with incompressible constituents (`α = 1`, zero storage
  compressibility); the only storage is skeletal deformation.
- Darcy radial flow with horizontal permeability `k_h = 1.0 × 10⁻⁹ m/s` in the
  undisturbed clay and `k_s = k_h/3 = 3.333 × 10⁻¹⁰ m/s` in the smear zone
  (`r_w < r < r_s`). Isotropic permeability equal to `k_h` is assigned to the
  undisturbed zone; only radial flow is active because top and bottom are
  impermeable.
- Unit weight of water `γ_w = 9.81 kN/m³`. The reference coefficient of
  consolidation is
  `c_h = k_h M / γ_w = 2.03874 × 10⁻⁷ m²/s` (`0.017614 m²/day`).

## Solution method, time integration and convergence

The semi-discrete coupled Biot equations are

```
A u − Q p = f
Qᵀ du/dt + D p = 0
```

with elastic stiffness `A`, coupling `Q`, Darcy diffusion matrix `D`. Since the
load is constant, static condensation of the displacement gives
`S dp/dt + D p = 0` with `S = Qᵀ A⁻¹ Q`. This linear system is solved by its
generalised eigenmodes `D φ = λ S φ`; the pressure and average degree of
consolidation then follow as exact exponential sums in time. This is exact time
integration of the semi-discrete system (no time-step error), which is why a
time-step convergence study is not needed; a backward-Euler scheme would only
add numerical damping. The modal representation was checked against an
independent 1-D radial coupled finite-element model with 2 000 elements
(`output/radial_1d_verification.py`), including the small rigid-plate/lateral
strain correction; the two models agree to within `7 × 10⁻⁶` in `U`.

Radial mesh convergence of the full 2-D axisymmetric model:

| Radial elements | `U_5d` | `U_20d` | First rate `λ₁` (1/s) |
|---:|---:|---:|---:|
| 50  | 0.184098 | 0.541299 | 4.443558e-07 |
| 100 | 0.183472 | 0.540035 | 4.428248e-07 |
| 200 | 0.183307 | 0.539702 | 4.424215e-07 |
| 400 | 0.183265 | 0.539617 | 4.423191e-07 |
| 800 | 0.183255 | 0.539596 | 4.422934e-07 |

Successive increments between the 400- and 800-element meshes are below
`1 × 10⁻⁵` for `U_5d` and below `3 × 10⁻⁵` for `U_20d`, so the finest-mesh
result is converged.

## Results

| Time | Average degree of consolidation `U` | Mean excess pore pressure | Settlement |
|---:|---:|---:|---:|
| 5 days  | **0.18325** | 40.84 kPa | 45.81 mm |
| 20 days | **0.53960** | 23.02 kPa | 134.90 mm |

![Degree of consolidation versus time](consolidation_curves.png)

![Radial excess pore-pressure profiles](pressure_profiles.png)

The corresponding dimensionless time factors are
`T_h = c_h t / d_e² = 0.0881` at 5 days and `0.3523` at 20 days
(`d_e = 2R = 1 m`). The average excess pore pressure remains high (about
40.8 kPa of the initial 50 kPa) at 5 days because the low-permeability smear
zone controls the radial flow into the drain; by 20 days it has fallen to
23.0 kPa.

## Discussion and plausibility

The results are consistent with the stated physics and with the classical
Hansbo (1981) equal-strain approximation. With
`n = R/r_w = 20`, `s = r_s/r_w = 2`, `k_h/k_s = 3`, Hansbo's resistance factor
(neglecting well resistance) is
`μ = ln(n/s) + (k_h/k_s) ln(s) − 3/4 = 3.632`, and
`U ≈ 1 − exp(−8 T_h / μ)` gives 0.176 at 5 days and 0.540 at 20 days. The
single-exponential Hansbo form is a quasi-steady approximation and slightly
underestimates very early consolidation; an exact radial diffusion series for
the same piecewise permeability gives 0.1841 and 0.5413, and the fully coupled
axisymmetric Biot model (rigid smooth plate, traction-free drain) gives the
reported 0.1833 and 0.5396 — a small (about 0.3–0.4 %) mechanical-coupling
correction from lateral strains. The monotonic increase of `U` with time, the
magnitudes at both dates, the reduced rate caused by the threefold lower smear
permeability, and the final settlement of 250 mm are all physically
plausible.

## Main modelling choices (open items in the statement)

- One element through the 10 m thickness exploiting exact `z`-invariance;
  radial mesh graded strongly into the smear zone and near the drain.
- Smooth rigid top plate (uniform vertical displacement, total force equal to
  50 kPa × unit-cell area) as stated; smooth fixed base and `u_r = 0` at the
  outer symmetry boundary.
- Traction-free drain boundary and zero well resistance (`p = 0` along the
  drain); no-flow outer boundary (standard unit-cell symmetry).
- Linear elastic `ν = 0` (`E = M = 2000 kPa`) and incompressible-constituent
  Biot storage (zero additional compressibility).
