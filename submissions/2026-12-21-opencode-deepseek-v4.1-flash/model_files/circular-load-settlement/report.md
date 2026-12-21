# Surface settlement of a flexible circular load on an elastic half-space

## Software

In-house axisymmetric finite-element program (`axisymmetric_fem.py`) using
Python 3.11, NumPy 2.4.6 and SciPy 1.17.1.  Four-node bilinear (Q4)
isoparametric elements with 2×2 Gauss quadrature were used.  The analysis is
fully scripted and reproducible with `make_plots.py` (convergence runs, plots
and `results.json`).

## Model

- **Idealisation.** Axisymmetric (r, z) half-space, r ≥ 0, z ≥ 0 measured
  downward from the ground surface.  Axisymmetric ring integration (r dr dz)
  is used; the common 2π factor is omitted consistently from both stiffness
  and load integrals (it cancels), and displacements are obtained directly in
  metres.
- **Geometry and loading.** Flexible circular loaded area of radius a = 1 m
  on z = 0.  A uniform vertical pressure q = 100 kPa acts downwards on
  0 ≤ r ≤ 1 m (consistent nodal loads integrated on the loaded surface
  elements); the remainder of the surface is traction-free.  The model is
  truncated at r = R and z = D = R, with R varied from 250 to 2000 m in the
  convergence study.
- **Boundary conditions.** Axis of symmetry r = 0: u_r = 0, u_z free
  (roller).  Outer vertical boundary r = R: u_r = 0, u_z free (roller).
  Bottom boundary z = D: u_z = 0, u_r free (roller).  These rollers allow the
  far-field 1/r decay of the half-space solution while preventing rigid-body
  motion; the remaining truncation error is removed by the R-extrapolation
  below.
- **Initial state and stages.** Weightless medium (unit weight γ = 0), zero
  initial stress and zero initial displacement.  One static load stage:
  the full pressure q is applied in a single linear-elastic step.  There is no
  time stepping (static analysis).

## Constitutive model and parameters

Homogeneous, isotropic, linear elastic material:

- Young's modulus E = 20 000 kPa
- Poisson's ratio ν = 0.3
- Weightless (γ = 0)
- Lamé constants λ = Eν/[(1+ν)(1−2ν)] = 11 538.5 kPa and
  G = μ = E/[2(1+ν)] = 7 692.3 kPa

## Mesh and convergence

The structured Q4 mesh is uniform with spacing h = 1/80 m = 0.0125 m over the
near-field block 0 ≤ r ≤ 2 m, 0 ≤ z ≤ 2 m (with a node exactly at r = 1 m),
and is geometrically stretched beyond that to the far boundaries so that
large truncation distances can be reached economically.

**Domain-size convergence** (near-field h = 0.0125 m, 400 geometric elements
per direction from 2 m to R = D):

| R = D (m) | centre settlement (mm) | edge settlement (mm) |
|---:|---:|---:|
| 250  | 9.0743 | 5.7669 |
| 500  | 9.0873 | 5.7799 |
| 1000 | 9.0937 | 5.7863 |
| 2000 | 9.0969 | 5.7895 |

The remaining error decays linearly in 1/R, as expected for a fixed far
boundary in an infinite medium.  A least-squares linear fit against 1/R of the
three largest domains gives the infinite-domain limits
**9.1002 mm** (centre) and **5.7928 mm** (edge).  The fit is shown in
`convergence.png`.

Additional checks:

- *Far-field mesh grading* (R = D = 500 m): increasing the number of geometric
  elements per direction from 100 to 200, 300 and 400 changed the centre value
  from 9.0915 to 9.0933, 9.0936 and 9.0937 mm (and edge from 5.7842 to 5.7859,
  5.7862 and 5.7863 mm), i.e. the far mesh is converged to <0.002 %.
- *Near-field refinement* (R = D = 2000 m): refining from h = 1/80 m to
  h = 1/160 m changed the centre settlement from 9.09646 to 9.09618 mm
  (−0.003 %) and the edge value from 5.78908 to 5.78925 mm (+0.003 %).
- The load-edge traction discontinuity produces a weak stress singularity at
  r = a; the corresponding displacement convergence is slower, but the
  remaining discretisation error is below about 0.01 % (≈0.0005 mm).

## Results

| Quantity | Value (mm, positive downwards) |
|---|---:|
| `settlement_centre` (r = 0) | **9.1002** |
| `settlement_edge` (r = 1 m) | **5.7928** |

The computed surface settlement profile is plotted against the independent
Boussinesq elastic half-space solution in `settlement_profile.png`.  As a
plausibility check only (the reported numbers come from the FE model and its
truncation extrapolation, not from the analytical formula), Boussinesq's
solution for a flexible uniform circular load gives 2qa(1−ν²)/E = 9.1000 mm at
the centre and 4qa(1−ν²)/(πE) = 5.7932 mm at the edge.  The FE values agree
with this check to within 0.01 %, and the settlement decays smoothly with
radius, reaching about 45 % of the edge value at r = 4 m.  The edge settlement
is about 64 % of the centre settlement, which is the expected shape for a
flexible (non-rigid) circular loaded area where the pressure distribution is
uniform rather than stiffened.
