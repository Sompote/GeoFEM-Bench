# Circular tunnel in undrained Tresca clay — plastic zone and wall convergence

## Software

Custom axisymmetric elastoplastic finite-element program `tunnel_fem_quad.py`
(Python 3.11, NumPy 2.4.6, SciPy 1.17.1, Matplotlib 3.11.2). The same script
and the post-processing script `postprocess.py` are included in `output/`.

## Model

- **Geometry and kinematics:** deep circular tunnel of radius `a = 3 m` in an
  infinite soil mass; plane strain, axisymmetric (radial) small-strain model.
  Because the loading, geometry and initial stress are axisymmetric, the 2-D
  plane-strain problem reduces exactly to a radial 1-D finite-element model
  over `a <= r <= R`. A large outer radius `R = 300 m` (`100a`) is used after
  checking boundary sensitivity (see below).
- **Initial state and loading:** uniform isotropic total stress `p0 = 250 kPa`
  (compression positive), zero initial displacement and plastic strain. The
  internal support pressure is reduced from 250 kPa to the final 100 kPa in
  100 equal load increments; the radial traction at the outer boundary is
  held at the far-field value. Excavation is therefore modelled as a
  quasi-static pressure-reduction (convergence-confinement) process.
- **Constitutive model:** linear elastic–perfectly plastic Tresca with
  associated flow, small strains. Parameters: `cu = 60 kPa`, `G = 6000 kPa`,
  `nu = 0.49`, giving `E = 2G(1+nu) = 17 880 kPa`. Plane strain is enforced
  (`eps_z = 0`), so the out-of-plane stress follows from the plane-strain
  response; it remained strictly intermediate between `sigma_r` and
  `sigma_theta` at all 3600 Gauss points in the final state, validating the
  smooth-face Tresca return mapping. The return mapping is exact for this
  monotonic loading and uses the exact consistent tangent (a negligible
  `0.02 G` deviatoric regularisation is used only in the Newton tangent
  matrix; the residual is always evaluated with the exact Tresca law).
- **Discretisation and solution:** 3-node quadratic radial ring elements,
  3-point Gauss integration with axisymmetric weight `2 pi r dr`, mesh graded
  towards the tunnel wall. The final mesh has 1200 elements (2401 nodes,
  3600 Gauss points). Each load step is solved by full Newton iteration to a
  relative force residual below `1e-9` (final absolute residual norm
  `7.4e-6` on boundary forces of order `10^4`).

## Verification, mesh and load-step convergence

The calculations were checked against the closed-form small-strain Tresca
cavity solution, derived independently from radial equilibrium and
compatibility:

- plastic radius `Rp = a exp((p0 - cu - pi)/(2 cu)) = 6.3510 m`;
- stresses in the plastic zone
  `sigma_r = -p0 + cu - 2cu ln(r/Rp)`, `sigma_theta = sigma_r - 2cu`, and in
  the elastic zone `sigma_r = -p0 + cu (Rp/r)^2`,
  `sigma_theta = -p0 - cu (Rp/r)^2`;
- wall convergence from integrating the plane-strain volumetric strain
  (`nu = 0.49`) gives `67.82 mm`.

Quadratic-element FEM convergence (all with 100 load steps unless noted):

| case | n_elements | R (m) | load steps | Rp (m) | wall convergence (mm) |
|---|---:|---:|---:|---:|---:|
| coarse | 75 | 90 | 100 | 6.3225 | 68.163 |
| medium | 150 | 90 | 100 | 6.3369 | 68.163 |
| fine | 300 | 90 | 100 | 6.3592 | 68.164 |
| load-step check | 150 | 90 | 25 | 6.3369 | 68.163 |
| load-step check | 150 | 90 | 200 | 6.3369 | 68.163 |
| boundary check | 150 | 60 | 100 | 6.3661 | 68.602 |
| boundary check | 300 | 300 | 100 | 6.3086 | 67.849 |
| boundary check | 600 | 300 | 100 | 6.3477 | 67.851 |
| **final** | **1200** | **300** | **100** | **6.3510** | **67.851** |

Wall convergence is mesh-insensitive (changes by < 0.002 mm between 75 and 300
elements) and load-step-insensitive (identical for 25–200 steps). The slight
increase of wall displacement with smaller `R` follows the expected elastic
outer-boundary error of order `(Rp/R)^2`: at `R = 300 m` it is only
`0.030 mm`, and removing it gives `67.820 mm`, in excellent agreement with the
closed-form value `67.820 mm`. The plastic radius converges to `6.3510 m` as
the mesh is refined (`6.3086 -> 6.3477 -> 6.3510 m`), matching the closed-form
value `6.3510 m`. Final stress and displacement profiles are compared with the
closed-form solution in `profiles.png`; convergence is shown in
`convergence.png`.

## Results

| Quantity | FEM (final) | Closed-form check | Reported |
|---|---:|---:|---:|
| `plastic_radius` (m) | 6.3510 | 6.3510 | **6.351** |
| `wall_convergence` (mm) | 67.851 (67.820 after outer-boundary correction) | 67.820 | **67.82** |

## Discussion and plausibility

Yielding begins when the support pressure reaches `p0 - cu = 190 kPa`; the
final pressure of 100 kPa gives a plastic radius of `Rp/a = 2.117`, i.e. the
plastic zone extends about 3.35 m beyond the 3 m tunnel wall. At the wall the
final stresses are `sigma_r = 100 kPa` and `sigma_theta = 220 kPa`, so
`sigma_theta - sigma_r = 120 kPa = 2 cu`, exactly on the Tresca yield criterion,
and `sigma_z` remains intermediate. The computed 67.8 mm inward wall movement
is 2.26% of the tunnel radius, a modest small-strain value consistent with
`cu/G = 0.01`; the displacement decays approximately as `1/r` outside the
plastic zone (`u(Rp) = 31.8 mm`, half the wall value at twice the radius).
The FEM results agree with the independent closed-form solution to better than
0.05% for both quantities, and both are obtained directly from the stated
parameters without tuning.
