# Undrained bearing capacity of a smooth strip footing with side surcharge

## Result

**Ultimate average bearing pressure under the footing: `q_ult = 174.25 kPa`**
(gross pressure; the net increment above the 20 kPa side surcharge is
`154.25 kPa`).

The value was obtained from two independent calculations carried out in this
workspace:

1. a P2 finite-element upper-bound limit analysis of the plane-strain
   boundary-value problem, with mesh refinement; and
2. a numerical integration of the plane-strain Tresca stress characteristics
   (slip-line method) for the smooth-footing Prandtl field.

Both are implemented in `output/upper_bound_p2.py` and
`output/prandtl_slip_line.py` (Python 3.11, NumPy 2.4.6, SciPy 1.17.1 with
HiGHS LP, Matplotlib 3.11.2).

## 1. Model and boundary conditions

The problem is a 2D plane-strain, small-strain, weightless half-space of
undrained saturated clay modelled as a rigid-perfectly plastic Tresca material
with undrained shear strength `c_u = 30 kPa`. The elastic constants
`E = 9000 kPa` and `nu = 0.49` apply before yielding.

* **Geometry:** half-domain by symmetry about the footing centreline,
  `0 <= x <= L = 6 m`, `-H <= y <= 0`, with `L = H = 6 m = 3B`. The smooth rigid
  strip footing of full width `B = 2 m` occupies `0 <= x <= 1 m` at `y = 0`.
  The free surface outside the footing is `x > 1 m, y = 0`.
* **Boundary conditions for the collapse (velocity) problem:** symmetry
  `u_x = 0` on `x = 0`; fixed zero velocity `u_x = u_y = 0` on `x = 6 m` and
  `y = -6 m`; the footing is pushed downward at prescribed velocity
  `u_y = -v_0 = -1` (arbitrary unit velocity) on `0 <= x <= 1, y = 0`, with
  `u_x` free (smooth base, zero tangential traction). The free surface
  `x > 1, y = 0` is traction-free except for the uniform downward surcharge
  `q = 20 kPa`.
* **Loading sequence:** the surcharge is applied first. A uniform surface
  surcharge of 20 kPa produces a stress difference of at most about 1 kPa in
  the far field (for `nu = 0.49` the lateral stress is about `0.96 q`), far
  below the yield stress difference `2 c_u = 60 kPa`, so this stage remains
  elastic and creates no plastic zone. The footing is then displaced
  downwards until collapse. For a rigid-perfectly plastic material the limit
  load is independent of the elastic constants and of the elastic pre-collapse
  path; `E` and `nu` affect only small pre-collapse settlements, not `q_ult`.
  The reported gross footing pressure includes the surcharge contribution
  (`+20 kPa`) at collapse.

## 2. Constitutive model and limit-analysis formulation

Plane-strain associated Tresca flow has the yield condition

`sqrt(((sigma_x - sigma_y)/2)^2 + tau_xy^2) = c_u`

and associated flow enforces plastic incompressibility, `d(exx) + d(eyy) = 0`.
The internal plastic dissipation per unit volume for a strain-rate field with
`eyy = -exx` is

`D = 2 c_u sqrt(exx^2 + exy^2)`, with `exy = (du_x/dy + du_y/dx)/2`.

For the upper-bound theorem, with unit downward footing velocity `v_0 = 1`, incompressibility and the velocity boundary conditions imply that the
upward volume flux across the free surface outside the footing is exactly
`v_0 * B/2 = 1` (verified numerically: `flux_up = 1.000000000`). Hence the
surcharge does negative external work of `q * 1` per unit thickness on the
half-domain, and the average footing pressure corresponding to any
kinematically admissible velocity field is

`p_ub = D_half / (v_0 * 1 m) + q = D_half + 20 kPa` (with `v_0 = 1`).

The upper-bound field uses continuous quadratic (P2, 6-node) triangular
velocity elements on a structured graded mesh: uniform spacing `h` in a
fine zone extending 1.8-2.0 m around the footing and the active mechanism, then geometric
stretching (factor 1.18) to the far boundaries. Incompressibility
`exx + eyy = 0` is enforced at three non-collinear points per triangle; since
the P2 divergence is linear, this makes it identically zero over each
triangle. The element dissipation norm is linearised by a 16-direction
circumscribed polygon in the LP (`scipy.optimize.linprog`, HiGHS interior
point). The reported upper bound is then evaluated using the **true Euclidean
norm** `2 c_u sqrt(exx^2 + exy^2)` and 7-point degree-5 Gauss quadrature on
the resulting admissible velocity field, so the polygon approximation does
not artificially lower or raise the bound. The maximum divergence over all
triangles was `~1e-10` (machine precision).

## 3. Mesh convergence and numerical results

| Mesh size `h` (m) | P2 nodes | Triangles | Upper bound `q_ult` (kPa) |
|---:|---:|---:|---:|
| 0.200 | 1369 | 648  | 182.52 |
| 0.125 | 3025 | 1458 | 179.91 |
| 0.100 | 4225 | 2048 | 178.97 |

All upper bounds approach the limit from above, as required. A polynomial
fit/extrapolation of these three mesh results to `h -> 0` gives
`174.8` kPa, consistent with the independent slip-line calculation
below. The convergence plot is saved as `output/convergence.png`.

## 4. Independent slip-line (method of characteristics) check

For weightless plane-strain Tresca material, writing compressive stresses in
terms of the mean pressure `p` and the orientation `theta` of the major
principal stress,

`sigma_x = p + c_u cos(2 theta)`, `sigma_y = p - c_u cos(2 theta)`,
`tau_xy = c_u sin(2 theta)`.

Substitution into the two equilibrium equations gives the characteristic
relation along the slip-line family used in the Prandtl fan,
`dp/dtheta = 2 c_u`. At the free surface just outside the smooth footing the
vertical surcharge is the minor principal stress and the horizontal stress is
at yield: `sigma_y = q = 20 kPa`, `sigma_x = q + 2 c_u = 80 kPa`,
`p_surface = q + c_u = 50 kPa`, `theta = 0`. Across the Prandtl fan the major
principal stress rotates by `pi/2` to vertical at the smooth base. Integrating
`dp/dtheta = 2 c_u` numerically with RK4 (20,000 steps) gives
`p_base = 144.24778 kPa`; at the smooth base the vertical contact stress is
the major principal stress, `q_ult = p_base + c_u = 174.24778 kPa`
(equivalently `q + (2 + pi) c_u`). The boundary stress states both satisfy
the Tresca yield condition with shear stress `30.000000 kPa`. The associated
Prandtl velocity field gives a matching upper bound, so this is the exact
limit load for the stated smooth, weightless footing.

## 5. Plausibility and discussion

* The net bearing factor is `(q_ult - q)/c_u = 154.2478/30 = 5.1416 = 2 + pi`,
  the classical exact smooth-footing Prandtl value for plane-strain
  undrained clay.
* The surcharge contributes `1.0 * q = 20 kPa` to the gross pressure, as
  expected for a weightless incompressible mechanism (`N_q = 1`, `N_gamma = 0`).
* Because the soil is weightless and rigid-perfectly plastic, `q_ult` is
  independent of footing width, elastic modulus and Poisson's ratio (provided
  the initial surcharge stage remains below yield, which it does).
* The finite-element upper bounds converge monotonically from above toward
  the slip-line value, and the finest mesh differs from it by only a few
  percent; the remaining difference is consistent with the piecewise-linear
  velocity discretisation near the singular footing edge and the coarse
  transition mesh outside the fine zone. Results are therefore considered
  converged and physically plausible for the stated idealisation.
