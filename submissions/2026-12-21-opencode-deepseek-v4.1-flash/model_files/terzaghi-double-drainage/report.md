# One-dimensional consolidation of a clay layer drained at both faces

## Software

Custom Python 3.11 finite-element analysis of the coupled Biot/Terzaghi
consolidation equations, using NumPy 2.4.6 and SciPy 1.17.1. An independent
single-field diffusion solution assembled with scikit-fem 12.0.2 was used as a
cross-check. Script: `output/terzaghi_fem.py`; full convergence output:
`output/convergence.txt`; plot: `output/terzaghi_results.png`.

## Model and assumptions

- **Geometry:** horizontal clay layer, thickness `H = 8 m`, represented as a
  one-dimensional vertical column `0 <= x <= H` with unit cross-section.
  Mid-depth is `x = H/2 = 4 m`, and the drainage path for double drainage is
  `Hd = H/2 = 4 m`.
- **Boundary conditions:** free drainage at both the top and base, i.e.
  excess pore pressure `p = 0` at `x = 0` and `x = H` for `t > 0`. Rigid base
  (`u = 0` at `x = 0`). The top surface is loaded by a uniform pressure
  `q0 = 100 kPa` applied instantaneously at `t = 0` and held constant.
- **Initial state:** undrained instantaneous response at `t = 0+`:
  excess pore pressure `p = q0 = 100 kPa` throughout the layer and vertical
  displacement `u = 0` (zero volumetric strain because water and grains are
  incompressible). Self-weight is ignored.
- **Constitutive model:** linear elastic skeleton with `E = 3000 kPa` and
  Poisson's ratio `nu = 0`, so the constrained (oedometer) modulus is
  `M = E(1-nu)/((1+nu)(1-2nu)) = 3000 kPa`. The coefficient of volume
  compressibility is `mv = 1/M = 3.3333e-4 kPa^-1`. Water and soil grains are
  incompressible; Darcy flow with permeability `k = 2e-9 m/s` and unit weight
  of water `gamma_w = 9.81 kN/m3`. The coefficient of consolidation is
  `cv = k M / gamma_w = 6.1162e-7 m2/s`.
- **Loading stage:** single instantaneous load step at `t = 0`, followed by
  transient consolidation with both faces draining. One year is taken as
  365 days = 31,536,000 s; 0.25 year = 7,884,000 s.

## Finite-element formulation and discretization

The column was solved with a coupled displacement–excess-pore-pressure
(`u-p`) mixed finite-element formulation. Using dimensionless variables
`xi = x/H`, `U = u/(q0 H/M)`, `P = p/q0` and `tau = cv t / H^2`, the weak
equations for linear elements are

- equilibrium: `K U - G P = f`, with `f_top = -1`;
- fluid continuity: `G^T dU/dtau + H P = 0`.

Here `K` and `H` are the standard 1D stiffness matrices for `U` and `P`, and
`G_ij = integral(phi_i' psi_j) dxi` couples displacement gradient to pore
pressure. Boundary conditions are `U(0) = 0` and `P(0) = P(1) = 0`, and the
initial nodal state is `U = 0`, `P = 1` (undrained). Surface settlement is
`S = -(q0 H/M) U_top`, with ultimate drained settlement
`S_ult = q0 H/M = 0.266667 m`.

Two independent solution controls were checked:

1. **Mesh convergence.** Uniform meshes of 20 to 640 linear elements were run
   with the coupled semi-discrete system condensed to
   `C dP/dtau + H P = 0`, `C = G^T K^-1 G`, and integrated exactly in time
   through the generalized eigenproblem `(H, C)`:

   | Elements `ne` | `S(0.25 yr)` (m) | `S(1 yr)` (m) | `p_mid(0.25 yr)` (kPa) |
   |---:|---:|---:|---:|
   | 20 | 0.164623 | 0.255806 | 60.1792 |
   | 40 | 0.164066 | 0.255672 | 60.4022 |
   | 80 | 0.163927 | 0.255638 | 60.4577 |
   | 160 | 0.163892 | 0.255630 | 60.4715 |
   | 320 | 0.163883 | 0.255627 | 60.4750 |
   | 640 | 0.163881 | 0.255627 | 60.4759 |

   The finest two meshes agree to within about `2e-6 m` in settlement and
   `0.001 kPa` in pore pressure; `ne = 640` was adopted.

2. **Time-step convergence.** Backward Euler on the condensed coupled system
   at `ne = 160` with `N = 100, 500, 1000, 2000, 4000` uniform steps gives
   `S(0.25 yr) = 0.163601, 0.163834, 0.163863, 0.163877, 0.163884 m` and
   `p_mid(0.25 yr) = 60.626, 60.503, 60.487, 60.479, 60.475 kPa`,
   converging monotonically toward the exact-in-time modal result. The
   adopted modal time integration removes time-step error altogether.

An independent scikit-fem linear diffusion model on 640 elements gave
`S(0.25 yr) = 0.163881 m`, `S(1 yr) = 0.255627 m`, and
`p_mid(0.25 yr) = 60.4759 kPa`, identical to the coupled `u-p` result. The
exact Terzaghi double-drainage series (evaluated for verification only) gives
`0.163880 m`, `0.255627 m`, and `60.4761 kPa`, confirming the numerical
analysis.

## Results

| Quantity | Value | Unit |
|---|---:|---|
| `settlement_0p25yr` | 0.163881 | m |
| `settlement_1yr` | 0.255627 | m |
| `excess_pore_pressure_mid_0p25yr` | 60.4759 | kPa |

At 0.25 year the time factor based on the drainage path is
`Tv = cv t / Hd^2 = 0.3014`, giving an average degree of consolidation
`U = S/S_ult = 61.4%`. At 1 year, `Tv = 1.2055` and `U = 95.9%`, so the
settlement is close to the ultimate drained value of `0.2667 m`. The
mid-depth excess pore pressure at 0.25 year remains high (`60.5 kPa`, 60% of
the applied load) because the two drainage fronts have not yet fully reached
the centre of the 8 m layer, even though the layer-average excess pressure
has already dissipated substantially. The isochrones and settlement history
are shown in `output/terzaghi_results.png`; all values are consistent with
classical Terzaghi one-dimensional consolidation theory.
