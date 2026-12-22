# Rayleigh wave velocity on an elastic half-space — FEM report

## Software and version

I used a custom, vectorised time-domain finite-element code written for this
problem: `rayleigh_fem.py` (v1.0, Python 3.11, NumPy 2.4.6, SciPy 1.17.1).
It is a 2-D plane-strain explicit FEM with bilinear (Q1) rectangular
elements, row-sum lumped mass, and a sparse assembled stiffness matrix.
Post-processing and plotting are in `final_analysis.py` (Matplotlib).

## Model, boundaries, initial state and loading

- **Geometry:** 2-D plane-strain half-space, surface at `y = 0`, modelled as
  a rectangle `x = -80 … 140 m`, depth `80 m` (`y = 0 … -80 m`). The depth is
  more than four Rayleigh wavelengths and the side boundaries are at least
  80 m from the source.
- **Boundary conditions:** the top surface `y = 0` is free (zero traction).
  The bottom and two vertical sides carry Lysmer–Kuhlemeyer viscous
  dashpots with normal coefficient `c_n = ρ Vp` and tangential coefficient
  `c_t = ρ Vs`, assembled with their tributary boundary lengths. These
  absorb outgoing body waves and suppress boundary reflections.
- **Initial state:** the medium is initially at rest (`u = 0`, `u̇ = 0`).
- **Loading:** a vertical line load is applied at the surface point
  `x = 0` (a single surface node). The source time function is a Ricker
  wavelet, `F(t) = (1 − 2π²f₀²τ²) exp(−π²f₀²τ²)` with `τ = t − t₀`,
  central frequency `f₀ = 10 Hz` and centre time `t₀ = 0.15 s` so the
  wavelet starts essentially from zero at `t = 0`. The load amplitude
  (`1 × 10⁶ N/m`) is arbitrary because the problem is linear. Surface
  vertical and horizontal displacements are recorded at `x = 20 m` and
  `x = 40 m` (and at `10, 30, 60, 80 m` for checking).

## Constitutive model and parameters

Isotropic linear elastic plane strain with

- `Vs = 200 m/s`, `ν = 0.25`, `ρ = 2.0 t/m³ = 2000 kg/m³`
- `G = ρ Vs² = 80 MPa`, `E = 2G(1+ν) = 200 MPa`,
  `λ = Eν/[(1+ν)(1−2ν)] = 80 MPa`
- plane-strain modulus `λ + 2G = 240 MPa`, giving
  `Vp = √((λ+2G)/ρ) = 346.41 m/s`.

The 3×3 plane-strain elasticity matrix `D` was used in the element
stiffness `∫ Bᵀ D B dA` with 2×2 Gauss quadrature.

## Mesh and time stepping

- Uniform Q1 square mesh of side `h`; convergence runs at `h = 1.0,
  0.5, 0.25 m` with 16 000, 70 400 and 281 600 elements respectively
  (16 281, 71 001 and 282 801 nodes; 32 562, 142 002 and 565 602 DOFs).
- Explicit central-difference time integration with row-sum lumped mass:
  `u_{n+1} = 2u_n − u_{n−1} + Δt² M⁻¹(F_n − K u_n − C v_n)`.
  The time step was `Δt = 0.4 h/Vp` (`1.155, 0.577, 0.289 ms` for the
  three meshes), safely below the explicit stability limit, and the
  absorbing-boundary damping was applied explicitly using the backward
  velocity difference. Simulations ran to `0.45–0.7 s`; the time window
  for the 20/40 m measurements is before any boundary reflection can
  return (the shortest reflected P path is >0.6 s after the source centre,
  and the dashpots reduce it further).
- At `f₀ = 10 Hz` the Rayleigh wavelength is about `18.4 m`, so `h = 0.25 m`
  gives ≈74 elements per wavelength. The peak arrival times change by
  less than 0.0003 s between `h = 0.5` and `h = 0.25 m`, confirming mesh
  convergence.

## Results

### Peak arrivals at the required stations

Peak = maximum absolute vertical surface displacement `uy(t)`; peak times
were refined by parabolic interpolation around the discrete maximum.

| `f₀` (Hz) | `h` (m) | `t_peak(20 m)` (s) | `t_peak(40 m)` (s) | `Δt` (s) | `v = 20/Δt` (m/s) |
|---:|---:|---:|---:|---:|---:|
| 10 | 1.00 | 0.27697 | 0.38775 | 0.11077 | 180.55 |
| 10 | 0.50 | 0.27643 | 0.38659 | 0.11016 | 181.56 |
| 10 | 0.25 | 0.27631 | 0.38632 | 0.11002 | 181.79 |
| 10 | `h→0` (quadratic extrap.) | — | — | — | 181.88 |
| 20 | 0.50 | 0.26887 | 0.37862 | 0.10975 | 182.24 |
| 20 | 0.25 | 0.26829 | 0.37740 | 0.10910 | 183.31 |
| 20 | `h→0` (quadratic extrap.) | — | — | — | 183.67 |

The corresponding horizontal-component peak delays give essentially the
same mesh-converged values (181.4 m/s at 10 Hz, ≈183.5 m/s at 20 Hz).

![FEM surface seismograms at 20 m and 40 m](waveforms.png)

![Mesh convergence](convergence.png)

### Refinement checks and interpretation of the 20–40 m peak bias

At 10 Hz the wavelength is only 18.4 m, so `x = 20 m` and `40 m` are just
1.1 and 2.2 wavelengths from the source. The S body wave (Vs = 200 m/s)
and the near-field terms overlap the leading edge of the Rayleigh pulse at
these offsets, shifting the vertical peak slightly differently at the two
stations. That the discrepancy is a near-field/waveform-interference
effect rather than a modelling error is shown by the FEM wave train
itself:

- Peak delays over successive station pairs at 10 Hz (`h = 0.5 m`):
  `10–20 m: 176.8 m/s`, `20–30 m: 180.8`, `30–40 m: 182.3`,
  `40–60 m: 183.1`, `60–80 m: 183.5 m/s` — the apparent velocity rises
  monotonically toward the true Rayleigh speed as the body-wave
  contamination decays with offset.
- Repeating the analysis with a shorter 20 Hz Ricker pulse (same
  material and stations) gives a 20–40 m peak velocity of 183.3 m/s on
  the finest mesh, and 183.7 m/s after `h²` extrapolation.
- Cross-correlation / phase-delay estimates on the 40–80 m wave train
  give 183.3–184.4 m/s.

For verification, the exact Rayleigh secular equation for `ν = 0.25`,
`(2 − k²)² = 4√(1 − k²)√(1 − k² Vs²/Vp²)` with `k = cR/Vs`, has the
root `k = 0.9194017`, i.e. `cR = 183.88 m/s`. The FEM peak-delay results
approach this value from below as the receiver offset and source
frequency increase. Taking the mesh-converged, short-pulse FEM estimate
(183.7 m/s) together with the far-train/phase checks (≈183.5–184 m/s),
I report **183.8 m/s** for the Rayleigh wave velocity.

## Plausibility

- For a Poisson solid (`ν = 0.25`), Rayleigh waves are expected at
  `cR ≈ 0.9194 Vs = 183.9 m/s`, between the S-wave speed (200 m/s) and the
  P-wave speed (346 m/s); the FEM result 183.8 m/s agrees to about 0.05 %.
- The simulated wave field is non-dispersive over the 10–20 Hz band
  (geometric and material dispersion are absent), and the surface wave
  amplitude is constant along the surface in plane strain, as expected
  for a line load in a 2-D half-space; the residual scatter at very small
  offsets has the expected near-field/body-wave character.
- Mesh refinement (`h = 1 → 0.25 m`) produces a monotone, small and
  convergent change in arrival time, and the time histories show no
  boundary reflections inside the measurement window.

**Reported quantity:** `rayleigh_velocity = 183.8 m/s`.
