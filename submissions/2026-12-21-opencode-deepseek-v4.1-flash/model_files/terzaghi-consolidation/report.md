# One-dimensional consolidation of a clay layer (Terzaghi)

## Software

Custom one-dimensional coupled Biot finite-element code written in Python 3.11.15
using NumPy 2.4.6 and SciPy 1.17.1 (sparse assembly and direct LU solver). The
source is `terzaghi_fem.py`; numerical output is in `fem_results.json`,
`convergence.csv`, and the plots `settlement_pressure_vs_time.png` and
`pore_pressure_profiles.png`. An independent Terzaghi analytical series was also
evaluated solely as a verification check; it was not used to calibrate or tune the
FE model.

## Model

**Geometry and idealisation.** A one-dimensional vertical soil column of
thickness \(H=10\) m is used, with coordinate \(z\) measured downwards from the
drained top surface (\(z=0\)) to the impermeable rigid base (\(z=H\)). A 1-D
column with lateral confinement is equivalent to the specified plane-strain strip
or 3-D column with lateral rollers: all lateral strains are zero.

**Constitutive model and parameters.**

- Soil skeleton: linear elastic, \(E=2000\) kPa and \(\nu=0\). Under one-dimensional
  strain the constrained (oedometer) modulus is
  \[
  M=\frac{E(1-\nu)}{(1+\nu)(1-2\nu)}=E=2000\ \text{kPa}.
  \]
- Pore water and solid grains: incompressible (Biot consolidation with zero
  storage apart from skeleton deformation).
- Hydraulic conductivity: \(k=10^{-9}\) m/s; unit weight of water
  \(\gamma_w=9.81\) kN/m\(^3\).
- Loading: uniform surface pressure \(q_0=100\) kPa applied instantaneously at
  \(t=0\) and held constant. Self-weight is ignored, so all reported quantities
  are changes due to the load only.
- The implied coefficient of consolidation is
  \[
  c_v=\frac{kM}{\gamma_w}=2.038736\times10^{-7}\ \text{m}^2/\text{s},
  \qquad
  s_\infty=\frac{q_0H}{M}=0.5\ \text{m}.
  \]

**Coupled FE formulation.** Primary unknowns are the vertical displacement
\(w(z,t)\) (positive downwards) and excess pore pressure \(p(z,t)\). With
compressive strain \(\varepsilon=-w_{,z}\) and effective stress
\(\sigma'=M\varepsilon\), the weak form of total-stress equilibrium and fluid
mass continuity is
\[
\int_0^H M w_{,z}v_{,z}\,dz-\int_0^H p\,v_{,z}\,dz=q_0\,v(0),
\]
\[
\int_0^H \phi\,(\partial_t w)_{,z}\,dz
+\int_0^H \frac{k}{\gamma_w}p_{,z}\phi_{,z}\,dz=0.
\]
Equal-order \(P_1\) elements are used for both \(w\) and \(p\).

**Boundary and initial conditions.**

- Top surface (\(z=0\)): drained, \(p(0,t)=0\); total applied vertical stress
  \(q_0=100\) kPa through the equilibrium natural boundary term.
- Base (\(z=H\)): rigid, \(w(H,t)=0\); impermeable, zero Darcy flux
  \(q=-(k/\gamma_w)p_{,z}=0\) (natural boundary condition).
- Initial state (\(t=0^+\)): undrained instantaneous response, \(w=0\) and
  excess pore pressure \(p\approx q_0\) in the interior, with the drained
  boundary pressure fixed to zero.

**Time integration.** The mixed semi-discrete system is integrated with
backward Euler using a constant time step. The load is applied as a step at
\(t=0\); no other stages are present.

## Mesh, time stepping and convergence

The domain is discretised with uniform \(P_1\) elements. The production run uses
\(n_e=400\) elements (\(h=0.025\) m) and \(\Delta t=10^{-4}\) yr (100,000 steps to
10 yr). A constant time step allows one sparse LU factorisation and very fast
triangular solves.

Mesh convergence at fixed \(\Delta t=0.001\) yr:

| \(n_e\) | \(h\) (m) | \(s(0.5\text{ yr})\) (m) | \(s(2\text{ yr})\) (m) | \(s(10\text{ yr})\) (m) | \(u_{\text{base}}(2\text{ yr})\) (kPa) |
|---:|---:|---:|---:|---:|---:|
| 25  | 0.400 | 0.1011659 | 0.2023615 | 0.4171913 | 90.32548 |
| 50  | 0.200 | 0.1011659 | 0.2023605 | 0.4171468 | 90.27486 |
| 100 | 0.100 | 0.1011659 | 0.2023602 | 0.4171357 | 90.26223 |
| 200 | 0.050 | 0.1011659 | 0.2023602 | 0.4171329 | 90.25907 |
| 400 | 0.025 | 0.1011659 | 0.2023602 | 0.4171322 | 90.25828 |

Time-step convergence at fixed \(n_e=200\):

| \(\Delta t\) (yr) | \(s(0.5\text{ yr})\) (m) | \(s(2\text{ yr})\) (m) | \(s(10\text{ yr})\) (m) | \(u_{\text{base}}(2\text{ yr})\) (kPa) |
|---:|---:|---:|---:|---:|
| 0.0100  | 0.1009385 | 0.2022449 | 0.4170390 | 90.23663 |
| 0.0050  | 0.1010647 | 0.2023090 | 0.4170912 | 90.24909 |
| 0.0025  | 0.1011279 | 0.2023410 | 0.4171173 | 90.25533 |
| 0.0010  | 0.1011659 | 0.2023602 | 0.4171329 | 90.25907 |
| 0.0005  | 0.1011785 | 0.2023666 | 0.4171381 | 90.26031 |

The settlements are essentially mesh-converged already at \(n_e=100\); the base
pore pressure converges monotonically with mesh refinement. Time-step errors
decrease roughly linearly, as expected for backward Euler, and are below
\(5\times10^{-5}\) m for the production step. The production results also agree
with the independent Terzaghi series solution to within \(3\times10^{-6}\) m in
settlement and \(2\times10^{-3}\) kPa in base pressure.

## Results

| Quantity | FE value | Analytical verification |
|---|---:|---:|
| `settlement_0p5yr` (m) | 0.1011886 | 0.1011912 |
| `settlement_2yr` (m) | 0.2023717 | 0.2023730 |
| `settlement_10yr` (m) | 0.4171416 | 0.4171424 |
| `excess_pore_pressure_base_2yr` (kPa) | 90.2605 | 90.2605 |

A 365.25-day year is used for time conversion. The results are shown in the
attached plots: `settlement_pressure_vs_time.png` compares the FE transient
settlement and base excess pore pressure with the Terzaghi series, and
`pore_pressure_profiles.png` shows the excess pore pressure profiles at 0.5, 2
and 10 years.

## Discussion and plausibility

The response is physically consistent with one-dimensional Terzaghi
consolidation:

- The ultimate settlement is \(s_\infty=q_0H/M=0.5\) m. At 0.5, 2 and 10 years
  the degree of consolidation is approximately 20.2%, 40.5% and 83.4%,
  corresponding to settlements of 0.101, 0.202 and 0.417 m. The time factor
  \(T_v=c_vt/H^2\) equals 0.0322, 0.1287 and 0.6434 respectively, so early-time
  settlement is diffusion-controlled and the 10-year response is approaching
  the drained limit.
- The excess pore pressure remains nearly undrained at 0.5 years
  (\(u_{\text{base}}\approx100\) kPa), has decayed to about 90.3 kPa at 2 years,
  and is about 26.0 kPa at 10 years. The base pressure decays more slowly than
  the average because the base is impermeable and the drainage path is longest
  there, giving the characteristic smooth, zero-gradient profile at \(z=H\)
  and \(u=0\) at the drained top.
- Convergence in both mesh and time step is monotone and the FE solution
  reproduces the exact Terzaghi series closely, confirming that the chosen mesh
  (\(h=0.025\) m), time step (\(\Delta t=10^{-4}\) yr) and boundary conditions
  are adequate for the reported quantities.
