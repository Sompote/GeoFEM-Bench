# Undrained expansion of a spherical cavity — limit pressure

## Software

Custom axisymmetric large-strain finite-element code **`mixed_fe.py` v1.0**
(Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1). The code is a mixed
displacement / element-mean-stress (`P1–P0`) formulation with Newton
iterations and consistent tangent; source and output histories are in
`/app/output/` (here `output/`).

## Model

* **Geometry and symmetry.** Initial spherical cavity radius
  \(a_0 = 0.05\ \mathrm{m}\) in an infinite medium. The axisymmetric
  (spherical) problem is solved with ring elements on the radial meridian,
  which is the exact symmetry reduction of the axisymmetric formulation
  (all shear strains and the two hoop stresses are equal,
  \(\sigma_\theta=\sigma_\phi\)). The outer boundary was placed at
  \(b_0 = 50\ \mathrm{m} = 1000a_0\) (about 20 times the final plastic-zone
  radius), with a geometrically graded mesh from \(a_0\) to \(b_0\).
* **Boundary conditions and loading.** Initial isotropic total stress
  \(p_0 = 200\ \mathrm{kPa}\) (compression positive). The cavity wall radius
  is prescribed and increased from \(a_0\) to \(10a_0 = 0.5\ \mathrm{m}\) in
  100 logarithmic displacement increments. The outer boundary carries the
  constant confining traction \(p_0 = 200\ \mathrm{kPa}\); the cavity pressure
  is obtained from the wall reaction as \(p = F_\mathrm{int,0}/(4\pi a^2)\).
* **Constitutive model.** Elastic–perfectly plastic Tresca clay with
  \(c_u = 50\ \mathrm{kPa}\) and \(G = 5000\ \mathrm{kPa}\). The primary
  analysis uses the undrained incompressible formulation
  (\(K\to\infty\)), enforced by a mixed `P1–P0` mean-stress field acting as a
  Lagrange multiplier for \(\int_e \mathrm{tr}\,\varepsilon\,\mathrm{d}V=0\).
  A companion analysis uses \(\nu=0.49\)
  (\(K = 2G(1+\nu)/[3(1-2\nu)] = 248333\ \mathrm{kPa}\)) with the same mixed
  element. Finite strain is represented by Hencky principal logarithmic
  strains with an additive elastic–plastic split; the Tresca return mapping
  uses the spherical-symmetry stress state
  \(\sigma_\theta=\sigma_\phi\) and associated isochoric flow
  \((-2,1,1)\,\mathrm{d}\lambda\). Equilibrium is enforced in the current
  configuration. The consistent tangent was verified against finite
  differences (relative error \(<2\times10^{-7}\)).

## Mesh, time stepping and convergence

Reference mesh: geometrically graded radial ring elements, 3-point Gauss
quadrature. The outer radius \(b_0=50\ \mathrm{m}\) made the finite-domain
boundary effect negligible (changing \(b_0\) from 50 m to 10 m in earlier
checks changed the plateau by about 0.1%). Time-step checks with 50, 100 and
200 logarithmic increments gave the same limit pressure to better than
0.01 kPa. Mesh convergence of the plateau pressure (mean over the last 10%
of expansion, incompressible formulation, 100 steps):

| elements `ne` | \(p_\mathrm{limit}\) (kPa) |
|---:|---:|
| 100 | 574.42 |
| 200 | 573.91 |
| 300 | 573.83 |

The reported value is from the finest mesh (`ne=300`), whose final pressure
was 573.86 kPa and whose plateau mean was 573.83 kPa (standard deviation over
the last 10%: 0.02 kPa).

## Results

| Formulation | \(p_\mathrm{limit}\) (kPa) |
|---|---:|
| Incompressible undrained (mixed `P1–P0`, `ne=300`) | **573.83** |
| \(\nu=0.49\) (\(K=248333\ \mathrm{kPa}\), `ne=300`) | 572.14 |

Cavity pressure at selected expansion ratios for the incompressible
reference run:

| \(a/a_0\) | 2.0 | 3.02 | 5.01 | 7.08 | 10.0 |
|---|---:|---:|---:|---:|---:|
| \(p\) (kPa) | 564.96 | 571.44 | 573.40 | 573.74 | 573.86 |

![Cavity pressure and mesh convergence](results_summary.png)

The plastic-zone radius stabilised at \(R_\mathrm{plastic}/a \approx 4.6\),
consistent with the incompressible kinematics estimate
\((G/c_u)^{1/3}=100^{1/3}=4.64\).

## Plausibility check

With incompressibility, Tresca yield \(\sigma_r-\sigma_\theta=2c_u\), and
spherical equilibrium, the classic closed-form limit pressure obtained from
the same assumptions is
\[
p_\mathrm{lim}=p_0+\frac{4}{3}c_u\left[1+\ln\frac{G}{c_u}\right]
=200+\frac{4}{3}(50)\left[1+\ln 100\right]
=573.68\ \mathrm{kPa}.
\]
The FE value from `ne=300`, 573.83 kPa, agrees with this independent
equilibrium/kinematics check within 0.15 kPa (0.03%). The \(\nu=0.49\)
analysis gives 572.14 kPa, 0.3% lower, as expected from the small additional
volumetric compression in the plastic zone. The initial yield pressure
\(p_0+\frac{4}{3}c_u=266.7\ \mathrm{kPa}\) is also consistent with the
elastic stage of the pressure–expansion curve. The reported limit pressure is
therefore well converged and physically plausible.
