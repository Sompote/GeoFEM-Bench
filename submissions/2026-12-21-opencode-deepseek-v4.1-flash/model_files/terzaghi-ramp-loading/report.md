# Consolidation under a ramp load (Terzaghi/Olson problem)

## Software

Custom one-dimensional coupled Biot consolidation finite-element code written in
Python 3.11.15 using NumPy 2.4.6 and SciPy 1.17.1 (`output/consolidation_fem.py`).
All numbers reported below were produced by this analysis.

## Model

- **Geometry and coordinates:** horizontal saturated clay layer, thickness
  \(H = 10\ \mathrm{m}\), \(z\) measured upward from the rigid base (\(z=0\)) to
  the ground surface (\(z=H\)). A one-dimensional (vertical strain) model is
  appropriate because the geometry, loading and drainage are horizontally
  uniform and \(\nu=0\).
- **Boundary conditions:** impermeable rigid base at \(z=0\) (\(w=0\), zero
  vertical Darcy flux), drained top at \(z=H\) (excess pore pressure \(p=0\)),
  loaded by a uniform surface traction. Single drainage, so the drainage path
  is \(H_d=H=10\ \mathrm{m}\).
- **Initial state:** zero displacement, zero excess pore pressure and zero
  effective stress increase at \(t=0\).
- **Loading:** uniform surface pressure increased linearly from 0 at \(t=0\) to
  \(q_{\max}=100\ \mathrm{kPa}\) at \(t_c=1\ \mathrm{yr}\), then held constant:
  \(q(t)=100\,t\) for \(0\le t\le1\ \mathrm{yr}\), \(q(t)=100\ \mathrm{kPa}\)
  for \(t>1\ \mathrm{yr}\).

## Constitutive model and parameters

Linear elastic soil skeleton in 1D constrained compression with Poisson's ratio
\(\nu=0\), constrained modulus \(E_{oe}=2000\ \mathrm{kPa}\); water and grains
incompressible; unit weight of water \(\gamma_w=9.81\ \mathrm{kN/m^3}\);
permeability \(k=1\times10^{-9}\ \mathrm{m/s}\); no self-weight. These give the
coefficient of consolidation

\[
c_v=\frac{k E_{oe}}{\gamma_w}
 = \frac{1\times10^{-9}\times2000}{9.81}\ \mathrm{m^2/s}
 = 2.0387\times10^{-7}\ \mathrm{m^2/s}
 = 6.4338\ \mathrm{m^2/yr},
\]

and the ultimate one-dimensional settlement

\[
S_\infty=\frac{q_{\max} H}{E_{oe}}
 = \frac{100\times10}{2000}=0.500\ \mathrm{m}.
\]

The coupled Biot formulation uses displacement \(w\) (positive upward) and
excess pore pressure \(p\) (positive compression) as independent fields:

\[
K w - B p = f(t),\qquad
B^{\mathsf T}\dot w + H p = 0,
\]

with \(E_{oe}\), \(k/\gamma_w\) and the loading \(q(t)\) assembled directly in
consistent units. Linear P1 elements are used for both fields; the base
displacement and top pore pressure are prescribed. Time integration is the
Crank–Nicolson/\(\theta=0.5\) midpoint scheme (backward Euler was also checked).

## Mesh, time stepping and convergence

A uniform mesh of 200 elements (element size 0.05 m, 402 coupled unknowns) and
time step \(\Delta t=0.002\ \mathrm{yr}\) (1500 steps) were used for the
production run. Convergence checks are summarised below (settlement in m):

| Mesh \(n\) (400, 200, 100, 50, 25 elements, \(\Delta t=0.005\) yr) | \(t=0.5\) yr | \(t=1\) yr | \(t=3\) yr |
|---|---:|---:|---:|
| 400 | 0.033730 | 0.095404 | 0.225813 |
| 200 | 0.033730 | 0.095404 | 0.225813 |
| 100 | 0.033730 | 0.095404 | 0.225814 |
| 50  | 0.033730 | 0.095404 | 0.225815 |
| 25  | 0.033730 | 0.095404 | 0.225818 |

The solution is essentially mesh-independent beyond about 100 elements (the
differences are below \(5\times10^{-6}\ \mathrm{m}\)).

| Time step \(\Delta t\) (yr), \(n=200\) | \(t=0.5\) yr | \(t=1\) yr | \(t=3\) yr | max error vs. series solution |
|---|---:|---:|---:|---:|
| 0.02  | 0.033729 | 0.095403 | 0.225813 | \(1.8\times10^{-6}\) m |
| 0.01  | 0.033730 | 0.095404 | 0.225813 | \(4.1\times10^{-7}\) m |
| 0.005 | 0.033730 | 0.095404 | 0.225813 | \(1.0\times10^{-7}\) m |
| 0.002 | 0.033730 | 0.095404 | 0.225813 | \(7.9\times10^{-8}\) m |
| 0.001 | 0.033730 | 0.095404 | 0.225813 | \(7.8\times10^{-8}\) m |

For comparison, backward Euler at the same mesh with \(\Delta t=0.002\) yr
gave 0.033781, 0.095475 and 0.225835 m, showing the expected first-order
time-discretisation error and confirming the second-order scheme. As an
independent verification, the FE results agree with the analytical
Terzaghi/Olson ramp-loading series (convolution of the step-load Terzaghi
solution with the ramp derivative) to better than \(1\times10^{-6}\ \mathrm{m}\)
at all three reporting times.

## Results

| Key | Time | Surface settlement (m) |
|---|---:|---:|
| `settlement_0p5yr` | 0.5 yr | 0.033730 |
| `settlement_1yr` | 1 yr (end of ramp) | 0.095404 |
| `settlement_3yr` | 3 yr | 0.225813 |

The computed settlement history is shown in `output/settlement_curve.png`
alongside the analytical ramp-loading convolution.

## Discussion and plausibility

The settlement increases monotonically with time and remains below the
ultimate 0.500 m value. At the end of the ramp (1 yr) the settlement is
0.0954 m, about 19.1 % of ultimate; at 3 yr it is 0.2258 m, about 45.2 % of
ultimate. These relatively small early values are physically expected because
the load itself is still rising during the first year, and pore-pressure
dissipation lags the loading: under an instantaneous step load the degree of
consolidation at 1 yr would be much larger. The gradual approach to the
0.500 m asymptote, the one-dimensional drainage response, and the agreement
between the coupled FE solution and the classical series solution all support
the plausibility of the reported values.
