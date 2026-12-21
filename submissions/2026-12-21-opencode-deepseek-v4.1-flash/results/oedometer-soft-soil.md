# Oedometer compression of a normally consolidated clay

## 1. Software and analysis approach

The analysis was performed with a purpose-written small-strain finite-element
code in **Python 3.11.15** using **NumPy 2.4.6** and **SciPy 1.17.1**
(`output/model.py`). The code implements the one-dimensional (oedometer)
idealisation of the Modified Cam-Clay / Soft Soil model: a 1-D P1 finite-element
column with a three-dimensional constitutive stress state and the lateral
strains constrained to zero. All results below are from this analysis; no
reference or published result was used.

## 2. Model geometry, boundary conditions and loading

- Sample height: \(H_0 = 20\) mm (0.020 m), unit cross-sectional area
  (1 m x 1 m), so the stress state is homogeneous and the problem is a true
  element test.
- Coordinate \(z\) runs from the fixed base (\(z=0\)) to the top (\(z=H_0\)).
- Bottom boundary: vertical displacement \(u_z=0\).
- Lateral boundaries / material constraint: zero lateral strain,
  \(\varepsilon_x=\varepsilon_y=0\) (rigid oedometer ring, smooth sides).
- Initial vertical effective stress: \(\sigma'_{v0}=100\) kPa. The initial
  lateral stress is chosen with Jaky's normally consolidated K0 relation,
  \(K_0=1-\sin\phi'=1-\sin 30^\circ=0.5\), giving
  \(\sigma'_{h0}=50\) kPa,
  \(p'_0=(\sigma'_{v0}+2\sigma'_{h0})/3=66.667\) kPa,
  \(q_0=\sigma'_{v0}-\sigma'_{h0}=50\) kPa and
  \(\eta_0=q_0/p'_0=0.75\).
- Initial state is on the yield surface. With the MCC yield function
  \[
  F=q^2+M^2 p'(p'-p_c)=0,
  \]
  the initial preconsolidation pressure is
  \(p_{c0}=p'_0(1+\eta_0^2/M^2)=92.708\) kPa.
- Loading: drained increase of vertical effective stress from 100 kPa to
  200 kPa (compression positive), applied as a top traction in load increments
  while the lateral strain remains zero. The base is held fixed.

## 3. Constitutive model and parameters

The Modified Cam-Clay / Soft Soil model is used in its small-strain,
compression-positive form:

| Parameter | Value | Meaning |
|---|---|---|
| \(\lambda^*\) | 0.10 | modified compression index |
| \(\kappa^*\) | 0.02 | modified swelling index |
| \(M\) | 1.2 | critical-state slope (\(M=6\sin\phi'/(3-\sin\phi')\) for \(\phi'=30^\circ\)) |
| \(\nu_{ur}\) | 0.15 | unloading/reloading Poisson's ratio |
| \(H_0\) | 20 mm | sample height |
| \(K_0\) | 0.5 | initial normally consolidated lateral stress coefficient |

Stress invariants are \(p'=(\sigma'_v+2\sigma'_h)/3\) and
\(q=\sigma'_v-\sigma'_h\). Elastic volumetric and deviatoric increments are
\[
d\varepsilon_v^e=\kappa^*\frac{dp'}{p'},\qquad
d\varepsilon_q^e=\frac{dq}{3G},\qquad
G=\frac{3(1-2\nu_{ur})}{2(1+\nu_{ur})}K,\quad K=\frac{p'}{\kappa^*}.
\]
Plastic flow is associated with the MCC ellipse:
\[
d\varepsilon_v^p=d\Lambda\,\frac{\partial F}{\partial p'},\qquad
d\varepsilon_q^p=d\Lambda\,\frac{\partial F}{\partial q},\qquad
d\varepsilon_v^p=(\lambda^*-\kappa^*)\frac{dp_c}{p_c}.
\]
Under the oedometer constraint \(\varepsilon_x=\varepsilon_y=0\) the total
strain increments satisfy \(d\varepsilon_v=d\varepsilon_1\) and
\(d\varepsilon_q=\tfrac{2}{3}d\varepsilon_v\). Starting on the yield surface,
the stress path is obtained by integrating the resulting three rate equations
for \((p',q,p_c)\). Plastic loading is accompanied by an elastic trial check;
unloading would follow the stress-dependent elastic law.

## 4. Mesh and load-step convergence

The homogeneous column is represented by P1 line elements with one integration
point per element (constant strain per element), consistent with the uniform
stress state. The constitutive equations are integrated with fourth-order
Runge-Kutta sub-stepping within each load step.

Mesh convergence (100 load steps, 4 RK4 sub-steps):

| Number of elements | Compression (mm) |
|---:|---:|
| 1 | 1.35198669 |
| 2 | 1.35198669 |
| 4 | 1.35198669 |
| 8 | 1.35198669 |
| 16 | 1.35198669 |

Load-step convergence (4 elements, 4 RK4 sub-steps):

| Load steps | Compression (mm) |
|---:|---:|
| 20 | 1.35198668 |
| 50 | 1.35198669 |
| 100 | 1.35198669 |
| 200 | 1.35198669 |

The solution is independent of mesh and load-step size to the printed
precision; this is expected for a homogeneous element test with an exact
linear displacement field. The reference run used 8 elements, 200 load steps
and 8 RK4 sub-steps; the final yield function was \(F\approx4\times10^{-9}\)
kPa\(^2\) (relative to stress-squared scales of \(10^4\)), confirming that the
state remains on the yield surface. Final equilibrium gave
\(\sigma'_v=200.000\) kPa.

## 5. Results

The computed compression is:

\[
\boxed{\Delta H = 1.352\ \text{mm}}
\]

(vertical strain \(\varepsilon_v=\Delta H/H_0=0.06760\), i.e. 6.76 %).

Summary of the computed states:

| Quantity | Initial | Final |
|---|---:|---:|
| \(\sigma'_v\) (kPa) | 100.00 | 200.00 |
| \(\sigma'_h\) (kPa) | 50.00 | 127.47 |
| \(p'\) (kPa) | 66.67 | 151.65 |
| \(q\) (kPa) | 50.00 | 72.53 |
| \(p_c\) (kPa) | 92.71 | 175.74 |
| \(K_0=\sigma'_h/\sigma'_v\) | 0.500 | 0.637 |
| Compression (mm) | 0.000 | 1.352 |

The stress path and compression curve are shown in `output/results.png`
(vertical-stress versus compression, and the \(p'\)-\(q\) stress path with the
final yield ellipse and critical-state line).

## 6. Discussion and plausibility

For a normally consolidated clay loaded from 100 to 200 kPa, the simple
isotropic/one-dimensional virgin-compression estimate is
\(\Delta H = H_0\lambda^*\ln(200/100)=20\times0.10\times0.6931=1.386\) mm
(6.93 % strain). The present coupled MCC/Soft Soil analysis gives 1.352 mm,
2.5 % smaller. The difference is physically consistent with the K0 stress
path: the initial stress ratio \(\eta_0=0.75\) (set by Jaky \(K_0=0.5\)) is not
the steady stress ratio attained during one-dimensional plastic straining of
the MCC ellipse, so early in loading the stress path moves around the yield
surface (K0 rises toward about 0.64 as \(q/p'\) decreases). The resulting
evolution of \(p'\), \(q\) and \(p_c\) makes the average plastic hardening,
and hence the vertical compression, slightly less than the simple
\(\lambda^*\ln(\sigma'_v/\sigma'_{v0})\) estimate over this stress range. Once
the stress path approaches its steady one-dimensional direction, the tangent
compression slope tends back to \(\lambda^*\) with respect to vertical stress.
The computed strain of about 6.8 % for a doubling of vertical stress is
typical of a soft clay with \(\lambda^*=0.10\) (equivalently a compression
index of about 0.23 per log10 cycle for a typical initial void ratio near
1), and the final \(K_0\approx0.64\) is within the range commonly predicted by
Cam-Clay-type models for normally consolidated clays. The results are thus
physically plausible and the calculation is well converged.
