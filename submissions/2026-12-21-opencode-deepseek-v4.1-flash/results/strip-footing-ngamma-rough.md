# Rough strip footing on cohesionless sand — $N_\gamma$ problem ($\phi'=30^\circ$)

## 1. Software and approach

All results were produced with in-house Python 3.11 finite-element programs
using NumPy 2.4.6 and SciPy 1.17.1 (sparse direct solver and the HiGHS linear
programming solver). Two independent analyses were used:

1. **Elastoplastic displacement-controlled FE** (`fe_bearing.py`):
   plane-strain, small-strain, 4-node bilinear quadrilaterals with 2×2 Gauss
   integration, geostatic initial stress with $K_0=0.5$, gravity loading, then
   prescribed downward displacement of a perfectly rough rigid footing.
2. **Kinematic (upper-bound) finite-element limit analysis** (`ub_limit.py`):
   linear-velocity triangles, exact associated Mohr–Coulomb plane-strain flow
   cone (faceted from inside, with the number of facets extrapolated to the
   smooth cone), solved as a linear program. This was used as an independent
   check and to obtain a mesh-converged collapse load without load-path or
   localization effects.

The two analyses converge to the same ultimate pressure to within their
estimated discretization errors.

## 2. Model

**Geometry and boundary conditions.** A half-symmetry plane-strain model is
used: $x=0$ is the centreline, the footing occupies $0\le x\le B/2=1$ m on the
surface $y=0$ ($B=2$ m), the model extends to $x=8$ m and depth $H=8$ m
(4$B$ below the surface, 3.5$B$ beyond the footing edge). The bottom is fixed
($u_x=u_y=0$); the vertical sides are smooth rollers ($u_x=0$). Outside the
footing the surface is traction-free. The footing is perfectly rough: all
soil nodes under the footing have $u_x=0$, and for the push analysis they
receive the same prescribed downward displacement $u_y=-\delta$ (rigid
footing). For the upper-bound analysis the same velocity boundary conditions
are used with unit downward footing velocity, $u_y=-1$ m/s.

Boundary-distance sensitivity was checked by extending the coarse model to
$16\times16$ m; the upper-bound load changed by less than 0.5 kPa.

**Initial state and gravity.** Unit weight $\gamma=18$ kN/m³ is applied as a
vertical body force $b_y=-\gamma$. The initial geostatic stress field is
$\sigma'_{yy}=\gamma y$ (compression negative in the FE convention),
$\sigma'_{xx}=\sigma'_{zz}=K_0\gamma y$ with $K_0=0.5$. The discrete residual
of this initial stress field against the consistent nodal body forces was
$2\times10^{-14}$ kN (machine precision), so no initial geostatic
displacement step was required. The elastic constants are $E=30000$ kPa and
$\nu=0.3$.

**Constitutive model.** Perfectly plastic Mohr–Coulomb with $c'=0$,
$\phi'=30^\circ$ and associated flow ($\psi=\phi'=30^\circ$). The elastoplastic
FE uses a principal-stress return mapping (smooth-face and edge formulas in
3-D principal stress space, with plane-strain $\varepsilon_{zz}=0$ and
$\sigma_{zz}$ retained as a state variable), and a numerically consistent
tangent. For numerical stability in the elastoplastic FE, a very small
cohesion $c'=0.2$ kPa was used (well below the 0.5 kPa allowance); its effect
was quantified by companion analyses and the reported cohesionless value is
taken from the $c'=0$ limit analysis / extrapolation. (A $c'=0$ FE check was
also run: at the same settlement it gave about 12 kPa lower load than
$c'=0.2$ kPa.)

## 3. Mesh, loading and convergence

**Elastoplastic FE.** The structured graded quadrilateral meshes refined both
the footing zone and the far field: coarse 1296 elements (minimum size
0.0625 m), medium 2916 (0.0417 m), fine 4900 (0.03125 m). The footing was
displaced in increments of $\Delta\delta=0.0005$ m (coarse and medium) or
0.00025 m (fine), up to $\delta=0.08$ m ($4\%B$). At each increment a
Newton iteration with line search reduced the free-DOF residual norm below
$10^{-5}$ of the reference body-force norm. Near localization the consistent
tangent can be locally singular; a tiny diagonal regularization was used
only when the sparse factorization was singular, while the residual was still
solved with the exact constitutive update. The computed average footing
pressures at the common settlement $\delta=0.08$ m were:

| FE mesh | elements | min. element size (m) | $q$ at $\delta=0.08$ m, $c'=0.2$ kPa (kPa) | $q$ at $\delta=0.08$ m, $c'=0$ (kPa) |
|---|---:|---:|---:|---:|
| coarse | 1296 | 0.0625 | 436.0 | 425.0 |
| medium | 2916 | 0.0417 | 394.5 | 382.3 |
| fine | 4900 | 0.03125 | 372.0 | 359.1 |

The load–settlement curves rise smoothly to a broad plateau; the pressure
is still decreasing with mesh refinement, consistent with the well-known
shear-band/localization sensitivity of perfect-plasticity elastoplastic FE.
Power-law extrapolation in element size ($q=q_\infty+C h^p$) for the
$c'=0$ runs gives $q_\infty\approx 265$–$270$ kPa (the $c'=0.2$ runs give
about 280 kPa, with the 12–13 kPa cohesion offset at $\delta=0.08$ m).
The load–settlement curves are shown in `convergence.png` and the raw
histories are in `fe_*.csv`.

**Upper-bound limit analysis.** For associated plane-strain Mohr–Coulomb with
$c'=0$, the kinematic constraint on the strain-rate tensor
$\dot\varepsilon=(\dot\varepsilon_x,\dot\varepsilon_y,\dot\gamma_{xy})$ is

\[
\dot\varepsilon_x+\dot\varepsilon_y \;\ge\;
\sin\phi'\sqrt{(\dot\varepsilon_x-\dot\varepsilon_y)^2+\dot\gamma_{xy}^2}.
\]

This is imposed at every triangle using a regular $N_f$-facet polygon; the
coefficient $\sin\phi'/\cos(\pi/N_f)$ makes the polygon an inner
approximation of the true cone, so the resulting load is a strict upper
bound. The objective (virtual work with unit footing velocity, half-width
1 m) is $q = D_{\rm plastic}+\gamma\int_\Omega \dot u_y\,dA$; for $c'=0$,
$D_{\rm plastic}=0$ on the associated flow cone, leaving the gravity/heave
term. The resulting sparse LP was solved with HiGHS. Mesh and facet
convergence for the mesh family:

| UB mesh | triangles | min. size (m) | $N_f=16$ $q_{\rm ub}$ (kPa) | cone-extrap. $N_f\to\infty$ $q_{\rm ub}$ (kPa) |
|---|---:|---:|---:|---:|
| small | 648 | 0.125 | 561.2 | 525.9 |
| coarse | 2592 | 0.0625 | 407.1 | 383.5 |
| medium | 5832 | 0.0417 | 364.1 | 343.3 |
| fine | 9800 | 0.03125 | 343.7 | 324.3 |
| ultrafine | 15138 | 0.025 | 331.3 | 312.7* |

$N_f$ sensitivity was computed explicitly on the small, coarse and medium
meshes ($N_f=8,12,16,24,32,48$ on the small mesh; $N_f=16,24,32$ on the
coarse and medium meshes); extrapolating against $\sec(\pi/N_f)-1$ gave the
tabulated cone-smooth values (a correction of about 5–6 % from $N_f=16$).
(For the ultrafine mesh the cone correction was extrapolated from the
finer-mesh factor, $\approx0.944$; marked *.) Fitting
$q=q_\infty+C h^p$ to the four finest meshes gives $p=1.10$ with maximum
residual 0.2 kPa and $q_\infty=271$–$272$ kPa, i.e.
$N_\gamma\approx15.1$. The mesh and facet convergence is consistent with the FE
extrapolation.

## 4. Result and discussion

\[
\boxed{q_{\rm ult}\approx 271\ \text{kPa}}
\]

Equivalently $N_\gamma = q_{\rm ult}/(0.5\gamma B)=271/(0.5\times18\times2)
\approx 15.1$. For a rough strip footing on cohesionless soil this $N_\gamma$
is in the range of the classical exact/characteristic solutions and
engineering correlations for $\phi'=30^\circ$ (Hansen-type values around
15 are usually quoted, while the rougher empirical Vesic expression gives
about 22 and simpler correlations give 15–20). The computed failure mode is
a deep wedge beneath the rough base with a fan/shear zone spreading outward
and heaving the surface; self-weight is the only source of bearing
resistance because $c'=0$ and there is no surcharge. The solution is
independent of $E$, $\nu$ and $K_0$ in the perfectly plastic limit, although
those parameters control the pre-collapse settlement and the geostatic
initial state; the elastoplastic FE included them as specified. The small
cohesion used for numerical stability ($0.2$ kPa) shifts the FE load by
about 3–4 %, which is why the reported value is based on the $c'=0$ limit
analysis extrapolation confirmed by the FE mesh trend (FE $c'=0$ extrapolation
about 265–270 kPa, limit analysis 271 kPa). The two independent numerical
methods therefore agree within about 2 %, and the remaining uncertainty is
mainly mesh discretization of the shear bands and of the rough-base edge
singularity.
