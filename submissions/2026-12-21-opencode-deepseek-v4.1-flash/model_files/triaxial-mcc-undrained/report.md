# Undrained triaxial compression of normally consolidated Modified Cam-Clay

## Software

The analysis was performed with an in-house element-test driver written in
Python 3.11.15 using NumPy 2.4.6 and SciPy 1.17.1 (`mcc_driver.py`), with
post-processing and plotting in Matplotlib 3.11.2 (`analysis.py`).  The driver
implements a backward-Euler return mapping for the Modified Cam-Clay (MCC)
model in triaxial invariant space and is independently verified against the
closed-form critical-state solution derived below.

## Model geometry, boundary conditions, initial state and loading

Because an undrained triaxial element test produces homogeneous stress and
strain fields, the specimen is represented by a single material point (a
one-element, one-integration-point model).  The implicit specimen is a
cylindrical sample with axisymmetric loading:

- **Initial state:** isotropically normally consolidated to $p' = 200$ kPa,
  $q = 0$, with preconsolidation pressure $p_c = 200$ kPa, so the initial state
  lies on the yield surface.  Excess pore pressure is zero and the total cell
  pressure is $\sigma_3 = 200$ kPa.
- **Stage 1 (consolidation):** isotropic compression to the initial state above
  (defining the reference zero-strain state).
- **Stage 2 (undrained shearing):** axial strain-controlled compression with
  isochoric constraint $\varepsilon_v = \varepsilon_1 + 2\varepsilon_3 = 0$
  (no drainage) and constant total cell pressure $\sigma_3 = 200$ kPa.
  Consequently $\varepsilon_3 = -\varepsilon_1/2$ and, with
  $\varepsilon_q = \tfrac{2}{3}(\varepsilon_1-\varepsilon_3)$,
  $\Delta\varepsilon_q = \Delta\varepsilon_1$.  Shearing was continued to
  $\varepsilon_1 = 30\%$, well beyond the critical state (reached by
  $\varepsilon_1 \approx 15\text{--}20\%$).

All stresses are compression positive; $p'=(\sigma_1'+2\sigma_3')/3$ and
$q=\sigma_1'-\sigma_3'$.  The excess pore pressure follows from the effective
radial stress and the constant total cell pressure:
$u = \sigma_{3,\mathrm{tot}} - \sigma_3'$, with
$\sigma_3' = p' - q/3$.

## Constitutive model and parameters

Modified Cam-Clay with associated flow:

- Yield surface: $f = q^2 + M^2 p'(p' - p_c) = 0$.
- Flow rule: $\mathrm{d}\varepsilon_v^p = \mathrm{d}\lambda\,M^2(2p'-p_c)$,
  $\mathrm{d}\varepsilon_q^p = 2q\,\mathrm{d}\lambda$.
- Hardening: $\mathrm{d}\ln p_c = \mathrm{d}\varepsilon_v^p/(\lambda^*-\kappa^*)$.
- Elasticity: $\mathrm{d}\varepsilon_v^e = \kappa^*\,\mathrm{d}\ln p'$,
  $\mathrm{d}\varepsilon_q^e = \mathrm{d}q/(3G)$, with $K=p'/\kappa^*$ and
  $G = 3K(1-2\nu)/[2(1+\nu)]$.

Parameters used as stated:

| Parameter | Value |
|---|---|
| Modified compression index $\lambda^*$ | 0.1 |
| Modified swelling index $\kappa^*$ | 0.02 |
| Critical state stress ratio $M$ | 1.0 |
| Poisson's ratio $\nu$ | 0.2 |
| Initial mean effective stress $p'_0$ | 200 kPa |
| Initial preconsolidation pressure $p_{c0}$ | 200 kPa |
| Constant total cell pressure $\sigma_3$ | 200 kPa |

## Mesh, time stepping and convergence

The problem is a homogeneous element test, so spatial discretisation is exact
with one integration point: there are no stress or strain gradients to resolve
and mesh refinement would not change the solution.  The only numerical
approximation is the strain-increment size of the backward-Euler return map.
Each increment solves the coupled yield, elastic-volumetric, elastic-deviatoric
and hardening equations simultaneously to a residual tolerance of $10^{-12}$.

Convergence was checked by varying the number of equal strain increments.  At
the critical state ($\varepsilon_1 = 0.30$), even 100 increments give
$q_f$ and $u_f$ within $2\times10^{-6}$ kPa of the analytical values.  A more
sensitive check at the intermediate strain $\varepsilon_1 = 0.10$ (before the
asymptotic critical state is fully reached; reference run with 4000 steps) is:

| Steps | Step size | $q$ (kPa) | $u$ (kPa) | $\Delta q$ (kPa) | $\Delta u$ (kPa) |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.01000 | 114.7470 | 122.8931 | -9.60e-2 | -4.11e-1 |
| 40 | 0.00250 | 114.8261 | 123.2312 | -1.70e-2 | -7.31e-2 |
| 160 | 0.00063 | 114.8393 | 123.2883 | -3.71e-3 | -1.60e-2 |
| 640 | 0.00016 | 114.8423 | 123.3009 | -7.89e-4 | -3.40e-3 |
| 1280 | 0.00008 | 114.8427 | 123.3029 | -3.18e-4 | -1.37e-3 |

The differences decrease approximately linearly with step size (first-order
backward Euler), confirming convergence.  All reported values use 4000
increments to $\varepsilon_1=0.30$; at that point the yield residual is below
$10^{-9}$ and the critical-state values have changed by less than
$10^{-7}$ kPa over the last doubling of step count.

## Analytical verification

Under undrained conditions $\mathrm{d}\varepsilon_v=0$, so
$\mathrm{d}\varepsilon_v^p = -\mathrm{d}\varepsilon_v^e
= -\kappa^*\,\mathrm{d}\ln p'$.  Combining this with the hardening law and
integrating from the initial state $(p'_0,p_{c0})$ gives

$$p_c = p_{c0}\left(\frac{p'}{p'_0}\right)^{-\kappa^*/(\lambda^*-\kappa^*)}.$$

At the critical state $q=Mp'$ and the yield surface gives
$p_c = p' + q^2/(M^2p') = 2p'$.  With $p_{c0}=p'_0=200$ kPa this yields

$$p'_f = p'_0\,2^{-(\lambda^*-\kappa^*)/\lambda^*}
= 200 \times 2^{-0.8} = 114.8698\ \text{kPa},$$

$$q_f = M p'_f = 114.8698\ \text{kPa}.$$

The radial effective stress at critical state is
$\sigma_{3,f}' = p'_f - q_f/3 = (1-M/3)p'_f = 76.5799$ kPa, hence

$$u_f = \sigma_{3,\mathrm{tot}} - \sigma_{3,f}'
= 200 - 76.5799 = 123.4201\ \text{kPa}.$$

The numerical driver reproduces these closed-form values to better than
$4\times10^{-9}$ relative error, and its stress path satisfies
$p_c p'^{\kappa^*/(\lambda^*-\kappa^*)} = \text{const}$ to machine precision.

## Results

| Quantity | Value (kPa) |
|---|---:|
| Deviator stress at critical state, `q_failure` | **114.87** |
| Excess pore pressure at critical state, `excess_pore_pressure_failure` | **123.42** |
| (Supporting) mean effective stress $p'_f$ | 114.87 |
| (Supporting) preconsolidation pressure $p_{c,f}$ | 229.74 |

![Undrained MCC triaxial results](mcc_undrained_results.png)

The figure shows (a) deviator stress versus axial strain, (b) the effective
stress path in the $p'$–$q$ plane together with the analytical path and
critical state line, and (c) excess pore pressure versus axial strain.

## Discussion and plausibility

The normally consolidated sample contracts plastically during undrained
shearing.  Because drainage is prevented, the contractive tendency is
balanced by elastic swelling (a reduction in $p'$) and a continued rise in
positive excess pore pressure, which reduces the radial effective stress from
200 kPa to 76.6 kPa.  Plastic volumetric contraction hardens the yield surface
slightly, increasing $p_c$ from 200 to 229.7 kPa; the stress path therefore
reaches the critical state line at $p'_f = p_c/2 = 114.9$ kPa rather than at
$p'_0/2 = 100$ kPa.  The resulting undrained strength ratio
$q_f/(2p'_0) = 0.287$ is typical for a normally consolidated clay with
$M=1$, and the ratio $u_f/q_f = 1.07$ is consistent with the expected
generation of large positive pore pressure in an undrained NC triaxial test.
Poisson's ratio only enters the elastic shear modulus and thus affects the
strain required to approach critical state, not the critical-state stresses
themselves, so the reported values depend only on $\lambda^*$, $\kappa^*$,
$M$, and the initial consolidation stress, as required by critical-state
theory.
