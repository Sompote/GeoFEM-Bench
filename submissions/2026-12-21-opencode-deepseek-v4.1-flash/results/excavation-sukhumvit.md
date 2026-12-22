# Sukhumvit MRT station top-down excavation: wall deflection at IN4 (final excavation stage)

## Software and model summary

The analysis was performed with a purpose-written Python 3.11 plane-strain finite-element
program (`output/fem_model.py`, NumPy 2.4.6 / SciPy 1.17.1). Soil is discretised with
4-node bilinear quadrilaterals using a B-bar (mean dilatation) formulation to avoid
volumetric locking in the undrained clays. The diaphragm wall and slabs are
Euler–Bernoulli beams and the centre columns/bored piles are axial bars, all sharing
translational degrees of freedom with the soil mesh. The constitutive model is an
effective-stress Hardening Soil (Schanz et al. 1999) implementation: stress-dependent
elastic stiffness

`E_ur = E_ur,ref * ((c cot(phi) + sigma'_3)/(c cot(phi) + p_ref))^m`

with `nu_ur = 0.2`, a Mohr–Coulomb cone with mobilised friction and non-associated
constant-volume flow (`psi = 0` for every layer), and hyperbolic shear hardening
calibrated to `E50`, `q_f`, `R_f` and the triaxial hyperbolic law. The initial
hardening variable is set so that the shear yield surface passes through the initial
K0 stress state. The volumetric cap (`Eoed`) is not activated in this implementation;
for this excavation the imposed response is dominated by unloading/swelling and
undrained or constant-volume shear, so the shear-hardening HS cone is the closest
available model. The `g0_ref`/`gamma_07` values were treated as non-activated
small-strain metadata because the material label is Hardening Soil (Schanz et al.
1999); a supplementary small-strain-style run is noted under checks below.

## Geometry, initial state and construction stages

The model is a 2-D plane-strain section across the station width at mid-length of the
long side (the IN4 section; the 200 m long excavation is much longer than its 23 m
width, so end effects are negligible there). Taking half the excavation:

- Soil domain: `x = 0` (centreline of excavation, symmetry) to `x = 71.5 m`;
  `z = -45 m` to ground surface `z = 0`.
- Excavation: `0 < x < 11.5 m`, final depth 21 m.
- Diaphragm wall: vertical beam at `x = 11.5 m`, `z = 0` to `-27.9 m`, thickness
  1.0 m, `E = 28 GPa`, `nu = 0.15`, unit weight 16.5 kN/m3 included as wall self-weight
  (16.5 kN/m vertical line load; slabs, columns and piles have zero weight in the input).
- Slabs: horizontal beams from the wall to centreline at `z = -1.5, -7.5, -12.5 m`
  (thickness 1.0 m) and base slab at `z = -21 m` (thickness 1.8 m), `E = 28 GPa`.
  Each slab is activated with zero strain at its construction stage in the current
  deformed geometry, as in staged construction.
- Centre columns (`z = -21` to `-1.5 m`) and bored piles (`z = -45` to `-21 m`) at
  `x = 0`: axial stiffness `E*d` from the supplied equivalent plates
  (856,000 and 1,926,000 kN/m per metre out-of-plane width), obtained by smearing
  the quarter-model plate stiffness. A sensitivity with 0.5x and 2x these values
  changed the maximum deflection by about 1%.

Boundary conditions: `u_x = 0` on `x = 0` (symmetry) and on `x = 71.5 m` (roller),
`u_x = u_z = 0` at `z = -45 m`, free ground/excavation surfaces. Plane strain in `y`.
The supplied layer profile (total 45 m) was used:

| Layer (top to bottom) | thickness (m) | drainage | gamma (kN/m3) | E50ref (kPa) | Eoedref (kPa) | Eurref (kPa) | m | c (kPa) | phi (deg) | K0nc |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Made ground | 2.5 | drained | 18.0 | 45600 | 45600 | 136800 | 1.0 | 1 | 25 | 0.58 |
| Bangkok soft clay | 9.5 | undrained | 16.5 | 800 | 850 | 8000 | 1.0 | 1 | 23 | 0.70 |
| Medium clay | 2.0 | undrained | 17.5 | 1650 | 1650 | 5400 | 1.0 | 10 | 25 | 0.60 |
| 1st stiff clay | 6.0 | undrained | 19.5 | 8500 | 9000 | 30000 | 1.0 | 25 | 26 | 0.50 |
| Clayey sand | 1.5 | drained | 19.0 | 38000 | 38000 | 115000 | 0.5 | 1 | 27 | 0.55 |
| 2nd stiff clay | 4.5 | undrained | 20.0 | 8500 | 9000 | 30000 | 1.0 | 25 | 26 | 0.50 |
| Hard clay | 19.0 | undrained | 20.0 | 30000 | 30000 | 120000 | 1.0 | 40 | 24 | 0.50 |

Initial total vertical stress was integrated from the layer weights; the supplied
piecewise-linear pore pressure profile
(`z = -2: 0`, `-12: 100`, `-21: 0`, `-60: 370 kPa`) was used to obtain effective
vertical stress, with `K0 = K0nc` (OCR = 1, POP = 0) and equal horizontal effective
stress in x and y. The resulting total stress field is in exact discrete equilibrium
with gravity (initial free residual norm about 6e-12 kN). For the saturated clays,
undrained conditions were imposed through a volumetric penalty (total volumetric
strain approximately zero) with the excess pore pressure as the penalty pressure;
the effective stress follows the HS model. The penalty was checked at
`K = 1e6, 1e7, 1e8 kPa` (see convergence table).

The construction sequence was followed stage by stage: wall/columns/piles installed
(stage 1), excavation to -1.5 m (stage 2), roof slab (stage 3), excavation to -7.5 m
(stage 4), access slab (stage 5), excavation to -12.5 m (stage 6), concourse slab
(stage 7), excavation to -21 m (stage 8). Excavation was applied in 0.5 m lifts with
Newton iterations to resolve the path; the base slab (stage 9) is cast after the
reported final excavation stage. The wall–soil interface is represented by shared
nodes (perfect bond); the supplied `R_inter = 0.7` strength reduction was not
separately modelled with zero-thickness interface elements.

## Mesh, convergence and checks

A graded structured mesh is used: finer near the wall/excavation (about 0.25–0.4 m
horizontally behind the wall and 0.5–0.75 m vertically) and coarser in the far field
and deep hard clay. The reported calculation uses 7,224 quadrilaterals, 7,395 nodes
and 14,978 DOFs (4 Gauss points per element). Selected checks are:

| Run | mesh / option | max deflection (mm) | depth (m) |
|---|---|---:|---:|
| coarse | 3,480 el., 1.0 m lifts, no wall weight | 35.21 | 17.75 |
| fine | 7,224 el., 0.5 m lifts, no wall weight | 35.40 | 17.50 |
| very fine | 11,445 el., 0.75 m lifts, no wall weight | 35.52 | 17.60 |
| boundary extended | coarse mesh, x=100 m, z=-60 m | 34.55 | — |
| penalty K | 1e6 / 1e7 / 1e8 kPa (coarse) | 34.85 / 35.21 / 35.25 | — |
| final (with wall weight) | 7,224 el., 0.5 m lifts | **35.55** | **17.54** |

A supplementary run using the supplied `g0_ref`/`gamma_07` in a HSsmall-style
stiffness degradation gave about 19.8 mm, showing the sensitivity to small-strain
stiffness; the reported value corresponds to the stated Hardening Soil model.
A doubling of `Eur` gives 24.0 mm and a doubling of `E50` gives 32.9 mm, so the
result is more sensitive to unloading/reloading stiffness than to the primary shear
modulus. Newton residuals converged to `< 3e-6` relative in every excavation lift.

## Results

At the end of excavation to 21 m the wall deflection towards the excavation is
**35.55 mm**, occurring at **17.54 m below ground surface** (quadratic interpolation
around the fine-mesh profile maximum; the nodal maximum is 35.55 mm at 17.5 m).
The full profile is in `output/wall_profile_final.csv` and plotted in
`output/wall_deflection.png`; selected values are:

| depth (m) | 0 | 1.5 | 5 | 7.5 | 10 | 12.5 | 14 | 16 | 17.5 | 19 | 21 | 24 | 27.9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| deflection (mm) | 24.75 | 25.63 | 28.8 | 30.59 | 31.40 | 31.72 | 32.90 | 34.86 | 35.55 | 35.03 | 32.16 | 23.77 | 10.03 |

The shape is consistent with the top-down sequence: a relatively large top movement
is locked in when the wall deflects before the roof slab is cast at -1.5 m, the
concourse/access slabs restrain the wall at their levels (small kinks/plateaux near
-7.5 and -12.5 m), and the largest bulge develops in the lowest 8.5 m bay between the
concourse slab (-12.5 m) and excavation base (-21 m). The toe moves about 10 mm in
the stiff clays below the base. The maximum is 0.17% of the 21 m excavation depth and
0.84H deep, within the range typically observed for propped/top-down excavations in
soft Bangkok clay (roughly 0.1–0.5% of excavation depth, with the maximum in the final
unsupported bay). The base slab, cast after this stage, would add restraint but does
not change the reported final-excavation-stage quantity.
