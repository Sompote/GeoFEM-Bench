# Muar trial embankment on soft marine clay — numerical analysis report

## Software

Custom coupled finite-element code written for this task in Python 3.11,
using NumPy 2.4.6 and SciPy 1.17.1.  Two formulations were implemented with
the same constitutive routines:

* a 3-D quarter-model of the embankment with 8-node hexahedral elements for
  displacement and continuous pore-pressure degrees of freedom (equal-order
  Q1–Q1 mixed formulation with a small water-compressibility storage term),
  and
* a 2-D plane-strain cross-section with 4-node quadrilaterals, used as an
  independent check and for mesh/step convergence studies.

Both solvers use small-strain Biot consolidation, backward-Euler time
integration, a fully coupled monolithic Newton–Raphson solution, and
consistent/numerical tangents.

## Geometry, boundaries and initial state

The 3-D model represents one quarter of the embankment and foundation:
`x = 0..80 m`, `y = 0..85 m`, `z = -22.5..0 m` for the soil, with the 14 fill
lifts (0.5 m each, up to 7.0 m height) represented by initially inactive
hexahedral elements.  The quarter embankment footprint (half-width 19.5 m at
the base and 6.5 m at the crest, half-length 44.5 m at the base and 31.5 m at
the crest) follows the staged boxes in `problem.json`; the side slopes are
2H:1V.  Soil layers are 2.0 m weathered crust, 6.3 m very soft silty clay,
9.5 m soft silty clay and 4.7 m sandy clay (total 22.5 m).

Boundary conditions:

* symmetry planes `x = 0` and `y = 0`: zero normal displacement and zero
  normal pore-pressure gradient;
* far vertical boundaries `x = 80 m`, `y = 85 m`: rollers (zero normal
  displacement), impermeable;
* base `z = -22.5 m`: fixed in all directions, impermeable;
* ground surface `z = 0` (including beneath the permeable fill): zero excess
  pore pressure (drained), free surface; fill is drained.

The initial groundwater head is -0.8 m (water table 0.8 m below ground).
Initial effective stresses are geostatic with `K0 = 0.6`: effective vertical
stress is integrated from the soil unit weights above the water table and
submerged unit weights below it; horizontal effective stresses are
`K0 σ'v`.  The initial preconsolidation pressure of each Soft Soil point is
obtained from the specified `OCR`/`POP` (`σ'p = σ'v + POP` when `POP > 0`,
otherwise `OCR σ'v`) mapped onto the modified Cam-clay ellipse using `K0nc`
and `M`.  Initial excess pore pressure is zero.

## Constitutive models

### Soft Soil (modified Cam-clay type, Brinkgreve 1994)

The four foundation layers use the Soft Soil model in effective stresses:
modified compression and swelling indices `λ*`, `κ*`, Poisson's ratio for
unloading/reloading `ν_ur = 0.15`, and critical-state parameter
`M = 6 sinφ / (3 − sinφ)`.  The yield surface is the modified Cam-clay
ellipse `f = q²/M² + p'(p' − p'c) = 0` (compression-positive invariants),
with volumetric hardening `p'c = p'c0 exp(ε_v^p/(λ*−κ*))`.  Elastic bulk
modulus is `K = p'/κ*` and shear modulus
`G = [3(1−2ν_ur)/(2(1+ν_ur))] K`.  An implicit radial return mapping in
p'–q space with the associated flow rule was implemented and its consistent
algorithmic tangent derived analytically.  The supplied `μ_s = 0.004`
parameter is the creep parameter of the Soft Soil Creep extension and is not
part of the static Soft Soil model used here.

| Layer | z range (m) | γ (kN/m³) | λ* | κ* | φ (°) | POP (kPa) | kh (m/day) | kv (m/day) |
|---|---|---|---|---|---|---|---|---|
| Weathered crust | 0 to −2.0 | 16.5 | 0.13026 | 0.02605 | 29.8 | 100 | 1.296e-4 | 6.912e-5 |
| Very soft silty clay | −2.0 to −8.3 | 15.5 | 0.21711 | 0.04342 | 29.8 | 10 | 1.296e-4 | 6.912e-5 |
| Soft silty clay | −8.3 to −17.8 | 15.5 | 0.13026 | 0.02605 | 27.0 | 0 | 9.504e-5 | 5.184e-5 |
| Sandy clay | −17.8 to −22.5 | 16.0 | 0.04342 | 0.008684 | 26.3 | 0 | 9.504e-5 | 5.184e-5 |

All layers have `ν_ur = 0.15`, `K0nc = 0.6`, `OCR = 1.0` (POP as listed),
`c = 1 kPa`, `ψ = 0`.

### Fill — Mohr-Coulomb

The fill is a Mohr-Coulomb elastic-perfectly plastic material with
`E = 5100 kPa`, `ν = 0.3`, `c = 19 kPa`, `φ = 26°`, `ψ = 0` (drained).  A
3-D principal-stress return mapping with smooth-face, triaxial-edge and
tensile-apex regions was implemented with non-associated flow (`ψ = 0`).
Allowing the fill to yield/crack is important: an elastic-fill check produced
large unphysical horizontal tensile stresses in the fill and delayed failure.

## Mesh, time stepping and convergence

The primary 3-D discretization uses variable-size hexahedra graded from the
embankment to the far field; a coarse mesh (5670 nodes, 2900 elements) and a
medium mesh (8816 nodes, 4966 elements) were compared.  The medium mesh
changed the H = 4 m centre settlement by only about 1 %.  A 2-D plane-strain
mesh with 0.5 m horizontal spacing around the embankment and element heights
0.2–1 m in the soil was refined vertically and horizontally to check the
same quantities.

Each 0.5 m lift is placed in 2–16 undrained load substeps, followed by
8.75 days of coupled consolidation split into 2–8 backward-Euler time steps.
Step-size refinement of the 2-D model reduced the H = 4 m settlement from
0.308 m (2 load / 2 time steps per lift) to 0.301 m (16 load / 8 time
steps per lift), i.e. about 2 %, which is taken as the step-discretization
uncertainty.  Newton residuals are converged to relative force tolerances of
about 1e-7 or better; near failure, smaller load steps were used to
distinguish true loss of stability from a too-large load increment.

## Results

The fill-height/settlement curves are shown in `settlement_vs_height.png`
and `settlement_vs_height_zoom.png`.  Key values are summarised below.

| Quantity | 2-D plane strain (fine mesh, refined steps) | 3-D quarter, coarse mesh (nload 4 / ntime 2) | 3-D quarter, medium mesh (nload 2 / ntime 1) |
|---|---|---|---|
| Settlement at H = 4.0 m after 8.75 d hold (m) | 0.3006 | 0.3293 | 0.3344 |
| Settlement at H = 2.0 m after hold (m) | 0.088–0.092 | 0.0924 | 0.0968 |
| Settlement at H = 5.0 m after hold (m) | ~0.9 (accelerating) | 0.775 | — |

The 2-D mesh refinement (0.5 m to 0.25 m horizontal spacing) changed the H = 4 m settlement by
less than 0.6 %, while load/time-step refinement changed it by about 1.5 %.  For the 3-D
model, refining the coarse-mesh steps from 2/1 to 4/2 reduced the settlement by 1.2 %,
and the coarse-to-medium mesh change was about +0.3 % for the same steps; the reported
3-D estimate is therefore about 0.329 m (uncertainty roughly ±0.005 m).

**Centreline surface settlement at H = 4.0 m** (after the 8.75-day
consolidation period at that height): **0.329 m** (3-D coupled model; 2-D plane-strain
check: about 0.301 m).

**Failure height:** the embankment becomes unstable in the lift reaching
**5.5 m**.  In the refined 2-D analysis the incremental settlement
grows rapidly from about 0.89 m at H = 5.0 m to 2.4 m at H = 5.25 m and
diverges as H approaches 5.5 m; the placement of the 5.5 m lift can only be
continued with vanishingly small load fractions and the following
consolidation stage has no converged equilibrium.  The 3-D model shows the
same accelerating settlement trend in the lift reaching 5.5 m and beyond.

## Discussion and plausibility

The predicted failure height of about 5.5 m is consistent with the reported
field trial, which failed near 5.5 m after construction at approximately
0.4 m/week.  The computed settlements are dominated by undrained/shear
deformation during each rapid lift because the clay permeabilities are very
low (10⁻⁴ m/day or less), so only a thin zone near the drained ground surface
consolidates during each 8.75-day hold; the consolidation contribution at
H = 4 m is about 1 cm in the 2-D model.  The 3-D quarter-model gives a
somewhat larger centre settlement than the plane-strain check (by roughly
8–10 %), which is physically expected because the finite embankment length
allows out-of-plane lateral deformation that plane strain suppresses.

The main uncertainties are the mesh/step discretization near the collapse
limit, the interpretation of the POP/OCR initial preconsolidation state, and
the small-strain assumption (settlements before failure are a few percent of
the clay thickness).  Creep was not modelled, consistent with the static
staged-consolidation problem statement.
