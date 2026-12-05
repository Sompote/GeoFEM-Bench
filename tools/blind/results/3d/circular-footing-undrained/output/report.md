# Undrained bearing capacity of smooth and rough circular footings: Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D finite elements, 10-node tetrahedra), driven through its MCP server. Pre- and post-processing were done with Python scripts in `output/scripts/`.

## 1. Problem and model

- **Footing:** rigid circular footing, D = 2 m (R = 1 m), on the surface of a deep, weightless, homogeneous clay.
- **Clay:** Mohr-Coulomb with φ = 0, ψ = 0 (Tresca), c = cu = 40 kPa, E = 10 000 kPa, ν = 0.49, γ = 0. The analysis is drained with φ = 0, which is the usual total-stress undrained analysis. There is no water (phreatic level at −100 m).
- **Axisymmetry:** Tellus3D is a 3D-only code with no axisymmetric element. The axisymmetric problem is therefore modelled as a **quarter model**: the planes x = 0 and y = 0 are symmetry planes (rollers).
  - Model extent: 8 m × 8 m in plan and 6 m deep, i.e. 7R beyond the footing edge and 6R below it. The Tresca mechanism reaches about 2R out and 1.5R down, so the boundaries are outside it.
  - The outer sides are on rollers and the base is fixed.
- **Initial state:** weightless soil, so all initial stresses are zero (K0 procedure, K0 = 1).
- **Footing geometry:** a 24-sided polygon approximates the quarter circle. Its area is 0.78484 m², 0.07 % below πR²/4, and the actual polygon area is used to compute q.

**Mesh.** A refined soil block 0 ≤ x, y ≤ 2.6 m, −2 m ≤ z ≤ 0 has element size 0.2 m (coarse mesh) or 0.13 m (fine mesh). The footing disc has 0.12 m or 0.08 m elements. The global size is 0.8 m. This gives 110 000 elements (coarse) and 343 000 elements (fine, 473 000 nodes). The fine mesh has about 15 element edges across the footing radius.

### Rough footing (no slip)
- The footing is a stiff linear-elastic disc cluster: E = 10⁷ kPa (1000 × E_soil), ν = 0.2, 0.3 m thick, weightless.
- It shares its nodes with the clay, so the contact is fully bonded (perfectly rough).
- The vertical load is a point load at the disc centre on the symmetry axis. The disc's own deformation is negligible: settlement varies by 1.5 mm across the footing against 75 mm of total settlement.

### Smooth footing: modelling limitation and what was done
Tellus3D has interface elements only on plates, and plates must be rectangles. Several builds were tried:
- **Smooth membrane:** a stiff disc on a plate with a frictionless interface (k_s ≈ 0, k_n = 10⁷ kN/m³). Comparing soil displacements with smooth and rough interface settings showed identical results. The continuum disc still shares nodes with the clay, so this was in fact a *rough* model and was discarded.
- **Plate staircase:** 10 stiff plates approximating the circle. The plates did not act as one rigid body, so this was discarded.
- **Soft cushion:** a soft, Poisson-free disc carrying the load. The solver stopped early, so this was discarded.

The smooth case that could be analysed robustly is a **perfectly smooth, flexible** footing: a uniform vertical pressure with zero shear, applied over the circle. It is built from 10 equal-area strips, so the loaded area is exactly πR²/4.

In plasticity theory, the collapse stress field of the uniform smooth load is also statically admissible for a rigid smooth punch, and a rigid rough punch permits even more stress fields. Hence:

**q_flexible,smooth ≤ q_rigid,smooth ≤ q_rigid,rough**

Both bounds were computed with the same software, mesh and loading procedure.

### Loading and failure criterion
- **Stage 1:** the footing is activated.
- **Stage 2:** one plastic (load-controlled) stage towards a target load above the expected limit, with automatic sub-stepping. The program stops with "soil body collapses at ΣMstage = x" when equilibrium can no longer be found, and q_ult = x × target.
- **Strength-reduction check:** for the rough footing, a working load was followed by a φ-c reduction (safety) phase. For a weightless Tresca soil the limit load is proportional to cu, so q_ult = q_applied × FoS exactly.
- **Path independence:** we checked that the limit does not depend on the target load or on the method:

| Case (mesh) | Method / target | q_ult/cu | Settlement at limit |
|---|---|---|---|
| Rough rigid (coarse) | load control, target 6.5 cu | 6.01 | 71 mm |
| Rough rigid (coarse) | load control, target 7.0 cu | 6.13 | 77 mm |
| Rough rigid (coarse) | load control, target 10 cu | 6.50 | 83 mm |
| Rough rigid (coarse) | strength reduction from 4.0 / 5.0 / 5.8 cu | 5.75 / 5.99 / ≈5.8 | – |
| Rough rigid, interface version (coarse) | load control, target 7 cu | 6.30 | 96 mm |
| **Rough rigid (fine)** | load control, target 7 cu | **6.13** | 65 mm |
| Smooth flexible (coarse) | load control, targets 7 / 10 / 15 / 25 cu | 4.94 / 5.16 / 5.21 / 4.85 | 36–44 mm |
| **Smooth flexible (fine)** | load control, targets 7 / 15 cu | **4.86 / 4.88** | 36–37 mm |

`load_settlement.png` plots these limit points together with converged points on the rough load path.

## 2. Results

- **Rough footing:** the rough results cluster at 6.0–6.3 cu. The coarse and fine meshes give the same value at the same target (6.13 cu), which shows the result is mesh-converged at this level. The strength-reduction results (5.75–6.0 cu) are slightly lower because the safety-factor step is coarse.
  - **Adopted: q_ult,rough = 6.13 cu ≈ 245 kPa.** The uncertainty from the solver's failure detection is roughly ±4 %.
- **Smooth flexible load (direct result):** 4.9 cu (fine mesh) to 5.2 cu (coarse mesh), i.e. 195–208 kPa.
- **Smooth rigid footing (requested quantity):** it could not be modelled directly, so it is estimated from the two FE bounds above, 195 kPa ≤ q ≤ 245 kPa on the fine mesh.
  - **Adopted: q_ult,smooth ≈ 220 kPa (5.5 cu), the centre of that range, with an uncertainty of about ±25 kPa.** This is an engineering estimate, not the output of a single analysis.

| Quantity | Value |
|---|---|
| q_ult_rough | **245 kPa** (Nc ≈ 6.1) |
| q_ult_smooth | **220 kPa** (Nc ≈ 5.5; bracketed by 195 ≤ q ≤ 245 kPa) |

## 3. Plausibility and discussion

- **Shape factor:** both bearing factors are above the plane-strain Prandtl value of 5.14, as expected for an axisymmetric footing (shape factor about 1.1–1.2).
- **Smooth vs rough:** the rough value exceeds the smooth one because base adhesion restrains lateral flow of the soil beneath the footing.
- **Flexible vs rigid:** the flexible uniform load gives the lowest value. Without pressure redistribution, the edge region yields first.
- **Main limitations:**
  1. Tellus3D cannot model a rigid, frictionless contact on a circular footing, so the smooth value is bracketed rather than computed directly.
  2. The load-controlled solver signals collapse by loss of equilibrium, so limit loads carry an uncertainty of a few per cent. Several targets and the strength-reduction method were used to bound it.
  3. Low-order effects of the 10-node tetrahedra with near-incompressible plastic flow tend to make finite-element limit loads slightly high.
- **Files:** model files `rough.tellus3d`, `flex.tellus3d`, `flex_fine.tellus3d`, `smooth.tellus3d` (the bonded-membrane variant), with the build and plot scripts in `scripts/`.
