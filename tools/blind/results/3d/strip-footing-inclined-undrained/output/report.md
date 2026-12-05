# Rough strip footing on Tresca clay under combined V–H load

**Software:** Tellus3D 0.1.0 (3D FE with 10-node tetrahedra), driven through its MCP server. The project file is `strip_footing_VH.tellus3d`, the scripts are in `scripts/`, and the run data are in `results.json`.

## Result

| Quantity | Value |
|---|---|
| **V_ult** (at H = 50 kN/m = 0.5·B·cu) | **462 kN/m** (V/(B·cu) = 4.62) |

## Model

* **Plane strain from a 3D model.** I modelled a slice 0.5 m thick in y. Both y-faces have roller (normal) supports, which enforces plane strain. The model is x = −8…+8 m (4B on each side of the footing edges) and 6 m deep (3B). The vertical sides are on rollers and the base is fixed. A Tresca mechanism at this load level reaches about 1.5B sideways and less than 1B deep, so these boundaries do not affect it.
* **Footing.** The footing is a block 2 m wide and 0.3 m high, linear elastic with E = 3·10⁷ kPa, i.e. 2000 × the soil stiffness, so it is effectively rigid. It shares nodes with the soil, which makes the base perfectly rough (full bonding, so it can carry adhesion up to cu).
* **Loads.** The vertical load is a uniform pressure on the top of the block, acting through the centre. The horizontal load is a uniform x-traction on the base plane (z = 0), so it acts at the footing base as specified. The applied moment about the base centre is therefore zero.
* **Rotation.** The footing is not mechanically prevented from rotating, because Tellus3D has no prescribed-displacement or rotation-fixity option. Under this load set, though, it carries no moment. Green's mechanism has uniform normal and shear stresses on the base, so its moment about the centre is zero. The zero-moment model therefore matches the no-rotation condition at collapse.
* **Soil.** The clay is a total-stress Mohr–Coulomb model with φ = ψ = 0 (Tresca), c = cu = 50 kPa, E = 15 000 kPa and ν = 0.49. It is treated as "drained", meaning a total-stress analysis with no pore pressures; the water table is below the model.
* **Unit weight.** The task specifies weightless soil. A truly weightless run broke down at about 1 % of the load, because the stresses are zero everywhere at the start. I therefore gave the soil γ = 20 kN/m³ with K₀ = 1, i.e. an isotropic initial stress. For φ = 0 and a level surface, self-weight has no effect on the collapse load, because the gravity work in an isochoric mechanism is zero. I checked this: a run with γ = 200 gave the same load-control result as γ = 20.

## Solution procedure

**Load control did not work.** I first increased V in phases after applying H. Tellus3D's "soil body collapses" check stopped every run at small displacements:
* for the vertical-only case, at 3.9·B·cu, against 2+π = 5.14 from Prandtl;
* the passive wedges were only partly plastic at that point;
* the stopping load depended on the step size.

These load-control limits are therefore numerical artefacts, and I discarded them.

**Strength reduction (φ-c reduction) was used instead.** For a Tresca material the collapse load is proportional to cu. So if a safety phase under loads (V₀, H₀) returns ΣMsf = F, then (F·V₀, F·H₀) lies on the failure envelope. I applied V₀ = 150 kPa and H₀ = 15, 16.5 and 18 kPa in a plastic phase, followed by a safety phase. This gives failure points that bracket H/(B·cu) = 0.5, and I took V_ult from a linear fit through them at h = 0.5. Because the soil is associated (ψ = φ = 0) and perfectly plastic, the collapse load does not depend on the load path.

## Mesh and convergence

| Mesh (size in the zone 7 × 2.5 m under the footing / elsewhere) | Elements | V/(B·cu) for V only (exact 5.14) | V/(B·cu) at h ≈ 0.5 |
|---|---|---|---|
| 0.15 m / 0.5 m | 65 550 | 5.33 (+3.7 %) | 4.73 (interpolated) |
| 0.10 m / 0.4 m | 173 350 | 5.29 (+2.8 %) | **4.62** |

* **Mesh.** Refining the mesh lowers the result, as expected for displacement-based elements, which over-predict collapse loads. The finer mesh still sits about 3 % above the exact value for the vertical-only case.
* **Scatter.** The individual safety factors scatter by about ±2 %, which is the resolution of the c-reduction search.
* **Poisson's ratio.** On the coarse mesh, ν = 0.49 caused volumetric locking: the vertical-only capacity came out at 5.78, 12 % high. On the fine mesh the ν = 0.49 and ν = 0.3 runs at h = 0.513 gave identical results (F = 1.553 for both). The reported value therefore holds for the specified parameters.

Failure points from the fine mesh (V₀ = 150 kPa):

| H₀ (kPa) | ν | Msf | H/(B·cu) | V/(B·cu) |
|---|---|---|---|---|
| 0 | 0.30 | 1.763 | 0 | 5.29 |
| 15 | 0.30 | 1.551 | 0.465 | 4.65 |
| 16.5 | 0.30 | 1.553 | 0.513 | 4.66 |
| 16.5 | 0.49 | 1.553 | 0.513 | 4.66 |
| 18 | 0.30 | 1.484 | 0.534 | 4.45 |

![V-H envelope](VH_failure_envelope.png)

## Plausibility

* **Comparison with theory.** The closed-form lower/upper bound for a rough strip on Tresca soil (Green 1954, also Bransby & Randolph 1998) is V/(B·cu) = 1 + π/2 + arccos h + √(1−h²). At h = 0.5 this gives 4.48, i.e. 448 kN/m. I computed it only for comparison; it was not used to set the answer.
* **Error.** The FE value of 4.62 is 3 % higher. That matches the 2.8 % over-prediction of the same mesh for the vertical-only case, where the exact answer is known.
* **Reduction from pure vertical load.** The FE capacity drops by about 13 % from pure vertical load to h = 0.5, against 13 % in theory.
* **Likely bias.** A further mesh refinement would probably move the result 1–3 % lower, towards about 450 kN/m. I report the direct, unadjusted result of the finest mesh: **V_ult ≈ 462 kN/m**.
