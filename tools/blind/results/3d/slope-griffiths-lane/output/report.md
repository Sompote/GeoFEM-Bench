# Factor of safety of a homogeneous slope (Griffiths & Lane 1999, Example 1)

**Software:** Tellus3D 0.1.1 (Tellus 0.1.1), driven through its MCP server. Solid elements are 10-node tetrahedra, and the strength reduction is a phi-c reduction (ΣMsf).

## Model
- **Geometry:** slope height H = 10 m, face 2H:1V. The toe is at (x = 0, z = 0) and the crest at (x = 20, z = 10). With depth factor D = 1, the base of the model is at toe level and no foundation soil is modelled. The crest plateau runs to x = 70 m, i.e. 50 m (5H) behind the crest. A 50 m domain (30 m = 3H behind the crest) was also run as a check. In front of the toe there is no soil, because the toe lies on the firm base.
- **Plane strain:** a slice 1 m thick (y = 0–1 m) with roller (normal) boundaries on both y faces, so u_y = 0 everywhere and the model is plane strain.
- **Boundary conditions:** base fully fixed (firm stratum). The vertical rear face at x = 70 has rollers. The slope face and crest are free.
- **Initial state and loading:** gravity loading (the "gravity" initial-phase method suits sloping ground), then a plastic nil step. Strength reduction comes after that. There is no water (phreatic level set far below the model).

## Material (Mohr–Coulomb, drained)
| E | ν | γ | c' | φ' | ψ |
|---|---|---|---|---|---|
| 1e5 kPa | 0.3 | 20 kN/m³ | 10 kPa | 20° | 0° (non-associated) |

## Procedure and mesh
1. **Automatic phi-c reduction** in Tellus3D's safety phase, with c' and tan φ' divided by the same factor ΣMsf.
2. **Manual strength reduction (bracketing):** reduced parameters c'/F and atan(tan φ'/F) are put in directly. The check is whether gravity can be fully applied (ΣMstage = 1) or the soil body collapses. Collapse here means the equilibrium iterations fail to converge and a mechanism forms. This is the same non-convergence criterion that Griffiths & Lane used.

Two reasons led me to base the answer on the manual bracket. First, the automatic search gave values between 1.34 and 1.41 depending on the mesh. Second, some of those runs stopped after only 4–5 steps with small displacements, which suggests the automatic stepping is sensitive to when iterations stall. The bracket is a direct and reproducible test.

| Domain behind crest | Element size | Elements | Automatic ΣMsf | Manual bracket (stable / collapse) |
|---|---|---|---|---|
| 30 m | 1.0 m | 2 970 | 1.402 | – |
| 30 m | 0.7 m | 8 940 | 1.400 | – |
| 30 m | 0.6 m | 10 132 | 1.350 | – |
| 30 m | 0.5 m | 24 360 | 1.350 | 1.34 / 1.36 (collapse at ΣMstage 0.995) |
| 30 m | 0.4 m | 56 950 | 1.344 | – |
| 50 m | 0.5 m | 34 320 | 1.414 | 1.37 / 1.38 (collapse at 0.991) |
| 50 m | 0.4 m | 78 925 | 1.350 | 1.36 / 1.37 (collapse at 0.991) |

- **Mesh trend:** the coarse meshes (≥ 0.7 m) over-predict at about 1.40, as low-order and coarse tetrahedral meshes are too stiff. With 0.4–0.6 m elements (25–40 elements over the slope height) the limit is 1.34–1.38.
- **Domain size:** going from 3H to 5H behind the crest changes the result by about 0.01–0.02, which is the same size as the scatter between different unstructured meshes. The failure surface ends well inside both domains (see the figure), so the boundary does not control it.

## Result
**Factor of safety F = 1.36**, with an estimated band of ±0.02 from the manual brackets on the finest meshes. The automatic SRM values on fine meshes (1.344–1.35) are consistent with this.

Failure mechanism (incremental displacement in the safety phase, 0.4 m mesh): `failure_utot_h0.4.png`. Plastic points: `failure_plastic_h0.4.png`. The mechanism is a single circular toe failure. It leaves the face at the toe and reaches the crest surface about 2–4 m behind the crest edge.

## Plausibility
- For this geometry (2:1, c'/γH = 0.05, φ' = 20°), Bishop/Spencer limit-equilibrium analysis typically gives about 1.38, and the reference FE solution is about 1.4. The present value of 1.36 sits slightly below these. That is expected when using fine meshes with zero dilatancy and a sharp toe corner on a rigid base, where plastic zones start early.
- The mechanism is a toe circle, which is the expected mode for a slope with D = 1.
- Gravity displacements are small and elastic away from the toe, as expected.

**Limitations:** the 3D tetrahedral mesh is unstructured, so different meshes scatter by about ±0.01–0.02. The value reported is the mean of the brackets from the finest meshes. Files: `slope_griffiths_lane.tellus3d` (model with the original parameters, 50 m domain behind crest, 0.5 m mesh) and the two PNGs.
