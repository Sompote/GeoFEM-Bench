# Upward seepage through a two-layer soil column — Tellus3D steady-state seepage

**Software:** Tellus3D 0.1.1 (Tellus application / MCP server, 10-node tetrahedra, steady-state groundwater flow option). Model file: `two_layer_column.tellus3d`.

## 1. Problem
The column is 5 m high: 2 m of sand (k = 1e-5 m/s) on top of 3 m of silty clay (k = 1e-7 m/s). The total head at the base is 5 m higher than at the top, so water flows upwards. The results to report are the Darcy velocity q and the head loss across the sand.

## 2. Model
**Orientation.** Tellus3D sets fixed-head boundaries through "water bodies" (pools). A pool is a plan rectangle with a head, and it acts on exposed soil faces. It cannot be put on the bottom face of the model. For that reason the column was modelled lying on its side, as a 1 × 1 m prism along x:
- x = 0–3 m: silty clay. This is the column base side.
- x = 3–5 m: sand. This is the column top side.

For steady saturated Darcy flow the governing equation, div(k grad h) = 0, contains only the total head h. Elevation enters only through the boundary heads. So turning a confined, fully saturated 1D column on its side does not change q or the head distribution, provided the boundary heads are the same.

**Boundary conditions.**
- Pool "Base" at x < 0: h = 15 m.
- Pool "Top" at x > 5: h = 10 m.
- This gives Δh = 5 m. The datum is arbitrary, and both heads are well above the soil, so the soil stays fully saturated.
- Faces y = 0, y = 1 and z = 0 are no-flow (the default).

**Impermeable cap.** In a first run the free top face (z = 1 m) acted as a seepage face (h = z), which made the flow 2D and wrong. That run was discarded. The final model has a 0.5 m cap over the whole column with k = 1e-10 m/day. This is 10⁸ times less than the clay, so it behaves as a no-flow boundary. Results confirm this: the head is uniform over each cross-section to 1e-9 m.

**Materials.** Permeabilities were entered in m/day: sand 0.864, clay 0.00864, both isotropic. Flow is the only physics of interest. Stiffness and strength (linear elastic, defaults) do not affect the seepage result.

**Stages.**
- Initial phase: gravity.
- One plastic phase with steady-state seepage between the two pools. No loads were applied.

## 3. Mesh and convergence
Element size 0.25 m gives 5220 quadratic tetrahedra (8337 nodes). A check with 0.5 m elements (630 elements) gave the same interface head to 1e-10 m.

This is expected. The exact head field is piecewise linear and the layer interface coincides with element faces, so quadratic elements reproduce it exactly. The result is therefore mesh-independent. The problem is steady, so there is no time stepping.

## 4. Results

| Location (column elevation above base) | FE head (m, relative to top) | Exact (m) |
|---|---|---|
| 0 (base) | 5.000 | 5.000 |
| ≈1.0 (clay) | 3.374 | 3.355* |
| 3.0 (clay/sand interface) | 0.033113 | 0.033113 |
| 4.0 (sand) | 0.016556 | 0.016556 |
| 5.0 (top) | 0.000 | 0.000 |

*The FE node is at 0.982 m. The exact value at that node is 3.374 m.

**Derived quantities.**
- Head loss across the sand: Δh_sand = 10.033113 − 10 = **0.03311 m**.
- Specific discharge: q = k_sand · Δh_sand / L_sand = 1e-5 × 0.033113 / 2 = **1.656e-7 m/s**, upwards.
- The clay gives the same q: 1e-7 × 4.96689 / 3 = 1.656e-7 m/s, so continuity holds.

![head profile](head_profile.png)

## 5. Plausibility
The layers act in series. The exact solution is:
- q = Δh / (L_s/k_s + L_c/k_c) = 5 / (2e5 + 3e7) = 1.6556e-7 m/s.
- Δh_sand = q · L_s/k_s = 0.03311 m.

The FE results agree to 6 significant figures.

Physically, the clay is 100 times less permeable and 1.5 times thicker than the sand. Its flow resistance (3e7 s) is therefore 150 times that of the sand (2e5 s), so 99.3 % of the 5 m head is lost in the clay. Only 0.7 % (3.3 cm) is lost in the sand.

The hydraulic gradient in the sand is very small: i = 0.0166. Upward seepage therefore poses no risk of heave in the sand. The clay carries a gradient of i = 1.656, which exceeds the critical gradient of about 1. Heave or uplift of the clay would need to be checked against the weight of the overburden at the base.
