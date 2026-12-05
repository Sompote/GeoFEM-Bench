# Settlement under a flexible circular load on an elastic half-space

**Software:** Tellus3D 0.1.0 (3D FE, 10-node quadratic tetrahedra), driven through its MCP server; Python for pre- and post-processing.

## 1. Problem and model

- Load: uniform vertical pressure q = 100 kPa on a circle of radius a = 1 m at the surface. The load is flexible (a traction with no structural element).
- Soil: homogeneous, isotropic, linear elastic, with E = 20 000 kPa and ν = 0.3. It is weightless (γ = 0) and dry, with the water table set far below the model. The initial stress is therefore zero, and the single loading phase gives the elastic response directly. The `linear_elastic` model was used, so plasticity plays no part (0 plastic points).
- Geometry: a **quarter model** that uses the two vertical symmetry planes x = 0 and y = 0. It covers 0 ≤ x, y ≤ L and −L ≤ z ≤ 0, with L = 10, 20 and 40 m.
- Boundary conditions: rollers (normal fixed) on the symmetry planes and the far sides, and a fully fixed base. Tellus3D has no infinite elements, so the truncation effect was removed by a domain-size study (§3).
- Load geometry: Tellus3D surface loads are rectangles. I modelled the quarter circle as a staircase of **8 rectangular strips**. The staircase is symmetric about the 45° line, and its corners lie on a circle of radius 1.032 m. That radius was chosen so the loaded area is exactly π/4 m² per quarter, which makes the total force exactly π·a²·q = 314.16 kN. Strip breakpoints (m): 0, 0.179, 0.353, 0.516, 0.663, 0.790, 0.894, 0.970, 1.016. Because x and y share the same breakpoints, no very thin slices appear in the structured grid. An earlier version with arbitrary strip heights produced 0.016 m slices, and I dropped it.
- Loading: one phase (`Load`) applies −100 kPa on all strips. Since the model is linear, the step count (4) does not matter.

## 2. Mesh and convergence

The mesh is a structured grid of tetrahedra. I used two kinds of mesh:

| Mesh (L = 20 m) | Elements | u_z centre (mm) |
|---|---|---|
| uniform h = 2.0 m (old staircase) | 19 440 | 8.224 |
| uniform h = 1.0 m (old staircase) | 90 720 | 8.725 |
| uniform h = 0.7 m (old staircase) | 225 504 | 8.805 |
| uniform h = 0.7 m (final staircase) | 225 504 | 8.793 |
| graded: 0.2 m in a 1.5 m box, 0.5 m in a 5 m box, 2 m beyond | 100 602 | 8.773 |

The FE displacement converges from below, as expected for a displacement-based formulation. The graded mesh comes within 0.2 % of the 0.7 m uniform mesh at under half the element count, so I used it for the domain study. A uniform 0.5 m mesh (508 000 elements) exceeded the available memory and could not be run. Based on the trend in the table, I estimate the remaining discretisation error at about −0.3 to −0.5 % (results slightly low).

## 3. Domain-size (truncation) study, graded mesh

| L = lateral extent = depth (m) | Elements | u_z centre (mm) | u_z at node (1, 0, 0) (mm) |
|---|---|---|---|
| 10 | 52 272 | 8.449 | 5.281 |
| 20 | 100 602 | 8.773 | – |
| 40 | 271 062 | 8.936 | 5.766 |

Each time L doubles, the difference halves (0.324 → 0.163 mm). The truncation error is therefore proportional to 1/L, which is what you expect from the 1/R decay of the Boussinesq far field. Richardson extrapolation to L → ∞ gives u_c = 2·8.936 − 8.773 = **9.099 mm**, and the 10/20 m pair gives 9.097 mm, which agrees. The truncation shift is practically uniform over the loaded area: between L = 10 and 40 m it was +0.487 mm at the centre and +0.485 mm at the edge. The same +0.163 mm correction is therefore applied at the edge. A direct L = 80 m run (319 000 elements) did not finish within the solver's 30-minute time limit, so the extrapolation rests on the three domains above. The fact that the 1/L trend holds across all three supports it.

## 4. Edge value

Near r = a the surface settlement changes steeply, at about 10 mm/m. The staircase boundary lies between r = 0.94 and 1.03 m depending on the direction, so a value read at a single node depends on the angle. On the x-axis the staircase reaches r = 1.016 m, and node (1, 0, 0) gives 5.77 mm. I therefore took a **ring average**: I collected 28 surface nodes with 0.90 < r < 1.10 m at angles from 0 to 45° (the model is symmetric about 45°) and fitted u_z(r) linearly. This gives u(r = 1 m) = 5.652 mm at L = 40 m (data and script: `ring_L40.json`, `ring_avg.py`). Adding the truncation correction gives **5.82 mm**.

## 5. Results

| Quantity | Value |
|---|---|
| settlement_centre | **9.10 mm** |
| settlement_edge | **5.82 mm** |

![plots](settlement_plots.png)

*Left: centre settlement against 1/L with the extrapolation. Right: surface profile along the x-axis at L = 40 m.*

## 6. Plausibility

- The closed-form elastic solution for a flexible circular load gives w₀ = 2qa(1−ν²)/E = 9.10 mm at the centre and w_a = 4qa(1−ν²)/(πE) = 5.79 mm at the edge, a ratio of 2/π = 0.637. My FE results are 9.10 and 5.82 mm, a ratio of 0.64. They agree within 0.1 % at the centre and about 0.5 % at the edge.
- The remaining edge difference comes from the staircase outline and from fitting across a steep gradient. I estimate it at ±1 to 2 %. The FE values were not adjusted towards the closed-form values.
- The settlement profile decays as about 1/r outside the load: 0.98 mm at r = 4 m and 0.75 mm at r = 5 m (these are the L = 40 m values, before the truncation shift).
- The axis displacement at depth decays with depth as expected for a half-space with a rigid base at z = −L.
- Practical lesson: even a 20 m × 20 m quarter model (20 radii to the side and 20 radii deep) under-predicts the centre settlement by about 3.6 %. With a rigid base, a domain size rule of the "3 × footing width" type is not enough for a half-space. Extrapolation in 1/L, or very large domains, is needed.

Files: `circular_load_L40.tellus3d` (model), `tellus3d_report_L40.pdf` (Tellus3D report), `base_model.json`, `make_plots.py`, `ring_avg.py`, `ring_L40.json`, `settlement_plots.png`.
