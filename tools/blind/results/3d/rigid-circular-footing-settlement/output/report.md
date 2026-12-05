# Settlement of a rigid, smooth circular footing on an elastic half-space

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra, direct cuDSS/Cholesky solver), driven through its MCP tools; pre-processing with the Python script `gen2.py`.

**Result:** footing settlement **w ≈ 7.1 mm** (estimated uncertainty about ±3 %).

## 1. Model

| Item | Choice |
|---|---|
| Geometry | Quarter model (x ≥ 0, y ≥ 0) using the two vertical symmetry planes. Footing radius a = 1 m. |
| Soil | Homogeneous, weightless, linear elastic: E = 20 000 kPa, ν = 0.3 |
| Footing | Quarter-cylinder block, 0.5 m thick, linear elastic E = 2·10⁸ kPa (10⁴ × E_soil, so effectively rigid), weightless. The plan is a 24- to 32-segment polygon split into concentric ring sectors (see §3). |
| Smooth base | A 0.03 m thick interlayer between the block and the soil: E = 300 kPa, ν = 0.49999, so G = 100 kPa and K = 5·10⁶ kPa. It carries the normal contact stress with negligible compression (< 0.01 mm), but almost no shear: the soil surface under the footing is free to move inward (u_r up to 0.7 mm at the edge). The plate-interface option in Tellus3D had no effect for a horizontal slab under a volume (identical results with smooth and rough interface settings), so it was not used. |
| Load | Point load P/4 = 78.54 kN (P = 100 kPa · π · 1² = 314.16 kN) at the block axis, applied in one phase. A rigid block makes the result independent of how the load is distributed. |
| Boundaries | Symmetry planes and far sides: normal displacement fixed; base: fully fixed; ground surface: free |
| Initial state | Weightless soil, no water (phreatic level far below the model); K0 phase with zero stress |
| Analysis | One linear-elastic phase (the 4 load steps are irrelevant for linear behaviour) |

## 2. Mesh and domain

The mesh is graded with nested soil clusters that do not overlap (each shell is an L-shaped prism plus a slab):

* 0.07–0.1 m near the footing (to 1.6 m)
* 0.2–0.3 m (to 3 m)
* 0.6–0.8 m (to 8 m)
* 2.5 m (to 25 m)
* 5 m (to 50 m)
* 5–10 m beyond that

The quarter domain is L × L in plan and L deep, with L = 25, 50 or 100 m (25a to 100a). Models have 0.2 to 0.57 million elements.

## 3. Modelling problems found and resolved (justification of the final model)

1. **Structured-grid refinement zones** (`refine`) were silently coarsened to about 0.5 m at the footing, so they could not resolve the footing edge. Local soil clusters were used instead.
2. **The footing polygon as one cluster** is meshed as a fan of slender triangles from the centre (72 elements). That forced a poor soil-surface mesh under the footing, and the result depended on the domain mesh (6.1 to 6.7 mm). Splitting the footing into 6 to 9 concentric ring sectors removed this: the soil surface under the footing now settles uniformly (±0.5 %).
3. **Plausibility of the contact stress:** with the final model, σ_zz under the footing is 50 kPa at r = 0.3a and 68 kPa at r = 0.6a. The exact rigid-punch distribution P/(2πa√(a²−r²)) gives 52 and 63 kPa.

## 4. Results (settlement of the top of the rigid block, mean of centre and edge nodes)

| Run | L [m] | Base | Near-field mesh | w [mm] |
|---|---|---|---|---|
| E25_s | 25 | smooth (G_layer = 100 kPa) | 0.1 m, 6 rings | 7.12 |
| E50_s | 50 | smooth (G = 100 kPa) | 0.1 m, 6 rings | 7.28 |
| E100_s | 100 | smooth (G = 100 kPa) | 0.1 m, 6 rings | 7.30 |
| E50_s900 | 50 | interlayer G = 300 kPa | 0.1 m, 6 rings | 7.10 |
| E50_r | 50 | rough (block bonded) | 0.1 m, 6 rings | 6.56 |
| **F50_s** | 50 | smooth (G = 100 kPa) | **0.07 m, 9 rings, finer shells** | **7.04** |

* **Domain:** going from L = 50 m to 100 m changes w by only +0.02 mm (+0.3 %). So 50a to 100a is enough, and the truncation is about +0.02 to 0.05 mm.
* **Mesh:** refining the near field (0.1 → 0.07 m, 6 → 9 rings) changed w from 7.28 to 7.04 mm (−3 %). The coarser model was spuriously flexible in the squeeze of the thin interlayer. The fine mesh is taken as the best estimate.
* **Interlayer:** the interlayer's shear stiffness still restrains the soil surface slightly. A stiffer interlayer (G = 300 kPa) lowers w by 2.5 %, so the ideal frictionless value lies slightly above the G = 100 kPa value.
* **Best estimate:** fine-mesh value 7.04 mm, plus the domain correction (+0.03 mm), plus a small allowance for residual interlayer shear. This gives **w ≈ 7.1 mm**.

The spread over all credible smooth runs (7.0 to 7.3 mm) gives an uncertainty of about ±3 %.

## 5. Plausibility

* Elastic theory for a rigid circular punch on a half-space gives w = P(1−ν²)/(2aE) = 314.16·0.91/(2·1·20 000) = 7.15 mm. This is the same as π q a (1−ν²)/(2E), i.e. 0.79 × the centre settlement of a flexible footing. The FE value of 7.1 mm agrees with it within about 1 %.
* The rough-base model (6.56 mm at L = 50 m) is stiffer, as expected: base friction prevents the inward surface movement. Its difference from the smooth model is larger than theory predicts (about 3 % for ν = 0.3). This reflects the coarse resolution of the oscillatory edge singularity of the bonded case, which was not refined further.
* The surface settlement outside the footing decays roughly like (2/π)·w·asin(a/r), e.g. 2.15 mm at r = 2a against 2.38 mm theory. It is slightly lower because of the fixed far boundaries.
* Contact stresses follow the rigid-punch distribution (concentrated at the edge), and the footing tilts by less than 0.5 % of w.

## Files

* `gen2.py`: generator for the project files.
* `E*_s.tellus3d`, `F50_s.tellus3d`: the runs in the table.
* `superseded/`: earlier variants (single-polygon footing, refinement zones) that were rejected for the reasons in §3.
