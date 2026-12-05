# Mandel's problem (Mandel–Cryer effect): Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra, coupled Biot consolidation), run through its MCP server. Post-processing is in `postprocess.py`.

## 1. Model

**Problem.** A plane-strain specimen 2 m wide and 2 m high sits between rigid, smooth, impermeable plates. At t = 0 a force of 200 kN/m (mean 100 kPa) is applied to the top plate and held constant. The sides are free of stress and free-draining. The skeleton is linear elastic (E = 10 000 kPa, ν = 0.2), k = 1e-8 m/s, γw = 9.81 kN/m³, and there is no self-weight.

**Why the model is rotated.** In Tellus3D the ground surface always drains. That rules out putting the impermeable loaded plate on top. Also, the "normal" (roller) condition on the model *bottom* acts as fully fixed (I checked this in a first trial). So the specimen is rotated 90°:

| Tellus3D axis | Physical meaning | Extent | Boundary |
|---|---|---|---|
| x | loading direction (specimen height) | 0 – 1 m: half height, using symmetry | x = 0: roller and impermeable (mid-height symmetry plane). x = 1: rigid plate, see below |
| z | specimen width | 0 – 2 m: full width | top z = 2 (ground surface) and bottom z = 0: stress free and drained (u = 0) |
| y | out-of-plane direction | 0 – 0.1 m slice | rollers on both faces, impermeable, so plane strain |

- **Rigid smooth plate.** A plate element at x = 1 m (E = 1e8 kPa, d = 0.5 m, weightless) joined to the soil by an interface with c = 0, φ = 0, k_s = 10 kN/m³ and k_n = 1e8 kN/m³. This makes the contact frictionless and the plate effectively rigid. The plate face is impermeable (closed side). The load is a side traction of 100 kPa over the 2 m face, i.e. 200 kN/m.
- **Rigid-body support.** With both z faces free, the model needs one vertical support. By symmetry u_z = 0 on the mid-width plane z = 1, so the nodes on the line x = 0, z = 1 are pinned. This is exact, and it does not affect the solution.
- **Plate behaviour check.** Across the face, the plate displacement varies by less than 0.15 % (u_x = 8.961–8.975 mm at 24 h). The undrained pore pressure is uniform (49.2–49.3 kPa), which is the expected Mandel initial state.

**Water and initial state.** There is no self-weight (γ_unsat = 0) and no hydrostatic pressure. The phreatic level is put below the model so that only excess pore pressure exists, and K0 initial stresses are zero.

**Material.** Linear elastic, E = 10 000 kPa, ν' = 0.2, "undrained" drainage type (Biot coupling).
- Tellus3D models the pore fluid with a bulk modulus K_w/n set from ν_u = 0.495, and this cannot be changed. It is close to, but not exactly, incompressible water and grains (Skempton B = 0.987 instead of 1).
- **Permeability: a units correction.** A check of hydrostatic pore pressure showed that Tellus3D uses γw = 10 kN/m³ internally (20.0 kPa at 2 m depth). Darcy flow is governed by k/γw. So to model the stated k = 1e-8 m/s with γw = 9.81 kN/m³, I entered k = 1e-8 × 86400 × 10/9.81 = 8.807e-4 m/day. This is a conversion of the given data into the program's units, not calibration. Without it, consolidation runs 1.9 % slower (see the convergence table).

**Stages.**
1. Initial (K0, all zero).
2. Load applied in a plastic (undrained) step: the t = 0⁺ state.
3. 26 consolidation phases ending at t = 0.25, 0.5, 1, 2, 3, …, 24 h. Each phase is 1 h long except the first three. Tellus3D subdivides each phase automatically into 17–21 time steps.

## 2. Mesh and time-step convergence

| Run | Element size | Phases (time steps) | k entered [m/day] | p_c(1 h) [kPa] | p_c(24 h) [kPa] | ε_v(24 h) |
|---|---|---|---|---|---|---|
| A | 0.10 m | 1 h + one 23 h phase (17 + 22 steps) | 8.64e-4 | 53.54 | 15.27 | 0.008897 |
| B | 0.10 m | 11 phases, 1–3 h each | 8.64e-4 | 53.54 | 14.13 | 0.008951 |
| C | 0.10 m | 26 phases, ≤1 h each | 8.64e-4 | 53.53 | 14.04 | 0.008955 |
| D | 0.05 m (9 840 elements) | 26 phases, ≤1 h each | 8.64e-4 | 53.44 | 14.04 | 0.008948 |
| **Final** | **0.05 m** | **26 phases, ≤1 h each** | **8.807e-4** | **53.47** | **13.62** | **0.008968** |

- **Time step.** The program's step control loses accuracy over long phases (run A, a 13 % error at 24 h, from implicit time integration with large steps). Going from 1–3 h phases to 1 h phases changes p(24 h) by only 0.6 %, so the time discretisation is converged.
- **Mesh.** Halving the element size from 0.10 to 0.05 m changes the results by less than 0.2 %, so the mesh is converged.

## 3. Results

![results](mandel_results.png)

| Quantity | Tellus3D | Exact Mandel, ν_u = 0.495 (fluid as in Tellus3D) | Exact Mandel, incompressible |
|---|---|---|---|
| p_centre at t = 0⁺ | 49.3 kPa | 49.1 kPa | 50.0 kPa |
| **p_centre_1h** | **53.47 kPa** | 53.48 kPa | 54.53 kPa |
| p_centre peak (≈2 h) | 54.18 kPa | – | – |
| **p_centre_24h** | **13.62 kPa** | 13.56 kPa | 13.41 kPa |
| **vertical_strain_24h** | **0.008968** | 0.008968 | 0.008975 |

Vertical strain is the plate displacement divided by the half-height, which equals plate displacement over the full height. Compression is positive.
- Undrained strain: 0.00606.
- Fully drained limit: σ(1 − ν²)/E = 0.0096.

The exact solutions (Abousleiman et al. 1996 form) were evaluated only to check the FE results after the runs. Every reported number comes from the Tellus3D analysis.

## 4. Discussion

- **The Mandel–Cryer effect is reproduced.**
  - The specimen first drains and softens near the free sides. Load then transfers to the stiffer, still undrained core, so the centre pore pressure rises from 49.3 kPa to a peak of 54.2 kPa at about 2 h. It is 53.5 kPa at 1 h, about 8 % above the initial value.
  - After that it decays: it is 13.6 kPa at 24 h (T = c·t/a² ≈ 0.98 with c ≈ 1.13e-5 m²/s).
  - Pore pressure is uniform along the loading direction, as the theory requires (53.47 / 53.48 / 53.46 kPa at x = 0, 0.5 and 1 m).
- **Agreement with theory.** Against the exact solution with the same slightly compressible fluid, the FE results agree to within 0.5 %.
- **Remaining difference.** The difference from the ideal incompressible solution is about −2 % at 1 h and +1.6 % at 24 h. It comes from Tellus3D's fixed ν_u = 0.495 fluid model (B = 0.987), not from the mesh, the time step or the boundary representation.
- **Early-time dip.** At 0.25 h the centre value dips slightly (48.6 kPa). This is the usual early-time oscillation of equal-order coupled elements: the first time steps are short and the pressure gradient at the suddenly drained faces is very steep. It is gone by 0.5 h and does not affect the 1 h and 24 h results.
- **Strain.** The 24 h strain lies between the undrained (0.0061) and drained (0.0096) limits, as expected at about 90 % of the long-term settlement.

**Files:**
- `mandel_final_h0.05_kcorr.tellus3d`: final model.
- `mandel_run*.tellus3d`: convergence runs.
- `postprocess.py`, `mandel_analytic.py`: post-processing and the analytical check.
- `mandel_results.png`: plot.
