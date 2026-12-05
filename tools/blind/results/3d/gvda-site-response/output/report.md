# GVDA – 2016 Borrego Springs (Mw 5.2): linear site response, 50 m borehole input

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra, Newmark time integration), driven through its MCP server. An independent 1D shear-beam Newmark code in Python (`scripts/ref1d.py`) was used only as a check.

## Model
- **Geometry:** soil column 2 m × 2 m in plan, 50 m deep (ground surface z = 0, base z = −50 m), with the 51 layers of `data/profile.json` modelled exactly (one Tellus3D layer/material per profile layer, 0.3–1.4 m thick).
- **Boundary conditions (dynamic phase):** all four lateral sides **tied** in pairs (periodic), so the column deforms as a 1D shear beam (free-field, vertically propagating SH waves). Base: **rigid** (`base: none`), the recorded 50 m motion is prescribed there as a *within* motion, so the down-going waves are already in it and no outcrop-to-within conversion or base dashpot is used. The half-space below 50 m (Vs 583 m/s) therefore does not enter the model.
- **Loading:** E–W record at 50 m → x, N–S record → y, applied together (linear analysis, so the components do not interact), base_scale 9.81 (input in g), 25 s (5001 samples, dt = 0.005 s), the 22–47 s window as supplied, no extra filtering or baseline correction.
- **Initial state:** K0 procedure, water table placed below the model. In a linear total-stress analysis the static stresses do not affect the response; the mass density is taken from the given unit weight of each layer (ρ = γ/g), which for the layers below 2.5 m already is the saturated weight.

## Material
Linear elastic for each layer: G = ρVs², ν = 0.3 (E = 2G(1+ν)). ν affects only P-waves, which are not excited by horizontal base motion in a 1D column. Damping: Rayleigh, ξ = 2 % at 1.64 and 8.2 Hz as specified → α = 0.3435 s⁻¹, β = 6.470×10⁻⁴ s. Note: the fixed-base natural frequencies of this 50 m column computed from the profile are 2.23, 4.65, 8.40, 11.3, 14.8 Hz; the specified 1.64–8.2 Hz pair (likely from a column with an elastic base / different averaging) was kept as instructed. Over 1.64–8.2 Hz the damping is ≤ 2 % (1.7 % at 2.23 Hz, 1.5 % at 4.65 Hz), rising above 8.2 Hz (≈ 3 % at 15 Hz).

## Mesh and time step
- Element size 0.5 m (9 792 quadratic tets, 16 605 nodes). Softest layer Vs = 150 m/s; at 25 Hz λ = 6 m → 12 element lengths (≥ 24 nodal spacings) per wavelength, well above the 8–10 requirement.
- dt = 0.005 s (record sampling), Newmark average acceleration (β = 0.25, γ = 0.5, unconditionally stable); ≥ 8 steps per period up to 25 Hz.
- **Convergence:** rerun with 1.0 m elements (1 272 elements): surface PGA identical to 4 digits (table). The independent 1D lumped-mass check (0.25 and 0.5 m sub-layers) agrees within 0.4 %.

| Model | PGA E [g] | PGA N [g] | time of peak E / N [s] |
|---|---|---|---|
| Tellus3D, h = 0.5 m (**reported**) | **0.0907** | **0.0450** | 7.125 / 8.025 |
| Tellus3D, h = 1.0 m | 0.0907 | 0.0450 | 7.125 / 8.025 |
| 1D Python check, 0.25 m | 0.0904 | 0.0451 | 7.125 / 8.025 |
| Input at 50 m (recorded) | 0.0281 | 0.0164 | – |

## Results
Peak ground (surface) acceleration: **PGA_E = 0.0907 g, PGA_N = 0.0450 g** (amplification surface/50 m of 3.2 and 2.7). Time histories: `surface_acc.png`; raw monitor data `tellus_dyn_h05.json`, model `gvda_h05.tellus3d`, Tellus3D PDF report `tellus3d_report.pdf`.

![surface accelerations](surface_acc.png)

## Discussion
The amplification factors of ~3 are typical for a soft alluvial layer (Vs 150–280 m/s over the top ~18 m) over decomposed granite under a within-motion input, where the rigid base reflects all down-going energy and the response is controlled by the column's resonances (2.2 and 4.6 Hz) with light (≈2 %) damping. Input PGAs of 0.016–0.028 g imply shear strains of order 10⁻⁵–10⁻⁴, so linear analysis with small-strain damping is reasonable, but a linear model with only 2 % damping (and less in the 2–8 Hz band) and no strain-dependent damping/scatter tends to over-predict the surface peak; actual recorded surface peaks may be lower. Uncertainty also comes from the near-surface Vs (read from a cone figure) and the 1D assumption. The near-identical results of two meshes and of an independent 1D code show the numbers are converged for the stated model.
