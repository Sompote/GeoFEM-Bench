# Seepage under a single sheet pile in a 10 m layer: Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D geotechnical FE code, driven through its MCP server). The steady-state seepage solver was run on this computer.
**Result:** flow under the wall **q = 1.725 × 10⁻⁵ m³/s per m** (q/(kH) = 0.431).

## 1. Model
- **Geometry.** The layer is homogeneous and isotropic, 10 m thick (ground surface z = 0, impermeable base z = −10 m), and runs from x = −50 m to x = +50 m. That is 50 m (5T) on each side of the wall, more than the 40 m minimum. Tellus3D is a 3D code, so the plane-flow problem is modelled as a thin slice with closed (no-flow) faces at y = 0 and y = y_max. Those faces are planes of symmetry, so the flow is 2D. The slice is 1 m deep for the 0.5 m and 0.25 m meshes and 0.25 m deep for the 0.125 m mesh. Results are always worked out per metre run.
- **Sheet pile.** A 6 m deep wall at x = 0, modelled as a soil volume 0.05 m thick (x = ±0.025 m, z = 0 to −6 m) with k_wall = 10⁻⁶ k. Tellus3D's seepage solver does not accept k = 0, and a plate element shares the soil nodes, so it would not cut off the flow. A volume with k six orders of magnitude lower acts as an impermeable cut-off; the flow through it is about 10⁻⁶ of q. A 0.2 m thick wall was also run to measure how much the wall's thickness matters (Section 3).
- **Hydraulic boundary conditions.** Two Tellus3D water bodies (pools) are used: an upstream pool over x < −0.025 m with its level at +4 m (head 4 m on the upstream ground surface) and a downstream pool over x > +0.025 m with its level at 0 m (head 0). The difference across the wall is ΔH = 4 m. The base and the far vertical sides are left at the default "closed" (no flow). Far from the wall the flow is negligible: the computed head at x = −40 m is 3.9975 m. So whether the far sides are closed or held at fixed head makes no measurable difference, and the model represents a layer of infinite length.
- **Material.** Darcy flow with k = 1 × 10⁻⁵ m/s = 0.864 m/day, entered in Tellus3D's units of m/day, with k_h = k_v. The mechanical properties (linear elastic, E = 30 MPa, ν = 0.3) have no effect on the steady flow field.
- **Stages.** The initial phase uses the K0 procedure with hydrostatic water at z = 0. Phase 1 is a "plastic" phase with steady-state seepage switched on and both pools active. The steady head field is the result.

## 2. Mesh and post-processing
Tellus3D builds a structured tetrahedral mesh. Three uniform element sizes were run: 0.5 m (48 k elements), 0.25 m (386 k) and 0.125 m (770 k, on the thinner slice). The mesh has node lines on both faces of the wall (x = ±0.025 m).

The program does not report the discharge directly, so it was worked out from the computed heads. All the water passes through the vertical section below the wall tip (−10 ≤ z ≤ −6 m). Continuity means the flux through every vertical line between the two wall faces equals q. Averaging over the wall's thickness t therefore gives

  q = k ∫ (h(x=−t/2, z) − h(x=+t/2, z)) / t dz

with no differentiation error. The heads were read at the nodes on these two lines and the integral was evaluated with the trapezoidal rule at node spacing. The script is `flux.py`.

## 3. Results and convergence

| Wall thickness t | Element size | q [m³/s/m] | q/(kH) |
|---|---|---|---|
| 0.20 m | 0.50 m | 1.714e-5 | 0.428 |
| 0.20 m | 0.25 m | 1.689e-5 | 0.422 |
| 0.05 m | 0.50 m | 1.762e-5 | 0.441 |
| 0.05 m | 0.25 m | 1.734e-5 | 0.434 |
| **0.05 m** | **0.125 m** | **1.725e-5** | **0.431** |

![results](results.png)

- **Mesh convergence.** For t = 0.05 m, q changes by 1.6 % when the mesh goes from 0.5 m to 0.25 m and by 0.55 % from 0.25 m to 0.125 m. That is about the convergence rate expected with the singular flow at the pile tip. Richardson extrapolation gives a mesh-independent value of about 1.72 × 10⁻⁵, within 0.3 % of the finest mesh.
- **Wall thickness.** A thicker, flat-ended wall lengthens the shortest flow path and reduces q: going from t = 0.20 m to 0.05 m raised q by 2.7 % on the 0.25 m mesh. Scaling that effect down, a wall of zero thickness would carry about 0.2–0.3 % more than the t = 0.05 m model. This roughly cancels the remaining mesh error, which acts in the opposite direction.
- **Reported value.** The finest model is reported: **q = 1.725 × 10⁻⁵ m³/s/m**. The estimated numerical uncertainty is about ±0.5 %.

## 4. Plausibility
- The head field is antisymmetric about the wall, as it should be. The head below the tip at x = 0 is 2.000 m, half of ΔH.
- The head drop is concentrated within about ±2T of the wall; the head along the base is plotted in the figure.
- In the far field the head approaches 4 m upstream and 0 m downstream. At x = ±40 m the remaining deviation is 0.0025 m, so the 50 m boundaries do not affect the result.
- The shape factor q/(kH) = 0.43 is equivalent to a flow net with N_f/N_d ≈ 0.43, for example about 4 flow channels and 9–10 equipotential drops. That is the usual range for a pile reaching 60 % of the layer depth.
- As a check, the closed-form conformal-mapping solution for a single sheet pile in a layer of finite depth (Polubarinova-Kochina; Harr), q/(kH) = K(λ′)/(2K(λ)) with λ = sin(πs/2T) = sin(0.3π), gives 0.4325 (q = 1.730 × 10⁻⁵ m³/s/m). The FE result is 0.3 % lower than this.

Files: `sheet_pile_seepage.tellus3d` (the model at its final, finest state), `flux.py` (the discharge integration and the convergence table), `plot.py` and `results.png`, and `tellus_report.pdf` (Tellus3D's automatic report, written after the first, coarse 1.0 m-mesh run with the 0.2 m wall, so it does not show the final model).
