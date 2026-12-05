# Axially loaded pile on linear shaft and base springs: Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D geotechnical FE code with 10-node quadratic tetrahedra), driven through its MCP server.
**Files:** `winkler_pile_h0.5.tellus3d` and `winkler_pile_h0.25.tellus3d` (models), `plot.py` (closed-form check and plot), `profiles.png`.

## 1. Problem
Pile length L = 20 m, EA = 1.5×10⁷ kN. Linear shaft springs k_s = 30 000 kN/m per m of shaft, linear base spring K_b = 2×10⁵ kN/m, head load P = 1000 kN. Required: head settlement and the axial force at the base.

## 2. Modelling approach
Tellus3D has no user-defined bar-and-spring elements. Its embedded pile takes its interface stiffness from the surrounding soil, and the user cannot set that stiffness. I therefore built the load-transfer model from continuum elements. Each part is calibrated so that it reproduces the given stiffnesses exactly. All materials are linear elastic, weightless (γ = 0) and have ν = 0, so there is no Poisson coupling. The water table is far below the model (z = −50 m), so there are no pore pressures.

| Part | Geometry (x, y, z in m) | Material | Calibration |
|---|---|---|---|
| Pile (bar) | 0–1 × 0–1 × (−20 to 0) | E = 1.5×10⁷ kPa | A = 1 m², so EA = 1.5×10⁷ kN |
| Shaft springs | 0–1.1 × … : a layer of thickness t = 0.1 m on face x = 1, z −20 to 0 | E = 6000 kPa (G = 3000 kPa) | Shear spring per m of shaft = G·b/t = 3000·1/0.1 = 30 000 kN/m² |
| Base spring | 0–1 × 0–1 × (−21 to −20) | E = 2×10⁵ kPa | E·A/t_b = 2×10⁵·1/1 = 2×10⁵ kN/m |

**Boundary conditions:**
* The outer face of the shaft layer (x = 1.1 m) is fully fixed. This is the "rigid ground" behind the springs.
* The bottom of the base spring (z = −21 m) is fully fixed.
* The faces x = 0, y = 0 and y = 1 are rollers. The column therefore acts as a 1D bar, and the shaft layer acts as a simple shear spring.
* The underside of the shaft layer and the side face of the base layer are free.

The shaft layer is thin and soft, so its own vertical bar stiffness, E·t = 600 kN, is negligible compared with EA = 1.5×10⁷ kN. It therefore acts as a pure Winkler shear spring.

**Stages:** an initial phase with zero stress (the model is weightless), then phase "HeadLoad". In that phase P is applied as a uniform pressure of 1000 kPa on the 1 m² pile head. The analysis is linear, so it is independent of the load stepping (4 steps, converged, no plastic points).

## 3. Mesh and convergence
| Mesh | Elements / nodes | w_head, x = 0 / centre / x = 1 [mm] | Base load (σ_zz in base spring × 1 m²) [kN] |
|---|---|---|---|
| h = 0.5 m | 16 188 / 25 754 | 1.7919 / 1.7902 / 1.7829 | 206.9 |
| h = 0.25 m | 87 312 / 129 201 | 1.7924 / 1.7908 / 1.7834 | 207.0 |

The two meshes agree to better than 0.05 %, so the solution is mesh converged. The quadratic elements represent the linear shear profile through the 0.1 m layer exactly.

The head settlement varies slightly across the section (±0.25 %). The cause is shear lag: the shaft friction acts on only one face of the 1 m wide column. I report the mean over the section, **1.790 mm**. The base load is the mean σ_zz in the base spring times 1 m². It agrees with K_b·w_base = 2×10⁵ × 1.0345×10⁻³ = 206.9 kN.

## 4. Results
| Quantity | Tellus3D (h = 0.25 m) | Closed form (check) | Difference |
|---|---|---|---|
| Head settlement | **1.790 mm** | 1.787 mm | +0.2 % |
| Base load | **207.0 kN** | 206.5 kN | +0.3 % |

![profiles](profiles.png)

*Settlement and axial force with depth (h = 0.5 m mesh) against the closed-form load-transfer solution.*

The closed-form check is the standard elastic solution (Fleming et al., 2009):
* μ = √(k_s/EA) = 0.0447 m⁻¹, so μL = 0.894.
* Ω = K_b/(EA·μ) = 0.298.
* P_b/P = Ω/(sinh μL + Ω cosh μL).
* K_head = EAμ(Ω + tanh μL)/(1 + Ω tanh μL) = 5.60×10⁵ kN/m.

## 5. Discussion
* **Load sharing:** the shaft carries about 79 % of the load (793 kN = ∫k_s·w dz) and the base about 21 %. This is consistent with μL ≈ 0.9: the pile is only moderately compressible. The settlement drops from 1.79 mm at the head to 1.04 mm at the base, so the elastic shortening is 0.75 mm.
* **Global equilibrium:** 1000 kN = shaft 793 kN + base 207 kN.
* **Agreement with the closed form:** the FE results agree to within 0.3 %. The small excess comes from the continuum representation of the "bar": shear lag across the 1 m section and its finite width. Mesh refinement does not change it.
* **Applicability:** the springs are linear, so the results scale with the load. Shaft slip and base yield are not modelled, which follows the problem statement.
