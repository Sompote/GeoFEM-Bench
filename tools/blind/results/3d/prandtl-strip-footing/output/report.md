# Undrained bearing capacity of a smooth strip footing (Prandtl) – Tellus3D

**Software:** Tellus3D 0.1.1 (Tellus server 0.1.1), driven through its MCP interface. Model file: `prandtl_strip.tellus3d`; post-processing: `post.py`; plot: `load_settlement.png`.

## Result

| Quantity | Value |
|---|---|
| Ultimate average bearing pressure q_u (finest mesh, h = 0.25 m) | **259.8 kPa** (q_u/cu = 5.20) |
| Richardson extrapolation to h → 0 (for information only) | ≈ 258.4 kPa |
| Prandtl exact solution (2+π)·cu | 257.1 kPa |

## Model

* **Geometry.** Tellus3D is a 3D code, so I modelled plane strain as a slice 0.5 m thick in y. Both y faces are normal rollers, so ε_yy = 0. I used symmetry about the footing centre-line, so the model covers x = 0…11 m: the half-width is 1 m, leaving 10 m = 5B from the footing edge to the side. The depth is 10 m = 5B below the footing.
* **Boundary conditions.** x = 0 (symmetry plane) and x = 11 m are normal rollers, the y faces are rollers and the base is fixed.
* **Footing.** A uniform vertical pressure on 0 ≤ x ≤ 1 m (half-width), with no shear traction. This means the interface is perfectly smooth. Tellus3D has no prescribed-displacement option for surface loads, so I used load control. Each stage was solved with the program's automatic sub-stepping until it reported "soil body collapses". For a smooth footing on weightless Tresca soil, the collapse pressure of a flexible uniform load equals that of a rigid footing (Prandtl mechanism), so this is a valid way to get the limit load.
* **Initial state.** The soil is weightless (γ = 0), with the water table far below the model (z = −100 m), so there are no pore pressures and the initial stresses are zero (K0 procedure).
* **Material.** Mohr-Coulomb with φ = 0 and ψ = 0 (Tresca): c = cu = 50 kPa, E = 10 000 kPa, ν = 0.49. The analysis is in total stresses ("drained" material type, no pore-pressure generation), which is the usual way to analyse undrained behaviour when only cu is given.

### Tension cut-off and the surcharge device

In the first runs without surcharge, the program stopped at about 205–210 kPa. Settlement at that point was small, and the result did not change with ν = 0.3 or with a finer mesh. The cause is the tension cut-off in Tellus3D's Mohr-Coulomb model. In a weightless soil with zero initial stress, small tensile stresses form beside the footing edge during the elastic stage (σxx ≈ +13 kPa was found there), and the cut-off softens the soil locally. A Tresca material has no such limit, and the cut-off cannot be switched off through the interface.

So I first applied a uniform surcharge q0 = 100 kPa over the whole surface (phase S100). This phase stays fully elastic: no plastic points, and under 1D compression the deviatoric stress is (1−2ν)/(1−ν)·q0 ≈ 4 kPa. I then increased the footing pressure by Δq on top of it. With Tresca and γ = 0, Prandtl's solution gives q_u = (2+π)cu + q0 exactly. The increment Δq_u at collapse is therefore the bearing pressure asked for, and the surcharge does not change the strength or the mechanism. The surcharge only keeps all stresses compressive, so the cut-off is never activated. The value reported is this increment Δq_u.

### Stages

Initial (K0, no stresses) → S100 (surcharge 100 kPa) → footing increments Δq = 200, 240, 255, 262, 268, … kPa. Each stage started from the previous one. The collapse load is Δq at the reported fraction ΣMstage of the stage that failed: Δq_u = q_prev + ΣMstage·(q_stage − q_prev).

## Mesh and convergence

The elements are 10-node tetrahedra. The global element size h was halved under loads, so it is finer under the footing and at the ground surface.

| h [m] | elements | nodes | failing stage | ΣMstage | Δq_u [kPa] | Δq_u/cu |
|---|---|---|---|---|---|---|
| 0.50 | 10 560 | 18 245 | 260→275 | 0.247 | 263.7 | 5.27 |
| 0.35 | 44 544 | 68 499 | 255→262 | 0.866 | 261.1 | 5.22 |
| 0.25 | 84 480 | 129 033 | 255→262 | 0.681 | 259.8 | 5.20 |

The limit load decreases steadily as the mesh is refined: the steps are −2.6 and then −1.3 kPa, which is about second-order convergence. Displacement-based elements overestimate collapse loads, so this trend is expected. A Richardson estimate gives about 258.4 kPa for h → 0. I report the directly computed finest-mesh value, **259.8 kPa**, which is +1.1 % above the exact value.

The load-settlement curves (`load_settlement.png`) flatten towards the limit. On the finest mesh the settlement increment roughly doubles between the 240→255 and 255→260 kPa steps, and the stage then fails. This is a true plastic collapse, not a numerical stop at small deformation.

![load-settlement](load_settlement.png)

## Discussion

* The computed q_u/cu = 5.20 agrees with Prandtl's 2+π = 5.14 to within 1.1 %, and it converges from above, as expected for a displacement finite element method.
* **Boundary effects.** The Prandtl mechanism reaches about 2B from the footing centre laterally and about 0.7B in depth. The boundaries at 5B are therefore well outside it.
* **Near-incompressibility.** ν = 0.49 with quadratic tetrahedra did not cause visible locking. The elastic settlement before yield is reasonable, and the collapse load converges.
* **Limitations.** Displacement control and a rigid smooth footing were not modelled directly. They were replaced by a uniform flexible pressure, which has the same theoretical collapse load. The surcharge device is exact for weightless Tresca soil, but it is still a modelling workaround for the program's tension cut-off. Plane strain is modelled as a 3D slice with roller faces.
