# Long beam on a Winkler foundation under a point load: Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D geotechnical FE code with 10-node tetrahedra and plate elements), driven through its MCP server.
Model file: `winkler_beam.tellus3d`. Plot script: `plot.py`.

## 1. Problem
Infinitely long beam, EI = 50 000 kN m², on a Winkler bed k = 10 000 kN/m² (per metre of beam), with a point load P = 500 kN at mid-length. We need the deflection and the bending moment under the load.

## 2. Model
Tellus3D has no beam-on-spring element. I therefore modelled the Winkler bed as **a thin continuum layer calibrated to k**, with the beam as a plate on top of it:

* **Geometry:** a strip from x = −15 m to +15 m (30 m long), 1 m wide (y = 0 to 1), on a soil layer of thickness t = 0.25 m (z = 0 to −0.25). With λ = (k/4EI)^¼ = 0.473 m⁻¹, the half-length gives λL = 7.1. The free-beam response decays as e^(−λx), which is below 0.1 % at the ends, so the beam acts as infinitely long. At x = 14 m the FE settlement is 0.03 mm.
* **Winkler layer:** linear elastic, ν = 0, E = k·t = 10 000 × 0.25 = 2 500 kPa, unit weight 0. With ν = 0 and laterally restrained sides, the constrained modulus equals E. Each column of soil then has a vertical stiffness of E/t = 10 000 kN/m³, which over the 1 m width is exactly k. The layer also has some shear coupling. It acts like a Pasternak shear layer with G_p ≈ G·t = k t²/2. Its relative effect, G_p λ²/k = (λt)²/2 ≈ 0.7 %, is close to zero. For comparison, a real half-space would give a large effect.
* **Beam:** a horizontal plate at z = 0, 1 m wide, ν = 0, weight 0. I used d = 0.1 m and E = 6.0×10⁸ kPa, so EI = E d³/12 = 50 000 kN m² per metre width. Because the plate is thin, shear flexibility is negligible. A first run with d = 0.5 m (E = 4.8×10⁶ kPa) gave w = 12.00 mm, about 1.5 % too flexible because of Mindlin shear deformation, so I made the plate thinner.
* **Boundary conditions:** the bottom of the layer is fixed (the rigid base of the springs). All four sides are rollers. The y-sides make the strip a plane-strain slice of the beam, and the x-ends are far from the load and have no influence.
* **Loading / stages:** an initial phase with zero stress (weightless soil), then phase "Load". In that phase the plate is activated and P is applied as a uniform line load across the beam width. It is modelled as a surface load on a very narrow strip of width a centred on x = 0, with q = P/a. Using a 1 m wide strip means the result is per metre width, which is the unit asked for.
* **Constitutive model:** linear elastic throughout, so the result is independent of the load stepping (4 steps, converged).

## 3. Mesh and convergence
| run | element size | load strip a | elements | w under load [mm] | M under load [kN m/m] |
|---|---|---|---|---|---|
| plate d = 0.5 m | 0.25 m | 0.10 m | 5 856 | 12.00 | 255.4 |
| plate d = 0.5 m | 0.125 m | 0.10 m | 46 464 | 12.00 | 255.4 |
| d = 0.1 m | 0.25 m | 0.04 m | 5 856 | 11.817 | 261.4 |
| d = 0.1 m | 0.125 m | 0.04 m | 46 464 | 11.819 | 261.2 |
| **d = 0.1 m (final)** | **0.125 m** | **0.01 m** | **46 464** | **11.819** | **263.3** |

* **Mesh refinement:** halving the element size changes w by 0.02 % and M by 0.1 %, so the mesh is converged.
* **Load strip width:** the peak moment depends on how widely the load is spread. For a strip of width a, M ≈ P/(4λ) − P·a/8. The FE moments follow this trend (261.2 for a = 0.04, 263.3 for a = 0.01). Extrapolating linearly to a → 0 gives about 264.1 kN m/m.
* **Reported moment:** I report the directly computed value for the narrowest strip, 263.3 kN m/m.

## 4. Results
| quantity | Tellus3D | Hetenyi closed form (check) |
|---|---|---|
| deflection under load | **11.82 mm** | Pλ/(2k) = 11.82 mm |
| moment under load | **263.3 kN m/m** | P/(4λ) = 264.3 kN m/m |

![deflection](deflection_profile.png)

The FE settlement profile (see `deflection_profile.png`) matches the closed-form curve along the whole beam:
* 9.85 mm at x = 1.02 m;
* 3.22 mm at x = 3.02 m;
* a change of sign near x = 3π/(4λ) ≈ 5.0 m;
* the largest uplift, −0.51 mm, at x ≈ π/λ = 6.64 m. The closed form gives −0.51 mm there.

## 5. Discussion
* **Deflection:** this is a global quantity and is reproduced to within 0.03 %.
* **Moment:** it is 0.4 % below the ideal point-load value. That is the expected effect of spreading the load over 10 mm and of recovering the moment at the plate's integration points instead of at the load point itself.
* **Equilibrium:** the shear force on either side of the load is about P/2.
* **Calibration:** the model stays this close to the Winkler solution only because of the two calibration choices: a thin layer with ν = 0, which gives a pure spring bed with negligible shear coupling, and a thin plate, which gives Euler-Bernoulli behaviour. With a deep elastic continuum, the soil's shear stiffness would spread the load and the result would no longer be a Winkler solution.
* **Plausibility:** the values are plausible for a stiff strip footing. The ground pressure under the load is k·w ≈ 118 kPa, and the characteristic length is 1/λ = 2.1 m.
