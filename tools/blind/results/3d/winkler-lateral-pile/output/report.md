# Long pile on Winkler springs under a lateral head load: Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra plus plate elements), driven through its MCP server.
Model file: `winkler_pile_final.tellus3d`. Post-processing: `postprocess.py`. Plot: `deflection_profile.png`.

## 1. Problem
- Pile: L = 30 m, EI = 200 000 kN m², free head at the ground surface, no axial load.
- Soil: linear Winkler springs, k = 20 000 kN/m per m of pile, constant with depth.
- Load: H = 100 kN horizontal at the head.
- Required: head deflection and maximum bending moment.

## 2. Modelling strategy
Tellus3D has no discrete Winkler springs. Its soil is a continuum. A first attempt placed an *embedded pile*
(a beam joined to the soil by springs) in an elastic soil block. That model was too soft: the head moved 6.4 mm and
M_max was 95 kN m. The cause was the local soil compliance around a line-type beam and the pile–soil coupling
springs, so the soil block did not act as k = 20 000 kN/m². I rejected that model.

The final model builds the Winkler foundation exactly from the continuum.

- **Spring medium.** A thin linear-elastic soil strip, 2a long in x (the load direction) and b = 0.2 m wide in y,
  runs from z = 0 to −31 m. Its parameters are ν = 0 and γ = 0, so the strip has no initial stress and no Poisson
  coupling. The faces x = ±a are fixed normally (rollers). Each side of the pile is then a uniaxial bar of
  stiffness E·b/a per m of depth, so k = 2·E·b/a. Choosing a = 0.125 m and E = k·a/(2b) = 6 250 kPa gives
  k = 20 000 kN/m². This is how the given k is represented; it is not a fit to any expected result. The y faces
  are rollers, and the base (z = −31 m) is fixed.
- **Pile.** A plate (shell) on the plane x = 0, 0.2 m wide and 30 m long, with no interface, so it shares the soil
  nodes. With ν = 0 the plate bending stiffness is E·t³/12 per m. Using t = 0.15 m and E = 3.556·10⁹ kPa gives
  EI = E·t³·b/12 = 200 000 kN m². The pile moment is the plate moment per m × b.
- **Unwanted continuum effects, and how they were kept small:**
  1. Shear coupling between depths (a Pasternak term G_p ≈ E·a·b/3 ≈ 0.3 % of 2√(k·EI)). Halving a from 0.25 to
     0.125 m changed the results by less than 0.01 %, so this effect is negligible.
  2. Transverse shear deformation of the Mindlin plate. The thick plate gave 4.004 mm; the thin plate gives
     3.978 mm (table below). The final model uses t = 0.15 m, where the shear deformation is negligible.
- **Load and stages.** Initial phase: K0 procedure, weightless soil, water table at −100 m, so all stresses are
  zero. Phase 1 activates the pile. Phase 2 applies a 100 kN point load in +x at (0, 0, 0). The analysis is linear
  and converged in 4 steps with no plastic points.

The checks below confirm that the strip behaves as independent springs.
- u_x varies linearly across the strip: at z = −1 m it is 2.46 mm at the pile and 1.23 mm at x = a/2.
- u_x is uniform across the pile width: at the head the centre and edge values differ by only 0.1 %.

## 3. Mesh and convergence
In the final configuration the element size gives at least 2 elements across each half-strip and about 40
elements per characteristic length 1/β = 2.5 m.

| Case | a [m] | t_plate [m] | element size [m] | elements | u_head [mm] | M_max [kN m] |
|---|---|---|---|---|---|---|
| embedded beam in elastic block (rejected) | 0.5 | – | 0.25 | 5 952 | 6.39 | 94.9 |
| plate, thick | 0.25 | 0.6 | 0.125 | 11 904 | 4.002 | 80.80 |
| plate, thick | 0.25 | 0.6 | 0.0625 | 95 232 | 4.004 | 80.81 |
| plate, thick, narrower strip | 0.125 | 0.6 | 0.0625 | 47 616 | 4.004 | 80.81 |
| plate, t = 0.3 | 0.125 | 0.3 | 0.0625 | 47 616 | 3.983 | 81.01 |
| plate, t = 0.15 | 0.125 | 0.15 | 0.125 | 5 952 | 3.978 | 81.05 |
| **plate, t = 0.15 (final)** | 0.125 | 0.15 | 0.0625 | 47 616 | **3.978** | **81.06** |

Halving the element size changes the results by less than 0.03 %, so the mesh is converged.

## 4. Results

| Quantity | Tellus3D |
|---|---|
| Head deflection | **3.978 mm** |
| Maximum bending moment | **81.06 kN m** (405.3 kN m/m × 0.2 m) |

![deflection](deflection_profile.png)

The deflection profile at points along the pile:

| z [m] | 0 | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| u_x [mm] | 3.978 | 3.196 | 2.463 | 1.812 | 1.256 | 0.802 | 0.445 | −0.016 | −0.221 | −0.266 | −0.165 | −0.050 |

## 5. Plausibility
- **Long pile.** β = (k/4EI)^¼ = 0.398 m⁻¹, so βL = 11.9 > π. The pile is "long": below about 12 m the deflection
  is effectively zero, and the 30 m length and the tip condition do not matter.
- **Hand check.** Hetényi's closed form for a semi-infinite beam with a free head is used only as a check:
  - y₀ = 2Hβ/k = 3.976 mm; the FE value is +0.05 %.
  - M_max = 0.3224·H/β = 81.08 kN m, at z = π/(4β) = 1.98 m; the FE value is −0.03 %.
- **Shape.** The FE profile is the expected damped wave. It passes through zero near z ≈ 4 m (exact: 3π/(4β) =
  5.9 m for the moment zero and π/(2β) = 3.95 m for the deflection zero), and its negative lobe reaches −0.27 mm.
- **Remaining differences.** These are below 0.1 % and come from small remaining plate shear deformation and
  continuum shear in the spring strip.

The reported values are the Tellus3D results of the final model: head deflection 3.978 mm, M_max = 81.06 kN m.
