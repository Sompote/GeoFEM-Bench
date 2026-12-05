# Thick-walled cylinder under internal pressure (Lamé) – Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra), driven through its MCP server. Python was used for pre- and post-processing (`make_project.py`, `post.py`, `post_coarse.py`, `plot.py`).

## 1. Model
* **Geometry:** a long cylinder with a = 1 m and b = 3 m. The axis runs along the global y axis. Tellus3D drawn clusters must be single-valued in z, so the cross-section in the x–z plane is built from two clusters (`add_cluster_from_section`, extruded along y): an upper quarter-annulus (z ≥ 0) and a lower quarter-annulus (z ≤ 0). Together they form the half-annulus x ≥ 0, which uses the symmetry about the plane x = 0. The arcs are polygons: 48 segments per quarter on the outer arc and 36 (fine model 72) segments on the inner half-circle. The slice thickness along the axis is L = 0.1 m (coarse model 0.25 m).
* **Plane strain:** the faces y = 0 and y = L are rollers (u_y = 0), so ε_yy = 0 exactly.
* **Symmetry and support:** x = 0 is a roller (u_x = 0). Tellus3D always fixes the model bottom fully, so the base of the model is at z = −3 m. This bottom touches the body only along the line (x = 0, z = −3). That line acts as the support that removes the rigid-body translation in z. Its only effect is a rigid shift of the whole body by +u_r(b) in z, which does not change stresses. Radial displacements were therefore read on the z = 0 plane (u_x), where the shift has no effect. On the x = 0 line I subtracted the shift as a check. The outer surface r = 3 m and the far side x = 3 are free.
* **Material:** linear elastic, E = 20 000 kPa, ν = 0.3. The unit weight is 0, so there is no initial stress and the response is due only to the pressure. There is no water (phreatic level below the model).
* **Phases:** an initial phase (stress-free), then one plastic-type phase that applies the internal pressure p = 100 kPa. The solution is linear, so the phase converged in 4 steps with no plastic points.

## 2. Applying the internal pressure
Tellus3D only has surface loads on horizontal or vertical rectangles, so it cannot apply a pressure on a curved face directly. The pressure was therefore applied as a dense grid of outward radial **point loads** on the inner surface:
* NT points around the half-circle at the mid-angles θ_k = −90° + (k + ½)·Δθ, which are also the vertices of the inner polygon, so each point lies on the surface;
* NY rows along y;
* each point carries F = p·a·Δθ·Δy.

The mesher inserts a node at every load point. The resultant was checked: ΣF_x = p·2a·L exactly (e.g. 20.00 kN for L = 0.1 m).

| model | load grid (NT × NY) | spacing on surface | element size | elements / nodes |
|---|---|---|---|---|
| coarse | 36 × 2, L = 0.25 m | 8.7 cm × 12.5 cm | 0.15 m | 78 302 / 120 285 |
| fine | 72 × 4, L = 0.10 m | 4.4 cm × 2.5 cm | 0.10 m | 173 815 / 257 984 |

Discrete loads cause a local, self-equilibrated disturbance (St-Venant). It reaches a depth of about one load spacing: the loaded nodes have small displacement spikes, and the nodal stresses right at the surface are noisy (fine model, surface nodes: u = 7.59 to 7.79 mm, σθ = 130 to 140 kPa). The interior solution is not affected.

## 3. Post-processing
The **values at the surface** were obtained from the undisturbed interior FE solution, 1.1 < r < 1.75 m, along the z = 0 plane:
1. A least-squares fit of the FE nodal displacements to u(r) = A·r + B/r. This is the general solution of the axisymmetric Navier equation without body forces, and it uses no load or boundary data.
2. Evaluation at r = a: u(a) = A + B. The hoop stress follows from the plane-strain Hooke law with ε_θ = u/r and ε_r = du/dr.

As an independent check, the radial stress from the same fit at r = a is σ_r = −99.97 kPa. This reproduces the applied boundary pressure of 100 kPa, which the fit was not given. A direct fit of the nodal hoop stresses to a + b/r² gives 124.8 kPa, consistent with the displacement-based value. Polynomial extrapolation of the raw nodal values (degree 3 and 4) gives 7.61 to 7.63 mm and 122.6 to 123.3 kPa, slightly lower because of the larger extrapolation error of polynomials.

## 4. Results and convergence

| model | fit range r [m] | u(a) [mm] | σθ(a) [kPa] | σ_r(a) [kPa] |
|---|---|---|---|---|
| coarse | 1.14 – 1.75 | 7.635 | 124.9 | −100.1 |
| coarse | 1.30 – 2.05 | 7.631 | 124.9 | −99.9 |
| fine | 1.14 – 1.75 | **7.638** | **125.0** | −99.97 |
| fine | 1.30 – 2.05 | 7.638 | 125.0 | −99.97 |

Raw FE values at interior nodes of the fine model:

| r [m] | 1.111 | 1.5 | 2.014 | 3.0 |
|---|---|---|---|---|
| u_r [mm] | 6.944 | 5.364 | 4.287 | 3.413 |
| σθ [kPa] | 103.2 | 62.4 | 40.3 | 23.4 (surface node) |

Between the two load grids and meshes, u changes by 0.05 % and σθ by 0.1 %. The result is also insensitive to the fit range. Plots are in `profiles.png` (FE profiles and fit), `utot_front.png` (total displacement) and `mesh_fine_front.png` (mesh).

**Reported:** u_inner = **7.64 mm** (outward), hoop stress at the inner surface = **125.0 kPa** (tension).

## 5. Plausibility
* **Hoop stress:** σθ(a) − σ_r(a) ≈ 225 kPa, and σθ decays roughly as 1/r² towards about 25 kPa at the outer surface. This is the expected behaviour of a thick cylinder. Equilibrium of half the cylinder needs ∫σθ dr = p·a = 100 kN/m; integrating the FE hoop profile over 1 m ≤ r ≤ 3 m gives 99.7 kN/m.
* **Displacement:** u_r at the outer surface (3.41 mm) is less than at the inner surface, as it should be for a thick wall. Plane strain makes the cylinder stiffer than plane stress would.
* **Closed-form check:** as a check only (it was not used to obtain the reported numbers), the plane-strain Lamé formulas give u(a) = p·a·(1+ν)[(1−2ν)a² + b²]/[E(b²−a²)] = 7.64 mm and σθ(a) = p(a²+b²)/(b²−a²) = 125 kPa. The Tellus3D results agree within 0.01 %, and the interior FE nodes (r = 1.1 to 2 m) agree within 0.05 %.
* **Strain level:** the strains are small (about 0.8 %), so the linear elastic small-strain assumption holds.
* **Engineering relevance:** a tensile hoop stress of 125 kPa is significant for soil-cement, whose tensile strength is often only of this order. In practice cracking would have to be checked; the problem, however, prescribes linear elasticity.

## 6. Files
* `lame_fine_final.tellus3d` and `lame_h015.tellus3d`: Tellus3D models (fine and coarse).
* `make_project.py`: generates the geometry and the radial point-load grid.
* `post.py`, `post_coarse.py`: extract the surface values from the interior fit.
* `plot.py`: draws `profiles.png`.
* `profiles.png`, `utot_front.png`, `mesh_fine_front.png`: figures.
