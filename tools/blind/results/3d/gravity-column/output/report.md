# Soil column under its own weight: settlement and stresses

**Software:** Tellus3D 0.1.0, a 3D finite element program with 10-node quadratic tetrahedra, driven through its MCP server. Model file: `gravity_column.tellus3d`.

## 1. Model

- **Geometry:** a 2 m × 2 m column in plan, 20 m high (z = −20 m to 0 m). Under one-dimensional conditions the plan size has no effect on the result.
- **Boundary conditions:** these are Tellus3D's standard boundaries. The four side faces are fixed in the normal direction only, so they act as smooth rigid walls. The bottom is fixed in all directions, so it acts as a rigid base. Together these give zero lateral strain (oedometric conditions).
- **Stress-free start and gravity in one step:** Tellus3D needs some soil in place in the initial phase. The initial phase also resets displacements, so the gravity settlement cannot be read from it. I therefore built the model as follows:
  - The borehole defines a 1 m thick **base layer** (z = −21 m to −20 m) made of a nearly rigid elastic material (E = 1·10⁸ kPa). Only this layer exists in the initial phase.
  - The 20 m soil column is a **soil volume** (z = −20 m to 0 m) that is not in place in the initial phase, so it starts with zero stress.
  - In phase "Gravity" (a plastic calculation, done in 4 load steps) the column is switched on. Its full self-weight is then applied as a body force to the stress-free soil. This is gravity loading; no K0 procedure is used.
  - The base layer compresses by only 2.7·10⁻⁶ m, which is about 0.001 % of the settlement. In effect it is the rigid base.
- **Water:** the soil is dry. The phreatic level is set at z = −100 m, so there are no pore pressures.

## 2. Material

Soil: linear elastic, drained. E = 10 000 kPa, ν = 0.3, γ = 18 kN/m³.

## 3. Mesh and convergence

- Element size 1 m: 504 elements and 1075 nodes (10-node tetrahedra).
- Check mesh with element size 2 m: 264 elements.
- Both meshes give the same top settlement (0.2674312 m) and the same σh at 10 m depth (77.1429 kPa), to at least 7 significant digits.
- This is expected. The exact displacement field is quadratic in z and the exact stress is linear in z. Quadratic elements reproduce both exactly.
- The material is linear, so the number of load steps does not affect the result. The solution converged in all steps.

## 4. Results

Values are read at the nodes of the column axis (x = y = 1 m). Tellus3D gives tension as positive; below, compression is positive.

| Depth (m) | u_z FE (m) | σv FE (kPa) | σh FE (kPa) |
|---|---|---|---|
| 0 (top) | 0.26743 | – | – |
| 5 | 0.25072 | 90.0 | 38.57 |
| 10 | 0.20057 | 180.0 | **77.14** |
| 15 | 0.11700 | 270.0 | 115.71 |
| 20 (base) | 0.0000027 | – | 150.4 (at 19.5 m) |

The values are identical at the corner nodes of the same depth, so the solution is uniform in plan, as it should be.

![profiles](profiles.png)

**Reported values:**
- Top settlement = **0.26743 m**.
- σh at 10 m depth = **77.14 kPa** (compression).

## 5. Plausibility

Under one-dimensional conditions with zero lateral strain, the problem has a closed-form solution:

- Constrained (oedometer) modulus: M = E(1−ν)/[(1+ν)(1−2ν)] = 13 461.5 kPa.
- Top settlement: s = γH²/(2M) = 18·400/(2·13 461.5) = 0.26743 m.
- Vertical stress: σv = γz, which gives 180 kPa at z = 10 m.
- Lateral stress: from εh = 0, σh = ν/(1−ν)·σv = 0.4286·180 = 77.14 kPa.

The FE results match all three, and the full depth profiles, to within round-off. The settlement looks large (1.3 % mean vertical strain). That follows from the low stiffness E = 10 MPa over a 20 m height, and is consistent with a small-strain linear elastic analysis.

Note that the elastic lateral stress ratio ν/(1−ν) = 0.43 comes from gravity loading under lateral confinement. It is not a K0 input.
