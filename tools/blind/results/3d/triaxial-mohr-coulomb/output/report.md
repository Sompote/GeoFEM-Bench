# Drained triaxial compression of a Mohr-Coulomb sample: Tellus3D element test

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra), driven through its MCP server. Model file: `triaxial.tellus3d`.

## Model
- **Geometry:** a 1 m × 1 m × 1 m cube, using one quarter of the sample by symmetry (z = 0 top, z = −1 m bottom). Because the stress state is homogeneous, the size has no effect.
- **Boundary conditions:** rollers on x = 0 and y = 0 (symmetry planes). The faces x = 1 and y = 1 are free and carry the cell pressure as side tractions over z ∈ [−1, 0]. The top face carries the axial stress as a uniform surface load.
- **Smooth ends:** in this version the bottom boundary acts as rough: both "normal" and "horizontal" also stop horizontal movement. A first run with the sample directly on that boundary gave non-uniform stresses (σxx from −36 to −108 kPa under isotropic loading) and is rejected. To get a frictionless base, the sample sits on a 0.25 m "lubricant" layer: linear elastic, E = 20 kPa (1/1000 of the soil), ν = 0, weightless, no lateral load, fixed base. With ν = 0 it compresses vertically under the uniform axial stress without lateral strain. Its shear stiffness (G = 10 kPa) puts less than 0.1 kPa of restraint on the sample base. Its large vertical compression only offsets the sample rigidly and has no effect on the sample's stresses or strains.
- **Initial state:** weightless soil (γ = 0), water table far below (dry, so effective stress equals total stress). Initial stress is zero.
- **Stages (load control, each phase starts from the one before):**
  1. Isotropic consolidation: σa = σr = 100 kPa.
  2. Drained axial loading at constant σr = 100 kPa: σa = 200, 300, 330, 334, 334.5, 334.6, 334.63 … 340 kPa. The increments get finer near failure to bracket the collapse load.
- **Failure criterion:** under load control in an elastic-perfectly plastic material, failure is the load at which the solver reports collapse ("soil body collapses", no equilibrium possible). q_f is taken as the last converged load plus the fraction of the next step reached (ΣMstage).

## Constitutive model
Soil: Mohr-Coulomb, drained, E = 20 000 kPa, ν = 0.3, c' = 10 kPa, φ' = 30°, ψ = 0°.

## Mesh and stepping
- Fine mesh: element size 0.25 m, 1920 tetrahedra, 3179 nodes (used for the result).
- Check mesh: element size 0.5 m, 288 elements.

The stress field is homogeneous, so the mesh should not matter, and the check confirms it. Each phase uses the automatic load stepping (4 to 12 steps). The final bracket is 0.03 kPa wide.

| Mesh | Last converged σa (kPa) | Collapse in next step (334.6→334.63) | σa,f (kPa) | q_f (kPa) |
|---|---|---|---|---|
| 0.5 m (288 el.) | 334.60 | ΣMstage = 0.072 | 334.602 | 234.60 |
| 0.25 m (1920 el.) | 334.60 | ΣMstage = 0.062 | 334.602 | 234.60 |

## Results
Checks in the fine mesh:
- **Uniform stresses:** at σa = 334.5 kPa, σ'zz = −334.46 to −334.52 kPa and σ'xx = −99.95 to −100.03 kPa at all sampled interior points. At σa = 334.6 kPa, q = 234.53 to 234.64 kPa.
- **Elastic response matches theory:**
  - After σa = 300 kPa the sample shortening is 0.0120 m. Theory: εa = 0.4·100/E + 200/E = 0.0120.
  - The lateral displacement of the free face is +1.00 mm. Theory: −0.002 + 0.3·0.01 = +0.001.
- **Onset of plasticity:** no plastic points up to σa = 334 kPa. They appear at 334.5 kPa, and the whole sample is plastic at 334.6 kPa. The sample collapses just above 334.60 kPa, at an axial strain of 1.37 %. Failure comes straight from the elastic line, as expected for perfect plasticity.

| Stage | σa (kPa) | q (kPa) | εa sample (%) | State |
|---|---|---|---|---|
| Iso | 100 | 0 | 0.20 | elastic |
| Ax300 | 300 | 200 | 1.20 | elastic |
| Ax334 | 334 | 234 | 1.37 | elastic |
| Ax334.6 | 334.6 | 234.6 | 1.374 | fully plastic |
| Ax334.63 | — | — | — | collapse at 334.602 |

**q_failure = 234.6 kPa**

## Plausibility
In closed form, Mohr-Coulomb gives σ1 = σ3·Nφ + 2c'·√Nφ, with Nφ = (1 + sin φ')/(1 − sin φ') = 3. That gives σ1 = 300 + 34.64 = 334.64 kPa and q_f = 234.64 kPa. The FE result (234.60 kPa) agrees to within 0.02 %, which is within the solver's equilibrium tolerance. With ψ = 0 the plastic flow has no volume change, but that has no effect on the strength of the homogeneous sample. The test is drained and dry, so pore pressure plays no part.
