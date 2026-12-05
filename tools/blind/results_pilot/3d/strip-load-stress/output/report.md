# Vertical stress under a flexible strip load on an elastic half-space

**Software:** Tellus3D 0.1.0 (3D finite elements, 10-node quadratic tetrahedra), driven through its MCP server.

## 1. Model

**Problem.** A uniform pressure q = 100 kPa acts on a strip of width B = 2 m (half-width b = 1 m) on a weightless,
linear elastic half-space with E = 20 000 kPa and ν = 0.3, in plane strain. The result needed is the vertical stress
increase on the centreline at z = 1, 2 and 4 m.

**Plane strain in a 3D code.** Tellus3D only works in 3D. The model is therefore a slice 1 m thick in y (0 ≤ y ≤ 1 m),
with roller (normal-fixed) boundaries on both y faces. Because u_y = 0 everywhere, this is exactly plane strain
(ε_yy = 0). The strip load covers the full thickness of the slice, so it is effectively infinitely long.

**Symmetry.** Only half of the problem is modelled (x ≥ 0). The centreline x = 0 is a roller boundary, which is the
correct symmetry condition for a symmetric vertical load. The load covers 0 ≤ x ≤ 1 m, which is the half-strip.
Tellus3D warns that the load lies close to a model side. That warning does not apply here, because that side is the
symmetry plane.

**Geometry and boundaries.**
- Final model: 60 m wide (x) and 60 m deep, which is 30 B in each direction.
- Check model: 30 m × 30 m.
- Far side x = 60 m: rollers.
- Base: fully fixed.
- Ground surface: free.

**Initial state.**
- Unit weights γ = 0, so the soil is weightless and the initial stresses are zero (K0 phase).
- Phreatic level placed at −100 m, below the model, so there are no pore pressures.
- The computed stresses are therefore the stress increase caused by the load.

**Loading.** There is one phase, in which the surface load of −100 kPa (downwards) is switched on over the strip.
The phase converged in 4 steps, with no plastic points as expected for an elastic material.

**Constitutive model.** Linear elastic, drained, with E = 20 000 kPa and ν = 0.3. Strength parameters are not used.

**Sign convention.** Tellus3D gives σ_zz with tension positive. The values are reported with the sign reversed, so
they are positive in compression.

## 2. Mesh and convergence

The mesh is unstructured, made of 10-node tetrahedra. Stresses are read at the mesh nodes on the centreline
(x = 0, y = 0.5 m).

| Run | Domain (x × depth) | Element size | Elements | Δσz 1 m | Δσz 2 m | Δσz 4 m |
|---|---|---|---|---|---|---|
| A | 30 × 30 m | 1.0 m | 11 160 | 81.56 | 54.35 | 30.45 |
| B | 30 × 30 m | 0.5 m | 89 280 | 82.04 | 54.86 | 30.58 |
| **C (reported)** | **60 × 60 m** | **0.5 m** | **351 360** | **82.03** | **54.85** | **30.54** |

**Mesh refinement.** Halving the element size (A to B) changes the stresses by at most 0.5 kPa (0.9 %).

**Domain size.** Doubling the domain (B to C) changes them by less than 0.05 kPa.

**Plane-strain check.** At z = 1, 2 and 4 m, the results at y = 0, 0.5 and 1 m agree to within 0.07 kPa.

So the stresses have converged with respect to both mesh and domain size. Settlement does keep growing with domain
depth (22.3 mm for 30 m, 26.3 mm for 60 m). This is the expected behaviour of a plane-strain half-space, where surface
settlement depends on the depth to the rigid base. Settlement was not requested.

## 3. Results

| Depth z | Tellus3D Δσz (kPa) | Elastic closed form, check only (kPa) | Difference |
|---|---|---|---|
| 1 m | **82.03** | 81.83 | +0.24 % |
| 2 m | **54.85** | 54.98 | −0.24 % |
| 4 m | **30.54** | 30.58 | −0.11 % |

The reported values are from run C. The independent check uses the standard elastic strip-load expression
Δσz = (q/π)(α + sin α), with α = 2 arctan(b/z) the angle subtended by the strip at the point. The finite element
results were not adjusted towards it.

## 4. Discussion

- **Agreement with theory.** The finite element results match the elastic solution to within 0.25 %. That is the size
  of discretisation error expected from quadratic elements of 0.5 m, compared with a strip 2 m wide.
- **Physical behaviour.** The stress decays with depth as expected:
  - at z = B/2, about 82 % of q;
  - at z = B, about 55 % of q;
  - at z = 2B, about 31 % of q, which is close to the 2:1 spread estimate q·B/(B+z) = 33 kPa.
- **Independence from stiffness.** In a homogeneous elastic half-space the stress does not depend on E. Under plane
  strain, it does not depend on ν either. So the stiffness values only affect the displacements.
- **Finite domain.** The finite depth of the model has a negligible effect on the stresses at these depths, as the
  60 m run confirms.

## Files

- `strip_load_h0.5.tellus3d`: the 30 m model, saved with the 0.5 m mesh setting (run B).
- `strip_load_60m_h0.5.tellus3d`: the 60 m model, 0.5 m mesh (run C).
- `post.py`: post-processing script that compares the runs and writes `answer.json`.
- `answer.json`: the reported values.
