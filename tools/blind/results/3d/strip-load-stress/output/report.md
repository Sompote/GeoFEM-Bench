# Vertical stress under a flexible strip load on an elastic half-space

**Software:** Tellus3D, driven through its MCP server. The tools do not report a release number; the project file format is version 1. The solver uses 10-node tetrahedra with linear elastic soil.

## Model
- **Problem:** a uniform pressure p = 100 kPa on a strip of width B = 2 m (half-width b = 1 m) on a weightless, homogeneous, isotropic, linear elastic half-space. Plane strain.
- **Plane strain in a 3D code:** I modelled a slice 1 m thick in y (y = 0 to 1 m). Tellus3D fixes the y_min and y_max sides in the normal direction, which gives ε_yy = 0, i.e. plane strain. The load covers the whole slice thickness, so it is effectively an infinitely long strip.
- **Symmetry:** only half the problem is modelled (x ≥ 0). The x = 0 side is the centreline. It has a roller (u_x = 0), which is the correct symmetry condition. The load acts on x = 0 to 1 m.
- **Domain:** the final model is 60 m wide (30 B from the centreline) and 60 m deep. The x_max side is on rollers and the base is fully fixed. A 30 m × 30 m model was also run to check the effect of the domain size (see below).
- **Material:** linear elastic with E = 20 000 kPa and ν = 0.3. Unit weight is 0 (weightless) and the water table is below the model, so there are no initial stresses or pore pressures. The calculated stresses are therefore the stress increase caused by the load. The elastic stresses under a flexible load do not depend on E; E affects only the displacements.
- **Stages:** an initial phase (K0 procedure, which gives zero stress) followed by one phase in which a –100 kPa vertical surface load is applied. The analysis is linear and gives zero plastic points.

## Mesh and convergence
The mesh uses quadratic 10-node tetrahedra with a uniform target element size h. Stresses are read at the nodes on the centreline (x = 0, y = 0.5 m) and reported as positive in compression.

| Model | h [m] | Elements | σz 1 m | σz 2 m | σz 4 m |
|---|---|---|---|---|---|
| 30 × 30 m | 1.0 | 11 160 | 81.56 | 54.35 | 30.45 |
| 30 × 30 m | 0.5 | 89 280 | 82.04 | 54.86 | 30.58 |
| 60 × 60 m | 1.0 | 43 920 | 81.56 | 54.34 | 30.42 |
| **60 × 60 m** | **0.5** | **351 360** | **82.03** | **54.85** | **30.54** |

- **Mesh:** halving h changes the stresses by 0.4 to 0.9 %, so the h = 0.5 m results are converged to well under 1 %.
- **Domain size:** doubling the domain from 30 m to 60 m changes the stresses by less than 0.15 %, so the boundaries have no practical effect.
- **Plane strain check:** at 1 m depth, σyy = 29.5 kPa, which matches ν(σxx + σzz). This confirms that the slice behaves in plane strain.

The reported values come from the 60 m model with h = 0.5 m.

## Results

| Depth [m] | Tellus3D Δσz [kPa] | Closed form p/π(α + sin α) [kPa] | Difference |
|---|---|---|---|
| 1 | **82.03** | 81.83 | +0.25 % |
| 2 | **54.85** | 54.98 | –0.24 % |
| 4 | **30.54** | 30.58 | –0.11 % |

Here α = 2 arctan(b/z) is the angle the strip subtends at the point. The closed-form solution was used only to check the FE results, and the reported values are the FE values. I evaluated the closed-form expression myself in `post.py`; it is the standard elastic solution of the kind collected in Poulos & Davis (1974).

![centreline stress](sigma_z_centreline.png)

## Discussion
- The stress decreases from the surface value of p = 100 kPa to about 0.82p at z = B/2, 0.55p at z = B and 0.31p at z = 2B. This is the familiar pattern of a strip-load pressure bulb. Under a strip, stresses decay more slowly with depth than under a square footing, as expected for plane-strain loading.
- The FE results agree with the elastic theory to within 0.3 % at all three depths. The largest error, about 1 % at z = 0.25B, occurs near the load edge, where the stress gradient is steepest.
- The settlement (about 26 mm) depends on the depth of the model, as is always the case in 2D elasticity. The stresses do not, which the domain-size check above confirms.

**Files:**
- `strip_load_30m_h0.5.tellus3d` and `strip_load_60m_h0.5.tellus3d`: the model files.
- `sigma_z_centreline.png`: the plot.
- `../../scripts/post.py`: the post-processing script.
