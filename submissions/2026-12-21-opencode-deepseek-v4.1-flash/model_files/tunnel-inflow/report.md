# Steady groundwater inflow to a drained circular tunnel

## Result

Groundwater inflow into the tunnel per metre length:

**q = 4.86203 × 10⁻⁵ m³/s per m**  (= 0.0486 L/s per m, or 2.92 L/min per m)

The value is obtained from the exact conformal-mapping solution for the stated semi-infinite problem and independently confirmed by a finite-element analysis (P1 triangles, Gmsh 5.0.0 + custom Python/NumPy/SciPy assembly and solve, Python 3.11, NumPy 2.4.6, SciPy 1.17.1).

## Problem model and parameters

* Geometry: circular tunnel of radius r = 3 m, axis at depth H = 20 m below the horizontal ground surface. The ground is a semi-infinite half-space.
* Material: homogeneous, isotropic, saturated linear Darcy medium with hydraulic conductivity k = 1.0 × 10⁻⁶ m/s. Steady state, no storage or time dependence.
* Hydraulic boundary conditions (steady seepage, total head h):
  * Ground surface: constant total head equal to the water-table elevation; taking datum at the ground surface, h = 0 at y = 0.
  * Tunnel perimeter: constant total head equal to the elevation of the tunnel axis, h = −20 m at the tunnel wall. Thus the head drop driving seepage is Δh = H = 20 m.
  * Far field: h approaches the surface value (0) at infinity; this follows from the finite-strength sink and its image across the constant-head surface.
* Governing equation: ∇·(k∇h) = 0, with Darcy flux **q** = −k∇h. With drawdown s = h_surface − h, the same equation holds with s = 0 on the surface/far field and s = 20 m on the tunnel wall; inflow is the outward normal flux k∇s·n integrated over the tunnel perimeter.

No initial state or loading stages are involved because the analysis is a single steady-state stage.

## Analytical verification

Conformal mapping of the half-plane with a circular hole gives the exact solution. With z = x + i y (y measured downward), a = √(H² − r²) = 19.7737 m, and w = (z − i a)/(z + i a), the ground surface maps to |w| = 1 and the tunnel wall to |w| = c = exp(−u), where u = arccosh(H/r) = 2.584594. The harmonic drawdown is

s = (H/u) ln(1/|w|),

and the exact inflow per unit tunnel length is

q = 2π k H / arccosh(H/r) = 2π (1×10⁻⁶)(20) / 2.584594 = 4.8620287 × 10⁻⁵ m³/s per m.

For comparison, the classical deep-tunnel approximation 2πkH/ln(2H/r) gives 4.85138 × 10⁻⁵ m³/s per m, only 0.22 % lower, which supports the plausibility of the result.

## Finite-element model and discretisation

A half-domain x ∈ [0, W], depth y ∈ [0, D] was modelled using symmetry at x = 0 (natural zero-flux condition). The semicircular tunnel boundary was excised and assigned the Dirichlet drawdown s = 20 m. The ground surface and the outer right/bottom truncation boundaries were assigned s = 0. The mesh was generated with Gmsh (unstructured Frontal-Delaunay triangles) with a distance-based size field: element size h_near at the tunnel wall grading to h_far away from it. The finite-element discretisation uses linear triangular (P1) elements. The steady linear system was solved with SciPy sparse direct elimination.

### Mesh convergence

To isolate discretisation error from domain truncation, a verification series used W = D = 200 m with the exact analytical drawdown imposed on the outer boundaries while refining the mesh. Inflow was evaluated from the consistent nodal (reaction) flux on the tunnel boundary (and, for comparison, by a direct element-gradient boundary integral):

| h_near (m) | nodes | triangles | consistent flux (m³/s/m) | relative error | direct boundary integral (relative error) |
|---:|---:|---:|---:|---:|---:|
| 0.40 | 5,977 | 11,640 | 4.86416 × 10⁻⁵ | +4.37 × 10⁻⁴ | −7.10 × 10⁻² |
| 0.20 | 23,448 | 46,272 | 4.86257 × 10⁻⁵ | +1.11 × 10⁻⁴ | −3.66 × 10⁻² |
| 0.10 | 92,775 | 184,306 | 4.86216 × 10⁻⁵ | +2.69 × 10⁻⁵ | −1.85 × 10⁻² |
| 0.05 | 369,616 | 736,749 | 4.86206 × 10⁻⁵ | +6.56 × 10⁻⁶ | −9.39 × 10⁻³ |

The consistent flux converges at second order, O(h²), to the exact value; the coarsest-to-finest error drops by a factor of ~67 as h is halved three times, and the finest result agrees with the exact value to 6.6 × 10⁻⁶ relative. The direct boundary integral converges only at first order, as expected for piecewise-constant P1 gradients, and is therefore not used for the reported value. This convergence is plotted in `convergence.png`.

### Domain truncation check

With the engineering far-field approximation s = 0 on the finite outer boundaries (h_near = 0.2 m, h_far = 5 m), increasing the domain size shows the expected approach to the infinite-domain solution:

| W = D (m) | nodes | consistent flux (m³/s/m) | relative error vs exact |
|---:|---:|---:|---:|
| 100 | 4,134 | 4.99518 × 10⁻⁵ | +2.74 × 10⁻² |
| 200 | 5,603 | 4.89600 × 10⁻⁵ | +6.99 × 10⁻³ |
| 400 | 11,262 | 4.87201 × 10⁻⁵ | +2.05 × 10⁻³ |
| 800 | 33,651 | 4.86607 × 10⁻⁵ | +8.32 × 10⁻⁴ |
| 1600 | 122,805 | 4.86458 × 10⁻⁵ | +5.25 × 10⁻⁴ |

The truncation error decreases monotonically and is already 0.05 % at W = D = 1600 m (80 times the 20 m axis depth, W/H = 80). The residual error is consistent with the slow 1/R decay of the far-field drawdown of a finite-strength sink beneath a constant-head plane, which is why a large domain or exact far-field head is needed for high accuracy. The reported value relies on the exact semi-infinite solution, with the FEM series providing independent verification of the governing equations, boundary conditions and flux evaluation.

## Plausibility

The predicted inflow corresponds to about 0.049 L/s per metre of tunnel, or roughly 4.2 m³/day per metre (about 420 m³/day for a 100 m length). For a low-permeability soil (k = 10⁻⁶ m/s ≈ 0.086 m/day) and a 20 m head difference, this is a physically reasonable order of magnitude: the mean radial hydraulic gradient at the tunnel wall implied by the solution is q/(2πrk) ≈ 2.6, with head loss concentrated near the small tunnel radius and a logarithmic/dipole-like far field. The drawdown contours (figure `mesh_field.png`) show the expected radial-to-dipole pattern, with zero drawdown at the ground surface and far field and the full 20 m drawdown at the drained lining.

## Files

* `tunnel_fem.py` – mesh generation (Gmsh) and P1 FEM solver, including analytical drawdown and exact inflow.
* `run_analysis.py` – convergence studies, JSON results and plots.
* `fem_results.json` – tabulated numerical convergence results.
* `tunnel_mesh.msh` – representative Gmsh mesh.
* `convergence.png` – mesh-refinement and domain-truncation convergence plots.
* `mesh_field.png` – near-tunnel mesh zoom and steady drawdown contour plot.
