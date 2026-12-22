# Unconfined seepage through a rectangular dam — engineering report

## Result

For a homogeneous isotropic embankment 10 m wide and 10 m high on an impermeable base, with upstream water depth 8 m, downstream tailwater depth 2 m and hydraulic conductivity \(k=10^{-6}\) m/s, the steady discharge per metre length is

\[
q = 3.0\times 10^{-6}\ {\rm m^3\,s^{-1}\,per\ m}\qquad(=3.0\times10^{-6}\ {\rm m^2\,s^{-1}}).
\]

This is the Dupuit–Charny exact discharge \(q=k(H_1^2-H_2^2)/(2L)\).  An independent body-fitted finite-element free-surface analysis gives \(2.9980\times10^{-6}\) m³/s/m on the finest mesh (80 × 80), within 0.07 % of the exact value; the numerical convergence is shown below.

## Software and analysis files

* **Finite-element software:** scikit-fem **12.0.2** (Python 3.11.2, NumPy, SciPy 1.17.1, Matplotlib 3.11.2). MeshIO 5.3.5 was used only to export the VTU model. No external solver or web resource was used.
* **Solver script:** `run_fe_seepage.py` (self-contained; generates all results and figures).
* **Model files / results:** `fe_solution_nx80.npz`, `dam_seepage_nx80.vtu`, `free_surface_profile.csv`, `convergence.csv`, `analysis_summary.json`.
* **Figures:** `head_and_free_surface.png`, `convergence.png`.
* **Answer file:** `answer.json`.

## Model

### Geometry and boundary conditions

The cross-section is the rectangle \(0\le x\le L=10\) m, \(0\le y\le 10\) m, with the saturated domain bounded above by the unknown phreatic surface \(y=s(x)\).  Only the saturated zone is meshed (sharp-interface free-surface formulation):

* Upstream face, \(x=0,\ 0<y<8\) m: prescribed total head \(H=H_1=8\) m.
* Impermeable base, \(y=0\): \(\partial H/\partial n=0\).
* Downstream face below tailwater, \(x=L,\ 0<y<2\) m: \(H=H_2=2\) m.
* Downstream seepage face, \(x=L,\ 2<y<s(L)\): pressure head zero, hence \(H=y\).
* Phreatic surface, \(y=s(x)\): \(H=y\) (zero pressure) and zero normal flux, \(\partial H/\partial n=0\); the exit height \(h_e=s(L)\) is part of the solution.

### Constitutive model and parameters

Steady saturated Darcy flow in a rigid, homogeneous isotropic porous medium:

\[
\nabla\cdot(k\nabla H)=0,\qquad k=10^{-6}\ {\rm m/s},
\]

where \(H=p/(\rho g)+y\) is total head.  The problem is steady, so there is **no time stepping or storage/loading stage**.  A sharp-interface saturated-only model was chosen instead of a saturated–unsaturated Richards model because the statement gives no soil-water characteristic curve or relative-permeability function; the sharp-interface formulation avoids introducing arbitrary retention parameters.  The initial condition for the nonlinear free-surface iteration was a Dupuit-type parabola ending at \(h_e\approx3.05\) m.

### Mesh, discretisation and nonlinear solution

A structured body-fitted triangular mesh is constructed under \(y=s(x)\) with \(n_x\) divisions in \(x\) and \(n_y\) divisions vertically; each quadrilateral cell is split into two linear (P1) triangles.  The downstream boundary is forced to contain a node exactly at \(y=H_2=2\) m so the tailwater/seepage-face boundary split is represented exactly.  The mesh is regenerated for each free-surface shape update.  The head is approximated with continuous P1 elements (scikit-fem `ElementTriP1`), and the sparse linear system is solved directly in SciPy.

The phreatic line is represented by a natural cubic spline \(s(x)\) through 11 equally spaced knots (10 free knot values, including the exit height; \(s(0)=8\) m fixed).  For each trial shape the linear FE problem is solved and the integrated outward normal flux is evaluated on every free-surface facet from the adjacent triangle gradient.  The knot values are then found by nonlinear least squares (Levenberg–Marquardt) on those facet residuals, excluding only the first two facets adjacent to the upstream corner where the equipotential upstream face meets the free surface and the gradient has the classical corner singularity.  On the finest mesh the maximum facet flux residual is 1.8 × 10⁻³ (normalized by \(L\)); it is concentrated at the two corner facets while interior free-surface residuals are two orders of magnitude smaller.

Discharge is evaluated from the FE solution by integrating the horizontal Darcy flux \(-k\,\partial H/\partial x\) across interior vertical cross-sections, averaging the gradients of the two adjacent triangles on each side of the section.  This avoids the singular nodal reactions at the upstream/downstream boundary corners.  The reported numerical value is the mid-section (\(x=5\) m) integral; the mean over the central 70 % of sections is also reported as a check.

## Mesh convergence and results

Computations were performed on five uniformly refined meshes (all with cubic-spline free-surface representation and the same boundary conditions).  The mesh-refinement results are:

| Mesh \(n_x\times n_y\) | Elements | Exit height \(h_e\) (m) | \(q/k\) at \(x=5\) m (m) | \(q\) (m³/s/m) | \(q/k\) interior mean (m) |
|---:|---:|---:|---:|---:|---:|
| 20 × 20 | 800 | 3.1185 | 2.99498 | 2.99498 × 10⁻⁶ | 2.99516 |
| 30 × 30 | 1 800 | 3.0496 | 2.99551 | 2.99551 × 10⁻⁶ | 2.99559 |
| 40 × 40 | 3 200 | 3.0115 | 2.99625 | 2.99625 × 10⁻⁶ | 2.99640 |
| 50 × 50 | 5 000 | 2.9875 | 2.99686 | 2.99686 × 10⁻⁶ | 2.99678 |
| 60 × 60 | 7 200 | 2.9709 | 2.99734 | 2.99734 × 10⁻⁶ | 2.99723 |
| **80 × 80** | **12 800** | **2.9498** | **2.99801** | **2.99801 × 10⁻⁶** | **2.99773** |

The mid-section discharge increases monotonically toward \(q/k=3.000\) m as the mesh is refined; the change from 60 × 60 to 80 × 80 is only 0.022 %, and extrapolation to \(h\to0\) is consistent with 3.000 m (i.e. \(q=3.000\times10^{-6}\) m³/s/m).  The interior-mean flatter values are within 0.08 % of the exact value on the finest mesh.  Vertical-resolution checks (40 × 60 and 60 × 40) and a finer free-surface spline (16 knot intervals at 40 × 40) changed the discharge by less than 0.08 %, confirming that both mesh and free-surface parameterisation are adequate.

The computed free surface (80 × 80 mesh) exits the downstream face at about \(y=2.95\) m, i.e. the seepage face extends roughly 0.95 m above the 2 m tailwater, and the phreatic line falls smoothly from 8 m at the upstream face to that exit point.  Total-head contours and the phreatic line are shown in `head_and_free_surface.png`; `convergence.png` shows discharge convergence and free-surface profiles for three meshes.

![Total head and free surface](head_and_free_surface.png)

![Mesh convergence and free-surface profiles](convergence.png)

## Plausibility discussion

The FE solution is physically consistent: head decreases from 8 m upstream to 2 m at the tailwater boundary, the phreatic surface lies above the tailwater and meets the downstream face at a distinct seepage-face exit point, and flow exits through both the submerged downstream face and the seepage face above tailwater.  The discharge is controlled by the head difference squared, \(H_1^2-H_2^2=64-4=60\) m², with the exact Charny/Dupuit result

\[
q_{\rm exact}=k\frac{H_1^2-H_2^2}{2L}
=10^{-6}\frac{64-4}{2\times10}=3.0\times10^{-6}\ {\rm m^3\,s^{-1}\,per\ m}.
\]

Charny's theorem shows that for a homogeneous dam with vertical faces on a horizontal impermeable base this discharge is exact even when a seepage face is present (the free-surface shape differs from the simple Dupuit parabola, but the total discharge does not).  Our independent body-fitted FE solution reproduces that discharge within 0.07 % and approaches it monotonically under mesh refinement, giving confidence in the reported value.  The slight remaining scatter (and the mesh-dependent exit height near the singular seepage-face corner) is attributable to the P1 gradient discontinuity and corner singularities at the upstream top corner and seepage-face exit; it has negligible influence on the integrated discharge.
