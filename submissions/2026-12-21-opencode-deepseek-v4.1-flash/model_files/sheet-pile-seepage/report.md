# Seepage under a single sheet pile in a layer of finite depth

## Software and analysis type

- **Software:** scikit-fem 12.0.2 under Python 3.11 (NumPy 2.4.6, SciPy 1.17.1); plots with Matplotlib 3.11.2.
- **Analysis:** two-dimensional steady-state saturated seepage (Laplace equation), single stage; no time stepping or initial state is required. Validation/cross-check with the closed-form conformal-mapping elliptic-integral solution.

## Model

### Geometry and coordinate system

A vertical cross-section is used with the impermeable base at \(y=0\), the horizontal ground surface at \(y=10\ \mathrm{m}\), and the sheet pile at \(x=0\). The pile penetrates \(6\ \mathrm{m}\), from the ground surface \(y=10\ \mathrm{m}\) down to its tip at \(y=4\ \mathrm{m}\). The permeable layer is \(T=10\ \mathrm{m}\) thick, homogeneous and isotropic with \(k=1\times10^{-5}\ \mathrm{m/s}\). The model extends \(L=40\ \mathrm{m}\) upstream and downstream, satisfying the required minimum of 40 m on each side; checks with \(L=60\) and \(80\ \mathrm{m}\) are reported below.

### Constitutive law and governing equation

Saturated, incompressible, Darcy flow with constant hydraulic conductivity:

\[
\mathbf{v}=-k\nabla h,\qquad \nabla\cdot\mathbf{v}=0
\quad\Longrightarrow\quad
\nabla^2 h=0,
\]

where \(h\) is total hydraulic head. The analysis is confined: the ground surface is a specified-head boundary on both sides, the base is impermeable, and the sheet pile is impermeable.

### Boundary conditions and symmetry

The water-level difference across the wall is \(\Delta h=4\ \mathrm{m}\). Using a downstream head of 0 and upstream head of 4 m:

- Upstream ground surface (\(y=10,\ x<0\)) and upstream far boundary (\(x=-40\)): \(h=4\ \mathrm{m}\).
- Downstream ground surface (\(y=10,\ x>0\)) and downstream far boundary (\(x=+40\)): \(h=0\ \mathrm{m}\).
- Impermeable base (\(y=0\)): \(\partial h/\partial n=0\).
- Sheet-pile faces (\(x=0,\ 4<y<10\)): \(\partial h/\partial n=0\).

Because the geometry is symmetric about \(x=0\) while the boundary heads are antisymmetric about the mean head of 2 m, the exact solution satisfies \(h(-x,y)=4-h(x,y)\). Therefore \(h=2\ \mathrm{m}\) along the symmetry plane below the pile tip (\(x=0,\ 0<y<4\)). This permits solving only the upstream half-domain \(x\in[-40,0]\) with:
top and left boundaries \(h=4\); right boundary \(h=2\) for \(0<y<4\); bottom no-flow; right boundary \(y\in[4,10]\) no-flow. The flux crossing the symmetry plane below the pile tip in the half-domain is the **full** flow rate under the wall, because all flow from upstream to downstream crosses that plane exactly once.

### Mesh and solution

A structured triangular mesh with quadratic (\(P_2\)) finite elements is used on the half-domain. Mesh spacing is geometrically graded toward the sheet-pile tip \((0,4)\), where the potential has a square-root singularity (the \(P_2\) mesh resolves the resulting \(r^{-1/2}\) gradient). The flow rate is obtained from the consistent boundary reaction on the symmetry-plane Dirichlet segment, equivalent to \(q=\int_0^4 -k\,\partial h/\partial x\,\mathrm{d}y\). Steady linear solve; no time stepping.

## Convergence and verification

### Mesh convergence

Relative errors below are against the independent closed-form conformal-mapping result (see next section); all meshes use the same geometric grading exponent.

| nx | ny | triangles | \(P_2\) DOFs | \(q\) (m\(^3\)/s per m) | relative error |
|---:|---:|---:|---:|---:|---:|
| 40 | 50 | 4,000 | 8,181 | 1.7303393e-05 | 0.0183 % |
| 80 | 100 | 16,000 | 32,361 | 1.7301777e-05 | 0.0089 % |
| 120 | 150 | 36,000 | 72,541 | 1.7301284e-05 | 0.0061 % |
| 160 | 200 | 64,000 | 128,721 | 1.7301044e-05 | 0.0047 % |
| 200 | 250 | 100,000 | 200,901 | 1.7300901e-05 | 0.0038 % |

The error decreases monotonically at approximately first order in \(1/n_x\), and Richardson extrapolation gives \(1.73002\times10^{-5}\ \mathrm{m^3/s}\) per metre. The analytical conformal solution is \(1.7300235\times10^{-5}\ \mathrm{m^3/s}\) per metre, an agreement of better than 0.004 % at the finest mesh.

### Far-field boundary check

Moving the upstream/far-field boundary from \(L=40\) to \(60\) and \(80\ \mathrm{m}\) changed \(q\) by only 0.0006 % and less than 0.00001 %, respectively, so \(L=40\ \mathrm{m}\) is adequate.

### Closed-form cross-check

Mapping the strip-with-slit domain to a rectangle gives the exact result for a single sheet pile in a layer of finite depth:

\[
q = k\,\Delta h\,\frac{K\!\left(\cos\frac{\pi d}{2T}\right)}
{2\,K\!\left(\sin\frac{\pi d}{2T}\right)},
\]

where \(K\) is the complete elliptic integral of the first kind, \(d=6\ \mathrm{m}\), \(T=10\ \mathrm{m}\), \(\Delta h=4\ \mathrm{m}\). With \(d/T=0.6\) this gives \(K(\cos 0.3\pi)/(2K(\sin 0.3\pi))=0.432506\), hence \(q=0.432506\times k\Delta h=1.73002\times10^{-5}\ \mathrm{m^3/s}\) per metre, independently confirming the FEM result.

## Results

\[
\boxed{q = 1.7300\times10^{-5}\ \mathrm{m^3/s\ per\ m}}
\]

Normalized: \(q/(k\Delta h)=0.43251\).

![Total head contours and mesh convergence](seepage_flow_net_and_convergence.png)

The head contours (left) show the expected strong concentration of gradient around the pile tip and nearly vertical equipotentials far upstream/downstream. Plausibility checks: the layer transmission for a 10 m thickness and 4 m head difference is \(k\Delta h=4.0\times10^{-5}\ \mathrm{m^2/s}\); the pile blocks 60 % of the layer depth, reducing flow to 43 % of this open-layer scale, which is physically reasonable. In the limits \(d\to0\) the resistance vanishes and \(q\to\infty\) (no wall), while \(d\to T\) seals against the base and \(q\to0\), both consistent with the solution.

## Files left in `output/`

- `answer.json` — reported quantity.
- `fem_seepage2.py` — scikit-fem model, mesh generator and solver.
- `make_figures.py` — convergence table and flow-net figure generation.
- `convergence.csv` — convergence data.
- `seepage_flow_net_and_convergence.png` — head contours and convergence plot.
- `fem_seepage.py` — initial finite-element script (equivalent half-domain model).
