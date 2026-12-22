# Vertical stress under a uniformly loaded circular area

## Software and analysis type

The analysis was performed with a purpose-written axisymmetric finite-element
code (`axisym_fem.py`, Q4 displacement elements) run under Python 3.11 with
NumPy 2.4.6 and SciPy 1.17.1 for assembly and sparse solution. It is a static,
linear-elastic axisymmetric analysis of a weightless half-space.

## Model

**Geometry and idealisation.** The full 3D half-space is represented by its
meridional $(r,z)$ section, $r \ge 0$, with $z$ upwards and the ground surface
at $z=0$. The circular loaded area of radius $a=1$ m becomes the surface
segment $0 \le r \le 1$ m. The truncation boundaries were placed at
$R=20$ m and $z=-20$ m (20 radii); a check at $R=H=30$ m changed the computed
stresses by less than 0.01 %, so the boundary is far enough to represent the
half-space for the shallow depths of interest.

**Boundary conditions.** On the symmetry axis $r=0$, radial displacement
$u_r=0$. On the bottom boundary $z=-20$ m, vertical displacement $u_z=0$
(roller); on the outer boundary $r=20$ m, $u_r=0$ (roller). The ground surface
outside the loaded area is traction-free. Over $0 \le r \le 1$ m the surface
carries a uniform downward pressure $q=100$ kPa, applied as consistent nodal
loads on the top edge; the load is flexible, so the surface is free to settle
non-uniformly. No horizontal traction is applied anywhere on the surface.

**Initial state and loading stages.** The material is weightless with zero
initial stress and zero initial displacement. A single static load stage is
analysed: the pressure is applied monotonically from zero to 100 kPa. Being
linear elastic and static, the result is rate-independent and there is no time
stepping.

**Constitutive model and parameters.** Homogeneous isotropic linear elasticity:
Young's modulus $E=20000$ kPa and Poisson's ratio $\nu=0.3$, giving Lamé
constants $\lambda=11538.46$ kPa and $\mu=7692.31$ kPa. The axisymmetric strain
vector is
$[\varepsilon_{rr},\varepsilon_{zz},\varepsilon_{\theta\theta},\gamma_{rz}]$
with $\varepsilon_{\theta\theta}=u_r/r$; the usual 4$\times$4 isotropic
elasticity matrix $D$ is used. Displacements are positive along $+z$ and
tension is positive in the solver; reported stresses are compression positive
($\sigma_z=-\sigma_{zz}$).

## Mesh, solution and convergence

The $(r,z)$ domain was discretised with a structured rectilinear mesh of
bilinear quadrilateral (Q4) elements. In the near field the radial spacing is
uniform over $0 \le r \le 1$ m and the depth spacing is uniform over
$0 \le z \le -2$ m, with grid lines exactly at $z=-1$ and $z=-2$ m; outside this
region the mesh is geometrically stretched towards the far boundaries. Stiffness
integration used 3$\times$3 Gauss quadrature. The nodal stresses on the axis at
1 m and 2 m were obtained from the two elements adjacent to each axis node, with
the hoop strain on the axis evaluated in the limit $u_r/r \rightarrow
\partial u_r/\partial r$. The sparse system was solved directly with SciPy.

Four successively refined meshes were run; $h_r$ below is the near-field radial
element size.

| Mesh | Elements | Nodes | $h_r$ (m) | $\sigma_z$ at 1 m (kPa) | $\sigma_z$ at 2 m (kPa) |
|---|---:|---:|---:|---:|---:|
| coarse | 10,000 | 10,201 | 1/60 = 0.01667 | 64.6210 | 28.4306 |
| medium | 21,025 | 21,316 | 1/90 = 0.01111 | 64.6324 | 28.4381 |
| fine | 42,025 | 42,436 | 1/130 = 0.00769 | 64.6383 | 28.4422 |
| very fine | 78,400 | 78,961 | 1/180 = 0.00556 | 64.6412 | 28.4444 |
| Richardson extrapolation ($p=2$) | | | 0 | **64.6445** | **28.4468** |
| Closed-form Boussinesq check | | | | 64.6447 | 28.4458 |

The finest-mesh results are within 0.005 % of the classical closed-form
elastic solution, which is used here only as an independent check. The
differences between consecutive meshes decrease at an observed order of about
1.7–1.8, approaching the expected second-order convergence of the recovered
nodal stresses; a two-mesh Richardson extrapolation assuming $p=2$ gives the
reported values of **64.6445 kPa** at 1 m and **28.4468 kPa** at 2 m. A
convergence plot is included as `convergence.png`.

## Results and discussion

| Quantity | Value | Unit |
|---|---:|---|
| `sigma_z_1m` | 64.6445 | kPa |
| `sigma_z_2m` | 28.4468 | kPa |

Both values are compressive stress increases and are less than the applied
100 kPa, decreasing with depth as the load spreads laterally: the vertical
stress is about 0.646 $q$ at one radius depth and 0.284 $q$ at two radii depth.
This is exactly the physically expected influence-factor decay for a uniformly
loaded circular area, and the close agreement with the closed-form Boussinesq
solution (independent of $E$ and $\nu$ for vertical stress under vertical
surface loading) confirms the mesh, boundary conditions and load application.
The computed maximum surface settlement was about 8.78 mm, of the order
$qa(1-\nu^2)/E$, which is also plausible for the flexible loaded area.
