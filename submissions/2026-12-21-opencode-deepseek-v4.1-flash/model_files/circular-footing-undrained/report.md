# Undrained bearing capacity of smooth and rough circular footings

## Software

Custom axisymmetric small-strain elastoplastic finite element program
`output/axisym_fem.py`, run with Python 3.11, NumPy 2.4.6 and SciPy 1.17.1.

## Model

**Geometry and idealisation.** Axisymmetric model of a rigid circular footing of
radius $R=1$ m (diameter 2 m) on a deep, weightless, homogeneous clay layer.
The soil domain is $0\le r\le B$, $-H\le z\le 0$ with $B=H=20$ m
(20$R$); a coarser check with $B=H=40$ m gave the same collapse pressure to
within 0.1 %. The axis $r=0$ is the symmetry axis.
The top surface $z=0$ is traction free outside the footing, $r>R$.

**Boundary conditions and loading.** On the symmetry axis $u_r=0$; on the outer
boundary $r=B$, $u_r=0$; and on the base $z=-H$, $u_r=u_z=0$. On the footing
area ($z=0$, $r\le R$) a uniform rigid vertical settlement $\delta$ is
prescribed ($u_z=-\delta$) and increased in stages. For the smooth interface
the radial displacement under the footing is left free, which enforces zero
shear traction ($\tau_{rz}=0$). For the rough interface $u_r=0$ is also
prescribed under the footing (no slip). The average bearing pressure is
$q=-\sum R_z /(\pi R^2)$, where the sum is over the vertical reaction forces at
the constrained footing nodes. The initial state is stress free and
displacement free (weightless soil, no gravity or in-situ stress).

**Constitutive model.** Isotropic linear elasticity with $E=10000$ kPa,
$\nu=0.49$, combined with perfect Tresca (Mohr–Coulomb with $\phi=0$)
plasticity with $c_u=40$ kPa and associated flow. The yield function is
$\max_i\sigma_i-\min_i\sigma_i\le 2c_u=80$ kPa. The stress return is an exact
closest-point projection of the trial principal stresses onto the Tresca
hexagonal prism in the deviatoric plane; the stress update is performed at
each integration point and the consistent algorithmic tangent is obtained by
numerical differentiation of the return map.

## Discretisation, solution and convergence

Eight-node serendipity axisymmetric quadrilaterals are used with full
$3\times3$ Gauss integration (9 integration points per element), which avoids
both the hourglass mode of reduced integration and the loss of accuracy seen
with one-point volumetric integration. Meshes are graded geometrically away
from the footing edge and the ground surface, with the finest element size
$h_0\approx0.02$–$0.06$ m near the edge. Loading is displacement controlled;
each stage is solved by a full Newton–Raphson iteration with line search and
adaptive step size (typical step 0.01–0.015 m), with a relative force
residual tolerance of $10^{-5}$. A typical fine mesh has about 1400 elements,
4500 nodes and 9000 degrees of freedom.

Mesh and domain checks (full-integration Q8 unless noted):

| Case / mesh | $h_0$ (m) | Elements | $\delta$ range (m) | $q_{ult}$ (kPa) |
|---|---:|---:|---:|---:|
| Smooth, coarse graded, $B=H=20$ | 0.060 | 736 | 0–0.12 | 239.1 |
| Smooth, coarse graded, $B=H=40$ | 0.060 | 972 | 0–0.12 | 239.1 |
| Smooth, medium graded | 0.030 | 1161 | 0–0.12 | 233.5 |
| Smooth, fine graded (reference) | 0.040 | 1395 | 0–0.15 | 235.3 |
| Smooth, edge-refined graded | 0.015 | 1296 | 0–0.12 | 231.1 |
| Smooth, reduced-integration check | 0.040 | 1395 | 0–0.20 | 232.3 |
| Rough, fine graded (reference) | 0.040 | 1395 | 0–0.15 | 252.0 |

The load–displacement curves reach a flat plateau beyond $\delta\approx
0.10$–0.12 m (i.e. about 5–6 % of the footing diameter), as shown in
`output/load_displacement.png`. The remaining mesh sensitivity reflects the
stress singularity at the sharp footing edge; the fine full-integration
results are selected as the reported values, with an estimated discretisation
uncertainty of about ±2 %. Domain-size variation is negligible (239.1 kPa on
both $B=H=20$ and 40 m meshes).

## Results

| Quantity | Value | $q_{ult}/c_u$ |
|---|---:|---:|
| `q_ult_smooth` | **234 kPa** | 5.85 |
| `q_ult_rough` | **252 kPa** | 6.30 |

The rough interface increases the average bearing pressure by about 7.7 %
relative to the smooth interface, because no-slip mobilises additional shear
resistance beneath and around the footing. The values are of the expected
order for an undrained circular footing on homogeneous Tresca clay: the
classic axisymmetric smooth/rough collapse factors are about 6.05 and 6.35,
and the computed factors are within a few percent of these, with the
displacement finite element mesh tending slightly on the low side because the
edge singularity is not fully resolved. The elastic parameters $E$ and $\nu$
govern the pre-peak stiffness and yield spread only; the large-settlement
plateau is controlled by $c_u$, as expected for perfect plasticity.

Model files, scripts and the load–displacement plot are left in `output/`
(`axisym_fem.py`, `load_displacement.png`, and the run result files).
