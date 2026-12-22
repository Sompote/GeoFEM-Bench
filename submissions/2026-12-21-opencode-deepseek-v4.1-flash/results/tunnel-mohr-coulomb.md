# Circular tunnel in Mohr-Coulomb ground: plastic zone and wall convergence

## Software and deliverables

- **Analysis software:** `TunnelMC-FE v1.0`, a custom axisymmetric (radial) small-strain elastoplastic finite-element code written in Python 3.11.15 with NumPy 2.4.6 / SciPy 1.17.1 (`output/fe_axisymmetric.py`).
- **Independent verification:** a closed-form implementation of the Salencon (1969) cylindrical-cavity solution built directly from the equilibrium, yield and flow equations (`output/analysis_salencon.py`).
- **Supporting files:** `output/convergence.json`, `output/salencon_results.json`, `output/profiles.png`.

## Model

**Geometry and idealisation.** Circular tunnel of radius \(a=3.0\) m in homogeneous ground under plane strain. Because the initial stress and support pressure are axisymmetric, the problem is solved as a radial axisymmetric model, \(r\in[a,R_\mathrm{out}]\), with a geometrically graded 1-D finite-element mesh and a plane-strain condition in the tunnel axis direction.

**Initial state and loading stages.** Initial stress is isotropic compression \(p_0=2000\) kPa (\(\sigma_r=\sigma_\theta=\sigma_z\) in the sense of the in-plane stresses; geostatic gravity is neglected). The initial state is elastic and well inside the yield surface. Excavation is simulated by reducing the uniform internal support pressure at \(r=a\) from \(p_0=2000\) kPa to the final value \(p_i=100\) kPa in 80 equal quasi-static increments. Each increment is solved by Newton-Raphson iteration with a consistent elastoplastic tangent and a residual tolerance of \(10^{-7}\). No time-dependence is present.

**Boundary conditions.** At the tunnel wall the radial stress is prescribed to the support pressure, \(\sigma_r(a)=p_i=100\) kPa. The outer boundary is restrained radially, \(u_r(R_\mathrm{out})=0\), at a distance chosen after the boundary-convergence study below (final runs use \(R_\mathrm{out}=450\) m \(=150a\); a 900 m \(=300a\) check is also reported). The plane-strain axial stress follows the elastic/plastic constitutive response.

**Constitutive model and parameters.** Linear elastic-perfectly plastic Mohr-Coulomb material with non-associated plastic flow:

- \(E=200\) MPa \(=200\,000\) kPa, \(\nu=0.3\), hence \(G=E/[2(1+\nu)]=76\,923\) kPa;
- \(c'=150\) kPa, \(\phi'=25^\circ\), dilatancy \(\psi=0^\circ\);
- compression-positive principal stresses: yield function
  \[
  f=\sigma_\theta-N_\phi\sigma_r-\sigma_c\le 0,\qquad
  N_\phi=\frac{1+\sin\phi}{1-\sin\phi}=2.46391,
  \]
  \[
  \sigma_c=2c\sqrt{N_\phi}=470.906\ \text{kPa};
  \]
- plastic potential \(g=\sigma_\theta-N_\psi\sigma_r\) with
  \(N_\psi=(1+\sin\psi)/(1-\sin\psi)=1\) for \(\psi=0\), giving
  \(d\varepsilon_r^p=-N_\psi d\varepsilon_\theta^p\), i.e. zero plastic volumetric strain. In the plastic zone \(\sigma_\theta\) is the major principal stress, \(\sigma_r\) the minor principal stress, and the elastic plane-strain \(\sigma_z=\nu(\sigma_r+\sigma_\theta)\) remains intermediate.

## Mesh, boundary and step convergence

The radial FE mesh uses linear displacement elements and 3-point Gauss integration. Near the tunnel wall the element size is geometrically graded, with first-element size \(dr_0\) from 0.04 to 0.005 m and growth ratio 1.01-1.06. A dense mesh has at most 484 elements. Boundary distance and mesh refinement results (wall convergence positive inward and plastic radius inferred from the radial-stress crossing \(\sigma_r=p_R\)) are:

| Study | Parameter | Elements | Plastic radius (m) | Wall convergence (mm) |
|---|---|---:|---:|---:|
| Outer boundary | \(R_\mathrm{out}=45\) m (\(15a\)) | 225 | 6.613 | 108.626 |
| Outer boundary | \(R_\mathrm{out}=90\) m | 261 | 6.572 | 113.461 |
| Outer boundary | \(R_\mathrm{out}=180\) m | 297 | 6.555 | 114.744 |
| Outer boundary | \(R_\mathrm{out}=450\) m (\(150a\)) | 344 | 6.606 | 115.117 |
| Outer boundary | \(R_\mathrm{out}=900\) m (\(300a\)) | 379 | 6.615 | 115.169 |
| Mesh refinement | \(dr_0=0.040\) m, \(q=1.06\) | 112 | 6.579 | 114.639 |
| Mesh refinement | \(dr_0=0.020\) m, \(q=1.03\) | 221 | 6.552 | 114.992 |
| Mesh refinement | \(dr_0=0.010\) m, \(q=1.02\) | 344 | 6.606 | 115.117 |
| Mesh refinement | \(dr_0=0.005\) m, \(q=1.015\) | 484 | 6.600 | 115.143 |
| Load steps | 20, 40, 80, 160 steps | 297 | 6.619 (identical) | 114.660 (identical) |

The outer-boundary study is important here: because the plastic zone extends to about \(2.2a\), a fixed boundary at the minimum 15 radii still suppresses the far-field displacement and underestimates wall convergence by about 5.5 %. Expanding the boundary to 150-300 radii reduces that boundary bias to below 0.1 %. Mesh refinement changes wall convergence by only about 0.4 % between the coarsest and finest meshes (the finest FE value is 115.14 mm); the result is independent of load-step size once at least 20 steps are used.

## Results

The closed-form solution with the stated parameters gives the critical pressure at which yielding first occurs at the wall,
\[
p_R=\frac{2p_0-\sigma_c}{N_\phi+1}=1018.82\ \text{kPa}.
\]
Since the final support pressure \(p_i=100\) kPa is below \(p_R\), a plastic annulus forms. Matching the plastic radial-stress field to the elastic field at \(r=R\) gives
\[
\frac{R}{a}=\left(\frac{p_R+c\cot\phi}{p_i+c\cot\phi}\right)^{1/(N_\phi-1)}
=2.20349,
\qquad
R=6.61048\ \text{m}.
\]
Integrating the kinematic/elastic volumetric relation in the plastic zone with zero plastic volumetric strain (\(\psi=0\)) and continuity of displacement at \(r=R\) gives the inward wall displacement
\[
u_r(a)=115.238\ \text{mm}\quad(0.115238\ \text{m}).
\]
The FE analyses converge to the same result: at \(R_\mathrm{out}=450\) m and 484 elements the FE wall convergence is 115.143 mm and plastic radius 6.60 m, within about 0.1 % of the closed-form values.

**Reported quantities**

| Quantity | Value | Unit |
|---|---:|---|
| `plastic_radius` | **6.61048** | m |
| `wall_convergence` | **115.238** | mm |

![Stress and displacement profiles](profiles.png)

## Discussion and plausibility

The yielded zone reaches about 2.2 tunnel radii because the support pressure (100 kPa) is far below the ~1019 kPa pressure needed to keep the wall elastic, while the initial stress \(p_0=2000\) kPa is about 13 times the cohesion. At the wall the computed radial stress equals the applied 100 kPa and the hoop stress is \(N_\phi p_i+\sigma_c=717.3\) kPa; the hoop stress rises to a maximum of about 2981 kPa at the elastic-plastic interface and then decays to the far-field 2000 kPa. The plastic strains are largest at the wall (hoop plastic strain about 4 %), and the predicted convergence is roughly three times the purely elastic Kirsch value of 37.1 mm for a 1900 kPa pressure drop, which is a plausible magnitude for a low-support tunnel with a well-developed plastic zone. Stresses remain compressive throughout, and the smooth matching of stresses and displacement at \(r=R\) confirms equilibrium and kinematic consistency. The agreement between the independent finite-element integration and the closed-form solution (about 0.1 % in both quantities) provides a strong check on the reported values.
