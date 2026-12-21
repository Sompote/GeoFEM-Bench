# Rough strip footing on undrained clay under combined vertical and horizontal load

## 1. Software and solution method

The analysis was performed with a purpose-written plane-strain, small-strain elastoplastic finite-element program in Python 3.11 using NumPy 2.4.6 and SciPy 1.17.1 (`fe_model.py`). The element is an 8-node serendipity quadrilateral (Q8). The deviatoric part of the stiffness and internal force is integrated with full 3x3 Gauss quadrature, while the volumetric part is integrated with 2x2 Gauss quadrature (selective reduced integration) to avoid volumetric locking in the nearly incompressible undrained limit. The nonlinear incremental equations are solved with a Newton-Raphson scheme using the consistent algorithmic tangent and a backtracking line search.

The implementation was verified by checking the plane-strain elastic stiffness/rigidity behaviour and by computing the pure vertical bearing capacity of the same surface footing with smooth and perfectly rough interfaces. Those checks extrapolated to \(V_0\approx 514\) kN/m, i.e. \(N_c=V_0/(B c_u)\approx 5.14\), as expected for a weightless Tresca strip footing.

## 2. Model geometry, boundary conditions and loading stages

- **Geometry:** full plane-strain domain, 20 m wide (\(x\in[-10,10]\) m, 5B each side of the 2 m wide footing) and 10 m deep (\(y\in[-10,0]\) m, 5B below the surface), unit thickness. The boundaries are five footing widths from the loaded area, beyond the significant plastic zone; the mesh is strongly graded towards the footing. A schematic and mesh zoom are shown in Fig. 1.
- **Footing:** rigid, perfectly rough strip of width \(B=2\) m centred at \(x=0\) on the ground surface \(y=0\). All surface nodes in \(-1\le x\le 1\) m are tied to two rigid-body translation degrees of freedom, \(U_x\) and \(U_y\); rotation is restrained. The interface is perfectly rough (no relative slip), so both translations are uniform along the base.
- **Boundary conditions:** base \(y=-10\) m fixed (\(u_x=u_y=0\)); vertical sides \(x=\pm 10\) m on rollers (\(u_x=0\), \(u_y\) free); ground surface outside the footing is traction-free.
- **Initial state:** weightless soil, zero initial stresses and zero initial displacements.
- **Stage 1 (small vertical load and horizontal load):** a small vertical preload \(V_s=10\) kN/m (about 2% of the pure vertical capacity) is applied first by force control. The horizontal load is then ramped from 0 to \(H=50\) kN/m in ten 5 kN/m increments while the vertical load is held at \(V_s\). Both rigid-footing translations are free during this stage; rotation remains fixed. The final horizontal force is \(H/(B c_u)=50/(2\times 50)=0.5\), i.e. half of the nominal sliding capacity \(B c_u\).
- **Stage 2 (failure under increasing vertical load):** the horizontal force is kept constant at 50 kN/m (force controlled) and the vertical movement is switched to displacement control by pushing the footing downwards. The vertical reaction \(V=-F_y\) is recorded until it reaches a well-defined plateau (failure). Horizontal translation remains free while rotation is prevented. The small preload value is not critical for a perfectly plastic material; it only ensures a positive initial contact load.

![Model geometry and graded Q8 mesh](model_schematic.png)

*Figure 1. Model geometry/boundary conditions (left) and zoom of the graded Q8 mesh near the footing (right).*

## 3. Constitutive model and parameters

The soil is linear elastic - perfectly plastic Tresca clay in plane strain:

- \(c_u=50\) kPa (undrained shear strength);
- \(E=15000\) kPa, \(\nu=0.49\), giving \(G=E/[2(1+\nu)]=5033.6\) kPa and plane-strain volumetric coefficient \(K_p=G/(1-2\nu)=251678\) kPa;
- weightless, no hardening, no softening.

In plane strain the in-plane stress state is represented by \(p=(\sigma_x+\sigma_y)/2\), \(s=(\sigma_x-\sigma_y)/2\) and \(\tau=\tau_{xy}\). The deviatoric yield measure is
\[
q=\sqrt{s^2+\tau^2}\le c_u ,
\]
which is the plane-strain Tresca criterion when \(\sigma_z\) is the intermediate principal stress. With \(\nu=0.49\), the elastic plane-strain \(\sigma_z=2\nu p=0.98p\), and in the yielded zone \(|p|\) is a few \(c_u\), so \(|(2\nu-1)p|\ll c_u\); hence \(\sigma_z\) lies between the in-plane principal stresses and the reduced criterion is valid. Plastic flow is associative, using a radial return algorithm in the \((s,\tau)\) plane; plastic volumetric strain is zero, so \(p=K_p(\varepsilon_x+\varepsilon_y)\) is purely elastic. The consistent tangent is used in every Newton iteration.

## 4. Mesh and time-stepping convergence

A structured, non-uniform Q8 mesh was used, refined strongly near the footing and surface. Three successively refined meshes were analysed, changing simultaneously the number of elements across the footing (`n_in`), the number grading outward from the footing edge (`n_side`), and the number grading downward from the surface (`ny`):

| Mesh | n_in | n_side | ny | Elements | Nodes | Reduced DOFs | \(V\) at \(u_y=-0.10\) m (kN/m) | Plateau \(V\) (kN/m) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse | 10 | 16 | 28 | 1176 | 3669 | 7298 | 502.8 | 504.1 at \(u_y=-0.131\) m |
| Fine | 16 | 24 | 42 | 2688 | 8277 | 16490 | 481.5 | 482.2 at \(u_y=-0.141\) m |
| Finer | 20 | 30 | 54 | 4320 | 13229 | 26378 | 473.3 | 473.4 at \(u_y=-0.106\) m |

The load-displacement curves (Fig. 2) reach a plateau well before the maximum imposed penetration; the vertical reaction changes by only a few tenths of a kN/m over the last 0.03-0.04 m. In Stage 1 the horizontal reaction remains 50.00 kN/m to Newton tolerance and the vertical load stays at 10 kN/m as prescribed. For the coarse mesh, a fixed vertical increment of 0.002 m and an adaptive increment run gave plateau values differing by less than 0.1 kN/m (<0.02%), confirming time-step independence. The adaptive vertical increments were \(10^{-4}\) to \(1.2\times10^{-2}\) m and the relative Newton residual tolerance was \(10^{-6}\).

One-at-a-time mesh sensitivity runs around the coarse mesh at \(u_y=-0.10\) m gave: baseline 502.8 kN/m; refining only `n_in` 10→16 gives 502.2 kN/m (change -0.6); refining only `n_side` 16→24 gives 486.7 kN/m (-16.1); refining only `ny` 28→42 gives 498.8 kN/m (-4.0). Thus the convergence is controlled mainly by the graded element sizes near the footing edge/depth, for which the first element size scales as \(n_{\rm side}^{-1.4}\) and \(n_y^{-1.4}\) (grading exponent 1.4), while inside-footing size scales as \(n_{\rm in}^{-1}\). Fitting all six runs with the power-law mesh-error model
\[
V_{\rm FE}=V_0 + A\,n_{\rm in}^{-q}+B\,n_{\rm side}^{-1.4q}+C\,n_y^{-1.4q}
\]
gives \(V_0=445.0\) kN/m, \(q=0.82\), and an RMS residual of only 0.08 kN/m (Fig. 3). This multi-direction fit and the three-mesh extrapolations bracket the collapse load within about \(\pm 3\) kN/m (roughly 0.7%). The extrapolated pure-vertical smooth and rough checks converge to about 514 kN/m, corroborating the mesh-error treatment.

![Load-displacement curves](load_displacement.png)

*Figure 2. Vertical reaction versus downward footing penetration for the three meshes, with \(H\) held at 50 kN/m; the dashed line is the extrapolated collapse load.*

![Mesh convergence](mesh_convergence.png)

*Figure 3. Mesh convergence of the combined-load plateau and one-at-a-time mesh sensitivity checks.*

## 5. Results and discussion

The computed collapse load for the perfectly rough strip footing under \(H=50\) kN/m (\(H/(B c_u)=0.5\)) is

\[
\boxed{V_{\rm ult}\approx 445\ {\rm kN/m}\ \text{(per metre of footing)}}
\]

corresponding to an average bearing pressure of about 222.5 kPa on the 2 m wide base, or \(V_{\rm ult}/(B c_u)\approx 4.45\). For reference, the pure vertical capacity of the same footing is about 514 kN/m, so the applied horizontal load reduces the vertical capacity to roughly 0.87 of its uniaxial value. This is a substantial but reasonable reduction for a load inclined at half the sliding capacity: the horizontal shear stresses use part of the available undrained shear strength and break the symmetry of the bearing mechanism, while the perfectly rough, non-rotating base still allows the soil to develop a bearing mechanism. The failure is ductile with a clear plateau in vertical reaction as plastic shearing spreads beneath and beside the footing; horizontal displacement grows during Stage 2 while the horizontal reaction remains at the prescribed 50 kN/m. The result is consistent with the expected convex interaction between vertical and horizontal capacities of an undrained clay foundation.

## 6. Files

- `fe_model.py` - plane-strain elastoplastic Q8 FE code and analysis driver.
- `postprocess.py` - convergence/load-displacement post-processing, fitted extrapolation and plots.
- `make_schematic.py`, `model_schematic.png` - model geometry/mesh illustration.
- `load_displacement.png`, `mesh_convergence.png` - result figures.
- `res_*_combined*.npz`, `sens3_*.npz`, `log_*.txt`, `fit_summary.json` - saved FE output and convergence records.
