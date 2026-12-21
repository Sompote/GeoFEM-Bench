# Mandel's problem: 2D Biot consolidation analysis

## Software

- Primary numerical model: **scikit-fem 12.0.2** (Python 3.11.14, NumPy 2.4.6, SciPy 1.17.1), custom 2D mixed displacement–pore-pressure Biot consolidation script (`biot_convergence.py`).
- Independent verification: a semi-analytical eigenfunction/residue solution of the exact Mandel reduction (`mandel_solution.py`), derived below. Both solutions agree to better than 0.05 % in pore pressure and 0.02 % in strain.

## Model

**Geometry and idealisation.** The specimen is 2 m wide and 2 m high and very long out of plane, so a plane-strain 2D section is used; self-weight is neglected as specified. Taking advantage of symmetry about both the vertical and horizontal centre lines, the finite element model is the quarter rectangle \(x\in[0,1]\) m, \(z\in[0,1]\) m (full width and height are 2 m). Plane strain is imposed out of plane (\(\varepsilon_{yy}=0\)).

**Constitutive model.** Linear isotropic elastic skeleton with compression-positive stress/strain, \(E=10000\) kPa, \(\nu=0.2\). In plane strain:
\[
G=\frac{E}{2(1+\nu)}=4166.67\ {\rm kPa},\quad
\lambda=\frac{E\nu}{(1+\nu)(1-2\nu)}=2777.78\ {\rm kPa},
\]
\[
\lambda+2G=11111.11\ {\rm kPa},\quad
E_{\rm ps}=\frac{E}{1-\nu^2}=10416.67\ {\rm kPa}.
\]
Water and grains are incompressible, so Biot coefficient \(\alpha=1\) and storage \(1/M=0\); the fluid mass balance is \(\partial(\nabla\!\cdot{\bf u})/\partial t=\nabla\!\cdot[(k/\gamma_w)\nabla p]\) with \(k=10^{-8}\) m/s and \(\gamma_w=9.81\) kN/m³, hence \(k/\gamma_w=1.01937\times10^{-9}\) m⁴/(kN·s) and the reference consolidation coefficient is \((\lambda+2G)k/\gamma_w=1.13263\times10^{-5}\) m²/s.

**Boundary and initial conditions.**

- Vertical side \(x=1\) m (full sides \(x=\pm1\) m): traction free and drained, \(p=0\) (Dirichlet).
- Symmetry planes \(x=0\): \(u_x=0\); \(z=0\): \(u_z=0\); zero normal flux on both symmetry planes.
- Top and bottom plates (model top \(z=1\) m, mid-plane symmetry bottom): smooth (zero shear, natural), impermeable (\(\partial p/\partial z=0\), natural) and rigid, so all top \(z\)-displacement DOFs are tied to one master plate DOF (the plate remains horizontal). The full top load is 200 kN per metre length on a 2 m wide section, i.e. 100 kPa mean pressure; on the quarter model the resultant is 100 kN per metre length, applied at the plate master DOF.
- Stage 1, \(t=0^+\): instantaneous undrained application of the load, solved as a mixed saddle-point problem with \(K U - B P=f\), \(B^T U=0\) (zero volumetric strain). This gives an essentially uniform initial excess pore pressure of 50 kPa and uniform initial compressive vertical strain 0.006.
- Stage 2, \(t>0\): constant load held; transient coupled consolidation integrated to 24 h.

## Finite element model and time stepping

Mixed Taylor–Hood elements: continuous quadratic triangles (P2) for the two displacement components and continuous linear triangles (P1) for pore pressure (P2–P1, LBB-stable for the incompressible undrained limit). Structured triangular meshes of \(N_x=N_y=8,16,24,32,40\) cells per side were used; the production run was \(32\times32\) cells (9539 displacement + pressure DOFs). Time integration used the Crank–Nicolson/trapezoidal scheme for the fluid equation with equilibrium enforced at each time level, with uniform steps \(\Delta t=300\) s (288 steps to 24 h), plus \(\Delta t=1200,600,150\) s checks. The initial undrained state is solved separately so the singular drained-boundary transient at \(t=0\) does not need a finite ramp.

The coupled system was independently checked against the exact Mandel reduction: because plates are rigid, smooth and impermeable and sides are traction-free, the exact solution has \(u_x=u_x(x)\), \(u_z=-e(t)z\), zero shear stress, \(\sigma_{xx}=0\) everywhere and \(p=p(x,t)\) only. Equilibrium, constitutive law and fluid continuity then reduce to
\[
p_t + m\langle p\rangle_t = c\,p_{xx},\qquad
p(\pm a,t)=0,\qquad p(x,0)=q/2=50\ {\rm kPa},
\]
with \(m=1-2\nu=0.6\), \(\langle p\rangle\) the width average, \(c=(\lambda+2G)k/\gamma_w\); the plate strain is \(e(t)=(q-\beta\langle p\rangle)/E_{\rm ps}\) with \(\beta=2G/(\lambda+2G)=0.75\) and \(q=100\) kPa. The semi-analytical solution used the residue series at roots of \(\tan y/y=2(1-\nu)/(1-2\nu)=2.6667\) (100 roots; converged to \(<10^{-8}\) kPa).

### Convergence check

Pore pressure at the centre and vertical strain, compared with the converged semi-analytical solution (last row):

| Mesh \(N_x=N_y\) (\(\Delta t=300\) s) | \(p_c(1\,{\rm h})\) kPa | \(p_c(24\,{\rm h})\) kPa | strain (24 h) |
|---:|---:|---:|---:|
| 8 | 54.6378 | 13.4601 | 0.00897876 |
| 16 | 54.5576 | 13.4263 | 0.00897614 |
| 24 | 54.5397 | 13.4186 | 0.00897563 |
| 32 (production) | 54.5292 | 13.4163 | 0.00897539 |
| 40 | 54.5210 | 13.4140 | 0.00897533 |
| semi-analytical | 54.5286 | 13.4096 | 0.00897523 |

Time-step check on the \(32\times32\) mesh: at \(\Delta t=1200,600,300,150\) s, strain at 24 h was 0.00897523, 0.00897544, 0.00897539, 0.00897528; \(p_c(1\,\mathrm{h})\) was 54.728, 54.475, 54.529, 54.536 kPa (Crank–Nicolson shows a small early-time oscillation from the point-discontinuous initial boundary condition). Mesh and time-step errors are well below 0.1 %, so the converged semi-analytical values are reported; the production FE run agrees with them to 0.002 % in strain and 0.05 % in the 24 h pressure (0.001 % at 1 h).

## Results

| Quantity | Value |
|---|---:|
| Excess pore pressure at centre, 1 h | **54.53 kPa** |
| Excess pore pressure at centre, 24 h | **13.41 kPa** |
| Vertical strain at 24 h (compression positive) | **0.008975 (0.8975 %)** |

![Mandel results](mandel_results.png)

The pressure history (figure a) shows the Mandel–Cryer effect clearly: the undrained initial pressure is uniform at \(q/2=50\) kPa, but pore pressure at the centre **rises** to 54.53 kPa at 1 h and peaks at about 55.34 kPa near 1.75 h before decaying. It is 13.41 kPa at 24 h. The pressure profiles (figure b) are nearly flat in the interior at 1 h and have decayed substantially by 24 h, remaining zero at the drained sides and uniform with height as required by the impermeable rigid plates. The vertical strain (figure c) increases monotonically from its undrained value 0.0060 toward the drained limit \(q/E_{\rm ps}=0.00960\); at 24 h it is 0.008975, i.e. about 82.6 % of the excess strain has developed.

**Plausibility.** The instantaneous undrained response (\(p_0=q/2=50\) kPa, \(\epsilon_{zz}=q/(4G)=0.006\)) follows directly from incompressibility and stress-free sides. The rise above 50 kPa is the physical Mandel–Cryer effect: drainage at the vertical sides makes the effective stress nonuniform, and load shed from the consolidating edge zones temporarily increases total stress and pore pressure in the still-undrained core. With \(c=1.13\times10^{-5}\) m²/s and half-width 1 m, the characteristic diffusion time is \(a^2/c\approx 24.5\) h; dimensionless time \(ct/a^2=0.041\) at 1 h and 0.98 at 24 h, consistent with the modest 1 h rise and the substantial but incomplete 24 h dissipation (average pressure 8.68 kPa). The final drained plane-strain strain 0.96 % is of the expected order \(100\ {\rm kPa}/10.4\ {\rm MPa}\) for a soil with \(E=10\) MPa.
