# Axially loaded pile on linear shaft and base springs

## Software and analysis approach

The analysis was performed with a purpose-written Python 3.11 script
(`pile_analysis.py`) using NumPy 2.4.6 for the finite-element solution and
Matplotlib for plots. The FE model is a 1D bar (truss) discretisation with
linear displacement interpolation and fully consistent shaft-spring terms;
the same script evaluates the closed-form load-transfer solution, which is
used as an independent verification of the FE result. No external input
files were required.

## Model

- **Geometry:** vertical pile of length $L = 20\ \mathrm{m}$, modelled along
  the depth coordinate $x$ measured downward from the pile head.
- **Axial rigidity:** $EA = 1.5\times 10^{7}\ \mathrm{kN}$ (linear elastic
  bar elements, constant $EA$ over the pile length).
- **Shaft support:** continuous linear (Winkler) shaft springs with
  stiffness $k_s = 30\,000\ \mathrm{kN/m^2}$ (i.e. 30 000 kN/m per metre of
  shaft), constant with depth.
- **Base support:** linear spring at the pile toe with stiffness
  $k_b = 200\,000\ \mathrm{kN/m}$.
- **Boundary conditions and loading:** the pile head is free to settle
  vertically under a single static vertical load $P = 1000\ \mathrm{kN}$
  applied downward at the head; there is no horizontal restraint or
  rotation considered (axial 1D model). The pile base carries axial force
  through the base spring. Initial state is unstressed and undisplaced
  ($u=0$, $N=0$). One static load stage is applied immediately to the full
  load $P$; no time stepping is needed for this static linear problem.

## Constitutive models and governing equations

Both the pile material and the two springs are linear elastic. With $u(x)$
the downward settlement and compressive axial force
$N = -EA\,du/dx$, equilibrium gives the load-transfer ODE

$$EA\,\frac{d^2u}{dx^2} = k_s u(x), \qquad \lambda=\sqrt{k_s/EA}=0.044721\ \mathrm{m^{-1}},$$

with boundary conditions

$$EA\,u'(0)=-P, \qquad -EA\,u'(L)=k_b\,u(L).$$

The closed-form solution is
$u(x)=C\cosh(\lambda x)+D\sinh(\lambda x)$ with
$D=-P/(EA\lambda)$ and
$C=[P/(EA\lambda)]\,[EA\lambda\cosh(\lambda L)+k_b\sinh(\lambda L)] /
[EA\lambda\sinh(\lambda L)+k_b\cosh(\lambda L)]$.

The finite-element model uses $n$ two-node linear bar elements of length
$h=L/n$ with element stiffness
$\frac{EA}{h}\begin{bmatrix}1&-1\\-1&1\end{bmatrix}$
plus consistent shaft-spring stiffness
$\frac{k_s h}{6}\begin{bmatrix}2&1\\1&2\end{bmatrix}$, a base spring
$k_b$ added to the last node, and the nodal load $P$ at the head node.
The resulting $n+1$ linear equations are solved directly.

## Mesh convergence

There is no time stepping (static linear analysis). A uniform mesh was
refined from $n=1$ to $n=1280$ elements to verify convergence. The FE
head settlement and base load converge monotonically to the closed-form
values (relative errors are shown in `convergence_plot.png`, with the
expected $O(h^2)$ rate for linear elements):

| Elements $n$ | Head settlement (mm) | Base load (kN) |
|---:|---:|---:|
| 1 | 1.716418 | 194.029851 |
| 10 | 1.786202 | 206.331569 |
| 20 | 1.786741 | 206.423325 |
| 40 | 1.786875 | 206.446261 |
| 80 | 1.786909 | 206.451995 |
| 160 | 1.786918 | 206.453428 |
| 640 | 1.786920 | 206.453876 |
| 1280 | 1.786920 | 206.453899 |
| Closed form | 1.786920 | 206.453906 |

At $n=1280$, the FE and closed-form results agree to better than
$10^{-7}$ relative error. The closed-form values are reported; they are
confirmed independently by the converged FE analysis.

## Results

- **Head settlement:** $u(0) = \boxed{1.786920\ \mathrm{mm}}$
- **Axial force reaching the base:** $N(L)=k_b u(L) =
  \boxed{206.453906\ \mathrm{kN}}$ (compressive), which is 20.65 % of the
  applied 1000 kN head load.
- Consequently, the shaft springs carry the remaining 793.546094 kN
  (79.35 %) of the head load.

The depth distributions of settlement and compressive axial force are
plotted in `load_transfer_plot.png`. Settlement decreases smoothly from
1.787 mm at the head to 1.032 mm at the base; axial force decreases from
1000 kN at the head to 206.45 kN at the base as load is shed into the
shaft springs.

## Discussion and plausibility

The characteristic transfer length $1/\lambda = 22.36\ \mathrm{m}$ is
comparable to the 20 m pile length ($\lambda L = 0.894$), so the pile is
relatively flexible/short with respect to shaft load transfer and a
substantial fraction of the head load reaches the base. The base
stiffness ($200\,000\ \mathrm{kN/m}$) is large compared with the total
shaft stiffness ($k_s L = 600\,000\ \mathrm{kN/m}$ per unit displacement),
and the computed base settlement $u(L)=1.0323\ \mathrm{mm}$ gives
$k_b u(L)=206.45\ \mathrm{kN}$, consistent with the applied equilibrium
$P = \int_0^L k_s u(x)\,dx + k_b u(L)$ (shaft integral 793.55 kN).
The head settlement of 1.787 mm corresponds to an overall secant
stiffness $P/u(0)=559.6\ \mathrm{MN/m}$, which is a plausible order of
magnitude for a 20 m pile with $EA=15\ \mathrm{GN}$. All computed values
are linear-elastic and satisfy equilibrium and the closed-form solution.
