# Steady-state amplification of a soil column on rigid rock

## 1. Software and method

All results were computed with a custom one-dimensional linear finite-element
code in **Python 3.11.15** using **NumPy 2.4.6** and **SciPy 1.17.1**
(`output/solve.py`). The equations of motion are integrated in the **time
domain** with the unconditionally stable, second-order accurate **Newmark
average-acceleration scheme** ($\beta_N=1/4$, $\gamma_N=1/2$) and a sparse
tridiagonal solver. An independent closed-form damped-layer transfer function
was evaluated only as a verification check; the reported values are the
time-domain finite-element results.

## 2. Model

### Geometry, idealisation and boundary conditions

* Uniform horizontal soil layer, thickness $H = 20$ m, resting on rigid
  bedrock, with a free ground surface. A one-dimensional shear column of unit
  area is used (equivalent to one element wide with tied/periodic sides):
  the only degree of freedom is horizontal displacement $u_x(z,t)$.
* Base ($z=0$): rigid bedrock, prescribed horizontal harmonic acceleration
  $a_g(t)=a_0\sin(2\pi f t)$, with $a_0=1\ \mathrm{m/s^2}$. Because the model
  is linear, the surface/base ratio is independent of $a_0$.
* Surface ($z=H$): free, zero shear traction ($\partial u_x/\partial z=0$).
* The problem is solved separately at 1.0, 2.5 and 4.0 Hz.

### Constitutive model and parameters

* Linear elastic isotropic soil in pure horizontal shear. For one-dimensional
  SH motion only the shear modulus and density enter:
  * $\rho = 2.0\ \mathrm{t/m^3} = 2000\ \mathrm{kg/m^3}$
  * $V_s = 200\ \mathrm{m/s}$
  * $G = \rho V_s^2 = 80.0\ \mathrm{MPa}$
  * $\nu = 0.3$ (given; for 1-D pure shear it does not affect the response;
    it would correspond to $E=2G(1+\nu)=208$ MPa)
* Rayleigh damping is purely stiffness-proportional: $\mathbf{C}=\beta\mathbf{K}$
  with $\beta = 0.010610$ s and no mass-proportional term. Thus
  $\xi(\omega)=\beta\omega/2$, giving $\xi=0.0500$ (5 %) at 1.5 Hz,
  3.33 % at 1.0 Hz, 8.33 % at 2.5 Hz and 13.33 % at 4.0 Hz.

### Finite-element discretisation and time stepping

* Two-node linear displacement shear elements with unit area. Element stiffness
  $\mathbf{k}_e=(G/h)\begin{bmatrix}1&-1\\-1&1\end{bmatrix}$ and consistent
  mass $\mathbf{m}_e=(\rho h/6)\begin{bmatrix}2&1\\1&2\end{bmatrix}$.
* Global damping is assembled exactly as $\mathbf{C}=\beta\mathbf{K}$.
* In the relative-displacement formulation the base is fixed ($v=0$) and the
  uniform base acceleration is applied as the consistent nodal load
  $-\mathbf{M}_{f,:}\mathbf{1}\,a_g(t)$.
* Initial state: column at rest relative to the bedrock ($v=0$,
  $\dot v=0$), zero initial acceleration. The response starts from rest and
  the initial transient is allowed to decay before measuring steady state.
* Production mesh: 200 elements, element size $h=0.10$ m; production time
  step $\Delta t = 2.5\times10^{-4}$ s, total duration 15 s. At 4 Hz the
  forcing period is 0.25 s, so the time step gives 1000 steps per cycle (1600
  steps per cycle at 2.5 Hz). The mesh has 500 elements per shear wavelength
  at 4 Hz ($\lambda=V_s/f=50$ m; 800 per wavelength at 2.5 Hz).
* Steady-state amplitude: the surface total acceleration
  $a_s(t)=\ddot v(H,t)+a_g(t)$ over the last four forcing cycles is fitted by
  least squares with $A\sin\omega t+B\cos\omega t+C$; the amplification is
  $\sqrt{A^2+B^2}/a_0$. The fit residual is $\sim 10^{-8}$ of the signal
  amplitude, confirming that transients have vanished (the first-mode decay
  time is $1/(\xi\omega)\approx0.76$ s, so 15 s is many decay times).

## 3. Convergence check

Mesh convergence (fixed $\Delta t=5\times10^{-4}$ s, 12 s duration):

| Elements | $h$ (m) | 1.0 Hz | 2.5 Hz | 4.0 Hz |
|---:|---:|---:|---:|---:|
| 25  | 0.800 | 1.234707 | 7.692971 | 1.196695 |
| 50  | 0.400 | 1.234718 | 7.691573 | 1.195941 |
| 100 | 0.200 | 1.234721 | 7.691221 | 1.195752 |
| 200 | 0.100 | 1.234721 | 7.691132 | 1.195705 |
| 400 | 0.050 | 1.234721 | 7.691110 | 1.195693 |

Time-step convergence (mesh 200 elements, 12 s duration):

| $\Delta t$ (s) | 1.0 Hz | 2.5 Hz | 4.0 Hz |
|---:|---:|---:|---:|
| $4.0\times10^{-3}$ | 1.234750 | 7.689823 | 1.193787 |
| $2.0\times10^{-3}$ | 1.234728 | 7.690831 | 1.195248 |
| $1.0\times10^{-3}$ | 1.234723 | 7.691073 | 1.195614 |
| $5.0\times10^{-4}$ | 1.234721 | 7.691132 | 1.195705 |
| $2.5\times10^{-4}$ | 1.234721 | 7.691147 | 1.195728 |

Changes between the production resolution (200 elements, $\Delta t=2.5\times
10^{-4}$ s) and the finest checks are below about 0.001 %, so the reported
values are converged. The independent analytical check
$|1/\cos(k^*H)|$ with
$k^*=\omega/V_s/\sqrt{1+i\omega\beta}$ gives 1.234721, 7.691126 and
1.195720, in agreement to within 0.001 %, confirming the implementation.

## 4. Results

| Quantity | FEM time-domain value |
|---|---:|
| `amplification_1p0Hz` | **1.2347** |
| `amplification_2p5Hz` | **7.6912** |
| `amplification_4p0Hz` | **1.1957** |

![Amplification versus frequency](amplification_curve.png)

![Steady-state response at 2.5 Hz](time_history_2p5Hz.png)

## 5. Discussion and plausibility

The fundamental fixed-base shear mode of a uniform layer on rigid rock is at
$f_1=V_s/(4H)=200/(4\times20)=2.5$ Hz, matching the maximum amplification in
the frequency sweep. At 2.5 Hz the amplification is 7.69; this is limited by
the stiffness-proportional damping at that frequency ($\xi=8.33$ %), and the
damped-layer estimate $\sim 1/(\xi kH)\approx1/(0.0833\times1.571)\approx7.6$
agrees with the computed value. At 1.0 Hz, below resonance, the layer still
amplifies motion moderately (1.235), close to the undamped elastic value
$1/\cos(\pi f/(2f_1))=1.236$; damping reduces it slightly. At 4.0 Hz, between
the first resonance and the first antiresonance near 5 Hz, the amplification
has fallen back to 1.196, again consistent with the damped transfer function
(undamped value at 4 Hz is 1.236, reduced by stiffness-proportional damping).
All three values are physically plausible for a 20 m linear elastic layer with
$V_s=200$ m/s and 5 % stiffness-proportional Rayleigh damping at 1.5 Hz.
