# Amplification of an undamped soil layer on elastic bedrock (compliant base)

## Software and method

The analysis was performed with a purpose-written one-dimensional (1D) time-domain
finite-element code in **Python 3.11.15** using **NumPy 2.4.6** and **SciPy 1.17.1**
(`fem_1d.py`). Time integration uses the implicit Newmark average-acceleration
scheme ($\gamma=1/2$, $\beta=1/4$), with a constant effective stiffness matrix
factorised once per run. No external finite-element package was required because
the problem is exactly 1D (vertically propagating SH wave, unit area).

## Model

- **Geometry:** vertical soil column, $H=20$ m, unit cross-sectional area
  ($A=1\ \mathrm{m^2}$), surface at $z=0$, soil–rock interface at $z=20$ m.
- **Constitutive models:** linear elastic shearing, zero material damping.
  Soil: $\rho_s=2.0\ \mathrm{t/m^3}$, $V_{s,s}=200\ \mathrm{m/s}$, hence
  $G_s=\rho_s V_{s,s}^2 = 80\,000\ \mathrm{kPa}$. Poisson's ratio 0.3 is irrelevant
  to the 1D SH problem (only $G$ and $\rho$, equivalently $V_s$, enter); no P-wave
  coupling occurs for vertical SH propagation.
  Bedrock half-space: $\rho_r=2.5\ \mathrm{t/m^3}$, $V_{s,r}=1000\ \mathrm{m/s}$,
  shear impedance $Z_r=\rho_r V_{s,r}=2500\ \mathrm{t/(m^2 s)}$.
- **Boundary conditions / initial state:** free (zero shear traction) surface; at
  the base a Lysmer–Kuhlemeyer viscous dashpot with coefficient
  $c_b = Z_r A = 2500\ \mathrm{kN\,s/m}$ represents radiation damping into the
  elastic half-space. The model starts from rest ($u=v=a=0$).
- **Loading:** a sinusoidal upward-propagating incident SH wave is applied as the
  equivalent shear force at the base, $F(t)=2 c_b v_{\mathrm{inc}}(t)$, with a
  5-cycle raised-cosine ramp. With the dashpot alone ($K=M=0$) this produces
  $v_{\mathrm{base}}=2v_{\mathrm{inc}}$, i.e. the rock **outcrop** motion (twice
  the incident wave amplitude). The incident displacement amplitude was chosen as
  $U_{\mathrm{inc}}=1$ mm; the response is linear, so the ratio is independent of
  amplitude. The reference outcrop acceleration amplitude is
  $a_{\mathrm{outcrop}}=2\omega^2 U_{\mathrm{inc}}$.
- **Extraction:** the surface acceleration is fitted by least squares to a
  sinusoid at the excitation frequency over the last 10 of 40–80 computed cycles,
  after transients have decayed (radiation damping provides the only energy loss).

## Mesh, time stepping and convergence

Two-node linear elements with a consistent mass matrix were used. At 2.5 Hz the
soil wavelength is $V_s/f=80$ m (the column is $H=\lambda/4$); even the coarsest
mesh has 80 elements per wavelength. The time step is $T/100$–$T/800$. Results
(the values are the steady-state amplitude ratio surface/outcrop):

| Elements (m) | steps/period | 1.25 Hz | 2.5 Hz |
|---|---:|---:|---:|
| 20 (1.0 m) | 100 | 1.39719 | 6.25366 |
| 40 (0.5 m) | 200 | 1.39664 | 6.25092 |
| 80 (0.25 m) | 400 | 1.39650 | 6.25023 |
| 40 (0.5 m) | 400 | 1.39649 | 6.25053 |
| 80 (0.25 m) | 800 | 1.39646 | 6.25013 |

Longer runs (20, 40, 80 cycles; 80 elements, $T/400$) give 1.396498 at 1.25 Hz
for all durations and 6.2405, 6.2502, 6.2502 at 2.5 Hz, showing the last-10-cycle
window is fully steady for runs of 40 cycles or more. The mesh and time-step
refinement changes are below 0.03 %, so the adopted results are the 80-element,
$T/400$ values.

## Results

| Quantity | Time-domain FE | Analytical 1D check |
|---|---:|---:|
| `amplification_1p25Hz` | **1.3965** | 1.39645 |
| `amplification_2p5Hz` | **6.2502** | 6.25000 |

For an undamped layer on an elastic half-space the harmonic transfer function is
$A(f)=1/\left|\cos(\omega H/V_s) - i(\rho_s V_s/\rho_r V_r)\sin(\omega H/V_s)\right|$
with $\omega=2\pi f$. The fundamental frequency is
$f_1=V_s/(4H)=2.5$ Hz; at 2.5 Hz the finite resonance amplification equals the
impedance ratio $Z_r/Z_s=2500/400=6.25$, limited by radiation damping into the
rock rather than material damping. At 1.25 Hz ($\omega H/V_s=\pi/4$) the
interference gives 1.396. Both are physically plausible and the FE results
reproduce the analytical response to within 0.02 %, confirming that the
Lysmer–Kuhlemeyer base and the $2c_b v_{\mathrm{inc}}$ input correctly represent
the compliant rock half-space and the outcrop normalization.

## Figures

- `time_histories.png`: steady-state surface and outcrop accelerations at 1.25 and
  2.5 Hz.
- `transfer_function.png`: FE frequency sweep compared with the analytical
  transfer function of the elastic layer on half-space.
