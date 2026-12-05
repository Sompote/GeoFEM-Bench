# Amplification of an undamped layer on elastic bedrock – Tellus3D

**Software:** Tellus3D 0.1.1 (Tellus application / MCP server 0.1.1, solver tellus3d-server 0.1.0), 10-node tetrahedra, Newmark time integration.
Model file: `amplification_fine.tellus3d`; post-processing: `fit.py`; histories: `dyn_1p25.json`, `dyn_2p5.json`; plot: `time_histories.png`.

## Model
* **Geometry:** a soil column 4 m x 4 m in plan, 20 m high (z = 0 to -20 m). One borehole, one layer.
* **Boundary conditions (dynamic phases):** all four sides *tied* (opposite side nodes tied in pairs), so the column
  behaves as a laterally infinite layer under vertically propagating shear waves (1-D shear beam).
  Base: *compliant* Lysmer–Kuhlemeyer base: dashpots with the bedrock impedance (ρ_r V_s,r per unit area in shear)
  and the input entering as the **outcrop** motion (2 x incident wave), i.e. the elastic half-space is represented exactly
  for vertically incident plane waves. Bedrock given to the base: γ = 24.525 kN/m³ (ρ = 2.5 t/m³), Vs = 1000 m/s,
  Vp = 1732 m/s (ν_r = 0.25 assumed – irrelevant for horizontal SH shaking).
* **Initial state:** K0 procedure, water table below the model (dry; it does not affect a linear-elastic dynamic analysis).
  The static phase produces no displacement; the dynamic phases start from it.
* **Loading:** two independent dynamic phases with harmonic base acceleration a(t) = 1.0·sin(2πft) m/s² (outcrop),
  f = 1.25 Hz and f = 2.5 Hz, duration 12 s, starting from rest.

## Material
Linear elastic soil: ρ = 2.0 t/m³ (γ = 19.62 kN/m³), Vs = 200 m/s → G = 80 MPa, ν = 0.3 → E = 208 MPa.
No material damping (Rayleigh α = β = 0); only radiation damping through the compliant base. Newmark β = 0.25, γ = 0.5
(average acceleration, no numerical damping).

## Mesh and time stepping
* Element size 1.0 m (1920 tetrahedra, 3321 nodes, quadratic). Shortest wavelength λ = Vs/f = 80 m at 2.5 Hz → 80 elements per wavelength (well above 8–10).
* dt = 0.004 s → 100 steps per period at 2.5 Hz, 200 at 1.25 Hz.
* Duration: the resonance builds up with reflection coefficient R = (1-α)/(1+α) = 0.724 per round trip (0.4 s);
  0.724^20 ≈ 2e-3, so after ≈ 8 s the start-up transient is negligible. The amplitude was taken by a least-squares
  sine fit at the forcing frequency over 8–12 s (and checked over 4–8 s).
* **Convergence check:** element size 2.0 m (240 elements) with dt = 0.008 s gives 1.3968 and 6.2495, i.e. differences < 0.03 %.

## Results

| Quantity | FE fine (1 m, 0.004 s) | FE coarse (2 m, 0.008 s) | Closed form 1/|cos kH + iα sin kH| |
|---|---|---|---|
| Amplification 1.25 Hz | **1.3965** | 1.3968 | 1.3965 |
| Amplification 2.5 Hz  | **6.250**  | 6.2495 | 6.250 (= 1/α) |

Additional steady-state amplitudes (fine model, outcrop = 1): at 1.25 Hz the base (within) motion is 0.9874 and mid-depth 1.2902;
at 2.5 Hz the base motion is ≈ 0.003 (node of the standing wave) and mid-depth 4.418 (= 6.25·cos 45°).
The window 4–8 s vs 8–12 s gives 6.248 vs 6.250 at resonance, confirming steady state.
The raw peak surface acceleration at 1.25 Hz (1.71) contains the start-up transient and is not the steady-state value.

![time histories](time_histories.png)

## Plausibility
Impedance ratio α = ρ_s V_s / (ρ_r V_r) = (2.0·200)/(2.5·1000) = 0.16. For an undamped layer on elastic rock the
transfer function to the outcrop is 1/|cos(kH) + iα sin(kH)|, k = ω/V_s. At 1.25 Hz kH = π/4 → 1.3965; at the fundamental
frequency f0 = Vs/4H = 2.5 Hz, kH = π/2 → 1/α = 6.25: without material damping, the resonant amplification is limited
only by radiation into the bedrock. The FE results reproduce this to 4 significant digits, and the within-motion
at the base (cos kH times the surface motion) is also correct, which confirms that the compliant base transmits the
outcrop input and absorbs the down-going waves correctly. A rigid base would have given infinite resonant amplification.
