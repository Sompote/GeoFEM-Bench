# Steady-state amplification of a 20 m soil column on rigid rock

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra, Newmark time integration), driven through its MCP server; post-processing in Python (`fit.py`).

## Model
- **Geometry:** a column 2 m × 2 m in plan and 20 m deep (z = 0 to −20 m), one homogeneous layer. Because the site is horizontally layered, the problem is one-dimensional (vertically propagating SH waves), so a narrow column is enough.
- **Boundaries (dynamic phases):** all four sides are `tied`, meaning opposite side nodes are given the same displacement (periodic). This reproduces 1D free-field shear. The base is `none`, i.e. rigid: the prescribed acceleration is the within (bedrock) motion, and no energy is radiated into the rock.
- **Initial state:** a K0 procedure, then a "Gravity" phase. The water table is set below the model (z = −30 m), so the soil is dry. The problem is linear, so the static state does not affect the dynamic response.
- **Loading:** three independent dynamic phases, all starting from the gravity phase. In each, the base gets a harmonic acceleration a(t) = 0.981 sin(2π f t) m/s² in the x direction, with f = 1.0, 2.5 and 4.0 Hz. The duration is 12 s. Because the model is linear, the amplitude does not change the ratio.

## Material
Linear elastic, ρ = 2.0 t/m³ (γ = 19.62 kN/m³), ν = 0.3, G = ρVs² = 80 000 kPa, E = 2G(1+ν) = 208 000 kPa (Vs = 200 m/s).
Rayleigh damping is [α, β] = [0, 0.01061 s], which is stiffness-proportional only. The damping ratio therefore grows with frequency, ξ = πβf: 3.3 % at 1 Hz, 8.3 % at 2.5 Hz and 13.3 % at 4 Hz. This is part of the problem as stated, and it is why the resonance peak is relatively low.

## Mesh, time stepping and convergence
- **Base case:** 1.0 m elements, giving 480 tetrahedra and 1 025 nodes. The time step is dt = 0.005 s, which gives 50 steps per period at 4 Hz. The Newmark constants are β = 0.25 and γ = 0.5 (average acceleration: unconditionally stable and free of numerical damping). The shortest wavelength is λ = Vs/f = 50 m at 4 Hz, so there are about 50 quadratic elements per wavelength, far more than the usual 8–10.
- **Refined case:** 0.5 m elements (3 840 tetrahedra, 6 561 nodes) and dt = 0.0025 s.
- **Steady-state extraction:** the surface (1, 1, 0) and base (1, 1, −20) accelerations recorded at every step were each fitted by least squares with a sin ωt + b cos ωt + c over the window t ≥ t0. The amplification is the ratio of the two fitted amplitudes. The slowest free mode is the first mode at 2.5 Hz with ξ = 8.3 %, which has a decay time constant of 1/(ξω) ≈ 0.76 s. After 8 s the start-up transient has therefore fallen to about e⁻¹⁰ of its initial value. The results are the same for t0 = 6, 8 and 10 s to 4 digits. The raw peak values (for example 1.99 at 4 Hz) include the start-up transient and are **not** the steady-state answer.

| f [Hz] | ξ(f) | h = 1 m, dt = 0.005 s | h = 0.5 m, dt = 0.0025 s (reported) | change |
|---|---|---|---|---|
| 1.0 | 3.3 % | 1.2348 | **1.235** | <0.01 % |
| 2.5 | 8.3 % | 7.6890 | **7.691** | 0.02 % |
| 4.0 | 13.3 % | 1.1927 | **1.195** | 0.19 % |

The remaining sensitivity comes mainly from the period elongation of the Newmark scheme, which scales with (ω dt)². It is negligible here.

![amplification](amplification.png)

*Left: FE amplification ratios with the closed-form damped-layer transfer function |1/cos(ωH/Vs\*)|, Vs\* = Vs√(1+iωβ), shown as an independent check. Right: surface and bedrock acceleration at 2.5 Hz, showing the transient dying out and the steady state reached after about 4–5 s.*

## Results and plausibility
| Key | Value |
|---|---|
| amplification_1p0Hz | 1.235 |
| amplification_2p5Hz | 7.691 |
| amplification_4p0Hz | 1.195 |

- The fundamental frequency is f₀ = Vs/(4H) = 2.5 Hz, so the 2.5 Hz case is at resonance. For a lightly damped layer the peak is about 1/(ξ π/2) = 1/(0.083 × 1.571) ≈ 7.6, which agrees with the FE value of 7.69.
- At 1 Hz (below resonance) and 4 Hz (between the first mode at 2.5 Hz and the second at 7.5 Hz) the amplification is modest, slightly above 1, as expected.
- The FE values agree with the closed-form viscoelastic transfer function (1.2347, 7.6911 and 1.1957) to within 0.1 %. This confirms the boundary conditions, the damping implementation and the steady-state extraction. The closed form was used only as a check: the reported numbers are the time-domain FE results.
- Monitors at the column centre (1, 1, 0) and at its corner (0, 0, 0) gave identical histories, which confirms that the tied boundaries produce a pure 1D response.

Files: `column_h1_dt0005.tellus3d` and `column_h0p5_dt00025.tellus3d` (models), `dyn_*Hz_m1/m2.json` (time histories), `fit.py` (steady-state fit), `amplification.png`.
