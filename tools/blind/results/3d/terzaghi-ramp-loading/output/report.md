# Consolidation under a ramp load (Olson): Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D coupled Biot consolidation; 10-node tetrahedra with quadratic displacements and linear pore pressures; implicit time integration). I built the model through the Tellus3D MCP server. The final runs used the same binary, driven over MCP stdio by `run_mcp.py` (see §4).

## 1. Model
- **Geometry:** a soil column 1 m × 1 m in plan and 10 m deep (z = 0 to −10 m). Under a uniform, laterally infinite load the problem is one-dimensional, so a column with roller sides represents it exactly.
- **Boundary conditions:** the sides are rollers (no normal displacement) and the base is fixed. Hydraulically, the sides and base are closed (impermeable) and the ground surface drains (excess pore pressure = 0). The longest drainage path is H = 10 m.
- **Initial state:** phreatic level at the ground surface (z = 0). Unit weights are set to 0 (self-weight ignored), so the initial effective stress is zero. Because the soil is linear elastic, this has no effect on the settlement response.
- **Loading:** a uniform surface load over the whole top. Tellus3D applies a consolidation phase's load change linearly over the phase time. The ramp 0 → 100 kPa over 1 year is therefore modelled as 20 consecutive consolidation phases of 0.05 yr (18.2625 d), each raising q by 5 kPa. These are followed by 8 hold phases of 0.25 yr at 100 kPa, up to t = 3 yr (1 yr = 365.25 d).

## 2. Material
- Linear elastic, E = 2000 kPa with ν = 0, so the constrained modulus M = E = 2000 kPa as specified (m_v = 5×10⁻⁴ 1/kPa).
- "Undrained" (coupled) drainage type, so pore pressure is generated and then dissipated by Biot consolidation.
- **Permeability:** Tellus3D works with a fixed γ_w = 10 kN/m³. I verified this from the computed hydrostatic pore pressure of 100.0 kPa at 10 m depth. Flow in Biot's equations is driven by k/γ_w · ∇u. To reproduce the stated k = 1×10⁻⁹ m/s with γ_w = 9.81 kN/m³, I entered k = 1×10⁻⁹ · 86400 · 10/9.81 = 8.807×10⁻⁵ m/day. This gives c_v = kM/γ_w = 2.039×10⁻⁷ m²/s = 6.434 m²/yr, and T_c = c_v·t_c/H² = 0.0643. This is a unit-consistency conversion; no parameter was fitted to a result. A run with the unconverted k (equivalent to γ_w = 10) is listed below for transparency.
- **Incompressible water and grains:** by default Tellus3D gives undrained soil a pore-fluid stiffness from ν_u = 0.495, which here is only K_w/n ≈ 99,000 kPa ≈ 50 M. That gives Skempton B ≈ 0.98, and I confirmed it: the first runs generated 49.0 kPa under 50 kPa. It also adds an immediate settlement of about 2% of the loading increment, which is significant early in the ramp. Tellus3D reads the environment variable `TELLUS3D_NU_U`. The final runs used ν_u = 0.4999, which gives B = 0.9996 (computed excess pore pressure 99.8 kPa at the end of the ramp under 100 kPa). With ν_u = 0.49999 the results changed by less than 0.2%, so the pore fluid is effectively incompressible.

## 3. Mesh and time stepping, convergence
- **Mesh:** element size 0.5 m, giving 1920 tetrahedra and 3321 nodes (20 quadratic elements over the depth).
- **Time steps:** Tellus3D chooses the steps automatically, with 14 to 18 implicit steps per phase.

| Check (surface settlement, m) | 0.5 yr | 1 yr | 3 yr |
|---|---|---|---|
| default ν_u = 0.495, 4 ramp phases, h = 0.5 m | 0.0380 | 0.1025 | 0.2269 |
| same, h = 0.25 m (15360 elements) | 0.0379 | 0.1024 | 0.2268 |
| ν_u = 0.4999, γ_w = 10 (k not converted), 4 ramp phases, h = 0.5 m | 0.0341 | 0.0955 | 0.2236 |
| same, ν_u = 0.49999 | 0.0341 | 0.0954 | 0.2235 |
| same, ν_u = 0.4999, 20 ramp phases | 0.0337 | 0.0949 | 0.2236 |
| **final:** ν_u = 0.4999, k converted (γ_w = 9.81), 4 ramp phases | 0.0345 | 0.0965 | 0.2257 |
| **final:** ν_u = 0.4999, k converted, 20 ramp phases (reported) | **0.0340** | **0.0958** | **0.2258** |

Halving the element size changes the settlement by less than 0.3%. Refining the phases from 4 to 20 during the ramp changes the settlement by about 1.3% at 0.5 yr and less than 0.1% at 3 yr. The reported model is converged to roughly 1% or better.

## 4. Results

| Quantity | Tellus3D | Olson analytical (my own evaluation) | Difference |
|---|---|---|---|
| settlement at 0.5 yr | **0.0340 m** | 0.0337 m | +0.7% |
| settlement at 1 yr (end of ramp) | **0.0958 m** | 0.0954 m | +0.4% |
| settlement at 3 yr | **0.2258 m** | 0.2258 m | 0.0% |

The values are taken at the surface node at the centre of the column; all surface nodes give the same value. The final consolidation settlement would be qH/M = 0.50 m, so the degree of consolidation is 6.8% at 0.5 yr, 19% at 1 yr and 45% at 3 yr. The computed excess pore pressure at the impermeable base is 84.4 kPa at 3 yr. An independent explicit finite-difference solution of the 1D equation gives 84.4 kPa (`fd_check.py`).

![settlement-time](settlement_time.png)

## 5. Plausibility
- **Analytical check:** I checked the FE results against Olson's (1977) closed-form ramp solution, evaluated with my own series (`olson.py`), and against a finite-difference solution of Terzaghi's equation (`fd_check.py`). They agree within 1%.
- **Shape of the curve:** settlement grows slowly during the ramp (proportional to t^1.5 at early times). It then follows the shifted Terzaghi curve after t = 1 yr, and is still far from the 0.5 m final value at 3 yr. That is consistent with T = 0.19 at 3 yr.
- **What controls accuracy:** the main modelling sensitivities were not the mesh. They were the pore-fluid compressibility (default ν_u would overestimate the early settlement by about 12%) and Tellus3D's built-in γ_w = 10, which leaves c_v 2% low if k is not converted (−1% at 3 yr). Both were handled explicitly to match the stated assumptions.

**Files:**
- `final_20phase_h05.tellus3d`: final model.
- `run_mcp.py`: script that drives Tellus3D over MCP stdio with `TELLUS3D_NU_U`.
- `res_*.json`, `log_*.txt`: run results and logs.
- `olson.py`, `fd_check.py`: analytical and finite-difference checks.
- `make_plot.py`, `settlement_time.png`: plot script and figure.
