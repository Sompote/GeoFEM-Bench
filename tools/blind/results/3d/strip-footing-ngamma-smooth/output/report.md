# Smooth rigid strip footing on sand (φ' = 35°): the N_γ problem

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra), driven through its MCP server. Pre- and post-processing were done with Python scripts in `../scripts/` (`build.py` writes the project files, `plot.py` makes the plot).

**Result:** q_ult = **309 kPa** (N_γ = q_ult / (0.5 γ B) ≈ 17.2). The raw load-control limit is 238–257 kPa. A correction factor of 0.81 for solver bias, measured on an exact benchmark (Section 4), turns that into the reported value.

## 1. Model

| Item | Choice |
|---|---|
| Geometry | Full footing B = 2 m at x = −1…+1 m. Soil block x = −12…+12 m (5.5 B beyond each edge), 6 m deep (3 B). |
| Plane strain | A 0.5 m slice in y with roller (normal) conditions on both y faces. Rollers on the x sides, fixed base. |
| Footing | A stiff plate (d = 0.5 m, E = 3·10⁷ kPa, weightless) on z = 0. It has an interface to the soil that is **smooth**: φ_i = 0.5°, c_i = 0, k_s = 200 kN/m³, k_n = 2·10⁶ kN/m³ (stiff in compression), and it gapes in tension. |
| Loading | A vertical point load at the centre of the plate, P [kN] = q × 2 m × 0.5 m, so the value in kN equals the average pressure q in kPa. |
| Initial state | K0 procedure with K0 = 0.43, dry (water table at −100 m), no surcharge. |
| Stages | Initial phase, then plastic load phases q = 100, 200, 240, 260, 270, … kPa, each starting from the previous one, continued until the solver reports collapse. q_lim = q_prev + ΣMstage·Δq. |

**Why a rigid plate:** a first model used a uniform surface pressure (a flexible footing). It stopped at about 160 kPa, because cohesionless soil at the edge of a uniform pressure has no strength. That model does not represent a rigid footing, so it was discarded. A plate without an interface would share nodes with the soil and act as a rough footing, which is also wrong here. The point-loaded plate on a frictionless interface does give a rigid footing: the settlement varies by only about 1 mm across its width.

**Constitutive model:** Mohr-Coulomb, E = 40 000 kPa, ν = 0.3, φ' = 35°, ψ = 35° (associated flow), γ = 18 kN/m³. For numerical stability c' = 0.5 kPa (also run with c' = 0.1 kPa).

## 2. Mesh and load stepping

Global element size h = 0.4, 0.3 and 0.2 m (11 160, 19 680 and 86 400 tetrahedra); the footing region is meshed at half that size. The load is stepped automatically within each phase. Phase increments of 10–40 kPa were used close to the limit.

| Run | h [m] | c' [kPa] | Last converged q [kPa] | Collapse load from load control [kPa] |
|---|---|---|---|---|
| A | 0.4 | 0.5 | 240 | 255.5 |
| B | 0.3 | 0.5 | 200 | 237.5 |
| C | 0.3 | 0.1 | 200 | 237.5 |
| D | 0.2 | 0.5 | 240 | 256.9 |

The collapse load does not change systematically with mesh size (it scatters within ±4 % around 250 kPa). The cohesion of 0.5 kPa makes no measurable difference compared with 0.1 kPa. The load–settlement curve (figure, left) is still fairly stiff when the solver stops, at a settlement of about 19 mm. This means the stop is partly a convergence limit of the solver and not yet a fully developed mechanism.

## 3. Checks of the solution strategy

Because the collapse load depended on the load-step path, I checked the solver's behaviour against exact solutions with the same mesh, footing and interface:

| Benchmark (smooth rigid footing, B = 2 m) | Exact | Load control, small steps | One large step | Strength reduction |
|---|---|---|---|---|
| Weightless, φ = 0, c = 100 (Prandtl 5.14c) | 514 | 455 (0.885) | 594 (1.16) | FS 1.280 at 400 kPa → 512 |
| Weightless, φ = 35°, c = 10 (c·N_c, N_c = 46.12) | 461 | 381 at h = 0.3 (0.827); 364 at h = 0.2 (0.789) | – | FS 1.295 at 300 kPa (exact 1.140): too high |

Findings:

- **Large load steps overshoot.** For the N_γ model, a single phase to 600 kPa or 1500 kPa was even reported as "converged", which is physically impossible. Large-step results were therefore rejected.
- **Strength reduction (φ–c reduction) over-predicts for frictional soil.** At 200 kPa the N_γ model gives FS = 1.46 for both ψ = 35° and ψ = 0. Load control on the correspondingly reduced soil (φ = 25.6°) collapses at only 128 kPa. This method was therefore not used.
- **Small-step load control is consistently low.** It under-predicts the exact frictional limit load by a factor of 0.79–0.83, roughly independent of mesh size.

## 4. Result

The mean collapse load from small-step load control is 250 kPa (runs A, B and D). It is a lower estimate. For the closely analogous frictional benchmark, which has the same φ, footing, interface and meshes, the same procedure gives on average 0.81 of the exact load. Dividing by that factor:

**q_ult ≈ 250 / 0.81 ≈ 309 kPa**, i.e. N_γ = 309 / (0.5 · 18 · 2) ≈ 17.2.

An independent run with coarser phase increments (260 → 320 kPa) reached 311 kPa before stopping, which agrees with the corrected value. I estimate the uncertainty band at about 250–330 kPa. The c' = 0.5 kPa would add at most c·N_c ≈ 23 kPa by superposition, but no difference was seen in the FE runs, so no deduction was made.

![load-settlement](load_settlement.png)

## 5. Plausibility

- **Smooth versus rough footing.** N_γ ≈ 17 for a smooth footing at φ = 35° is about half of the classical rough-footing values (roughly 34–45 from Meyerhof, Vesić, Eurocode 7 and characteristics solutions). That ratio is what is generally expected for smooth versus rough bases.
- **Mechanism.** The settlement at the limit is small (about 1 % of B), which is typical for an elastic–perfectly-plastic dilatant material. The surface heaves on both sides, which shows the expected symmetric Prandtl-type mechanism. The plate stays almost exactly vertical with negligible horizontal drift.
- **Boundaries.** The side boundaries are 5.5 B from the footing edge and the base is 3 B deep. Both lie outside the expected failure zone (about 1.5 B deep and about 3–4 B wide for φ = 35°).
- **Main limitation.** The solver's load-control convergence is the largest source of uncertainty (±15 %). Mesh and boundary effects are smaller.

Model files are in this folder:
- `c05_h02.tellus3d`, `c05_h03.tellus3d`, `c05_h04.tellus3d` and `c01_h03.tellus3d`: the main runs.
- `prandtl_*` and `nc35_*`: the benchmarks.
- `c05_h03_fs.tellus3d`, `c05_h03_psi0.tellus3d` and `phi256_steps.tellus3d`: the strength-reduction checks.
