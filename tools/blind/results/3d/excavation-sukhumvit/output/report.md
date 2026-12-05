# Sukhumvit MRT station – top-down excavation: diaphragm wall deflection at IN4

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra), driven through its MCP server. Model files:
`sukhumvit_h2.5.tellus3d` (main), `sukhumvit_h3.25.tellus3d` (mesh check); profiles `prof_h25.json`, `prof_h325.json`; plot `wall_deflection.png` (`plot.py`).

## Model
- **Geometry:** quarter model using the two symmetry planes of the station (x = 0: station centreline across the 23 m width; y = 0: mid-length of the ~200 m long side, i.e. the IN4 section). Extent 71.5 m × 150 m × 45 m depth, as suggested in `problem.json`: 60 m (≈ 2.9 H) behind the long wall, 50 m beyond the end wall, base at −45 m in hard clay (≈ 17 m below the wall toe).
- **Stratigraphy (top down):** made ground 0–2.5 m, Bangkok soft clay 2.5–12 m, medium clay 12–14 m, 1st stiff clay 14–20 m, clayey sand 20–21.5 m, 2nd stiff clay 21.5–26 m, hard clay 26–45 m (one borehole, horizontal layers).
- **Boundaries:** sides on rollers (normal displacement fixed, which is also the symmetry condition), base fixed.
- **Structures (plates):** 1.0 m diaphragm wall (E = 28 GPa, ν = 0.15, w = 16.5 kN/m²) to −27.9 m on the long side (x = 11.5 m) and the end (y = 100 m), with interfaces R_inter = 0.7. Roof (−1.5 m), access (−7.5 m), concourse (−12.5 m) slabs 1.0 m thick and base slab (−21 m) 1.8 m thick, E = 28 GPa. Columns and bored piles on the centreline as the equivalent smeared plates given in `problem.json` (d, E as given).
- **Water:** the given post-drawdown pore-pressure profile (0 at −2 m, 100 kPa at −12 m, back to 0 at −21 m from deep-well pumping, 370 kPa at −60 m), applied in every phase as the steady-state pore pressure.
- **Initial state:** K0 procedure with K0 = K0,nc of each layer (OCR = 1, POP = 0).
- **Stages (all plastic, undrained clays):** wall + columns/piles installed (wished-in-place) → dig to −1.5 m → roof slab → dig to −7.5 m → access slab → dig to −12.5 m → concourse slab → dig to −21 m → base slab. A null "Initial" plastic step precedes the wall stage (≈ 0 displacement, equilibrium check).

## Constitutive models and parameters
Hardening Soil (Schanz et al. 1999) for all layers with the parameters of Likitlersuang et al. (2013, Table 7) exactly as given in `problem.json` (E50ref/Eoedref/Eurref in kPa: made ground 45600/45600/136800, soft clay 800/850/8000, medium clay 1650/1650/5400, 1st and 2nd stiff clay 8500/9000/30000, clayey sand 38000/38000/115000 (m = 0.5), hard clay 30000/30000/120000; ν_ur = 0.2, p_ref = 100 kPa, R_f = 0.9, m = 1 for clays; c′, φ′, ψ = 0 and K0,nc as given). The HS-small parameters (G0ref, γ0.7) in the file were **not** used since the task specifies Hardening Soil; this is the standard HS model and is slightly conservative (larger deflections) compared with HS-small. Clays are **undrained** (effective-stress analysis with effective parameters, "undrained A": excess pore pressures from a bulk water stiffness corresponding to ν_u = 0.495); made ground and clayey sand are drained. No consolidation phase was added: excavation of each stage is short relative to the clay consolidation time (k = 1e-4 m/day), consistent with the source analysis.

## Mesh and solution control
Target element size 2.5 m (halved at structures) → 248 400 quadratic tetrahedra, 346 907 nodes; solution time 17 min on the local GPU. All phases converged (4–10 load steps each). **Mesh check:** a coarser mesh (3.25 m, 139 104 elements) gives a maximum deflection of 35.1 mm at ≈ 17 m versus 35.4 mm at 18 m with the 2.5 m mesh (total displacement); the difference is < 1 %, so the result is mesh-converged for practical purposes. A 2.0 m mesh (466 000 elements) exceeded the available memory of the server and could not be completed.

## Results (IN4, y = 0, after the final stage)
Horizontal wall displacement towards the excavation (2.5 m mesh). "Relative" = displacement since the end of the wall stage, i.e. as an inclinometer zeroed before excavation would record (the wall stage itself moves the wall 0.1–0.7 mm away from the excavation).

| depth (m) | 0 | 1.5 | 5 | 7.5 | 10.9 | 12 | 14 | 16 | 17 | **18** | 19 | 20 | 21 | 23.8 | 27.9 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| total (mm) | 23.1 | 24.3 | 28.4 | 31.2 | 32.7 | 33.4 | 33.7 | 35.1 | 35.4 | **35.4** | 34.6 | 33.2 | 31.2 | 23.8 | 8.3 |
| relative (mm) | 23.2 | 24.4 | 28.7 | 31.5 | 33.1 | 33.9 | 34.1 | 35.6 | 35.9 | **36.0** | 35.2 | 33.8 | 31.8 | 24.5 | 9.0 |

**Reported:** maximum deflection **36.0 mm** at **18.0 m** depth (relative to the start of excavation; the total value is 35.4 mm at the same depth).

![wall deflection](wall_deflection.png)

## Plausibility
- δ_max/H = 36/21 ≈ 0.17 %, within the 0.1–0.3 % range typical of stiff top-down systems in soft clay (Long 2001; Clough & O'Rourke) and in the lower part of the range for Bangkok excavations with diaphragm walls.
- The shape is a typical braced-excavation "bulging" profile: top restrained by the roof slab (23 mm, with cantilever movement during the first dig before the roof slab), maximum just above the final formation level (18 m vs. 21 m) where the wall spans from the concourse slab into the stiff clay, and toe movement of ≈ 8 mm in the stiff/hard clay.
- Much of the top movement develops in the first two stages, when the 1.5 m cantilever and the 6 m span below the roof slab are carried by very soft clay (E50ref = 800 kPa); the later stages add deeper bulging. Slab bending moments and wall moments (≈ 1.5 MNm/m) are reasonable for a 1 m wall.
- Limitations: wished-in-place wall (no installation effects), HS rather than HS-small (small-strain stiffness ignored; would reduce deflections), no time-dependent consolidation between stages (would increase them), smeared columns/piles, and nearest-node read-out at a sampling interval of ~1 m, so the depth of the maximum is ±1 m.
