# Undrained expansion of a cylindrical cavity: pressuremeter limit pressure

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra), driven through its MCP server. Post-processing used Python (`fit.py`, `plot.py`).
**Result:** **p_limit = 479.6 kPa** (total cavity pressure). The FE curve read at ΔV/V = 1 gives 478.1 kPa; a boundary-distance correction of +1.5 kPa is added.

## 1. Problem and strategy
A cylindrical cavity (a₀ = 0.05 m) in infinite Tresca clay is expanded undrained. The clay has cu = 50 kPa, G = 5000 kPa, ν = 0.49 and an isotropic initial stress σ₀ = 200 kPa.

**Two limitations of Tellus3D shaped the method:**
- **No large-deformation option.** Tellus3D has no updated-mesh / updated-Lagrangian option. It is small-strain only.
- **No pressure load on a curved face.** The only way to apply a radial pressure to a circular bore is the TBM-tunnel tool, through its grout pressure in the tail void.

The analysis was therefore set up as follows:

1. **Plane-strain slice with a TBM bore.** The cavity is modelled as a one-ring tunnel bore through a 1 m thick slice with rollers on both faces, which gives plane strain. The bore is excavated and the grout pressure p acts on its wall. The lining and shield are given negligible stiffness (E = 1 kPa, d = 1 mm, no weight), so p is the only action on the wall.
2. **One run per pressure.** Each run takes the cavity from σ₀ to p in one monotonic plastic phase. Runs were made for p = 300, 350, 400, 450, 480 and 520 kPa, which gives the pressure–expansion curve p(ΔV/V).
3. **Limit pressure from the curve.** In undrained (constant-volume) expansion the cavity pressure depends only on the cavity volumetric strain ΔV/V (Gibson & Anderson framework). The limit pressure is the pressure when ΔV/V → 1, i.e. when the current cavity area is much larger than its initial area (radius doubled or more). In the small-strain FE, ΔV/V = 2u/a₀. The FE curve is checked against the expected logarithmic law (slope dp/d ln(ΔV/V) = cu), and p_limit is read at ΔV/V = 1.

   This step stands in for a true large-strain run. It is exact for an incompressible material in this framework, but **the cavity radius was not actually doubled in an updated geometry**, because Tellus3D cannot do that. The 520 kPa run already reaches 2u/a₀ = 2.4, so the curve is calibrated beyond ΔV/V = 1 rather than extrapolated.

**Scaling.** The undrained cavity problem has no length scale: p depends only on u/a₀. Tellus3D's tunnel mesher produced spurious stresses for a 0.1 m bore, so the model was built with a₀ = 1 m (D = 2 m) and all lengths are reported as ratios to a₀.

## 2. Model
- **Geometry.** Slice x = 0–1 m (one ring), y = −50…50 m, z = −100…0 m. Cavity axis along x at (y, z) = (0.37, −50.13). The axis is deliberately kept off the mesh grid line y = 0: centred exactly there, the tunnel mesher produced a node artefact at the crown, with displacements even in a phase with no load. Boundaries are at ≈ 50 a₀.
- **Boundary conditions.**
  - x faces: rollers (plane strain).
  - y_min and bottom: rollers.
  - Top and y_max: free and loaded by 200 kPa. These are stress boundaries, so the far field is not artificially locked. With ν = 0.49, a fixed outer boundary would block the cavity volume change.
- **Initial state.** The soil is weightless (γ = 0) and starts unstressed. Phase "Initial stress" applies the 200 kPa boundary loads. This gives σyy = σzz = 200 kPa and σxx = 196 kPa (ν = 0.49 under plane strain) with no plastic points. The field is uniform, so it equals the isotropic σ₀ apart from a 4 kPa out-of-plane deviator.
- **Stages.**
  1. Initial stress (the loads above).
  2. Expansion: excavate the bore and apply grout pressure p, one run per value of p.
- **Material.** Mohr–Coulomb with φ = ψ = 0 and c = cu = 50 kPa, which is Tresca in plane strain. E = 2G(1 + ν) = 14 900 kPa, ν = 0.49. Total-stress ("drained" with no water) analysis; water table below the model.

## 3. Mesh and convergence
- **Mesh.** Swept tunnel mesh, refined around the bore: element size 2 m far away, 28 000 elements and 56 800 nodes. No flat elements.
- **Solver.** Tellus3D's automatic load stepping (4–25 steps); every phase converged.

| Check (p = 480 kPa) | u/a₀ | effect on p |
|---|---|---|
| Base mesh (2 m, 28k el.) | 0.5214 | – |
| Refined mesh (1 m, 108k el.) | 0.5189 | 50·ln(0.5214/0.5189) = 0.2 kPa |
| Boundaries at 30 a₀ instead of 50 a₀ | 0.5494 | 2.6 kPa |
| Extrapolated to R → ∞ (assuming u − u∞ ∝ 1/R²) | 0.5056 | +1.5 kPa correction to the base result |

- **Mesh effect:** negligible.
- **Boundary effect:** the plastic radius at p = 480 kPa is ≈ 10 a₀ (see `plastic_zone_p480.png`), and the 50 a₀ boundaries affect p by about 1.5 kPa.
- **Larger domains** (75 a₀ and 100 a₀) could not be run: Tellus3D stopped at the first load step of the initial-stress phase. The 1/R² extrapolation is used instead.

## 4. Results
u is the mean radial wall displacement over 8 wall nodes in the Expansion phase. The last column is the small-strain closed form for an incompressible material.

| p (kPa) | Δp = p − σ₀ | u/a₀ (FE) | ΔV/V = 2u/a₀ | Δp − cu·ln(ΔV/V) | u/a₀ closed form (ν = 0.5) |
|---|---|---|---|---|---|
| 300 | 100 | 0.0137 | 0.027 | 279.8 | 0.0136 |
| 350 | 150 | 0.0375 | 0.075 | 279.5 | 0.0369 |
| 400 | 200 | 0.1005 | 0.201 | 280.2 | 0.1004 |
| 450 | 250 | 0.2721 | 0.544 | 280.4 | 0.2730 |
| 480 | 280 | 0.5214 | 1.043 | 277.9 | 0.4974 |
| 520 | 320 | 1.2043 | 2.409 | 276.1 | 1.1070 |

- **Fit.** A least-squares fit Δp = A + B·ln(ΔV/V) gives B = 49.3 kPa (theory: cu = 50) and A = 278.1 kPa. Interpolating the FE curve at ΔV/V = 1 gives the same Δp = 278.1 kPa.
- **Correction.** Adding the boundary correction (+1.5 kPa):

**p_limit = σ₀ + 279.6 = 479.6 kPa** (see `pressure_expansion.png`).

## 5. Plausibility
- **Agreement with theory.** The FE expansion curve follows the closed-form undrained law to within 1 % in u up to ΔV/V ≈ 0.5. The slope of p against ln(ΔV/V) equals cu, and the plastic radius c ≈ a₀·√(G/cu) = 10 a₀ at the limit, as expected.
- **Comparison with the exact value.** The incompressible Gibson–Anderson limit is σ₀ + cu[1 + ln(G/cu)] = 200 + 50 × 5.605 = 480.3 kPa. The FE result is 0.7 kPa (0.15 %) lower.
- **Source of the small residual.** At large strains the FE points fall slightly below the incompressible line. Part of this is elastic volume compression in the plastic zone with ν = 0.49 (compressible solutions give a slightly lower limit). The rest is the remaining boundary effect.
- **Remaining uncertainty.** Mesh, boundary and the ν = 0.49 choice together give an uncertainty of about ±2 kPa.

**Main limitation.** The large-strain limit is obtained from a small-strain FE curve expressed in terms of cavity volumetric strain, not from an updated-geometry FE run. The method is exact within the stated undrained, constant-volume theory, but it is not an independent large-deformation simulation.

Files in `output/`: `cavity_p480.tellus3d` (model at p = 480 kPa), `fit.py` / `fit.json` (FE data and fit), `plot.py`, `pressure_expansion.png`, `plastic_zone_p480.png`.
