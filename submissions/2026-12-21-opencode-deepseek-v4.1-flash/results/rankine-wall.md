# Active and passive thrust on a smooth translating wall

## Software and method

The results were computed with a purpose-written plane-strain finite-element code
(`rankine_fem.py`, Python 3.11, NumPy 2.4.6, SciPy 1.17.1). It uses four-node
bilinear quadrilaterals (Q4) with 2×2 Gauss integration, small-strain
elastoplasticity, a Mohr–Coulomb yield criterion with associated flow, and a
displacement-controlled Newton–Raphson solver. The constitutive stress update is
a return-mapping projection in principal stress space (smooth faces, edges and
tension apex handled); the consistent tangent is obtained numerically from the
return mapping. All calculations are in kN, m and kPa (kN/m²), so forces per
metre of wall are directly in kN/m.

## Model, boundary conditions and loading

The soil block is rectangular: height `H = 5 m`, width `L = 20 m = 4H` behind
the wall. The wall is the vertical left boundary (`x = 0`), the rigid smooth
base is `y = 0`, and the far vertical boundary is `x = L`.

- **Wall:** smooth, vertical and rigid; vertical displacement is free (`σxy = 0`)
  and a uniform horizontal displacement is prescribed on all wall nodes, so the
  wall translates without rotation.
- **Base:** rigid and smooth; `uy = 0`, `ux` free (zero shear).
- **Far boundary:** vertical roller, `ux = 0`, `uy` free, placed 4H behind the
  wall. This is well outside the failure zones: the active wedge reaches
  `H tan(45°+φ/2) ≈ 8.66 m` and the passive wedge `H tan(45°−φ/2) ≈ 2.89 m` at
  the base. A separate check with `L = 15, 20 and 25 m` gave identical limit
  thrusts (75.0000 and 675.0000 kN/m), confirming boundary independence.
- **Top:** free surface.
- **Initial state:** `K0 = 0.5` geostatic stresses,
  `σv = −γ(H−y)`, `σh = σz = K0 σv`, with zero shear stress. These stresses
  equilibrate the self-weight body force `γ = 18 kN/m³` exactly; the initial
  wall reaction is 112.5 kN/m (`½ K0 γ H²`). No displacement is induced by the
  initialisation.
- **Stages:** Two independent analyses start from this initial state. In the
  active analysis the wall is translated away from the soil in small increments
  (negative `ux`), until the horizontal reaction reaches a minimum and remains
  constant. In the passive analysis the wall is translated into the soil
  (positive `ux`) until the reaction reaches a maximum and plateaus.
  Displacement control is used throughout; the wall thrust is the sum of the
  horizontal nodal reactions on the wall.

## Constitutive model and parameters

Dry sand, Mohr–Coulomb perfect plasticity, associated flow (dilatancy
`ψ = φ = 30°`):

- `γ = 18 kN/m³`, `φ' = 30°`, `c' = 0` (primary analyses; `c' = 0.1 kPa` was
  also run as a numerical-stability check),
- `E = 20000 kPa`, `ν = 0.3`, `K0 = 0.5`,
- plane-strain out-of-plane stress tracked in the 3D return mapping with
  `εz = 0`.

## Mesh, stepping and convergence

Four structured Q4 meshes were used, with `nx × ny = 10×5, 20×10, 30×15` and
`40×20` elements (element size from 2.0 m × 1.0 m down to 0.5 m × 0.25 m).
Active loading used displacement increments of `0.0002 m` (`0.0001 m` on the
finest mesh) up to `0.020 m`; passive loading used increments of `0.010 m` up to
`0.400 m`. Each Newton iteration used a force tolerance of about `5×10⁻⁵ kN/m`
(or relative `10⁻⁷`), typically converging in 3–8 iterations. The elastoplastic
limit load is mesh-insensitive because the exact Rankine stress field is
statically admissible and the associated-flow mechanism is not locked by the
Q4 elements.

### Convergence results (kN per m of wall)

| Mesh (Q4) | Active, c=0 | Passive, c=0 | Active, c=0.1 kPa | Passive, c=0.1 kPa |
|---|---:|---:|---:|---:|
| 10 × 5  | 75.0000 | 675.0000 | 74.4226 | 676.7321 |
| 20 × 10 | 75.0000 | 675.0000 | 74.4226 | 676.7321 |
| 30 × 15 | 75.0000 | 675.0000 | 74.4226 | 676.7321 |
| 40 × 20 | 75.0000 | 675.0000 | 74.4226 | 676.7321 |

The `c = 0.1 kPa` check matches the cohesive Rankine corrections
`P_a = ½KaγH² − 2cH√Ka` and `P_p = ½KpγH² + 2cH√Kp` to four decimals; because
the problem specifies `c' = 0`, the reported values are the `c = 0` results.

The active minimum is reached at a wall displacement of about `-0.0135 m`
(0.27% of H), and the passive maximum at about `+0.20 m` (4% of H), after
which the thrust remains on a perfectly plastic plateau. These displacements
are consistent with active earth pressure mobilising at much smaller movement
than passive pressure. The response curves and the analytical limits are shown
in `thrust_curves.png`; numerical data are in `results_summary.json` and
`results_curves.csv`.

## Results and plausibility

| Quantity | Value (kN/m) |
|---|---:|
| `thrust_active`  | **75.0** |
| `thrust_passive` | **675.0** |

For a smooth vertical wall, horizontal backfill and associated Mohr–Coulomb
soil, Rankine theory gives
`Ka = (1−sinφ)/(1+sinφ) = 1/3`, `Kp = 3`, and with `γ = 18 kN/m³`, `H = 5 m`:

`P_a = ½ Ka γ H² = 0.5 × (1/3) × 18 × 25 = 75 kN/m`,

`P_p = ½ Kp γ H² = 0.5 × 3 × 18 × 25 = 675 kN/m`.

The finite-element limit loads agree exactly. The ratio `Pp/Pa = 9 = Kp/Ka`
is the expected Rankine ratio for `φ = 30°`, and the active value is one third
of the initial at-rest thrust (112.5 kN/m), while the passive value is six
times it. The results are therefore physically and theoretically plausible.
