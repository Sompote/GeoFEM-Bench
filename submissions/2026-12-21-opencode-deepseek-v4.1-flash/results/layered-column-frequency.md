# Fundamental frequency of a two-layer soil column on rigid rock

## Software and method

- Python 3.11 numerical stack: NumPy 2.4.6, SciPy 1.17.1, Matplotlib.
- Custom 1-D quadratic (3-node) displacement-based finite-element eigensolver (consistent mass matrix, 4-point Gauss integration) written for this task (`solve_column.py`).
- Independent cross-check with **scikit-fem 12.0.2** (`ElementLineP2`, 300 elements) and with the exact 1-D transfer-matrix (analytic) characteristic equation.
- Analysis type: linear elastic, undamped free-vibration (generalized eigenvalue) analysis; no initial stress or staged loading is involved.

## Model

Coordinate `z` is measured upward from the rigid bedrock (`z = 0`) to the ground surface (`z = 30 m`). The statement places 10 m of soft clay **over** 20 m of dense sand over rigid rock, so the profile is:

| Layer | Elevation range (m) | Thickness (m) | Vs (m/s) | Density (t/m3 = 1000 kg/m3) | G = rho Vs^2 (MPa) | E = 2(1+nu)G, nu=0.3 (MPa) |
|---|---|---|---|---|---|---|
| Dense sand (lower) | 0–20 | 20 | 400 | 2.0 | 320.0 | 832.0 |
| Soft clay (upper) | 20–30 | 10 | 150 | 1.8 | 40.5 | 105.3 |

The Poisson ratio of 0.3 is honoured in the equivalent isotropic elastic constants, but the horizontal (anti-plane/SH) shear mode depends only on the shear modulus `G = rho Vs^2`. The governing equation for horizontally uniform SH motion `u(z,t)` is

`rho(z) u_tt = d/dz [ G(z) du/dz ]`.

Boundary and interface conditions:

- rigid bedrock at `z = 0`: `u = 0` (essential, fixed node);
- free ground surface at `z = 30 m`: `du/dz = 0` (natural, zero traction);
- clay/sand interface at `z = 20 m`: continuity of displacement `u` and shear traction `G du/dz` (nodes shared by both material regions; no interface elements or slip).

This 1-D model is the exact idealisation of horizontally propagating SH vibration of a horizontally layered column with a rigid base and free surface; lateral boundaries are irrelevant for this mode (zero horizontal wavenumber).

## Mesh, discretisation and convergence

The column is discretised with 3-node quadratic Lagrange line elements, with element boundaries conforming to the material interface at `z = 20 m`. The generalized eigenproblem `K phi = omega^2 M phi` is solved after condensing the fixed base degree of freedom. Mesh convergence was checked with both linear (P1) and quadratic (P2) elements; the reference is the exact transfer-matrix root `f1 = 2.816435779 Hz`:

| Mesh (sand + clay elements) | P1 f1 (Hz) | P1 error (Hz) | P2 f1 (Hz) | P2 error (Hz) |
|---|---|---|---|---|
| 10 + 5 | 2.822098922 | +5.66e-3 | 2.816438588 | +2.81e-6 |
| 20 + 10 | 2.817850208 | +1.41e-3 | 2.816435955 | +1.76e-7 |
| 40 + 20 | 2.816789302 | +3.54e-4 | 2.816435790 | +1.10e-8 |
| 80 + 40 | 2.816524154 | +8.84e-5 | 2.816435780 | +6.95e-10 |
| 160 + 80 | 2.816457873 | +2.21e-5 | 2.816435779 | +6.30e-11 |

The quadratic elements converge at the expected `O(h^4)` rate for eigenvalue error (the P1 data show the expected `O(h^2)` rate). A separate scikit-fem 12.0.2 P2 discretisation with 300 uniform elements gives `f1 = 2.816435779 Hz`, identical to the custom solver and the analytic value to nine significant figures.

## Results

| Mode | Frequency (Hz) |
|---|---|
| 1 | **2.816436** |
| 2 | 5.859796 |
| 3 | 10.991575 |
| 4 | 15.000000 |
| 5 | 19.008425 |

The reported fundamental frequency is **f1 = 2.816436 Hz** (period 0.355 s). Mode shapes and the convergence plot are saved in `convergence_and_modes.png`. In the fundamental mode the motion is essentially a quarter-wavelength shear deformation that is largest at the free clay surface and decays to zero at the rigid bedrock, with a distinct kink in strain at the clay/sand interface because the shear modulus changes by a factor of about 7.9.

## Plausibility

- For a homogeneous clay layer of the same 10 m thickness on rigid rock, `Vs/(4H) = 150/40 = 3.75 Hz`; for a homogeneous 30 m sand column, `400/120 = 3.33 Hz`. The one-way travel time through the actual two-layer profile is `10/150 + 20/400 = 0.1167 s`, giving a quarter-wave estimate `1/(4*0.1167) = 2.14 Hz`; impedance contrast (G ratio 7.9) and the mass/stiffness distribution shift the exact root upward to 2.82 Hz, which lies between the travel-time estimate and the homogeneous-layer values. This is consistent with the stiffer sand layer acting as a stiff lower pedestal carrying the softer clay layer.
- The mode spacing increases with frequency and approaches a roughly ~5–8 Hz spacing at higher modes, as expected for a finite layered column with strong impedance contrast.
- The solution is independent of mesh size (P2 error < 1e-10 Hz at the production mesh) and agrees with scikit-fem and the exact transfer-matrix solution, so numerical discretisation error is negligible relative to the stated material parameters.
