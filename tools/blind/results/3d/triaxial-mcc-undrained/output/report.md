# Undrained triaxial compression of normally consolidated Modified Cam-Clay – Tellus3D

**Software:** Tellus3D 0.1.0 (3D finite elements, 10-node tetrahedra), driven through its MCP server.
Model file: `triaxial_mcc_undrained.tellus3d`; post-processing: `postprocess.py` → `postprocess_results.json`, `stress_path.png`.

## 1. Results

| Quantity | Tellus3D | MCC closed form (check) |
|---|---|---|
| q at critical state, `q_failure` | **114.85 kPa** | 114.87 kPa |
| excess pore pressure at critical state | **123.36 kPa** | 123.42 kPa |
| p′ at critical state | 114.92 kPa | 114.87 kPa |
| last converged FE state (q = 113.5 kPa) | p′ = 119.80, Δu = 118.02 kPa | p′ = 119.81 kPa |
| FE collapse load (load control) | q = 113.98 kPa | – |

## 2. Model

* **Constitutive model.** Tellus3D has no model called "Modified Cam-Clay". Its **Soft Soil** model (Vermeer & Neher)
  has exactly the MCC ingredients:
  * an elastic bulk modulus K = p′/κ*;
  * an elliptic MCC cap p_p = p′ + q²/(M² p′) with associated flow;
  * hardening dε_v^p = (λ* − κ*) d ln p_p;
  * a Mohr–Coulomb failure line on top of the cap.

  The parameters were set to match the task:
  * λ* = 0.1 and κ* = 0.02.
  * ν_ur = 0.2.
  * OCR = 1 and POP = 0, so the sample starts on the yield surface with p_c = 200 kPa.
  * The program derives the cap M from K0nc. I chose K0nc = 0.7169, which gives M = 1 for λ*/κ* = 5 and ν_ur = 0.2 (PLAXIS-type relation).
  * The MC line is set to the same critical-state line: c′ = 0, φ′ = 25.377° (sin φ′ = 3M/(6+M) = 3/7, so M = 1 in compression), ψ = 0.
  * In triaxial compression the cap's deviatoric measure equals q.

  **Check that the cap really has M = 1.** A least-squares fit of the undrained MCC path
  ln p′ = ln p0 − Λ ln(1 + η²/M²) to the FE points, with Λ and M free, gives **M = 0.9994** and **Λ = 0.7993**.
  The exact values are M = 1 and Λ = (λ*−κ*)/λ* = 0.8. The fit only checks the model; no parameter was tuned to it.
* **Undrained behaviour.** Material drainage is "undrained". Pore water is lumped as K_w/n, which Tellus3D computes from the
  material's E using ν_u = 0.495. E is not used by the Soft Soil skeleton. With E = 10 MPa, K_w/n is low enough that the sample
  compresses slightly, and p′ ended about 1 kPa above the MCC curve. With E = 100 MPa (K_w/n ≈ 4 GPa, several hundred
  times K′ = p′/κ*) the FE path agrees with the closed form to within **0.03 kPa** at every point. The final run uses E = 100 MPa.
* **Geometry and boundary conditions.**
  * The sample is a quarter-symmetry prism, 0.5 × 0.5 × 4 m (x, y, z). The planes x = 0 and y = 0 are rollers.
  * The lateral faces x = 0.5 and y = 0.5 are free and carry the cell pressure as side tractions.
  * The top carries a uniform vertical traction (flexible, smooth platen).
  * In this version the base is restrained horizontally as well as vertically. A first 1 m cube therefore deformed
    non-uniformly, like a sample with a rough platen. I made the sample slender (H/B = 4 for the half-width model) and
    read all results in the upper part, 0.5–1.5 m below the top, more than 2.5 m above the base. Stresses there are uniform
    to 0.01 kPa (centre and corners agree), and the base-affected zone is stronger, so it does not govern collapse.
  * Unit weight of the sample is zero, so there is no gravity gradient. The water table is below the model, so only excess
    pore pressure exists.
* **Initial state and stages.**
  0. K0 procedure: a 1 m dummy elastic "overburden" (γ = 200 kN/m³), with K0 = 1 in the sample, gives an isotropic
     p′ = 200 kPa, q = 0, with p_c = 200 kPa (normally consolidated).
  1. *Cell pressure*: the overburden is switched off and replaced by tractions of 200 kPa on the top and on the free sides.
     The result is zero displacement and zero excess pore pressure, so the state is in equilibrium.
  2. *Undrained shear* (plastic phases, load control): the cell pressure stays at 200 kPa and the top traction is raised so
     that q = 20, 40, 60, 80, 100, 110, 111, 112, 112.5, 113, 113.5 and 114 kPa. Each phase is sub-stepped automatically
     (4 to 204 steps). The phase to q = 114 kPa collapsed at 96.9 % of its increment (q ≈ 113.98 kPa).
* **Mesh.**
  * Final mesh: element size 0.25 m, 1920 tetrahedra, 3321 nodes.
  * Convergence check: a coarse mesh (0.5 m, 240 elements) gives p′ = 119.77 kPa and Δu = 118.06 kPa at q = 113.5,
    against 119.80 and 118.02 kPa on the fine mesh. The collapse load is 113.89 against 113.98 kPa.
  * This is expected: the state in the measuring zone is homogeneous.

## 3. Determining the critical state

With MCC the undrained path of a normally consolidated sample reaches the critical-state line only asymptotically. The
tangent stiffness goes to zero as η → M, so a load-controlled FE analysis must stop slightly before the CSL. The last
converged state is q = 113.5 kPa at η = 0.947, with about 4.4 % axial strain in the uniform zone. Collapse occurs at
q ≈ 113.98 kPa.

The critical state was found by extrapolating the computed path along its own fitted relation to η = M_fit:
p′_cs = p0·2^(−Λ_fit) = 114.92 kPa, q_cs = M_fit·p′_cs = **114.85 kPa**.
The excess pore pressure follows from the total stress path, Δu = Δp − Δp′ = q/3 − (p′ − 200) = **123.36 kPa**.
The FE output checks this relation: at q = 113.5, Δu = 118.02 kPa from the program against 118.03 kPa from equilibrium.

## 4. Plausibility

![stress path](stress_path.png)

* **Closed-form check.** The closed-form MCC result for isotropically NC clay with Λ = 0.8 is p′_f = p0·(1/2)^Λ = 114.87 kPa,
  q_f = 114.87 kPa and Δu_f = 123.42 kPa. The FE values differ by less than 0.05 %. The whole effective stress path and the
  Δu–q curve lie on the analytical curves.
* **Physical trend.** Contractant, normally consolidated clay builds positive excess pore pressure throughout shearing:
  p′ falls from 200 to about 115 kPa. The undrained strength ratio s_u/p′0 = q_f/(2·200) = 0.287 is typical of NC clay
  with φ′ ≈ 25°.
* **Limitations.**
  1. The program's own collapse load (113.98 kPa) is a lower bound reached at finite strain under load control.
     The reported critical-state values are the asymptote of the computed path.
  2. The pore water has finite stiffness. With E = 100 MPa its effect is below 0.03 kPa.
  3. The result depends on the Soft Soil cap reproducing MCC. The fit (M = 0.999, Λ = 0.799) shows that it does.
