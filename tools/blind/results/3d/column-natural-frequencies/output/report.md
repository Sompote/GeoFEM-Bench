# Natural frequencies of a uniform soil column on rigid rock

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra, Newmark time integration). I built, ran and post-processed the model through the Tellus3D MCP tools. The spectra were evaluated with a small Python/NumPy script (`tf.py`).

## Model
- **Geometry:** a soil column 2 m × 2 m in plan and 30 m high (ground surface z = 0, rigid rock at z = −30 m).
- **Material:** linear elastic, Vs = 250 m/s, ρ = 1.9 t/m³ (γ = 1.9·9.81 = 18.64 kN/m³), ν = 0.3.
  So G = ρVs² = 118 750 kPa and E = 2G(1+ν) = 308 750 kPa. I set the damping to zero (Rayleigh α = β = 0) so that the computed frequencies are the undamped natural frequencies.
- **Boundary conditions (dynamic phase):** the base is rigid (`base: none`), so the prescribed motion is the within motion. All four side faces are **tied** in pairs (x_min↔x_max and y_min↔y_max), which makes the column behave as a 1D shear beam.
- **Initial state:** K0 procedure, water table below the model (dry). The stress state does not affect a linear elastic dynamic analysis.
- **Loading:** a broadband base acceleration in x. This is a Ricker wavelet with a peak of 0.1 m/s² and a 7 Hz central frequency, centred at t = 0.25 s. It has significant energy from about 1 Hz to 15 Hz, which covers the first three modes. After the pulse, the undamped column vibrates freely at its natural frequencies.
- **Identification of the frequencies:** I took the FFT of the surface acceleration (Hann window, zero-padded to 2¹⁸ points). Each peak was located by parabolic interpolation of the log spectrum. The base-motion FFT is smooth (a Ricker spectrum) and has no peaks, so every peak belongs to the column.

## Mesh and time step
For a column in shear, the shortest wavelength of interest is Vs/f3 ≈ 250/10.4 = 24 m. This is resolved by 24 quadratic elements (h = 1 m) or 48 (h = 0.5 m), well above the 8–10 elements per wavelength that is usually required.

| Run | Element size | Elements | dt (s) | Duration (s) | f1 (Hz) | f2 (Hz) | f3 (Hz) |
|---|---|---|---|---|---|---|---|
| A | 1.0 m | 720 | 0.0025 | 20 | 2.0831 | 6.2450 | 10.3936 |
| B | 0.5 m | 5 760 | 0.0025 | 20 | 2.0831 | 6.2450 | 10.3935 |
| C | 1.0 m | 720 | 0.00125 | 30 | **2.0833** | **6.2487** | **10.4109** |
| Exact (2n−1)Vs/4H | | | | | 2.0833 | 6.2500 | 10.4167 |

- **Mesh:** halving the element size changes nothing to 4 digits (A vs B), so the spatial discretisation is converged.
- **Time step:** the remaining error comes from the period elongation of the Newmark average-acceleration scheme. This error grows as (dt/T)². Halving dt (A → C) reduces the error in f3 from −0.22 % to −0.06 %, about a factor of 4 as expected.
  A Richardson extrapolation of A and C gives 2.0834 / 6.2499 / 10.4167 Hz, which matches the closed-form result.
- **Reported values:** I report run C directly in `answer.json`, without extrapolation.

![spectrum](spectrum.png)

*Normalised surface acceleration spectra. The dotted lines are (2n−1)Vs/4H.*

## Results
| Mode | f (Hz), Tellus3D run C | Closed form (2n−1)Vs/(4H) | Difference |
|---|---|---|---|
| 1 | 2.083 | 2.083 | 0.0 % |
| 2 | 6.249 | 6.250 | −0.02 % |
| 3 | 10.411 | 10.417 | −0.06 % |

The 4th peak at about 14.57 Hz (closed form 14.58 Hz) also matches the expected spectrum.

## Plausibility
- The frequencies are odd multiples of f1 (ratios 1 : 3.00 : 5.00). This is the expected pattern for a uniform shear beam that is fixed at the base and free at the top.
- f1 corresponds to the familiar site period T = 4H/Vs = 0.48 s.
- Poisson's ratio has no influence because the tied-side column deforms in simple shear.
- The rigid base gives an undamped system, so the peaks are sharp and their positions are unambiguous.
- The small remaining deficit is a numerical effect of the time integration. It would vanish as dt → 0.

## Files
- `column.tellus3d`: the model, run C settings.
- `tf.py`: FFT peak-picking script.
- `plot.py` and `spectrum.png`: the spectrum plot.
- `*.npz`: the spectra.
