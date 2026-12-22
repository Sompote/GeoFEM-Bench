#!/usr/bin/env python3
"""Independent numerical integration of the Boussinesq point-load solution
over the 2 m x 2 m uniformly loaded square (used only as a verification check,
not to replace the finite element analysis)."""
import json
import numpy as np
from scipy.integrate import dblquad

p = 100.0   # kPa
a = 1.0     # half-width of square (m)

out = {}
for z in (1.0, 2.0):
    # stress at centre = 4 quadrants; Boussinesq integrand for vertical stress
    # sigma_z = (3 p z^3)/(2 pi) * integral_A 1/(x^2+y^2+z^2)^(5/2) dA
    def f(y, x):
        return 4.0 * (3.0 * p * z**3) / (2.0 * np.pi) * (x*x + y*y + z*z)**(-2.5)
    val, err = dblquad(f, 0.0, a, lambda x: 0.0, lambda x: a, epsabs=1e-12, epsrel=1e-12)
    out[f"sigma_z_{int(z)}m"] = float(val)
    out[f"quadrature_error_{int(z)}m"] = float(err)
print(json.dumps(out, indent=2))
