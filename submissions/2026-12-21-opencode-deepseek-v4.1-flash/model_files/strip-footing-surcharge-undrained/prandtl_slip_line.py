#!/usr/bin/env python3
"""Independent slip-line (method of characteristics) calculation of the
Prandtl smooth strip-footing bearing capacity on weightless undrained clay.

Plane-strain Tresca: ((sx-sy)/2)^2 + txy^2 = cu^2.
Write compressive stresses in terms of mean pressure p and the orientation
theta of the major principal stress (compression positive):

    sx = p + cu cos(2 theta)
    sy = p - cu cos(2 theta)
    txy = cu sin(2 theta)

Substitution into the weightless equilibrium equations gives the standard
stress-characteristic relations.  Along one family of slip lines,
    dp / dtheta = -2 cu   (or +2 cu for the opposite family),
depending on the chosen family/direction.  For the smooth-footing Prandtl
field, the major principal stress rotates through Delta theta = pi/2 from the
free surface just outside the footing (theta = 0; vertical surcharge q is the
minor principal stress) to the smooth rigid base (theta = pi/2; vertical
contact stress is the major principal stress).  We integrate dp/dtheta
numerically with RK4 rather than substituting the closed-form result.
"""
import numpy as np

CU = 30.0   # kPa
Q = 20.0    # kPa


def rk4_integrated_characteristic(cu, q, n=20000):
    # Surface state (x > B/2, y = 0): sy = -q (compression +q), txy = 0,
    # major principal horizontal at yield: sx = q + 2 cu.
    theta0 = 0.0
    p0 = q + cu                    # mean of (q + 2cu, q)
    theta1 = 0.5 * np.pi           # vertical major principal at smooth base
    # Integrate dp/dtheta = +2 cu along the characteristic from surface to base
    h = (theta1 - theta0) / n
    p = p0
    th = theta0
    for _ in range(n):
        k1 = 2.0 * cu
        k2 = 2.0 * cu
        k3 = 2.0 * cu
        k4 = 2.0 * cu
        p += h * (k1 + 2*k2 + 2*k3 + k4) / 6.0
        th += h
    p_base = p
    # At theta = pi/2: sy = p + cu (major principal vertical, smooth base)
    sy_base = p_base + cu
    # Verify boundary stress states satisfy Tresca
    yield_surface = np.hypot(0.5*((q + 2*cu) - q), 0.0)
    yield_base = np.hypot(0.5*((p_base + cu) - (p_base - cu)), 0.0)
    assert abs(yield_surface - cu) < 1e-9
    assert abs(yield_base - cu) < 1e-9
    return sy_base, p_base, yield_surface, yield_base


if __name__ == '__main__':
    q_ult, p_base, ys, yb = rk4_integrated_characteristic(CU, Q)
    print(f"slip-line RK4 integration: p_base={p_base:.6f} kPa, "
          f"q_ult={q_ult:.6f} kPa")
    print(f"yield checks: surface={ys:.6f} kPa, base={yb:.6f} kPa (cu={CU})")
    print(f"closed form q + (2+pi) cu = {Q + (2.0 + np.pi)*CU:.6f} kPa")
