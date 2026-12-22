"""Numerical method-of-characteristics / slip-line solution for the
Prandtl-Reissner bearing capacity of a smooth strip footing on weightless
Mohr-Coulomb soil (associated flow), with surcharge.

Slip-line derivation used (compression positive):
p = (s1+s3)/2 + c cot(phi) on the Mohr-Coulomb yield envelope, with
s1 = p(1+sin phi) - c cot phi, s3 = p(1-sin phi) - c cot phi.
In the radial shear fan the characteristic relation for weightless soil is
dp/dtheta = 2 p tan(phi), theta in [0, pi/2].  At the free surface outside
the footing the minor principal stress is the surcharge q:
p0 = (q + c cot phi)/(1 - sin phi).
At the smooth footing base the vertical stress is the major principal stress,
q_ult = p_fan (1 + sin phi) - c cot phi.
The factor exp(pi tan phi) is obtained by numerically integrating the ODE
(not hard coded), with grid refinement to check convergence.
"""
import json, os
import numpy as np

c = 10.0       # kPa
q = 10.0       # kPa
phi = np.deg2rad(20.0)
sp = np.sin(phi)
cp = np.cos(phi)
cotp = cp / sp


def integrate_fan(nsteps, method='rk4'):
    theta_end = np.pi / 2.0
    h = theta_end / nsteps
    # solve d(ln p)/dtheta = 2 tan(phi) = const -> integrate numerically
    # integrate p directly for clarity
    p = (q + c * cotp) / (1.0 - sp)
    th = 0.0
    for _ in range(nsteps):
        if method == 'rk4':
            k1 = 2.0 * np.tan(phi) * p
            k2 = 2.0 * np.tan(phi) * (p + 0.5*h*k1)
            k3 = 2.0 * np.tan(phi) * (p + 0.5*h*k2)
            k4 = 2.0 * np.tan(phi) * (p + h*k3)
            p = p + h/6.0*(k1 + 2*k2 + 2*k3 + k4)
        elif method == 'trapezoid':
            # explicit trapezoid on p' = a p
            a = 2.0 * np.tan(phi)
            k1 = a * p
            k2 = a * (p + h * k1)
            p = p + 0.5 * h * (k1 + k2)
        th += h
    q_ult = p * (1.0 + sp) - c * cotp
    # equivalent factors from the same result
    # amplification factor as integrated:
    E = p / ((q + c * cotp) / (1.0 - sp))
    Nq = E * (1.0 + sp) / (1.0 - sp)
    Nc = (Nq - 1.0) * cotp
    return E, Nq, Nc, q_ult


if __name__ == '__main__':
    outdir = os.path.dirname(os.path.abspath(__file__))
    print("phi = 20 deg, c = 10 kPa, q = 10 kPa")
    print("Method of characteristics (RK4 integration of dp/dtheta = 2 p tan phi, theta 0..pi/2)")
    print(f"{'nsteps':>8} {'E':>16} {'Nq':>14} {'Nc':>14} {'q_ult (kPa)':>16}")
    rows = []
    for n in [2, 4, 8, 16, 32, 64, 128, 256]:
        E, Nq, Nc, qu = integrate_fan(n, 'rk4')
        rows.append(dict(n=n, E=E, Nq=Nq, Nc=Nc, q_ult=qu))
        print(f"{n:8d} {E:16.10f} {Nq:14.10f} {Nc:14.10f} {qu:16.10f}")
    # also trapezoid convergence for comparison
    print("Trapezoid integration convergence:")
    trap_rows = []
    for n in [10, 20, 40, 80, 160, 320]:
        E, Nq, Nc, qu = integrate_fan(n, 'trapezoid')
        trap_rows.append(dict(n=n, E=E, Nq=Nq, Nc=Nc, q_ult=qu))
        print(f"{n:8d} {E:16.10f} {Nq:14.10f} {Nc:14.10f} {qu:16.10f}")
    res = dict(phi_deg=20.0, c=c, q=q, rows=rows, trap_rows=trap_rows,
               q_ult=rows[-1]['q_ult'], Nq=rows[-1]['Nq'], Nc=rows[-1]['Nc'])
    with open(os.path.join(outdir, 'moc_results.json'), 'w') as fh:
        json.dump(res, fh, indent=2)
