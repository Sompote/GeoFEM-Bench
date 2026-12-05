"""Closed-form check (Salencon 1969): circular tunnel, MC, plane strain, isotropic p0, support pi.
Plastic stresses from equilibrium + yield; displacement by integrating the compatibility ODE with the flow rule.
Compression positive; u = inward radial displacement."""
import math
import numpy as np
from scipy.integrate import solve_ivp
def salencon(p0=2000., pi=100., c=150., phi=25., psi=0., E=200000., nu=0.3, R=3.):
    s = math.sin(math.radians(phi)); Kp = (1+s)/(1-s); sc = 2*c*math.cos(math.radians(phi))/(1-s)
    Kpsi = (1+math.sin(math.radians(psi)))/(1-math.sin(math.radians(psi)))
    H = c/math.tan(math.radians(phi))
    pcr = (2*p0 - sc)/(1+Kp)
    if pi >= pcr: return R, (p0-pi)*R*(1+nu)/E, pcr
    Rp = R*((2*(p0+H))/((Kp+1)*(pi+H)))**(1/(Kp-1))
    G = E/(2*(1+nu))
    def sig(r):   # plastic zone stresses
        sr = (pi+H)*(r/R)**(Kp-1) - H; st = Kp*sr + sc
        return sr, st
    # elastic strains (compression positive) from stress changes, plane strain
    def eel(r):
        sr, st = sig(r); dsr, dst = sr-p0, st-p0
        er = ((1-nu)*dsr - nu*dst)*(1+nu)/E; et = ((1-nu)*dst - nu*dsr)*(1+nu)/E
        return er, et
    # compression-positive strains: eps_t = u/r (u inward), eps_r = -du/dr ... (u inward positive: eps_r = -du/dr? ) use outward w=-u
    # outward displacement w: tensile strains e_t = w/r, e_r = dw/dr; compression-positive strains = -e
    # flow rule (psi): de_r^p + Kpsi de_t^p = 0 in tensile terms with e_t^p<0? For a cavity, plastic hoop compression, radial extension:
    # e_r^p = -Kpsi e_t^p   (tensile sign convention)
    def ode(r, w):
        er_c, et_c = eel(r); er_e, et_e = -er_c, -et_c         # tensile-positive elastic strains
        et_p = w[0]/r - et_e
        return [er_e - Kpsi*et_p]
    wRp = -(p0 - sig(Rp)[0])*Rp/(2*G)                          # elastic zone: inward u = (p0-sigma_re) Rp/(2G)
    sol = solve_ivp(ode, [Rp, R], [wRp], rtol=1e-10, atol=1e-14)
    return Rp, -sol.y[0][-1], pcr
if __name__ == "__main__":
    Rp, u, pcr = salencon()
    print(f"pcr = {pcr:.1f} kPa, Rp = {Rp:.4f} m, u_wall = {u*1000:.2f} mm")
    Rp2, u2, _ = salencon(p0=1900, pi=0, c=150+100*math.tan(math.radians(25)))
    print(f"Caquot-shifted check: Rp = {Rp2:.4f} m, u = {u2*1000:.2f} mm")
    print("elastic check (no plasticity, c huge):", salencon(c=1e6)[1]*1000, "mm")
