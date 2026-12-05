"""Radial wall convergence from Tellus3D total displacements of the load-path model.
usage: python3 wall.py ux.json uz.json  (lists of values at angles 0..180 step 15 from crown)"""
import json, math, sys
import numpy as np
E, nu, p = 200000.0, 0.3, float(sys.argv[3]) if len(sys.argv) > 3 else 1900.0
sy = nu*2*p
eh = (p - nu*(p + sy))/E          # homogeneous strain of the hole-free state (plane strain, isotropic in-plane)
ux = json.load(open(sys.argv[1])); uz = json.load(open(sys.argv[2]))
ang = np.arange(0, 181, 15)
R, zc, H = 3.0, 60.0, 120.0
x = R*np.sin(np.radians(ang)); z = zc + R*np.cos(np.radians(ang))
dux = np.array(ux) + eh*x                 # remove homogeneous part (u_h = -eh*x, +eh*(H-z))
duz = np.array(uz) - eh*(H - z)
s = (duz[0] + duz[-1])/2                  # rigid vertical shift (pin at top), from crown/invert symmetry
duz -= s
nx, nz = np.sin(np.radians(ang)), np.cos(np.radians(ang))
ur = -(dux*nx + duz*nz)                   # inward radial displacement
for a, u in zip(ang, ur): print(f"{a:4d} deg  u_r,in = {u*1000:7.2f} mm")
print(f"shift s = {s*1000:.2f} mm, eh = {eh:.6e}")
# average over the circumference (trapezoid over 0..180)
avg = np.trapz(ur, ang)/180
print(f"mean = {avg*1000:.2f} mm, crown/invert = {(ur[0]+ur[-1])/2*1000:.2f}, springline = {ur[6]*1000:.2f}")
