"""Post-process Tellus3D nodal results along the z=0 symmetry line (y=0.05) of the fine model."""
import numpy as np, json
# (r, ux [m], sig_zz = hoop [kPa]) at distinct FE nodes, from get_results
d = np.array([
[0.999762,0.007590992,139.98],[1.036834,0.007397218,120.27],[1.073906,0.007160471,105.85],[1.110978,0.006944293,103.21],
[1.148050,0.006743678,97.711],[1.192754,0.006519476,91.506],[1.237458,0.006312542,85.762],[1.282162,0.006121064,80.913],
[1.326866,0.005943462,76.261],[1.370150,0.005783467,72.401],[1.413433,0.005634124,68.712],[1.456717,0.005494508,65.497],
[1.5,0.005363749,62.427],[1.541678,0.005245541,59.823],[1.583355,0.005134260,57.321],[1.625033,0.005029393,55.096],
[1.666711,0.004930440,52.959],[1.706604,0.004840878,51.127],[1.746498,0.004755994,49.356],[1.786391,0.004675487,47.758],
[1.826284,0.004599057,46.214],[1.864223,0.004529923,44.878],[1.902161,0.004464038,43.585],[1.940099,0.004401211,42.405],
[1.978037,0.004341264,41.254],[2.013858,0.004287161,40.257]])
r, u, s = d[:,0], d[:,1]*1000, d[:,2]
m = (r > 1.1) & (r < 1.75)
out = {}
for deg in (2, 3, 4):
    out[f'poly{deg}'] = (float(np.polyval(np.polyfit(r[m], u[m], deg), 1.0)), float(np.polyval(np.polyfit(r[m], s[m], deg), 1.0)))
# fit with the general axisymmetric elastic solution u = A r + B / r (no load magnitudes or exact answer used)
M = np.vstack([r[m], 1/r[m]]).T
A, B = np.linalg.lstsq(M, u[m], rcond=None)[0]
E, nu = 20000., 0.3
C = E/((1+nu)*(1-2*nu))
u1 = A + B; dudr = A - B
sig_t = C*((1-nu)*u1 + nu*dudr)/1000  # u in mm -> strain
sig_r = C*((1-nu)*dudr + nu*u1)/1000
out['Ar+B/r'] = (float(u1), float(sig_t), float(sig_r))
# hoop stress fit sig = a + b/r^2
Ms = np.vstack([np.ones(m.sum()), 1/r[m]**2]).T
a, b = np.linalg.lstsq(Ms, s[m], rcond=None)[0]
out['sig a+b/r2'] = float(a+b)
out['surface node'] = (float(u[0]), float(s[0]))
print(json.dumps(out, indent=1))
