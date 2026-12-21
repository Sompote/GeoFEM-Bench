#!/usr/bin/env python3
"""Run mesh and outer-boundary convergence study with fe_axisymmetric."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from fe_axisymmetric import solve_fe

rows = []
# outer-boundary study (same inner discretisation: dr0=0.01, q=1.02)
for outer in [45.0, 90.0, 180.0, 450.0, 900.0]:
    res = solve_fe(nel=None, outer=outer, nsteps=80, dr0=0.01, q=1.02)
    rows.append(dict(study='outer', outer=outer, nel=res['nel'],
                     plastic_radius=res['plastic_radius'],
                     plastic_radius_sr=res['plastic_radius_sr'],
                     wall_convergence_mm=res['wall_convergence_m'] * 1000.0))
    print(f"outer {outer:6.1f} nel {res['nel']:4d}  R_sr={res['plastic_radius_sr']:.5f} m  "
          f"u={res['wall_convergence_m']*1000:.4f} mm  ({res['elapsed']:.1f}s)")

# mesh-refinement study at outer=450 m
for dr0, q in [(0.04, 1.06), (0.02, 1.03), (0.01, 1.02), (0.005, 1.015)]:
    res = solve_fe(nel=None, outer=450.0, nsteps=80, dr0=dr0, q=q)
    rows.append(dict(study='mesh', outer=450.0, nel=res['nel'],
                     dr0=dr0, q=q,
                     plastic_radius=res['plastic_radius'],
                     plastic_radius_sr=res['plastic_radius_sr'],
                     wall_convergence_mm=res['wall_convergence_m'] * 1000.0))
    print(f"mesh dr0={dr0:5.3f} q={q:4.2f} nel {res['nel']:4d}  R_sr={res['plastic_radius_sr']:.5f} m  "
          f"u={res['wall_convergence_m']*1000:.4f} mm  ({res['elapsed']:.1f}s)")

# load-step convergence at outer=180 m, medium mesh
for nsteps in [20, 40, 80, 160]:
    res = solve_fe(nel=None, outer=180.0, nsteps=nsteps, dr0=0.02, q=1.03)
    rows.append(dict(study='steps', outer=180.0, nel=res['nel'], nsteps=nsteps,
                     plastic_radius=res['plastic_radius'],
                     plastic_radius_sr=res['plastic_radius_sr'],
                     wall_convergence_mm=res['wall_convergence_m'] * 1000.0))
    print(f"steps {nsteps:3d}  R_sr={res['plastic_radius_sr']:.5f} m  "
          f"u={res['wall_convergence_m']*1000:.4f} mm  ({res['elapsed']:.1f}s)")

out = os.path.join(os.path.dirname(__file__), 'convergence.json')
with open(out, 'w') as f:
    json.dump(rows, f, indent=2)
print('wrote', out)
