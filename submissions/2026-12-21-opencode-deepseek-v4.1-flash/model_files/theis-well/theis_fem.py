#!/usr/bin/env python3
"""
Transient axisymmetric radial finite-element model of a fully penetrating
pumping well in an infinite confined aquifer (Theis problem).

Reduction: because the aquifer is homogeneous, the well fully penetrates the
full thickness and the top/bottom are impermeable, head depends only on r.
Multiplying the axisymmetric flow equation by r and integrating over the
thickness gives the 1-D radial weak form

    int Ss r (ds/dt) v dr + int K r (ds/dr)(dv/dr) dr = Q/(2*pi*b) v(rw)

with s = drawdown (m), s(r,0)=0, s(R,t)=0, and a line/ring flux source at
r = rw representing the pumping well.  The equation is discretised with
scikit-fem P1 line elements and a theta time integrator.
"""
import argparse
import json
import time
import numpy as np
from scipy.sparse.linalg import spsolve
from scipy.special import exp1
from skfem import MeshLine, Basis, ElementLineP1, BilinearForm, asm

# Problem parameters from the statement
Q = 0.005       # pumping rate, m^3/s
b = 10.0        # aquifer thickness, m
K = 1.0e-4      # hydraulic conductivity (permeability), m/s
Ss = 1.0e-5     # specific storage, 1/m
T = K * b
S = Ss * b
D = K / Ss


def make_radial_mesh(rw, rwell, R, n):
    """Log-spaced elements from rw to R with an exact node at r = rwell."""
    f = np.log(rwell / rw) / np.log(R / rw)
    n1 = max(1, int(round(n * f)))
    n2 = max(1, n - n1)
    r1 = np.geomspace(rw, rwell, n1 + 1)
    r2 = np.geomspace(rwell, R, n2 + 1)
    return np.concatenate([r1[:-1], r2])


def make_time_grid(t_end, t_targets, n_per_decade=None, ratio=None, n=None):
    """Build time nodes from 0 to t_end hitting all t_targets exactly.

    If ratio is given, use geometric growth within each segment between
    targets, starting from ratio * first step?  Simpler: use a power grid
    or geometric grid per segment.
    """
    targets = sorted(set([float(t) for t in t_targets if 0 < t < t_end] + [float(t_end)]))
    if n is not None:
        # power-law grid over total interval has very small first steps;
        # allocate n intervals proportional to log(r) increments
        pass
    if ratio is not None:
        # geometric steps within each segment, starting at dt0
        dt0 = ratio ** (-1)
        # find n per segment so sum of geometric sequence reaches length
        times = [0.0]
        for seg_end in targets:
            seg_start = times[-1]
            length = seg_end - seg_start
            # sum dt0*(1 + r + ... + r^(m-1)) = length
            # solve for m (may need scaling dt0 if length too small)
            dt = min(dt0, length / 10.0)
            # geometric sequence dt, dt*r, ... summing to length
            m = int(np.ceil(np.log(1.0 + length * (ratio - 1.0) / dt) / np.log(ratio)))
            dts = dt * ratio ** np.arange(m)
            dts = dts * (length / dts.sum())
            seg_times = seg_start + np.concatenate([[0.0], np.cumsum(dts)])
            seg_times[-1] = seg_end
            times.extend(seg_times[1:].tolist())
        return np.array(times)
    else:
        raise ValueError("specify ratio or n")


def make_time_grid_power(t_end, t_targets, n):
    """Power-grid time nodes with n steps, including targets by segment."""
    targets = sorted(set([float(t) for t in t_targets if 0 < t < t_end] + [float(t_end)]))
    # Blend: geometric in each segment proportional to log length
    # Use ratio chosen to give about n total steps
    ratio = (t_end / 0.05) ** (1.0 / max(n - 1, 1))
    return make_time_grid(t_end, targets, ratio=ratio)


def solve(rw=0.1, R=50000.0, n_elem=2000, theta=0.5, ratio=1.01,
          t_out=(3600.0, 86400.0), t_end=86400.0, return_profile=False):
    nodes = make_radial_mesh(rw, 20.0, R, n_elem)
    mesh = MeshLine(nodes)
    basis = Basis(mesh, ElementLineP1())
    # Make sure r=20 is node
    i20 = int(np.argmin(np.abs(nodes - 20.0)))
    assert abs(nodes[i20] - 20.0) < 1e-9

    @BilinearForm
    def mass_form(u, v, w):
        return Ss * w.x[0] * u * v

    @BilinearForm
    def stiff_form(u, v, w):
        return K * w.x[0] * u.grad[0] * v.grad[0]

    M = asm(mass_form, basis)
    A = asm(stiff_form, basis)
    N = nodes.size
    # source vector: Q/(2*pi*b) at inner well node (node 0)
    f = np.zeros(N)
    f[0] = Q / (2.0 * np.pi * b)

    # Dirichlet at outer boundary: last node
    free = np.arange(N - 1)

    times = make_time_grid(t_end, [t_out[0]], ratio=ratio)
    # include t_out[1]=t_end already; make sure both targets represented
    # (generalize)
    if sorted(t_out) != [3600.0, 86400.0] or t_end != 86400.0:
        times = make_time_grid(t_end, list(t_out), ratio=ratio)

    u = np.zeros(N, dtype=float)
    results = {}
    snaps = {}
    t_start = time.time()
    for k in range(len(times) - 1):
        dt = times[k + 1] - times[k]
        lhs = (M / dt + theta * A)[free][:, free]
        rhs_mat = (M / dt - (1.0 - theta) * A)
        rhs = rhs_mat[free][:, free] @ u[free] + f[free]
        # note: u_R=0 so contributions from Dirichlet column vanish
        u_new = np.zeros(N)
        u_new[free] = spsolve(lhs.tocsc(), rhs)
        u = u_new
        for target in t_out:
            if abs(times[k + 1] - target) <= 1e-9 * max(1.0, target):
                results[target] = float(u[i20])
                if return_profile:
                    snaps[target] = u.copy()
    elapsed = time.time() - t_start
    out = {
        "drawdown": {str(k): v for k, v in results.items()},
        "n_elem": n_elem,
        "n_steps": len(times) - 1,
        "theta": theta,
        "ratio": ratio,
        "rw": rw,
        "R": R,
        "elapsed_s": elapsed,
        "nodes": nodes if return_profile else None,
        "profiles": snaps if return_profile else None,
    }
    return out


def theis(r, t):
    u = r * r * Ss / (4.0 * K * t)
    return Q / (4.0 * np.pi * T) * exp1(u)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, default=2000)
    p.add_argument("--ratio", type=float, default=1.01)
    p.add_argument("--theta", type=float, default=0.5)
    p.add_argument("--rw", type=float, default=0.1)
    p.add_argument("--R", type=float, default=50000.0)
    args = p.parse_args()
    res = solve(rw=args.rw, R=args.R, n_elem=args.n, theta=args.theta,
                ratio=args.ratio, return_profile=True)
    print(json.dumps({k: v for k, v in res.items()
                      if k not in ("nodes", "profiles")}, indent=2))
    for label, t in [("1h", 3600.0), ("1d", 86400.0)]:
        s_fem = res["drawdown"][str(t)]
        print(label, "FEM", s_fem, "Theis", theis(20.0, t),
              "diff", s_fem - theis(20.0, t))
