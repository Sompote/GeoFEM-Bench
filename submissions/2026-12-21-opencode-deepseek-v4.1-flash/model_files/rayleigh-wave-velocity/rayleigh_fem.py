#!/usr/bin/env python3
"""Explicit plane-strain FEM for Rayleigh wave on an elastic half-space.

Problem: homogeneous linear elastic half-space, Vs=200 m/s, nu=0.25,
rho=2.0 t/m3 = 2000 kg/m3.  Vertical Ricker wavelet (f0=10 Hz) point/line
load at the free surface.  Measure vertical surface displacement at
x = 20 m and x = 40 m and estimate the Rayleigh wave velocity from the
peak arrival-time difference.

Model: 2D plane strain, Q1 (bilinear) rectangular elements, row-sum lumped
mass, central-difference explicit time integration, Lysmer-Kuhlemeyer
viscous absorbing boundaries on bottom and vertical sides, free surface.
"""

import json
import os
import sys
import time
import numpy as np
import scipy.sparse as sp

# ----------------------------------------------------------------------
# Material / geometry parameters (SI units)
# ----------------------------------------------------------------------
VS = 200.0          # m/s
NU = 0.25
RHO = 2000.0        # kg/m3 (2.0 t/m3)
F0 = float(os.environ.get("F0", "10.0"))  # Hz, central frequency of Ricker wavelet

G = RHO * VS**2
E = 2.0 * G * (1.0 + NU)
LAM = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU))
# plane-strain elasticity matrix D (3x3) for vector [exx, eyy, gxy] = [ux,x, uy,y, ux,y+uy,x]
C11 = LAM + 2.0 * G
D = np.array([[C11, LAM, 0.0],
              [LAM, C11, 0.0],
              [0.0, 0.0, G]], dtype=float)
VP = np.sqrt(C11 / RHO)
print(f"G={G/1e6:.3f} MPa, E={E/1e6:.3f} MPa, lambda={LAM/1e6:.3f} MPa, Vp={VP:.3f} m/s")

# Default mesh / time parameters
H = float(os.environ.get("H", "1.0"))
XMIN = float(os.environ.get("XMIN", "-80.0"))
XMAX = float(os.environ.get("XMAX", "120.0"))
DEPTH = float(os.environ.get("DEPTH", "80.0"))
TMAX = float(os.environ.get("TMAX", "0.55"))
DT_FACTOR = float(os.environ.get("DT_FACTOR", "0.40"))
DT = DT_FACTOR * H / VP
T0 = 0.15           # source Ricker centre time (s)
AMP = 1.0e6         # N/m line load amplitude (arbitrary, linear problem)


def build_mesh(h, xmin, xmax, depth):
    nx = int(round((xmax - xmin) / h)) + 1
    ny = int(round(depth / h)) + 1
    x = xmin + h * np.arange(nx)
    y = -h * np.arange(ny)          # surface y=0, depth downward negative
    X, Y = np.meshgrid(x, y)
    coords = np.column_stack([X.ravel(), Y.ravel()])
    return x, y, coords, nx, ny


def q1_stiffness(h):
    """8x8 element stiffness for a rectangular Q1 plane-strain element.

    DOF order: [ux1, uy1, ux2, uy2, ux3, uy3, ux4, uy4] with local nodes
    (x0,y0),(x1,y0),(x1,y1),(x0,y1), CCW in (x, depth-up) coordinates.
    """
    # 2x2 Gauss quadrature on reference square [-1,1]^2
    gp = [-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)]
    Ke = np.zeros((8, 8))
    # node coordinates in local order: bottom-left, bottom-right, top-right, top-left
    # physical element is h x h (coords scaled by h/2)
    Jdet = (h / 2.0) ** 2
    for xi in gp:
        for eta in gp:
            dN_dxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
            dN_deta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
            # dN/dx = dN/dxi * 2/h ; dN/dy = dN/deta * 2/h
            dNdx = dN_dxi * (2.0 / h)
            dNdy = dN_deta * (2.0 / h)
            B = np.zeros((3, 8))
            for a in range(4):
                B[0, 2 * a] = dNdx[a]
                B[1, 2 * a + 1] = dNdy[a]
                B[2, 2 * a] = dNdy[a]
                B[2, 2 * a + 1] = dNdx[a]
            Ke += (B.T @ D @ B) * Jdet
    return Ke


def assemble_stiffness(h, nx, ny):
    """Assemble global sparse stiffness matrix (CSR) for uniform grid."""
    nnode = nx * ny
    ndof = 2 * nnode
    Ke = q1_stiffness(h)
    # element connectivity vectorized
    ix = np.arange(nx - 1)
    iy = np.arange(ny - 1)
    IX, IY = np.meshgrid(ix, iy)
    n1 = IY * nx + IX
    n2 = IY * nx + (IX + 1)
    n3 = (IY + 1) * nx + (IX + 1)
    n4 = (IY + 1) * nx + IX
    # local Q1 order must be bottom-left, bottom-right, top-right, top-left
    # (physical y increases upward; iy increases downward, so n4/n3 are lower)
    nodes = np.stack([n4.ravel(), n3.ravel(), n2.ravel(), n1.ravel()], axis=1)  # (ne,4)
    # local dof indices 8 per element
    edofs = np.empty((nodes.shape[0], 8), dtype=np.int64)
    edofs[:, 0::2] = 2 * nodes
    edofs[:, 1::2] = 2 * nodes + 1
    # expand to 64 entries per element
    rows = np.repeat(edofs, 8, axis=1).ravel()
    cols = np.tile(edofs, (1, 8)).ravel()
    vals = np.tile(Ke.ravel(), nodes.shape[0])
    K = sp.coo_matrix((vals, (rows, cols)), shape=(ndof, ndof)).tocsr()
    return K


def build_lumped_mass(h, nx, ny):
    """Row-sum lumped mass for uniform Q1 grid (diagonal vector of length ndof)."""
    nnode = nx * ny
    # each element contributes rho*h^2/4 to each of its 4 nodes (row sum)
    mass_node = np.zeros(nnode)
    # interior / boundary / corner multiplicities naturally via element sum
    ix = np.arange(nx - 1)
    iy = np.arange(ny - 1)
    IX, IY = np.meshgrid(ix, iy)
    n1 = (IY * nx + IX).ravel()
    n2 = (IY * nx + IX + 1).ravel()
    n3 = ((IY + 1) * nx + IX + 1).ravel()
    n4 = ((IY + 1) * nx + IX).ravel()
    m_e = RHO * h * h / 4.0
    for arr in (n1, n2, n3, n4):
        np.add.at(mass_node, arr, m_e)
    m_dof = np.empty(2 * nnode)
    m_dof[0::2] = mass_node
    m_dof[1::2] = mass_node
    return m_dof


def build_absorbing_damping(h, nx, ny):
    """Lysmer-Kuhlemeyer dashpot diagonal vector for bottom and side boundaries.

    Bottom (horizontal, normal y): c_normal = rho*Vp for uy; c_tang = rho*Vs for ux.
    Sides (vertical, normal x): c_normal = rho*Vp for ux; c_tang = rho*Vs for uy.
    Free surface y=0 has no dashpots.
    """
    nnode = nx * ny
    c_node_x = np.zeros(nnode)
    c_node_y = np.zeros(nnode)

    def add_segment(n_a, n_b, nxflag, nyflag):
        # tributary length h/2 to each end
        for n in (n_a, n_b):
            if nxflag:
                c_node_x[n] += RHO * VP * h / 2.0
                c_node_y[n] += RHO * VS * h / 2.0
            else:
                c_node_y[n] += RHO * VP * h / 2.0
                c_node_x[n] += RHO * VS * h / 2.0

    # bottom row iy = ny-1
    for ix in range(nx - 1):
        n_a = (ny - 1) * nx + ix
        n_b = n_a + 1
        add_segment(n_a, n_b, nxflag=False, nyflag=True)
    # left side ix=0 and right side ix=nx-1, exclude top? include all vertical
    # boundary segments from iy=0 to ny-2; top corner also gets dashpot on side
    for iy in range(ny - 1):
        # left
        n_a = iy * nx
        n_b = (iy + 1) * nx
        add_segment(n_a, n_b, nxflag=True, nyflag=False)
        # right
        n_a = iy * nx + (nx - 1)
        n_b = (iy + 1) * nx + (nx - 1)
        add_segment(n_a, n_b, nxflag=True, nyflag=False)
    # Note: top-left/top-right corner nodes receive side dashpot; that's fine
    c_dof = np.empty(2 * nnode)
    c_dof[0::2] = c_node_x
    c_dof[1::2] = c_node_y
    return c_dof


def ricker(t, t0, f0):
    tau = t - t0
    a = (np.pi * f0 * tau) ** 2
    return (1.0 - 2.0 * a) * np.exp(-a)


def run_simulation(h, xmin, xmax, depth, tmax, dt, stations):
    t_start = time.time()
    x, y, coords, nx, ny = build_mesh(h, xmin, xmax, depth)
    nnode = nx * ny
    ndof = 2 * nnode
    print(f"Mesh: nx={nx}, ny={ny}, elements={(nx-1)*(ny-1)}, nodes={nnode}, dofs={ndof}, h={h}, dt={dt:.6g}, steps={int(round(tmax/dt))}")

    K = assemble_stiffness(h, nx, ny)
    m = build_lumped_mass(h, nx, ny)
    c = build_absorbing_damping(h, nx, ny)
    inv_m = 1.0 / m
    # source node at x=0, y=0 (surface)
    ix0 = int(round((0.0 - xmin) / h))
    assert abs(x[ix0]) < 1e-9
    src_node = ix0  # iy=0 -> node index ix0
    src_dof = 2 * src_node + 1   # vertical (uy)

    # station nodes at surface (iy=0): record both horizontal and vertical
    station_dofs = []
    for xs in stations:
        ixs = int(round((xs - xmin) / h))
        assert abs(x[ixs] - xs) < 1e-8, (x[ixs], xs)
        station_dofs.append((2 * ixs, 2 * ixs + 1))  # (ux, uy) DOFs

    nsteps = int(round(tmax / dt))
    # storage of signals only (plus a few diagnostics)
    rec_x = {xs: np.zeros(nsteps + 1) for xs in stations}
    rec_y = {xs: np.zeros(nsteps + 1) for xs in stations}
    # acceleration term per step: a = inv_m*(F - K u - C v)
    # u_{n+1} = 2u_n - u_{n-1} + dt^2 * inv_m*(F_n - K u_n) - dt*inv_m*c*(u_n-u_{n-1})
    u_prev = np.zeros(ndof)
    u = np.zeros(ndof)
    # initial acceleration? zero initial conditions; use u_prev=u=0 and start force at t=0 (tiny)
    # Record at t=0
    for xs, (dx, dy) in zip(stations, station_dofs):
        rec_x[xs][0] = u[dx]
        rec_y[xs][0] = u[dy]

    # Precompute K u operations; use float64 arrays
    f = np.zeros(ndof)
    dt2 = dt * dt
    inv_m_dt2 = inv_m * dt2
    inv_m_dt = inv_m * dt

    # force at t=0 is essentially zero; n=0 compute u1
    for n in range(nsteps):
        t_n = n * dt
        # F_n: source Ricker evaluated at t_n
        f[:] = 0.0
        f[src_dof] = AMP * ricker(t_n, T0, F0)
        v_explicit = (u - u_prev) / dt
        # internal + damping force
        rhs = f - K.dot(u) - c * v_explicit
        u_next = 2.0 * u - u_prev + inv_m_dt2 * rhs
        u_prev, u = u, u_next
        t_next = (n + 1) * dt
        for xs, (dx, dy) in zip(stations, station_dofs):
            rec_x[xs][n + 1] = u[dx]
            rec_y[xs][n + 1] = u[dy]
        if not np.all(np.isfinite(u)):
            print("Unstable at step", n)
            break
        if n % max(1, nsteps // 10) == 0:
            print(f"  step {n}/{nsteps}, t={t_next:.4f}s, umax={np.max(np.abs(u)):.3e}")
    elapsed = time.time() - t_start
    print(f"Simulation done in {elapsed:.1f} s")
    t = np.arange(nsteps + 1) * dt
    return t, rec_x, rec_y, elapsed


if __name__ == "__main__":
    stations = [10.0, 20.0, 30.0, 40.0, 60.0, 80.0]
    t, rec_x, rec_y, elapsed = run_simulation(H, XMIN, XMAX, DEPTH, TMAX, DT, stations)
    outdir = os.path.dirname(os.path.abspath(__file__))
    save = {"t": t, "H": H, "XMIN": XMIN, "XMAX": XMAX, "DEPTH": DEPTH,
            "DT": DT, "T0": T0, "AMP": AMP,
            "VS": VS, "NU": NU, "RHO": RHO, "F0": F0}
    for xs in stations:
        save[f"ux_{xs:g}"] = rec_x[xs]
        save[f"uy_{xs:g}"] = rec_y[xs]
    fname = os.path.join(outdir, f"seismograms_f{F0:g}_h{H:g}.npz")
    np.savez(fname, **save)
    print("saved", fname)
    for xs in stations:
        sig = rec_y[xs]
        idx = np.argmax(np.abs(sig))
        print(f"station {xs}: uy abs-max at t={t[idx]:.4f} s, amp={sig[idx]:.4e}")
