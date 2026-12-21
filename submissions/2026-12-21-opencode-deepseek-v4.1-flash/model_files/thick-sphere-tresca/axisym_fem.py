"""Axisymmetric small-strain elastic-perfectly-plastic FE model of a
thick-walled spherical shell under internal pressure.

Meridional domain: quarter annulus 1 <= rho <= 2, 0 <= phi <= pi/2,
coordinates r = rho*cos(phi), z = rho*sin(phi).
Symmetry: z=0 (u_z=0), axis r=0 (u_r=0).
Loading: uniform radial displacement u = delta*e_rho prescribed on rho=1
(displacement control); pressure recovered from the nodal reaction.
Constitutive: isotropic linear elasticity + von Mises (J2) perfect plasticity
with yield stress sigma_y = 2*cu (undrained shear strength convention).
"""
import json
import time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

# ---------------------------------------------------------------- parameters
E = 15000.0          # kPa
nu = 0.49
cu = 50.0            # kPa
sig_y = 2.0 * cu     # kPa  (Tresca/von Mises: sigma_1 - sigma_3 = 2 cu)
G = E / (2.0 * (1.0 + nu))
lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
Kbulk = E / (3.0 * (1.0 - 2.0 * nu))

# axisymmetric elastic matrix, strain = [err, ezz, ett, grz]
D_el = E / ((1.0 + nu) * (1.0 - 2.0 * nu)) * np.array([
    [1.0 - nu, nu, nu, 0.0],
    [nu, 1.0 - nu, nu, 0.0],
    [nu, nu, 1.0 - nu, 0.0],
    [0.0, 0.0, 0.0, 0.5 * (1.0 - 2.0 * nu)],
])


def make_mesh(nrho, nphi):
    nr, np_ = nrho + 1, nphi + 1
    rho = np.linspace(1.0, 2.0, nr)
    phi = np.linspace(0.0, np.pi / 2.0, np_)
    RR, PP = np.meshgrid(rho, phi, indexing='ij')  # [i, j]
    R = RR * np.cos(PP)
    Z = RR * np.sin(PP)
    nodes = np.column_stack([R.ravel(), Z.ravel()])
    rho_nodes = RR.ravel()
    phi_nodes = PP.ravel()

    def nid(i, j):
        return i * np_ + j

    elems = []
    for i in range(nrho):
        for j in range(nphi):
            elems.append([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)])
    elems = np.array(elems, dtype=int)

    # node sets
    inner = np.array([nid(0, j) for j in range(np_)])
    outer = np.array([nid(nrho, j) for j in range(np_)])
    sym_z = np.array([nid(i, 0) for i in range(nr)])       # z=0 -> u_z=0
    sym_axis = np.array([nid(i, nphi) for i in range(nr)])  # r=0 -> u_r=0
    return nodes, elems, inner, outer, sym_z, sym_axis, phi_nodes


# 2x2 Gauss rule on [-1,1]^2
GP = np.array([-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)])
GW = np.array([1.0, 1.0])


def gauss_data(nodes, elems):
    """Precompute B matrices and weights at all element Gauss points.

    Returns B (M,4,8), weights (M,), and element dof map (ne,8).
    DOF ordering per node: [u_r, u_z].
    """
    ne = len(elems)
    B_list = np.empty((ne, 4, 4, 8))   # ne, gp, comp, dof
    w_list = np.empty((ne, 4))
    for e, conn in enumerate(elems):
        xe = nodes[conn, 0]
        ze = nodes[conn, 1]
        gp = 0
        for xi in GP:
            for eta in GP:
                N = 0.25 * np.array([
                    (1 - xi) * (1 - eta),
                    (1 + xi) * (1 - eta),
                    (1 + xi) * (1 + eta),
                    (1 - xi) * (1 + eta),
                ])
                dN_dxi = 0.25 * np.array([
                    -(1 - eta), (1 - eta), (1 + eta), -(1 + eta)
                ])
                dN_deta = 0.25 * np.array([
                    -(1 - xi), -(1 + xi), (1 + xi), (1 - xi)
                ])
                J = np.array([
                    [np.dot(dN_dxi, xe), np.dot(dN_dxi, ze)],
                    [np.dot(dN_deta, xe), np.dot(dN_deta, ze)],
                ])
                detJ = np.linalg.det(J)
                invJ = np.linalg.inv(J)
                dN_dx = invJ[0, 0] * dN_dxi + invJ[0, 1] * dN_deta
                dN_dy = invJ[1, 0] * dN_dxi + invJ[1, 1] * dN_deta
                r_gp = np.dot(N, xe)
                N_over_r = N / r_gp
                Be = np.zeros((4, 8))
                for i in range(4):
                    Be[0, 2 * i] = dN_dx[i]
                    Be[1, 2 * i + 1] = dN_dy[i]
                    Be[2, 2 * i] = N_over_r[i]
                    Be[3, 2 * i] = dN_dy[i]
                    Be[3, 2 * i + 1] = dN_dx[i]
                B_list[e, gp] = Be
                w_list[e, gp] = 2.0 * np.pi * r_gp * detJ  # from 2 gauss weights=1
                gp += 1
    # element dof indices
    edof = np.zeros((ne, 8), dtype=int)
    for k in range(4):
        edof[:, 2 * k] = 2 * elems[:, k]
        edof[:, 2 * k + 1] = 2 * elems[:, k] + 1
    B = B_list.reshape(ne * 4, 4, 8)
    w = w_list.ravel()
    return B, w, edof


def return_map(eps, epsp_old, compute_tangent=True):
    """Vectorised J2 perfect-plasticity radial return.

    eps, epsp_old: (M,4) engineering strain [err, ezz, ett, grz].
    Returns sig (M,4), epsp_new (M,4), C (M,4,4).
    """
    M = eps.shape[0]
    eps_el = eps - epsp_old
    sig_tr = eps_el @ D_el.T
    p_mean = (sig_tr[:, 0] + sig_tr[:, 1] + sig_tr[:, 2]) / 3.0
    s = sig_tr.copy()
    s[:, 0] -= p_mean
    s[:, 1] -= p_mean
    s[:, 2] -= p_mean
    # tensor norm s:s with engineering shear component (2 * s_rz^2)
    s_norm2 = s[:, 0]**2 + s[:, 1]**2 + s[:, 2]**2 + 2.0 * s[:, 3]**2
    q = np.sqrt(1.5 * s_norm2)

    plastic = q > sig_y
    sig = sig_tr.copy()
    epsp_new = epsp_old.copy()
    C = np.broadcast_to(D_el, (M, 4, 4)).copy()

    if np.any(plastic):
        idx = np.where(plastic)[0]
        qp = q[idx]
        dlam = (qp - sig_y) / (3.0 * G)
        # flow direction in engineering strain space: n = (3/2) M s / q
        n = np.empty((len(idx), 4))
        n[:, 0] = 1.5 * s[idx, 0] / qp
        n[:, 1] = 1.5 * s[idx, 1] / qp
        n[:, 2] = 1.5 * s[idx, 2] / qp
        n[:, 3] = 3.0 * s[idx, 3] / qp
        epsp_new[idx] += dlam[:, None] * n
        factor = sig_y / qp
        sig[idx, 0] = p_mean[idx] + factor * s[idx, 0]
        sig[idx, 1] = p_mean[idx] + factor * s[idx, 1]
        sig[idx, 2] = p_mean[idx] + factor * s[idx, 2]
        sig[idx, 3] = factor * s[idx, 3]
        if compute_tangent:
            # exact algorithmic tangent for radial return with perfect plasticity:
            # C = D_vol + g*D_dev - (g/q) s (n^T D),  g = sig_y/q
            g = sig_y / qp
            # deviatoric projector in Voigt engineering space
            P = np.eye(4)
            P[:3, :3] -= 1.0 / 3.0
            D_vol = np.zeros((4, 4))
            D_vol[:3, :3] = (Kbulk * np.ones((3, 3)))
            D_dev = D_el - D_vol          # = P D (isotropic)
            s_p = s[idx]
            nD = n @ D_el.T               # (np,4)
            C[idx] = (D_vol[None, :, :]
                      + g[:, None, None] * D_dev[None, :, :]
                      - (g / qp)[:, None, None]
                      * (s_p[:, :, None] * nD[:, None, :]))
    return sig, epsp_new, C


def assemble(nodes, edof, B, w, epsp_old, u, ndof, compute_tangent=True):
    """Compute strain at Gauss points, stress, tangent, internal force and K."""
    ue = u[edof]                       # (ne,8)
    ne = edof.shape[0]
    ue_rep = np.repeat(ue, 4, axis=0)   # matches B gp ordering
    eps = np.einsum('mij,mj->mi', B, ue_rep)
    sig, epsp_new, C = return_map(eps, epsp_old, compute_tangent)
    # internal force per element: f_e[a] = sum_gp w * B[gp,a,b]? B comp x dof
    # f_i = sum_m w_m * B_m[:, i] . sig_m
    f_gp = np.einsum('mij,mi->mj', B, sig) * w[:, None]  # (M,8)
    f_e = f_gp.reshape(ne, 4, 8).sum(axis=1)             # (ne,8)
    f_int = np.zeros(ndof)
    np.add.at(f_int, edof.ravel(), f_e.ravel())
    if not compute_tangent:
        return f_int, epsp_new, sig, eps, None
    K_gp = np.einsum('m,mai,mab,mbj->mij', w, B, C, B)   # (M,8,8)
    K_e = K_gp.reshape(ne, 4, 8, 8).sum(axis=1)          # (ne,8,8)
    rows = np.repeat(edof, 8, axis=1).ravel()
    cols = np.tile(edof, (1, 8)).ravel()
    vals = K_e.ravel()
    K = coo_matrix((vals, (rows, cols)), shape=(ndof, ndof)).tocsr()
    return f_int, epsp_new, sig, eps, K


def constrained_dofs(nodes, inner, sym_z, sym_axis, phi_nodes):
    fixed = []
    # symmetry
    for n in sym_z:
        fixed.append(2 * n + 1)   # u_z = 0
    for n in sym_axis:
        fixed.append(2 * n)       # u_r = 0
    # inner boundary displacement (both components prescribed)
    for n in inner:
        fixed.append(2 * n)
        fixed.append(2 * n + 1)
    return np.array(sorted(set(fixed)), dtype=int)


def solve_pressure_control_elastic_test(nrho=8, nphi=8, p=1.0):
    """Validate axisymmetric mesh against exact elastic solution with
    pressure traction on inner boundary (for testing only)."""
    nodes, elems, inner, outer, sym_z, sym_axis, phi_nodes = make_mesh(nrho, nphi)
    ndof = 2 * len(nodes)
    B, w, edof = gauss_data(nodes, elems)
    ne = len(elems)
    epsp0 = np.zeros((ne * 4, 4))
    u = np.zeros(ndof)
    f_int, _, sig, eps, K = assemble(nodes, edof, B, w, epsp0, u, ndof)
    # pressure traction on inner boundary: f = int p * (phi shape) * n_out? 
    # outward normal of solid at inner boundary points to center (-e_rho);
    # traction applied by pressure = -p*n_solid = p*e_rho.
    # Use 1D quadratic? simplest nodal lumping not accurate; instead prescribe
    # displacement control test separately.
    return


def run_elastic_disp(nrho=8, nphi=8, delta=0.01):
    nodes, elems, inner, outer, sym_z, sym_axis, phi_nodes = make_mesh(nrho, nphi)
    ndof = 2 * len(nodes)
    B, w, edof = gauss_data(nodes, elems)
    ne = len(elems)
    epsp0 = np.zeros((ne * 4, 4))
    u = np.zeros(ndof)
    fixed = constrained_dofs(nodes, inner, sym_z, sym_axis, phi_nodes)
    free = np.setdiff1d(np.arange(ndof), fixed)
    # prescribed displacement on inner boundary
    e_rho = np.column_stack([np.cos(phi_nodes), np.sin(phi_nodes)])
    for n in inner:
        u[2 * n] = delta * e_rho[n, 0]
        u[2 * n + 1] = delta * e_rho[n, 1]
    for _ in range(10):
        f_int, epsp_new, sig, eps, K = assemble(nodes, edof, B, w, epsp0, u, ndof)
        res = f_int[free]
        if np.linalg.norm(res) < 1e-10:
            break
        du = spsolve(K[free][:, free].tocsc(), -res)
        u[free] += du
    # pressure from reaction
    react = 0.0
    for n in inner:
        react += f_int[2 * n] * e_rho[n, 0] + f_int[2 * n + 1] * e_rho[n, 1]
    p = react / (2.0 * np.pi)  # half-sphere inner area 2*pi*a^2
    # exact solution
    b = 2.0
    a = 1.0
    # sigma_r = C1 - 4G B/r^3, sigma_r(b)=0; u(a)=delta
    C1 = 4.0 * G * 1.0 / (b**3) * (1.0)  # placeholder solve below
    # A = 4G B/(b^3*(3lam+2G)); u(a)=A a + B/a^2 = delta
    denom = a * 4.0 * G / (b**3 * (3.0 * lam + 2.0 * G)) + 1.0 / a**2
    Bc = delta / denom
    Ac = 4.0 * G * Bc / (b**3 * (3.0 * lam + 2.0 * G))
    p_exact = -((3.0 * lam + 2.0 * G) * Ac - 4.0 * G * Bc / a**3)
    return p, p_exact, np.linalg.norm(f_int[free])


if __name__ == '__main__':
    t0 = time.time()
    p, p_ex, res = run_elastic_disp(8, 8, 0.01)
    print(f"elastic test: p_fe={p:.8f} kPa, p_exact={p_ex:.8f} kPa, "
          f"rel_err={abs(p-p_ex)/p_ex:.2e}, res={res:.2e}, t={time.time()-t0:.2f}s")


def run_elastoplastic(nrho=16, nphi=8, delta_max=0.05, nsteps=25,
                      tol=1e-8, maxiter=30, verbose=True):
    """Incremental displacement-controlled elastoplastic analysis."""
    nodes, elems, inner, outer, sym_z, sym_axis, phi_nodes = make_mesh(nrho, nphi)
    ndof = 2 * len(nodes)
    B, w, edof = gauss_data(nodes, elems)
    ne = len(elems)
    epsp = np.zeros((ne * 4, 4))
    u = np.zeros(ndof)
    fixed = constrained_dofs(nodes, inner, sym_z, sym_axis, phi_nodes)
    free = np.setdiff1d(np.arange(ndof), fixed)
    e_rho = np.column_stack([np.cos(phi_nodes), np.sin(phi_nodes)])

    # initialise symmetry zero; inner displacement set per step
    hist = {'delta': [], 'p': [], 'iters': [], 'res': [], 'psteps': []}
    # store per-step plastic fraction etc.
    deltas = np.linspace(0.0, delta_max, nsteps + 1)[1:]
    delta_prev = 0.0
    for step, delta in enumerate(deltas):
        # set prescribed values
        for n in inner:
            u[2 * n] = delta * e_rho[n, 0]
            u[2 * n + 1] = delta * e_rho[n, 1]
        for n in sym_z:
            u[2 * n + 1] = 0.0
        for n in sym_axis:
            u[2 * n] = 0.0

        conv = False
        for it in range(maxiter):
            f_int, epsp_new, sig, eps, K = assemble(nodes, edof, B, w, epsp, u, ndof)
            res = f_int[free]
            rnorm = np.linalg.norm(res)
            # reference reaction magnitude
            rref = max(1.0, abs(np.sum(f_int[2 * inner] * e_rho[inner, 0]
                                       + f_int[2 * inner + 1] * e_rho[inner, 1])))
            if verbose and (it < 3 or it == maxiter - 1):
                pass
            if rnorm < tol * rref:
                conv = True
                break
            try:
                du = spsolve(K[free][:, free].tocsc(), -res)
            except Exception as e:
                if verbose:
                    print(f'step {step} delta={delta:.4g} solve failed: {e}')
                break
            u[free] += du
        if not conv:
            if verbose:
                print(f'step {step} delta={delta:.4g} NOT converged, it={it}, '
                      f'res={rnorm:.3e}, rref={rref:.3e}')
            # continue anyway? mark
        epsp = epsp_new
        react = np.sum(f_int[2 * inner] * e_rho[inner, 0]
                       + f_int[2 * inner + 1] * e_rho[inner, 1])
        p = react / (2.0 * np.pi)
        # plastic fraction
        sig_dev = sig.copy()
        pm = sig_dev[:, :3].mean(axis=1)
        sig_dev[:, :3] -= pm[:, None]
        q = np.sqrt(1.5 * (sig_dev[:, 0]**2 + sig_dev[:, 1]**2
                           + sig_dev[:, 2]**2 + 2.0 * sig_dev[:, 3]**2))
        frac_pl = np.mean(q > sig_y * 0.999)
        hist['delta'].append(delta)
        hist['p'].append(p)
        hist['iters'].append(it + 1)
        hist['res'].append(rnorm)
        hist['psteps'].append(np.mean(np.max(np.abs(epsp), axis=1) > 0))
        if verbose:
            print(f'step {step+1:3d} delta={delta:.5f} p={p:9.4f} kPa '
                  f'it={it+1:2d} res={rnorm:.2e} qmax={q.max():7.2f} '
                  f'frac_q_yield={frac_pl:.3f}')
    out = {'hist': hist, 'u': u, 'sig': sig, 'eps': eps, 'epsp': epsp,
           'nodes': nodes, 'elems': elems, 'B': B, 'w': w, 'edof': edof,
           'inner': inner, 'e_rho': e_rho, 'phi_nodes': phi_nodes}
    return out


def gauss_coords(nodes, elems):
    """Return (M,2) coordinates [r,z] of Gauss points in the same order as B."""
    ne = len(elems)
    out = np.empty((ne * 4, 2))
    for e, conn in enumerate(elems):
        xe = nodes[conn, 0]
        ze = nodes[conn, 1]
        gp = 0
        for xi in GP:
            for eta in GP:
                N = 0.25 * np.array([
                    (1 - xi) * (1 - eta),
                    (1 + xi) * (1 - eta),
                    (1 + xi) * (1 + eta),
                    (1 - xi) * (1 + eta),
                ])
                out[e * 4 + gp, 0] = np.dot(N, xe)
                out[e * 4 + gp, 1] = np.dot(N, ze)
                gp += 1
    return out
