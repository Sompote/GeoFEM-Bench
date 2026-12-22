#!/usr/bin/env python3
"""
Large-strain axisymmetric (plane-strain) finite-element analysis of undrained
cylindrical cavity expansion in elastic-perfectly plastic Tresca clay.

The model is a 1-D radial total-Lagrangian finite-element discretization of an
infinite cylinder (unit height), using quadratic displacement elements (P2) in
the reference radial coordinate X = R/a0.  Constitutive response is written in
terms of logarithmic (Hencky) strains, which is exact for the coaxial,
monotonic, plane-strain deformation of this problem.  Both a nearly
incompressible elastic law (nu = 0.49, as permitted by the problem statement)
and an exact-incompressible reference quadrature (nu = 0.5, undrained limit)
are computed.
"""
import json
import time
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import spence
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------
# Problem parameters (SI-ish: lengths in m, stresses in kPa)
# ----------------------------------------------------------------------------
A0 = 0.05              # initial cavity radius (m)
CU = 50.0              # Tresca undrained shear strength (kPa)
G = 5000.0             # shear modulus (kPa)
NU = 0.49              # Poisson's ratio (nearly incompressible option)
SIG0 = 200.0           # initial isotropic total stress (kPa, compression +)

# Lamé / bulk constants
E = 2.0 * G * (1.0 + NU)
K = E / (3.0 * (1.0 - 2.0 * NU))
C1 = K + G / 3.0       # coefficient in plane-strain (eps_z=0) stress update
X_YIELD = CU / G       # shear strain at yield, gamma_y = cu/G


# ----------------------------------------------------------------------------
# Exact high-accuracy solution for the incompressible (nu=0.5) model
# ----------------------------------------------------------------------------
def p_incompressible(A, cu=CU, G=G, sig0=SIG0):
    """Cavity pressure (kPa) for dimensionless cavity radius A = a/a0.

    Uses exact incompressibility kinematics r^2 = R^2 + a^2 - a0^2 and the
    monotonic log-strain elastic-perfectly plastic Tresca relation
    sigma_theta - sigma_r = min(2 G gamma, 2 cu), gamma = 2 ln(r/R).
    Pressure is sigma0 + integral_a^inf q(r)/r dr.
    """
    if A <= 1.0:
        return sig0
    C = A * A - 1.0            # dimensionless (divided by a0^2)
    x = cu / G                 # = cu/G
    t = C / (A * A)            # C / a_current^2 = 1 - 1/A^2
    t_y = 1.0 - np.exp(-x)     # C/r_p^2 at elastic-plastic boundary
    if t <= t_y:               # entirely elastic
        # Li_2(t) = spence(1-t)
        return sig0 + G * spence(1.0 - t)
    # Plastic zone a <= r <= r_p, elastic zone r >= r_p
    rp_over_a2 = (np.exp(x) / (np.exp(x) - 1.0)) * (1.0 - 1.0 / (A * A))
    p_pl = 2.0 * cu * 0.5 * np.log(rp_over_a2)   # = 2 cu ln(rp/a)
    p_el = G * spence(np.exp(-x))                 # G Li_2(1-e^-x)
    return sig0 + p_pl + p_el


def p_limit_incompressible(cu=CU, G=G, sig0=SIG0):
    x = cu / G
    # r_p/a -> exp(x/2)/sqrt(exp(x)-1)
    return (sig0
            + 2.0 * cu * (0.5 * x - 0.5 * np.log(np.exp(x) - 1.0))
            + G * spence(np.exp(-x)))


# ----------------------------------------------------------------------------
# P2 radial total-Lagrangian FE model (nearly incompressible nu=0.49)
# ----------------------------------------------------------------------------
def build_mesh(n_elem, X_out):
    """Geometrically graded mesh in X = R/a0 from 1 to X_out.

    Element boundaries are equally spaced in ln(X); P2 nodes at ends and
    midpoints.  Returns array of node coordinates X_nodes (2*n_elem+1) and
    element boundary array X_edges (n_elem+1).
    """
    X_edges = np.exp(np.linspace(0.0, np.log(X_out), n_elem + 1))
    X_edges[0] = 1.0
    X_edges[-1] = X_out
    X_nodes = np.empty(2 * n_elem + 1)
    X_nodes[0::2] = X_edges
    X_nodes[1::2] = 0.5 * (X_edges[:-1] + X_edges[1:])
    return X_nodes, X_edges


def shape_data(n_elem, X_edges, ng=4):
    """Precompute shape functions, derivatives, weights at Gauss points."""
    xi, w = np.polynomial.legendre.leggauss(ng)
    N = np.empty((ng, 3))
    dN_dxi = np.empty((ng, 3))
    N[:, 0] = 0.5 * xi * (xi - 1.0)
    N[:, 1] = 1.0 - xi * xi
    N[:, 2] = 0.5 * xi * (xi + 1.0)
    dN_dxi[:, 0] = xi - 0.5
    dN_dxi[:, 1] = -2.0 * xi
    dN_dxi[:, 2] = xi + 0.5
    data = []
    for e in range(n_elem):
        Xl = X_edges[e]
        Xr = X_edges[e + 1]
        dX = Xr - Xl
        Xm = 0.5 * (Xl + Xr)
        Xg = Xm + 0.5 * dX * xi
        dN_dX = dN_dxi * (2.0 / dX)
        weight = w * (0.5 * dX)
        data.append((Xg, N, dN_dX, weight))
    return data


def assemble(x, n_elem, X_nodes, shape, return_tangent=True):
    """Assemble residual vector (and tangent) for FE model.

    x : nodal dimensionless current radii r/a0 (length 2*n_elem+1).
    Residual includes unit-test virtual work scaled by 2*pi*a0^2; cavity
    pressure reaction is computed from residual at the inner node.
    """
    n_nodes = 2 * n_elem + 1
    res = np.zeros(n_nodes)
    if return_tangent:
        J_blocks = []  # local 3x3 matrices and row/col indices
    for e in range(n_elem):
        idx = np.array([2 * e, 2 * e + 1, 2 * e + 2])
        xe = x[idx]
        Xg, N, dN, weight = shape[e]
        xg = N @ xe                  # (ng,)
        xpg = dN @ xe                # dx/dX
        Xg = np.asarray(Xg)
        eps_r = np.log(xpg)
        eps_t = np.log(xg / Xg)
        eps_v = eps_r + eps_t
        gamma = eps_t - eps_r
        q = np.minimum(2.0 * G * gamma, 2.0 * CU)
        sigma_m = -SIG0 + K * eps_v
        sigma_r = sigma_m + (G / 3.0) * eps_v - 0.5 * q
        sigma_t = sigma_m + (G / 3.0) * eps_v + 0.5 * q
        Jdef = xpg * xg / Xg
        # residual local
        local = np.zeros(3)
        for g in range(len(Xg)):
            f = sigma_r[g] * dN[g, :] / xpg[g] + sigma_t[g] * N[g, :] / xg[g]
            integrand = Jdef[g] * Xg[g] * f
            local += weight[g] * integrand
        res[idx] += local
        if return_tangent:
            Kloc = np.zeros((3, 3))
            for g in range(len(Xg)):
                c = N[g, :]
                d = dN[g, :]
                xv = xg[g]
                xpv = xpg[g]
                Xv = Xg[g]
                sr = sigma_r[g]
                st = sigma_t[g]
                Jg = Jdef[g]
                elastic = (2.0 * G * gamma[g]) < (2.0 * CU)
                A_s = 2.0 * G if elastic else 0.0
                f = sr * d / xpv + st * c / xv
                # derivative vectors wrt local x_j
                S = d / xpv + c / xv          # = d eps_v / d x_j
                T = c / xv - d / xpv          # = d gamma / d x_j
                dsigma_r = C1 * S - 0.5 * A_s * T
                dsigma_t = C1 * S + 0.5 * A_s * T
                # d f_i / d x_j
                # outer products: dsigma_r_i? careful indices:
                # i test index, j variable index
                df = np.outer(d / xpv, dsigma_r) \
                     + np.outer(c / xv, dsigma_t) \
                     - sr * np.outer(d, d) / (xpv * xpv) \
                     - st * np.outer(c, c) / (xv * xv)
                # plus J derivative term: outer(f, S)
                dI = Xv * Jg * (df + np.outer(f, S))
                Kloc += weight[g] * dI
            J_blocks.append((idx, Kloc))
    # outer far-field traction: total radial stress = -SIG0 (tension positive)
    # residual += +SIG0 * x_out
    res[-1] += SIG0 * x[-1]
    if not return_tangent:
        return res
    # assemble sparse tangent
    rows = []
    cols = []
    vals = []
    for idx, Kloc in J_blocks:
        for a in range(3):
            for b in range(3):
                rows.append(idx[a]); cols.append(idx[b]); vals.append(Kloc[a, b])
    rows.append(n_nodes - 1); cols.append(n_nodes - 1); vals.append(SIG0)
    J = csr_matrix((vals, (rows, cols)), shape=(n_nodes, n_nodes))
    return res, J


def solve_fe(n_elem=400, X_out=20000.0, targets=None, verbose=True):
    """Continuation in dimensionless cavity radius A = a/a0."""
    if targets is None:
        targets = [1.0, 1.002, 1.004, 1.006, 1.01, 1.02, 1.05, 1.1,
                   1.2, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
    X_nodes, X_edges = build_mesh(n_elem, X_out)
    shape = shape_data(n_elem, X_edges, ng=4)
    n_nodes = len(X_nodes)
    # initial undeformed state x = X
    x = X_nodes.copy()
    results = []
    for A in targets:
        if A <= 1.0:
            results.append((1.0, SIG0))
            continue
        # predictor from incompressible kinematics relative to previous x
        C_new = A * A - 1.0
        # map from previous approximate C_old (use previous inner radius)
        A_old = x[0]
        C_old = A_old * A_old - 1.0
        x_pred = np.sqrt(np.maximum(X_nodes**2 + C_new, 1e-12))
        # for compressible model, account for small volumetric strain by
        # scaling difference from previous solution (exact kinematics is close)
        x_old_exact = np.sqrt(np.maximum(X_nodes**2 + C_old, 1e-12))
        x = x + (x_pred - x_old_exact)
        # ensure monotonic and positive
        x = np.maximum(x, 1e-8 * X_nodes)
        # Newton iterations
        converged = False
        res_raw0 = 0.0
        for it in range(50):
            res, J = assemble(x, n_elem, X_nodes, shape, True)
            # store raw reaction at inner before imposing Dirichlet
            p_react = res[0] / A
            res_raw0 = res[0]
            # Dirichlet BC row 0: x0 = A
            res[0] = x[0] - A
            J = J.tolil()
            J[0, :] = 0.0
            J[0, 0] = 1.0
            J = J.tocsr()
            norm_res = np.linalg.norm(res)
            scale = max(1.0, abs(res_raw0))
            if norm_res < 5e-6 * scale:
                converged = True
                break
            dx = spsolve(J, -res)
            # damped line search on residual norm (with BC)
            alpha = 1.0
            accepted = False
            for ls in range(10):
                x_try = x + alpha * dx
                res_try = assemble(x_try, n_elem, X_nodes, shape, False)
                res_try[0] = x_try[0] - A
                nr_try = np.linalg.norm(res_try)
                if (not np.isfinite(nr_try)) or nr_try > (1.0 - 1e-4 * alpha) * norm_res:
                    alpha *= 0.5
                else:
                    x = x_try
                    accepted = True
                    break
            if not accepted:
                x = x + alpha * dx
            if np.linalg.norm(alpha * dx) < 1e-12 * max(1.0, abs(x[0])):
                converged = True
                break
        if not converged:
            # recompute residual check
            res = assemble(x, n_elem, X_nodes, shape, False)
            p_react = res[0] / A
            res[0] = x[0] - A
            if verbose:
                print(f"  WARNING A={A:.4f} not fully converged, |res|={np.linalg.norm(res):.3e}, scale={max(1,abs(res_raw0)):.3e}")
        else:
            if verbose:
                print(f"  A={A:7.4f}  p={p_react:9.4f} kPa  it={it+1}  |res|={norm_res:.2e}")
        results.append((A, p_react))
    return results, x, X_nodes


def main():
    t0 = time.time()
    print("Exact incompressible (nu=0.5) reference:")
    print(f"  p_limit = {p_limit_incompressible():.5f} kPa")
    for A in [1.0, 1.0050125, 1.1, 1.5, 2.0, 3.0, 5.0, 10.0]:
        print(f"  A={A:8.4f}  p={p_incompressible(A):9.4f} kPa")
    print("\nFE run, nu=0.49, n_elem=200, X_out=20000:")
    t1 = time.time()
    res, x, Xn = solve_fe(n_elem=200, X_out=20000.0)
    print(f"  elapsed {time.time()-t1:.1f}s")
    print("Done")
    with open("output/fe_results_test.json", "w") as f:
        json.dump({"results": res}, f, indent=2)


if __name__ == "__main__":
    main()
