#!/usr/bin/env python3
"""
Axisymmetric finite-element analysis of a thick-walled cylinder
(plane strain, small strain, elastic-perfectly plastic Tresca material)
under internal pressure with traction-free outer surface.

1-D radial isoparametric quadratic ring elements, 3-point Gauss integration.
Displacement control at the inner radius; reaction gives internal pressure.
"""
import json
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve

# ----------------------------- material -----------------------------------
E = 15000.0     # kPa
NU = 0.49
CU = 50.0       # kPa, undrained shear strength (Tresca)
A, B = 1.0, 2.0 # inner and outer radii (m)

lam = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU))
G = E / (2.0 * (1.0 + NU))
Ce = lam * np.ones((3, 3)) + 2.0 * G * np.eye(3)  # order r, theta, z
n_yield = np.array([-1.0, 0.0, 1.0])               # f = n.s - 2cu
Cep3 = Ce - G * np.outer(n_yield, n_yield)
Cep2 = Cep3[np.ix_([0, 1], [0, 1])]               # eps_z = 0 enforced

# 3-point Gauss on [-1,1]
XI = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)])
WI = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])


def shape(xi):
    N = np.array([0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)])
    dN = np.array([xi - 0.5, -2.0 * xi, xi + 0.5])
    return N, dN


def make_mesh(ne, power=2.0):
    """Quadratic radial mesh, graded towards inner radius with r=a+(b-a)*s^power."""
    s = np.linspace(0.0, 1.0, ne + 1)
    re = A + (B - A) * s ** power
    # node connectivity: boundaries 0,2,... and midside nodes
    nodes = []
    elems = []
    for e in range(ne):
        r1, r3 = re[e], re[e + 1]
        r2 = 0.5 * (r1 + r3)
        i1 = len(nodes); nodes.extend([r1, r2, r3])
        elems.append([i1, i1 + 1, i1 + 2])
    # merge shared boundary nodes
    # rebuild cleanly: boundaries and midsides indexed separately
    nodes = list(re)
    elems = []
    for e in range(ne):
        mid = len(nodes)
        nodes.append(0.5 * (re[e] + re[e + 1]))
        elems.append([e, mid, e + 1])
    return np.array(nodes, dtype=float), elems


def elem_kinematics(rnodes):
    """Return list of (B 2x3, r, weight) at Gauss points and element geometry."""
    out = []
    r1, r2, r3 = rnodes
    J = 0.5 * (r3 - r1)
    for xi, wi in zip(XI, WI):
        N, dN = shape(xi)
        r = np.dot(N, rnodes)
        dr = dN / J            # dN/dr
        B = np.vstack([dr, N / r])   # [eps_r; eps_theta] = B u_el
        out.append((B, r, wi * J, N))
    return out


def elastic_analysis(ne=80, power=2.0):
    """Solve elastic cylinder at unit inner displacement and return pressure and stress max."""
    nodes, elems = make_mesh(ne, power)
    nn = len(nodes)
    K = np.zeros((nn, nn))
    gp_info = []
    for el in elems:
        rn = nodes[el]
        k_e = np.zeros((3, 3))
        gps = elem_kinematics(rn)
        for B, r, w, N in gps:
            k_e += B.T @ Ce[:2, :2] @ B * (2.0 * np.pi * r * w)
            gp_info.append((el, B, r, w, N))
        idx = np.array(el)
        K[np.ix_(idx, idx)] += k_e
    # unit inner displacement, outer free
    f = np.zeros(nn)
    u = np.zeros(nn)
    u[0] = 1.0
    free = np.arange(1, nn)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], -K[np.ix_(free, [0])][:, 0] * u[0])
    # stresses at GPs
    max_tresca = 0.0
    max_at_inner = None
    for el in elems:
        rn = nodes[el]
        ue = u[el]
        for B, r, w, N in elem_kinematics(rn):
            eps = B @ ue
            s = Ce @ np.array([eps[0], eps[1], 0.0])
            tr = s[1] - s[0]
            if tr > max_tresca:
                max_tresca = tr
    # reaction at inner node: f_int = K u
    fint = K @ u
    p_unit = fint[0] / (2.0 * np.pi * A)
    return nodes, elems, u, p_unit, max_tresca


def nonlinear_analysis(ne=80, power=2.0, u_targets=None, verbose=False):
    nodes, elems = make_mesh(ne, power)
    nn = len(nodes)
    # Gauss point bookkeeping
    gp_data = []  # list of dicts: el, B, r, w, N, gpsi?
    elem_gp_indices = []
    for el in elems:
        rn = nodes[el]
        idxs = []
        for B, r, w, N in elem_kinematics(rn):
            idxs.append(len(gp_data))
            gp_data.append(dict(el=el, B=B, r=r, w=w, N=N))
        elem_gp_indices.append(idxs)
    ngp = len(gp_data)
    sig_old = np.zeros((ngp, 3))  # r, theta, z

    u_old = np.zeros(nn)
    results = []  # (u_inner, p, max plastic fraction, yielded count)

    for step, U in enumerate(u_targets):
        u = u_old.copy()
        u[0] = U
        # Newton iterations
        converged = False
        for it in range(40):
            K = lil_matrix((nn, nn))
            fint = np.zeros(nn)
            sig_new = np.zeros((ngp, 3))
            yielded = 0
            maxf = 0.0
            for gidx, gd in enumerate(gp_data):
                el = gd['el']
                ue = u[el]
                ue_old = u_old[el]
                de = gd['B'] @ (ue - ue_old)
                dvec = np.array([de[0], de[1], 0.0])
                trial = sig_old[gidx] + Ce @ dvec
                f = trial[1] - trial[0] - 2.0 * CU
                if f > 0.0:
                    snew = trial.copy()
                    snew[0] += 0.5 * f
                    snew[1] -= 0.5 * f
                    C = Cep2
                    yielded += 1
                else:
                    snew = trial
                    C = Ce[:2, :2]
                maxf = max(maxf, f)
                sig_new[gidx] = snew
                B = gd['B'][:, :]
                weight = 2.0 * np.pi * gd['r'] * gd['w']
                fe = B.T @ np.array([snew[0], snew[1]]) * weight
                ke = B.T @ C @ B * weight
                idx = np.array(el)
                fint[idx] += fe
                K[np.ix_(idx, idx)] += ke
            free = np.arange(1, nn)
            r = fint[free]
            # convergence: residual relative to inner reaction scale
            scale = max(abs(fint[0]), 1.0)
            rnorm = np.linalg.norm(r) / scale
            if rnorm < 1e-10 and it > 0:
                converged = True
                break
            if rnorm < 1e-12:
                converged = True
                break
            Kff = K.toarray()[np.ix_(free, free)]
            try:
                du = np.linalg.solve(Kff, -r)
            except np.linalg.LinAlgError:
                du, *_ = np.linalg.lstsq(Kff, -r, rcond=None)
            u[free] += du
            if np.max(np.abs(du)) < 1e-14:
                converged = rnorm < 1e-7
                # still check residual next? break
                break
        if not converged:
            if verbose:
                print(f"step {step}, U={U:.5f}: not fully converged relres={rnorm:.3e}")
        # accept state
        u_old = u.copy()
        sig_old = sig_new.copy()
        p = fint[0] / (2.0 * np.pi * A)
        results.append(dict(U=float(U), p=float(p), yielded=int(yielded),
                            ngp=int(ngp), maxf=float(maxf)))
        if verbose and (step % max(1, len(u_targets)//10) == 0 or step == len(u_targets)-1):
            print(f"step {step:4d} U={U:.5f} p={p:.4f} yielded={yielded}/{ngp}")
    return dict(nodes=nodes, elems=elems, results=results, u=u_old, sig=sig_old,
                gp_data=gp_data)


if __name__ == "__main__":
    # elastic verification
    nodes, elems, u, p_unit, max_tr = elastic_analysis(80, 2.0)
    print("Elastic unit-U check:")
    print("  p/U =", p_unit, " max(theta-r)/U =", max_tr)
    print("  first yield p from elastic FE =", 2.0 * CU / max_tr * p_unit)
    # analytic Lame check: at p=1, u(a)*? print inner displacement per unit p
    print("  u(a) per unit p =", 1.0 / p_unit)
    # analytic: plane strain u(a) = p*a/(2G) * [ (1-2nu)? ] let's derive check later

    # load stepping
    # Estimate first yield U ~ 37.5/p_unit? at p 37.5, U ~ 37.5/p_unit
    Ufy = 37.5 / p_unit
    print("estimated U first yield", Ufy)
    # geometric progression of U steps, more steps early, extend to large U
    # build sequence: 0 to ~0.15 m with 200 steps dense around yield
    Us = np.concatenate([
        np.linspace(0.0, 0.05, 21)[1:],
        np.linspace(0.05, 0.2, 31)[1:]
    ])
    res = nonlinear_analysis(80, 2.0, u_targets=Us, verbose=True)
    print("last p =", res['results'][-1])
    # print p every 10 steps
    for rr in res['results'][::10]:
        print(rr)
