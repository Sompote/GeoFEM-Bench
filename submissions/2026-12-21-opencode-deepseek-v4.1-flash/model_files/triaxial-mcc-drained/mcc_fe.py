#!/usr/bin/env python3
"""
Axisymmetric small-strain finite-element simulation of a drained triaxial
compression test on a normally consolidated Modified Cam-Clay sample.

Units: kPa for stress, dimensionless strain, lengths arbitrary (R=1, H=2).

Constitutive model (compression-positive stress and strain):
  yield:  F = q^2 + M^2 p (p - p_c) = 0
  flow:   associated
  elastic: d eps_v^e = kappa* d p / p ; G = 3(1-2 nu)/(2(1+nu)) * p/kappa*
  hardening: d eps_v^p = (lambda* - kappa*) d ln p_c

Return mapping uses exact exponential integration for the volumetric elastic
law and for the volumetric hardening law, implicit backward Euler for plastic
flow and deviatoric elasticity with G evaluated at the new p.
"""
import sys, os, json, time
import numpy as np

# ----------------------------------------------------------------------------
# Material parameters
# ----------------------------------------------------------------------------
LAM = 0.1       # modified compression index lambda*
KAP = 0.02      # modified swelling index kappa*
MCC_M = 1.0     # critical state stress ratio M
NU = 0.2        # Poisson's ratio
P0 = 200.0      # initial isotropic effective stress / preconsolidation (kPa)
CELL = 200.0    # constant cell pressure (kPa)
G_FAC = 3.0 * (1.0 - 2.0 * NU) / (2.0 * (1.0 + NU))  # = 0.75 for nu=0.2


def tensor_to_vec(S):
    return np.array([S[0, 0], S[1, 1], S[2, 2], S[0, 1]])


def vec_to_tensor(v):
    S = np.zeros((3, 3))
    S[0, 0] = v[0]
    S[1, 1] = v[1]
    S[2, 2] = v[2]
    S[0, 1] = S[1, 0] = v[3]
    return S


def strain_vec_to_tensor(dv):
    E = np.zeros((3, 3))
    E[0, 0] = dv[0]
    E[1, 1] = dv[1]
    E[2, 2] = dv[2]
    E[0, 1] = E[1, 0] = 0.5 * dv[3]   # engineering shear -> tensor shear
    return E


def q_of_s(s):
    return np.sqrt(1.5 * np.sum(s * s))


def update_mcc(stress_vec, pc_old, dstrain_vec, return_extra=False):
    """Stress update from old compression-positive state for one strain increment."""
    S_old = vec_to_tensor(stress_vec)
    p_old = (S_old[0, 0] + S_old[1, 1] + S_old[2, 2]) / 3.0
    s_old = S_old - p_old * np.eye(3)

    E = strain_vec_to_tensor(dstrain_vec)
    dev = E - (np.trace(E) / 3.0) * np.eye(3)
    dev_v = np.trace(E)

    # Elastic trial (exact exponential volumetric elasticity, G at trial p)
    p_tr = p_old * np.exp(dev_v / KAP)
    G_tr = G_FAC * p_tr / KAP
    s_tr0 = s_old + 2.0 * G_tr * dev
    q_tr0 = q_of_s(s_tr0)
    F_tr = q_tr0 ** 2 + MCC_M ** 2 * p_tr * (p_tr - pc_old)

    if F_tr <= 0.0:
        S_new = s_tr0 + p_tr * np.eye(3)
        out = (tensor_to_vec(S_new), pc_old)
        if return_extra:
            return out + (0.0, p_tr, q_tr0)
        return out

    m2 = MCC_M ** 2
    lmk = LAM - KAP

    # Location where 2 p(vp) - pc(vp) = 0.
    num = np.log(2.0 * p_old / pc_old) + dev_v / KAP
    den = 1.0 / KAP + 1.0 / lmk
    vp_zero = num / den

    # Evaluate F(vp) along the return path.  vp is the incremental plastic
    # volumetric strain (positive on the compression/right-hand branch,
    # negative on the dilation/left-hand branch of the ellipse).
    def eval_all(vp):
        p = p_old * np.exp((dev_v - vp) / KAP)
        pc = pc_old * np.exp(vp / lmk)
        dd = m2 * (2.0 * p - pc)
        if dd == 0.0:
            return None
        lam = vp / dd
        if lam < -1e-14:  # plastic multiplier must be non-negative
            return None
        G = G_FAC * p / KAP
        s_tr = s_old + 2.0 * G * dev
        q_tr = q_of_s(s_tr)
        D = 1.0 + 6.0 * G * lam
        if D <= 0.0:
            return None
        q = q_tr / D
        f = q * q + m2 * p * (p - pc)
        dp = -p / KAP
        dpc = pc / lmk
        ddd = m2 * (2.0 * dp - dpc)
        dG = G_FAC * dp / KAP
        dlam = (dd - vp * ddd) / (dd * dd)
        ds = 2.0 * dG * dev
        dS = 2.0 * np.sum(s_tr * ds)
        dq_tr = (1.5 * dS) / (2.0 * q_tr) if q_tr > 1e-30 else 0.0
        dD = 6.0 * (dG * lam + G * dlam)
        dq = (dq_tr * D - q_tr * dD) / (D * D)
        df = 2.0 * q * dq + m2 * ((2.0 * p - pc) * dp - p * dpc)
        return f, df, p, pc, lam, q, G, s_tr, D

    denom0 = m2 * (2.0 * p_tr - pc_old)
    if denom0 > 0.0:
        # Right/compression branch: admissible vp < vp_zero; plastic vp>0.
        a = 0.0
        b = vp_zero * (1.0 - 1e-12)
        if b <= a:
            b = max(abs(dev_v), 1e-12)
    elif denom0 < 0.0:
        # Left/dilation branch: admissible vp > vp_zero; plastic vp<0.
        a = vp_zero * (1.0 + 1e-12)
        if vp_zero == 0.0:
            a = -max(abs(dev_v), 1e-12)
        b = 0.0
    else:
        # Exactly at the critical-state apex; nudge onto the side indicated
        # by the trial deviatoric/volumetric loading direction.
        a = 0.0
        b = max(abs(dev_v), 1e-12) * (1.0 if dev_v >= 0.0 else -1.0)
        if dev_v < 0.0:
            a, b = b, 0.0

    ra = eval_all(a)
    rb = eval_all(b)
    # shrink/expand limits if numerical edge produced None
    cnt = 0
    while (ra is None or rb is None or ra[0] * rb[0] > 0.0) and cnt < 80:
        if ra is None:
            a = a + 0.5 * (b - a)
        elif rb is None:
            b = b - 0.5 * (b - a)
        else:
            # move toward the apex where F is negative
            b = b + 0.5 * (vp_zero - b)
        ra = eval_all(a)
        rb = eval_all(b)
        cnt += 1
    if ra is None or rb is None or ra[0] * rb[0] > 0.0:
        # Last-resort tiny trial return (should not be reached in practice)
        S_new = s_tr0 + p_tr * np.eye(3)
        out = (tensor_to_vec(S_new), pc_old)
        if return_extra:
            return out + (0.0, p_tr, q_tr0)
        return out

    fa = ra[0]
    fb = rb[0]
    x = 0.5 * (a + b)
    for it in range(60):
        rr = eval_all(x)
        if rr is None:
            # bisect toward a valid point
            x = 0.5 * (a + b)
            rr = eval_all(x)
            if rr is None:
                break
        f, df, p, pc, lam, q, G, s_tr, D = rr
        if f * fa > 0.0:
            a, fa = x, f
        else:
            b, fb = x, f
        scale = max(abs(a), abs(b), 1e-30)
        if (abs(b - a) <= 1e-14 * scale) or (abs(f) < 1e-12 and abs(b - a) <= 1e-10 * scale):
            break
        if abs(df) > 1e-30:
            xn = x - f / df
        else:
            xn = 0.5 * (a + b)
        if not (a < xn < b):
            xn = 0.5 * (a + b)
        if abs(xn - x) <= 1e-15 * scale:
            x = xn
            break
        x = xn

    rr = eval_all(x)
    if rr is None:
        S_new = s_tr0 + p_tr * np.eye(3)
        out = (tensor_to_vec(S_new), pc_old)
        if return_extra:
            return out + (0.0, p_tr, q_tr0)
        return out
    _, _, p, pc, lam, q_new, G, _, D = rr
    s_new = (s_old + 2.0 * G * dev) / D
    S_new = s_new + p * np.eye(3)
    out = (tensor_to_vec(S_new), pc)
    if return_extra:
        return out + (x, p, q_new, lam)
    return out


def tangent_numeric(stress_vec, pc_old, dstrain_vec, h=1e-7):
    C = np.zeros((4, 4))
    for j in range(4):
        d = np.zeros(4)
        d[j] = h
        sp, _ = update_mcc(stress_vec, pc_old, dstrain_vec + d)
        C[:, j] = (sp - update_mcc(stress_vec, pc_old, dstrain_vec)[0]) / h
    return C


class Mesh:
    def __init__(self, nr, nz, R=1.0, H=2.0):
        self.nr, self.nz, self.R, self.H = nr, nz, R, H
        self.rnodes = np.linspace(0.0, R, nr + 1)
        self.znodes = np.linspace(0.0, H, nz + 1)
        self.nn = (nr + 1) * (nz + 1)
        self.coords = np.zeros((self.nn, 2))
        for j in range(nz + 1):
            for i in range(nr + 1):
                nid = j * (nr + 1) + i
                self.coords[nid] = [self.rnodes[i], self.znodes[j]]
        self.elements = []
        for j in range(nz):
            for i in range(nr):
                n0 = j * (nr + 1) + i
                n1 = j * (nr + 1) + i + 1
                n2 = (j + 1) * (nr + 1) + i + 1
                n3 = (j + 1) * (nr + 1) + i
                self.elements.append([n0, n1, n2, n3])
        self.elements = np.array(self.elements, dtype=int)
        self.nel = len(self.elements)
        gp = 1.0 / np.sqrt(3.0)
        self.gauss = [(xi, eta) for xi in (-gp, gp) for eta in (-gp, gp)]

    def shape(self, xi, eta):
        N = 0.25 * np.array([(1 - xi) * (1 - eta),
                             (1 + xi) * (1 - eta),
                             (1 + xi) * (1 + eta),
                             (1 - xi) * (1 + eta)])
        dN_dxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
        dN_deta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
        return N, dN_dxi, dN_deta

    def B_and_weight(self, el, xi, eta):
        nodes = self.elements[el]
        xy = self.coords[nodes]
        N, dN_dxi, dN_deta = self.shape(xi, eta)
        r = N @ xy[:, 0]
        r_xi = dN_dxi @ xy[:, 0]
        r_eta = dN_deta @ xy[:, 0]
        z_xi = dN_dxi @ xy[:, 1]
        z_eta = dN_deta @ xy[:, 1]
        J = np.array([[r_xi, z_xi], [r_eta, z_eta]])
        detJ = np.linalg.det(J)
        invJ = np.linalg.inv(J)
        dN_dr = invJ[0, 0] * dN_dxi + invJ[0, 1] * dN_deta
        dN_dz = invJ[1, 0] * dN_dxi + invJ[1, 1] * dN_deta
        B = np.zeros((4, 8))
        for a in range(4):
            B[0, 2 * a] = dN_dr[a]
            B[1, 2 * a + 1] = dN_dz[a]
            B[2, 2 * a] = N[a] / r
            B[3, 2 * a] = dN_dz[a]
            B[3, 2 * a + 1] = dN_dr[a]
        w = detJ * r
        return B, w


def build_external_load(mesh, pressure):
    f = np.zeros(2 * mesh.nn)
    R = mesh.R
    dz = mesh.H / mesh.nz
    val = -pressure * R * dz / 2.0
    for j in range(mesh.nz):
        n0 = j * (mesh.nr + 1) + mesh.nr
        n1 = (j + 1) * (mesh.nr + 1) + mesh.nr
        f[2 * n0] += val
        f[2 * n1] += val
    return f


def prescribed_dofs(mesh, axial_disp):
    pres = {}
    for j in range(mesh.nz + 1):
        for i in range(mesh.nr + 1):
            nid = j * (mesh.nr + 1) + i
            if i == 0:
                pres[2 * nid] = 0.0
            if j == 0:
                pres[2 * nid + 1] = 0.0
            if j == mesh.nz:
                pres[2 * nid + 1] = axial_disp
    return pres


def run_fe(nr=1, nz=1, n_steps=100, max_eps_a=0.5, verbose=True):
    mesh = Mesh(nr, nz, R=1.0, H=2.0)
    ndof = 2 * mesh.nn
    nel = mesh.nel
    ngp = len(mesh.gauss)
    ne_gp = nel * ngp

    Bs = np.zeros((ne_gp, 4, 8))
    ws = np.zeros(ne_gp)
    gp_el = np.zeros(ne_gp, dtype=int)
    k = 0
    for el in range(nel):
        for xi, eta in mesh.gauss:
            B, w = mesh.B_and_weight(el, xi, eta)
            Bs[k] = B
            ws[k] = w
            gp_el[k] = el
            k += 1
    gp_dofs = np.zeros((ne_gp, 8), dtype=int)
    for k in range(ne_gp):
        nodes = mesh.elements[gp_el[k]]
        for a in range(4):
            gp_dofs[k, 2 * a] = 2 * nodes[a]
            gp_dofs[k, 2 * a + 1] = 2 * nodes[a] + 1

    stress_state = np.tile(np.array([P0, P0, P0, 0.0]), (ne_gp, 1))
    pc_state = np.full(ne_gp, P0)
    strain_state = np.zeros((ne_gp, 4))

    f_ext = build_external_load(mesh, CELL)
    u_old = np.zeros(ndof)
    hist = []
    t0 = time.time()

    for step in range(1, n_steps + 1):
        eps_a = max_eps_a * step / n_steps
        axial_disp = -eps_a * mesh.H
        pres = prescribed_dofs(mesh, axial_disp)
        free = np.array([d for d in range(ndof) if d not in pres], dtype=int)

        u_trial = u_old.copy()
        for d, val in pres.items():
            u_trial[d] = val

        converged = False
        stress_trial = None
        pc_trial = None
        for it in range(30):
            stress_trial = np.empty((ne_gp, 4))
            pc_trial = np.empty(ne_gp)
            tangents = np.empty((ne_gp, 4, 4))
            f_int = np.zeros(ndof)
            K = np.zeros((ndof, ndof))

            for k in range(ne_gp):
                dofs = gp_dofs[k]
                du = u_trial[dofs] - u_old[dofs]
                dstrain_t = Bs[k] @ du
                dstrain_c = -dstrain_t
                snew, pcnew = update_mcc(stress_state[k], pc_state[k], dstrain_c)
                stress_trial[k] = snew
                pc_trial[k] = pcnew
                Ctan = tangent_numeric(stress_state[k], pc_state[k], dstrain_c)
                tangents[k] = Ctan
                f_int[dofs] += -(Bs[k].T @ snew) * ws[k]
                Kel = (Bs[k].T @ Ctan @ Bs[k]) * ws[k]
                K[np.ix_(dofs, dofs)] += Kel

            R = f_int - f_ext
            Rf = R[free]
            tol = 1e-8 * max(1.0, np.linalg.norm(f_ext))
            if np.linalg.norm(Rf) < tol:
                converged = True
                break
            Kff = K[np.ix_(free, free)]
            try:
                du_f = np.linalg.solve(Kff, -Rf)
            except np.linalg.LinAlgError:
                du_f = np.linalg.lstsq(Kff, -Rf, rcond=None)[0]
            u_trial[free] += du_f
            if np.linalg.norm(du_f) < 1e-13 * max(1.0, np.linalg.norm(u_trial)):
                converged = True
                # recompute residual/states at final u below
                break
        if not converged:
            print(f"Warning: step {step} did not fully converge")

        # recompute final states at converged u
        for k in range(ne_gp):
            dofs = gp_dofs[k]
            du = u_trial[dofs] - u_old[dofs]
            dstrain_c = -(Bs[k] @ du)
            snew, pcnew = update_mcc(stress_state[k], pc_state[k], dstrain_c)
            stress_trial[k] = snew
            pc_trial[k] = pcnew
            strain_state[k] += dstrain_c

        stress_state = stress_trial
        pc_state = pc_trial
        u_old = u_trial

        # volume-weighted averages (all uniform in exact solution)
        wsum = np.sum(ws)
        savg = np.sum(stress_state * ws[:, None], axis=0) / wsum
        eavg = np.sum(strain_state * ws[:, None], axis=0) / wsum
        pcavg = np.sum(pc_state * ws) / wsum
        p_avg = (savg[0] + savg[1] + savg[2]) / 3.0
        sdev = np.array([savg[0] - p_avg, savg[1] - p_avg, savg[2] - p_avg, savg[3]])
        q_avg = np.sqrt(1.5 * (sdev[0] ** 2 + sdev[1] ** 2 + sdev[2] ** 2 + 2.0 * sdev[3] ** 2))
        eps_v = eavg[0] + eavg[1] + eavg[2]
        hist.append(dict(step=step, eps_a=eps_a, eps_v=eps_v, p=p_avg, q=q_avg,
                         pc=pcavg, sr=savg[0], sz=savg[1], sth=savg[2],
                         er=eavg[0], ez=eavg[1], eth=eavg[2]))
        if verbose and (step % max(1, n_steps // 10) == 0 or step == n_steps):
            print(f"step {step:4d} eps_a={eps_a:.4f} eps_v={eps_v:.6f} "
                  f"p={p_avg:8.3f} q={q_avg:8.3f} pc={pcavg:8.3f}", flush=True)

    elapsed = time.time() - t0
    if verbose:
        print(f"FE run nr={nr} nz={nz} steps={n_steps} max_eps_a={max_eps_a} "
              f"done in {elapsed:.2f} s")
    return hist


if __name__ == "__main__":
    # simple CLI
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--nr", type=int, default=1)
    ap.add_argument("--nz", type=int, default=1)
    ap.add_argument("--steps", type=int, default=100)
    ap.add_argument("--eps", type=float, default=0.5)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    hist = run_fe(args.nr, args.nz, args.steps, args.eps)
    if args.out:
        with open(args.out, "w") as f:
            keys = list(hist[0].keys())
            f.write(",".join(keys) + "\n")
            for row in hist:
                f.write(",".join(str(row[k]) for k in keys) + "\n")
