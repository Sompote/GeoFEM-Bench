#!/usr/bin/env python3
"""Axisymmetric spherical-cavity expansion FE model with a mixed
displacement / element-mean-stress formulation (P1-P0 in the radial
meridian) to treat the undrained, (nearly) incompressible response without
volumetric locking.

Finite deformation is represented by Hencky (logarithmic) principal strains
with an additive elastic-plastic split and an exact Tresca return mapping
for the axisymmetric spherical stress state (sigma_theta = sigma_phi).
Equilibrium is enforced in the current configuration.  The element mean
stress (total, tension-positive) is an independent field; for
`incompressible=True` it acts as a Lagrange multiplier enforcing
int_e tr(eps) dV = 0 (undrained incompressible formulation).  For finite K
the weak volumetric relation int_e [tr(eps) - (m+p0)/K] dV = 0 is used.
"""

import argparse
import json
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def gauss_legendre_01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


class MixedModel:
    def __init__(self, a0=0.05, b0=10.0, ne=200, ngp=3,
                 p0=200.0, su=50.0, G=5000.0, nu=0.49,
                 incompressible=True, nsteps=100,
                 a_final_ratio=10.0):
        self.a0 = a0
        self.b0 = b0
        self.ne = ne
        self.ngp = ngp
        self.p0 = p0
        self.su = su
        self.G = G
        self.nu = nu
        self.incompressible = incompressible
        if incompressible:
            self.Kbulk = np.inf
            self.lam = np.inf
        else:
            self.Kbulk = 2.0 * G * (1.0 + nu) / (3.0 * (1.0 - 2.0 * nu))
            self.lam = self.Kbulk - 2.0 * G / 3.0
        self.nsteps = nsteps
        self.a_final_ratio = a_final_ratio

        # geometrically graded reference mesh
        ratio = (b0 / a0) ** (1.0 / ne)
        self.R = a0 * ratio ** np.arange(ne + 1)
        self.R1 = self.R[:-1]
        self.R2 = self.R[1:]
        self.H = self.R2 - self.R1
        self.xi, self.w = gauss_legendre_01(ngp)
        self.N1 = 1.0 - self.xi
        self.N2 = self.xi
        self.Rgp = self.N1[None, :] * self.R1[:, None] + \
            self.N2[None, :] * self.R2[:, None]

        # committed plastic log strains (trace-free: epsp_t = -epsp_r/2)
        self.epsp_r = np.zeros((ne, ngp))
        self.epsp_t = np.zeros((ne, ngp))
        self.m_e = -p0 * np.ones(ne)
        self.sig_r = np.zeros((ne, ngp))
        self.sig_t = np.zeros((ne, ngp))
        self.s_r = np.zeros((ne, ngp))
        self.s_t = np.zeros((ne, ngp))
        self.eps_r = np.zeros((ne, ngp))
        self.eps_t = np.zeros((ne, ngp))
        self.yielding = np.zeros((ne, ngp), dtype=bool)

    def constitutive_dev(self, r_nodes):
        """Deviatoric Tresca constitutive update at all Gauss points."""
        r1 = r_nodes[:-1]
        r2 = r_nodes[1:]
        h = r2 - r1
        if np.any(h <= 0):
            raise RuntimeError("Element inversion: non-positive current length")
        rgp = self.N1[None, :] * r1[:, None] + self.N2[None, :] * r2[:, None]
        Fr = h / self.H
        Ftheta = rgp / self.Rgp
        eps_r = np.log(Fr)[:, None] * np.ones((1, self.ngp))
        eps_t = np.log(Ftheta)
        self.eps_r = eps_r
        self.eps_t = eps_t

        # trial stress difference D = sigma_theta - sigma_r
        # D_trial = 2G(eps_theta - eps_r) + 3G*epsp_r_committed
        G = self.G
        D_tr = 2.0 * G * (eps_t - eps_r) + 3.0 * G * self.epsp_r
        ftrial = D_tr - 2.0 * self.su
        yielding = ftrial > 0.0
        dlam = np.maximum(ftrial, 0.0) / (6.0 * G)
        epsp_r_new = self.epsp_r - 2.0 * dlam
        epsp_t_new = self.epsp_t + dlam
        D = np.where(yielding, 2.0 * self.su, D_tr)
        # trace-zero deviatoric stresses from D
        s_r = -2.0 * D / 3.0
        s_t = D / 3.0

        # derivatives of s wrt [eps_r, eps_theta]
        # elastic: s_r = -(4G/3)(eps_t-eps_r) = (4G/3)(eps_r-eps_t)
        #          s_t = (2G/3)(eps_t-eps_r)
        C11 = np.where(yielding, 0.0, 4.0 * G / 3.0)
        C12 = np.where(yielding, 0.0, -4.0 * G / 3.0)
        C21 = np.where(yielding, 0.0, -2.0 * G / 3.0)
        C22 = np.where(yielding, 0.0, 2.0 * G / 3.0)
        D11 = C11
        D12 = C12
        D22 = 2.0 * C22  # symmetric since C12 == 2*C21

        return dict(s_r=s_r, s_t=s_t,
                    eps_r=eps_r, eps_t=eps_t,
                    epsp_r=epsp_r_new, epsp_t=epsp_t_new,
                    D11=D11, D12=D12, D22=D22,
                    yielding=yielding, h=h, r1=r1, r2=r2, rgp=rgp)

    def assemble(self, r_nodes, m_e, state=None):
        """Assemble full internal force, coupled residual components and
        Jacobian blocks. Returns F_int (ne+1), C (ne), and sparse K pieces
        as dense elemental contributions inside global dense/sparse arrays."""
        if state is None:
            state = self.constitutive_dev(r_nodes)
        s_r = state["s_r"]
        s_t = state["s_t"]
        D11 = state["D11"]
        D12 = state["D12"]
        D22 = state["D22"]
        h = state["h"]
        r1 = state["r1"]
        r2 = state["r2"]
        rgp = state["rgp"]
        ne = self.ne
        ngp = self.ngp
        w = self.w[None, :]
        N1 = self.N1[None, :]
        N2 = self.N2[None, :]

        dV = 4.0 * np.pi * (rgp * rgp) * h[:, None] * w
        invh = (1.0 / h)[:, None]
        Br1 = -invh * np.ones((1, ngp))
        Br2 = invh * np.ones((1, ngp))
        Bt1 = N1 / rgp
        Bt2 = N2 / rgp

        # deviatoric internal forces per element
        F1s = np.sum((s_r * Br1 + 2.0 * s_t * Bt1) * dV, axis=1)
        F2s = np.sum((s_r * Br2 + 2.0 * s_t * Bt2) * dV, axis=1)

        # Q_{e,i} = dC_e/dr_i = int (B_ri + 2 B_theta_i) dV
        Q1 = np.sum((Br1 + 2.0 * Bt1) * dV, axis=1)
        Q2 = np.sum((Br2 + 2.0 * Bt2) * dV, axis=1)

        # deviatoric material tangent per element
        Ks11 = np.sum((Br1 * (D11 * Br1 + D12 * Bt1) +
                       Bt1 * (D12 * Br1 + D22 * Bt1)) * dV, axis=1)
        Ks12 = np.sum((Br1 * (D11 * Br2 + D12 * Bt2) +
                       Bt1 * (D12 * Br2 + D22 * Bt2)) * dV, axis=1)
        Ks21 = np.sum((Br2 * (D11 * Br1 + D12 * Bt1) +
                       Bt2 * (D12 * Br1 + D22 * Bt1)) * dV, axis=1)
        Ks22 = np.sum((Br2 * (D11 * Br2 + D12 * Bt2) +
                       Bt2 * (D12 * Br2 + D22 * Bt2)) * dV, axis=1)

        # deviatoric geometric tangent
        c1, c2 = -1.0, 1.0
        Kgs11 = np.sum(4.0 * np.pi * w * (
            2 * c1 * s_r * rgp * N1 +
            2 * s_t * N1 * N1 * h[:, None] +
            2 * s_t * N1 * rgp * c1), axis=1)
        Kgs12 = np.sum(4.0 * np.pi * w * (
            2 * c1 * s_r * rgp * N2 +
            2 * s_t * N1 * N2 * h[:, None] +
            2 * s_t * N1 * rgp * c2), axis=1)
        Kgs21 = np.sum(4.0 * np.pi * w * (
            2 * c2 * s_r * rgp * N1 +
            2 * s_t * N2 * N1 * h[:, None] +
            2 * s_t * N2 * rgp * c1), axis=1)
        Kgs22 = np.sum(4.0 * np.pi * w * (
            2 * c2 * s_r * rgp * N2 +
            2 * s_t * N2 * N2 * h[:, None] +
            2 * s_t * N2 * rgp * c2), axis=1)

        # Hessian of Q (geometric term multiplying m_e):
        # dQ_i/dr_j = 4*pi*int[2 c_i r N_j + 2 N_i h N_j + 2 N_i r c_j] dxi
        Km11 = np.sum(4.0 * np.pi * w * (
            2 * c1 * rgp * N1 +
            2 * N1 * N1 * h[:, None] +
            2 * N1 * rgp * c1), axis=1)
        Km12 = np.sum(4.0 * np.pi * w * (
            2 * c1 * rgp * N2 +
            2 * N1 * N2 * h[:, None] +
            2 * N1 * rgp * c2), axis=1)
        Km21 = np.sum(4.0 * np.pi * w * (
            2 * c2 * rgp * N1 +
            2 * N2 * N1 * h[:, None] +
            2 * N2 * rgp * c1), axis=1)
        Km22 = np.sum(4.0 * np.pi * w * (
            2 * c2 * rgp * N2 +
            2 * N2 * N2 * h[:, None] +
            2 * N2 * rgp * c2), axis=1)

        # constraint residual C_e = int tr(eps) dV
        tr_eps = state["eps_r"] + 2.0 * state["eps_t"]
        C = np.sum(tr_eps * dV, axis=1)
        # exact derivative of C_e wrt r_j includes both variation of strain
        # (Q_j) and variation of current volume element:
        # dC/dr_j = int (1 + tr eps) (B_rj + 2 B_theta_j) dV = Q_j + M_j
        M1 = np.sum(tr_eps * (Br1 + 2.0 * Bt1) * dV, axis=1)
        M2 = np.sum(tr_eps * (Br2 + 2.0 * Bt2) * dV, axis=1)

        # total internal force = deviatoric + m_e * Q
        F1 = F1s + m_e * Q1
        F2 = F2s + m_e * Q2

        # Assemble sparse Jacobian directly via COO lists
        rows = []
        cols = []
        vals = []
        # displacement node indices 0..ne ; pressure elem index 0..ne-1
        # We'll return element-level arrays for assembly externally maybe
        # easier: build dense K for ne up to few hundred? Use COO here.
        # Displacement equilibrium blocks (all nodes; boundary handled later)
        idx = np.arange(ne)
        # helper to add vector
        def add(r, c, v):
            rows.append(r)
            cols.append(c)
            vals.append(v)

        # K_rr entries (ne+1 x ne+1)
        K_rr_diag = np.zeros(ne + 1)
        K_rr_off = np.zeros(ne)
        # element contributions: node e (local1), node e+1 (local2)
        # local-local matrices:
        # 11 -> (e,e), 12->(e,e+1), 21->(e+1,e), 22->(e+1,e+1)
        K11 = Ks11 + Kgs11 + m_e * Km11
        K12 = Ks12 + Kgs12 + m_e * Km12
        K21 = Ks21 + Kgs21 + m_e * Km21
        K22 = Ks22 + Kgs22 + m_e * Km22
        np.add.at(K_rr_diag, idx, K11)
        np.add.at(K_rr_diag, idx + 1, K22)
        off12 = np.zeros(ne)  # (e,e+1)
        off21 = np.zeros(ne)  # (e+1,e)
        off12 += K12
        off21 += K21

        # We'll create sparse matrix blocks and then assemble global
        # displacement block: rows 0..ne, cols 0..ne
        rr_r = np.concatenate([idx, idx + 1, idx, idx + 1])
        rr_c = np.concatenate([idx, idx + 1, idx + 1, idx])
        rr_v = np.concatenate([K11, K22, K12, K21])
        K_rr = sp.coo_matrix((rr_v, (rr_r, rr_c)), shape=(ne + 1, ne + 1))

        # coupling displacement rows (0..ne) / pressure cols (0..ne-1)
        # R_i contains m_e Q_{e,i}: derivative wrt m_e is Q.
        K_rm = sp.coo_matrix(
            (np.concatenate([Q1, Q2]),
             (np.concatenate([idx, idx + 1]), np.concatenate([idx, idx]))),
            shape=(ne + 1, ne))

        # constraint rows (0..ne-1) / displacement cols (0..ne)
        # C_e derivative wrt r_j = Q_{e,j}  (incompressible)
        # For finite K residual Rm = C - V/K (m+p0):
        #   dRm/dr_j = Q - (m+p0)/K dV/dr_j ; dRm/dm = -V/K
        if self.incompressible:
            Q1m = Q1 + M1
            Q2m = Q2 + M2
            K_mr_diag_m = np.zeros(ne)
        else:
            VinvK = 1.0 / self.Kbulk
            dV1 = -4.0 * np.pi * r1 * r1
            dV2 = 4.0 * np.pi * r2 * r2
            fac = (m_e + self.p0) * VinvK
            Q1m = Q1 + M1 - fac * dV1
            Q2m = Q2 + M2 - fac * dV2
            V_e = (4.0 / 3.0) * np.pi * (r2 ** 3 - r1 ** 3)
            K_mr_diag_m = -V_e * VinvK

        K_mr = sp.coo_matrix(
            (np.concatenate([Q1m, Q2m]),
             (np.concatenate([idx, idx]), np.concatenate([idx, idx + 1]))),
            shape=(ne, ne + 1))
        K_mm = sp.diags(K_mr_diag_m, format="coo") if not self.incompressible \
            else sp.coo_matrix((ne, ne))

        F_int = np.zeros(ne + 1)
        np.add.at(F_int, idx, F1)
        np.add.at(F_int, idx + 1, F2)

        return F_int, C, K_rr.tocsr(), K_rm.tocsr(), K_mr.tocsr(), \
            K_mm.tocsr(), state

    def residual_and_jacobian(self, r_nodes, m_e, state=None):
        F_int, C, K_rr, K_rm, K_mr, K_mm, state = \
            self.assemble(r_nodes, m_e, state)
        # external traction at outer boundary (-p0 * 4*pi*b^2)
        F_res = F_int.copy()
        b = r_nodes[-1]
        F_ext_N = -self.p0 * 4.0 * np.pi * b * b
        F_res[-1] -= F_ext_N
        # derivative of -F_ext_N wrt b = +8*pi*p0*b added to K_rr[-1,-1]
        K_rr = K_rr.tolil()
        K_rr[-1, -1] += self.p0 * 8.0 * np.pi * b
        K_rr = K_rr.tocsr()

        if self.incompressible:
            C_res = C
        else:
            V_e = (4.0 / 3.0) * np.pi * \
                (r_nodes[1:] ** 3 - r_nodes[:-1] ** 3)
            C_res = C - V_e * (m_e + self.p0) / self.Kbulk
        return F_res, C_res, K_rr, K_rm, K_mr, K_mm, state

    def solve_system(self, F_res, C_res, K_rr, K_rm, K_mr, K_mm):
        """Assemble reduced sparse system for unknowns
        [r_1..r_ne, m_0..m_{ne-1}] and solve."""
        ne = self.ne
        # free displacement indices 1..ne -> rows/cols 1..ne in K_rr
        Kff = K_rr[1:, 1:]
        Kfm = K_rm[1:, :]
        Kmf = K_mr[:, 1:]
        Kmm = K_mm
        # build block sparse
        Z1 = sp.csr_matrix(Kff.shape)
        # scipy.sparse.bmat
        J = sp.bmat([[Kff, Kfm], [Kmf, Kmm]], format="csc")
        rhs = -np.concatenate([F_res[1:], C_res])
        sol = spla.spsolve(J, rhs)
        return sol[:ne], sol[ne:], J

    def run(self, verbose=True, store_full=False):
        R = self.R
        r = R.copy()
        m_e = self.m_e.copy()
        lam_final = np.log(self.a_final_ratio)
        lams = np.linspace(0.0, lam_final, self.nsteps + 1)[1:]
        a_vals = self.a0 * np.exp(lams)
        history = {"a": [self.a0], "p": [self.p0],
                   "step": [0], "newton_iters": [0],
                   "R_plastic": [self.a0]}
        t0 = time.time()
        prev_r = r.copy()
        prev_m = m_e.copy()
        for istep, a_target in enumerate(a_vals, start=1):
            r_trial = r.copy()
            r_trial[0] = a_target
            # Kinematic predictor: nearly incompressible spherical expansion
            # r^3 = R^3 + a^3 - a0^3 (exact for the incompressible model).
            r_pred = (R ** 3 + (a_target ** 3 - self.a0 ** 3)) ** (1.0 / 3.0)
            r_pred[0] = a_target
            if np.all(np.diff(r_pred) > 0):
                r_trial = r_pred
            m_trial = m_e.copy()
            # For finite K, m responds with geometry; predictor from last step
            if not self.incompressible and hasattr(self, "_m_before_prev"):
                dm_last = m_e - self._m_before_prev
                # scale by cavity increment ratio
                if istep >= 2:
                    da_last = r[0] - self._r_before_prev[0]
                    da_now = a_target - r[0]
                    if abs(da_last) > 0:
                        m_trial = m_e + dm_last * (da_now / da_last)

            converged = False
            nit = 0
            for it in range(30):
                nit = it + 1
                F_res, C_res, K_rr, K_rm, K_mr, K_mm, state = \
                    self.residual_and_jacobian(r_trial, m_trial)
                res = np.concatenate([F_res[1:], C_res])
                # scaling for convergence check
                res_max = np.max(np.abs(res))
                fscale = max(abs(self.p0) * 4.0 * np.pi * r_trial[0] ** 2, 1.0)
                # combine: constraints C has units m^3 * strain; scale by volume
                # use relative residual norm
                if it == 0:
                    base_res = res_max
                # scaled measure
                if self.incompressible:
                    # scale force rows and constraint rows separately
                    force_rel = np.linalg.norm(F_res[1:]) / fscale
                    vol_scale = (4.0 / 3.0) * np.pi * \
                        r_trial[0] ** 3  # near cavity volume
                    c_rel = np.linalg.norm(C_res) / vol_scale
                    tol_measure = max(force_rel, c_rel)
                else:
                    force_rel = np.linalg.norm(F_res[1:]) / fscale
                    vol_scale = (4.0 / 3.0) * np.pi * r_trial[0] ** 3
                    c_rel = np.linalg.norm(C_res) / (vol_scale * max(1e-12, abs(self.p0)))
                    tol_measure = max(force_rel, c_rel)
                if tol_measure < 1e-8:
                    converged = True
                    break
                try:
                    # scaled solve? Use direct
                    dr, dm, J = self.solve_system(F_res, C_res, K_rr,
                                                  K_rm, K_mr, K_mm)
                except Exception as ex:
                    # small regularization fallback
                    raise RuntimeError(f"Linear solve failed: {ex}")
                if not (np.all(np.isfinite(dr)) and np.all(np.isfinite(dm))):
                    raise RuntimeError("Non-finite Newton increment")
                # backtracking line search (Armijo on scaled residual)
                alpha = 1.0
                accepted = False
                best = (tol_measure, 1.0, None, None)
                for ls in range(18):
                    r_new = r_trial.copy()
                    r_new[1:] += alpha * dr
                    m_new = m_trial + alpha * dm
                    if np.any(np.diff(r_new) <= 0):
                        alpha *= 0.5
                        continue
                    try:
                        Fn, Cn, _, _, _, _, _ = \
                            self.residual_and_jacobian(r_new, m_new)
                    except RuntimeError:
                        alpha *= 0.5
                        continue
                    if self.incompressible:
                        force_rel_n = np.linalg.norm(Fn[1:]) / fscale
                        vol_scale = (4.0 / 3.0) * np.pi * r_new[0] ** 3
                        c_rel_n = np.linalg.norm(Cn) / vol_scale
                        meas_n = max(force_rel_n, c_rel_n)
                    else:
                        force_rel_n = np.linalg.norm(Fn[1:]) / fscale
                        vol_scale = (4.0 / 3.0) * np.pi * r_new[0] ** 3
                        c_rel_n = np.linalg.norm(Cn) / \
                            (vol_scale * abs(self.p0))
                        meas_n = max(force_rel_n, c_rel_n)
                    if np.isfinite(meas_n) and meas_n < best[0]:
                        best = (meas_n, alpha, r_new, m_new)
                    if np.isfinite(meas_n) and (
                            meas_n < 1e-8 or
                            meas_n <= (1.0 - 1e-4 * alpha) * tol_measure +
                            1e-15):
                        r_trial = r_new
                        m_trial = m_new
                        accepted = True
                        break
                    alpha *= 0.5
                if not accepted:
                    # use the best (smallest residual) point found, if it
                    # improves on the current residual
                    if best[2] is not None and best[0] < tol_measure:
                        _, _, r_trial, m_trial = best
                    else:
                        raise RuntimeError(
                            f"Line search failed at step {istep} it {it}; "
                            f"res={tol_measure:.3e}")
            if not converged:
                if verbose:
                    print(f"  step {istep}: warning not fully converged "
                          f"(measure={tol_measure:.2e}, nit={nit})")
            # commit state
            self.epsp_r = state["epsp_r"].copy()
            self.epsp_t = state["epsp_t"].copy()
            self.eps_r = state["eps_r"].copy()
            self.eps_t = state["eps_t"].copy()
            self.s_r = state["s_r"].copy()
            self.s_t = state["s_t"].copy()
            self.yielding = state["yielding"].copy()
            self.m_e = m_trial.copy()
            # pressure reaction at inner boundary
            F_int, C, K_rr, K_rm, K_mr, K_mm, state2 = \
                self.assemble(r_trial, m_trial)
            a = r_trial[0]
            p = F_int[0] / (4.0 * np.pi * a * a)
            # full stresses at GPs
            s_r = state2["s_r"]
            s_t = state2["s_t"]
            sig_r = s_r + m_trial[:, None]
            sig_t = s_t + m_trial[:, None]
            self.sig_r = sig_r
            self.sig_t = sig_t
            diff = sig_t - sig_r  # = s_t - s_r = D
            yld = diff > (2.0 * self.su - 1e-6)
            if np.any(yld):
                rgp = self.N1[None, :] * r_trial[:-1, None] + \
                    self.N2[None, :] * r_trial[1:, None]
                Rplast = np.max(rgp[yld])
            else:
                Rplast = a
            history["a"].append(a)
            history["p"].append(p)
            history["step"].append(istep)
            history["newton_iters"].append(nit)
            history["R_plastic"].append(Rplast)
            if store_full:
                history.setdefault("r_snapshots", []).append(r_trial.copy())
                history.setdefault("m_snapshots", []).append(m_trial.copy())
            # bookkeeping for predictor
            self._r_before_prev = prev_r.copy()
            self._m_before_prev = prev_m.copy()
            prev_r = r.copy()
            prev_m = m_e.copy()
            r = r_trial.copy()
            m_e = m_trial.copy()
            if verbose and (istep % max(1, self.nsteps // 10) == 0 or
                            istep == self.nsteps):
                print(f"step {istep:4d}/{self.nsteps}: "
                      f"a/a0={a/self.a0:7.3f}  p={p:9.3f} kPa  "
                      f"Rpl/a={Rplast/a:6.3f}  nit={nit:2d}  "
                      f"t={time.time()-t0:6.1f}s")
        self.r_final = r
        self.m_final = m_e
        self._r_before_prev = prev_r.copy()
        return history

    def check_jacobian(self):
        """Numerical finite-difference check of coupled Jacobian at an
        arbitrary deformed state (uses committed plastic strains as set)."""
        r = self.R.copy()
        r[1:] *= 1.0 + 1e-3 * np.linspace(0.0, 1.0, self.ne)
        r[0] *= 1.01
        m = -self.p0 * np.ones(self.ne)
        if not self.incompressible:
            m += 10.0 * np.linspace(-1, 1, self.ne)
        F, C, Krr, Krm, Kmr, Kmm, st = self.residual_and_jacobian(r, m)
        ne = self.ne
        eps = 1e-7
        # jacobian columns wrt r_j (j>=1) and m_e
        maxerr = 0.0
        for j in list(range(1, min(ne + 1, 8))) + [ne]:
            rp = r.copy(); rp[j] += eps
            Fp, Cp, *_ = self.residual_and_jacobian(rp, m)
            rm = r.copy(); rm[j] -= eps
            Fm, Cm, *_ = self.residual_and_jacobian(rm, m)
            dF = (Fp - Fm) / (2 * eps)
            dC = (Cp - Cm) / (2 * eps)
            # compare vs columns of blocks
            col_rr = Krr[:, j].toarray().ravel()
            col_mr = Kmr[:, j].toarray().ravel()
            err = max(np.max(np.abs(dF - col_rr)),
                      np.max(np.abs(dC - col_mr)))
            maxerr = max(maxerr, err / max(1.0, np.max(np.abs(dF))))
        for e in list(range(min(ne, 5))) + [ne // 2]:
            mp = m.copy(); mp[e] += eps
            Fp, Cp, *_ = self.residual_and_jacobian(r, mp)
            mm = m.copy(); mm[e] -= eps
            Fm, Cm, *_ = self.residual_and_jacobian(r, mm)
            dF = (Fp - Fm) / (2 * eps)
            dC = (Cp - Cm) / (2 * eps)
            col_rm = Krm[:, e].toarray().ravel()
            col_mm = Kmm[:, e].toarray().ravel()
            err = max(np.max(np.abs(dF - col_rm)),
                      np.max(np.abs(dC - col_mm)))
            maxerr = max(maxerr, err / max(1.0, np.max(np.abs(dF))))
        return maxerr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ne", type=int, default=200)
    ap.add_argument("--b0", type=float, default=10.0)
    ap.add_argument("--nsteps", type=int, default=100)
    ap.add_argument("--nu", type=float, default=0.49)
    ap.add_argument("--ratio", type=float, default=10.0)
    ap.add_argument("--ngp", type=int, default=3)
    ap.add_argument("--compressible", action="store_true")
    ap.add_argument("--out", type=str, default="")
    ap.add_argument("--plot", type=str, default="")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()

    m = MixedModel(ne=args.ne, b0=args.b0, nsteps=args.nsteps, nu=args.nu,
                   incompressible=not args.compressible, ngp=args.ngp,
                   a_final_ratio=args.ratio)
    if args.check:
        r = m.R.copy()
        r[1:] *= 1.0 + 2e-3
        r[0] *= 1.01
        me = -m.p0 * np.ones(m.ne)
        if not m.incompressible:
            me += 50 * np.sin(np.linspace(0, 3, m.ne))
        # create some yielding plastic strain artificially? Comment out
        err = m.check_jacobian()
        print("Jacobian FD max rel error:", err)
        return
    print(f"Running mixed FE: ne={args.ne}, b0={args.b0}, "
          f"nsteps={args.nsteps}, incompressible={m.incompressible}, "
          f"nu={args.nu}, K={m.Kbulk}, ratio={args.ratio}")
    h = m.run(verbose=True)
    p = np.array(h["p"])
    a = np.array(h["a"])
    k = max(3, len(p) // 10)
    p_last = p[-k:]
    print(f"Final p={p[-1]:.3f}, mean last {k} p={np.mean(p_last):.3f}, "
          f"std={np.std(p_last):.4f}")
    for frac in [0.5, 0.7, 0.85, 0.95, 1.0]:
        idx = int(round(frac * (len(a) - 1)))
        print(f"  a/a0={a[idx]/m.a0:6.2f}  p={p[idx]:.3f}")
    result = {
        "ne": args.ne, "b0": args.b0, "nsteps": args.nsteps,
        "nu": args.nu, "ngp": args.ngp, "ratio": args.ratio,
        "incompressible": m.incompressible,
        "G": m.G, "su": m.su, "p0": m.p0,
        "Kbulk": None if m.incompressible else m.Kbulk,
        "p_final": float(p[-1]),
        "p_mean_last10pct": float(np.mean(p_last)),
        "p_std_last10pct": float(np.std(p_last)),
        "a_over_a0": (a / m.a0).tolist(),
        "p_history": p.tolist(),
        "R_plastic": h["R_plastic"],
    }
    if args.out:
        with open(args.out, "w") as f:
            json.dump(result, f, indent=2)
        print("Wrote", args.out)
    if args.plot:
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        ax[0].plot(a / m.a0, p, "-k")
        ax[0].set_xscale("log")
        ax[0].set_xlabel("a / a0")
        ax[0].set_ylabel("cavity pressure (kPa)")
        ax[0].grid(True, alpha=0.3)
        ax[0].set_title("Cavity pressure vs expansion")
        Rp = np.array(h["R_plastic"])
        ax[1].plot(a / m.a0, Rp / a, "-b")
        ax[1].set_xscale("log")
        ax[1].set_xlabel("a / a0")
        ax[1].set_ylabel("R_plastic / a")
        ax[1].grid(True, alpha=0.3)
        ax[1].set_title("Plastic zone radius ratio")
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)
        print("Wrote plot", args.plot)


if __name__ == "__main__":
    main()
