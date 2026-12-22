#!/usr/bin/env python3
"""Axisymmetric (spherical-symmetry) large-deformation FE analysis of
undrained spherical cavity expansion in elastic-perfectly plastic Tresca clay.

The 3D axisymmetric problem is discretised along the radial meridian with
linear ring finite elements (4*pi*r^2 weighting).  Finite deformation is
described with Hencky (logarithmic) strains, additive elastic-plastic split,
and a Tresca return mapping for the spherical-symmetry principal-stress state
(sigma_theta = sigma_phi).  Equilibrium is enforced in the current
configuration (updated geometry).  Geometry is updated using Newton iterations
with the consistent elastoplastic tangent.
"""

import argparse
import json
import time

import numpy as np
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def make_mesh(a0, b0, ne):
    # geometrically graded reference mesh
    ratio = (b0 / a0) ** (1.0 / ne)
    R = a0 * ratio ** np.arange(ne + 1)
    return R


def gauss_legendre_01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    # map [-1,1] -> [0,1]
    return 0.5 * (x + 1.0), 0.5 * w


class Model:
    def __init__(self, a0=0.05, b0=10.0, ne=200, ngp=3,
                 p0=200.0, su=50.0, G=5000.0, nu=0.49,
                 nsteps=100, a_final_ratio=10.0,
                 fixed_outer=False):
        self.a0 = a0
        self.b0 = b0
        self.ne = ne
        self.ngp = ngp
        self.p0 = p0
        self.su = su
        self.G = G
        self.nu = nu
        self.Kbulk = 2.0 * G * (1.0 + nu) / (3.0 * (1.0 - 2.0 * nu))
        self.lam = self.Kbulk - 2.0 * G / 3.0
        self.nsteps = nsteps
        self.a_final_ratio = a_final_ratio
        self.fixed_outer = fixed_outer

        self.R = make_mesh(a0, b0, ne)
        self.R1 = self.R[:-1]
        self.R2 = self.R[1:]
        self.H = self.R2 - self.R1
        self.xi, self.w = gauss_legendre_01(ngp)
        # shape functions at gauss points, shape (ngp,)
        self.N1 = 1.0 - self.xi
        self.N2 = self.xi
        self.c = np.array([-1.0, 1.0])
        self.Rgp = self.N1[None, :] * self.R1[:, None] + \
            self.N2[None, :] * self.R2[:, None]

        # committed plastic log strains at each element/gauss point
        self.epsp_r = np.zeros((ne, ngp))
        self.epsp_t = np.zeros((ne, ngp))
        self.eps_r = np.zeros((ne, ngp))
        self.eps_t = np.zeros((ne, ngp))
        self.sig_r = np.zeros((ne, ngp))
        self.sig_t = np.zeros((ne, ngp))

    def constitutive(self, r_nodes):
        """Compute stress, plastic strain and consistent tangent at all GPs
        from current nodal radii using committed plastic strains."""
        r1 = r_nodes[:-1]
        r2 = r_nodes[1:]
        h = r2 - r1  # current element lengths
        if np.any(h <= 0):
            raise RuntimeError("Element inversion: non-positive current length")
        rgp = self.N1[None, :] * r1[:, None] + self.N2[None, :] * r2[:, None]
        Fr = h / self.H  # radial stretch (element-constant)
        Ftheta = rgp / self.Rgp
        # total Hencky strains (tension-positive)
        ev = np.log(Fr)[:, None] * np.ones((1, self.ngp))
        et = np.log(Ftheta)
        self.eps_r = ev
        self.eps_t = et

        ee_r = ev - self.epsp_r
        ee_t = et - self.epsp_t
        tr = ee_r + 2.0 * ee_t
        G = self.G
        lam = self.lam
        p0 = self.p0
        sig_r_tr = -p0 + 2.0 * G * ee_r + lam * tr
        sig_t_tr = -p0 + 2.0 * G * ee_t + lam * tr
        ftrial = (sig_t_tr - sig_r_tr) - 2.0 * self.su
        dlam = np.maximum(ftrial, 0.0) / (6.0 * G)
        yielding = ftrial > 0.0

        epsp_r_new = self.epsp_r - 2.0 * dlam
        epsp_t_new = self.epsp_t + dlam
        sig_r = sig_r_tr + 4.0 * G * dlam
        sig_t = sig_t_tr - 2.0 * G * dlam

        # consistent tangent in terms of [eps_r, eps_theta], [sig_r, sig_theta]
        C11 = np.where(yielding, lam + 2.0 * G / 3.0, lam + 2.0 * G)
        C12 = np.where(yielding, 2.0 * lam + 4.0 * G / 3.0, 2.0 * lam)
        C21 = np.where(yielding, lam + 2.0 * G / 3.0, lam)
        C22 = np.where(yielding, 2.0 * lam + 4.0 * G / 3.0,
                       2.0 * lam + 2.0 * G)
        # D_eff maps [d eps_r, d eps_theta] -> [d sig_r, d(2 sig_theta)]
        D11 = C11
        D12 = C12
        D22 = 2.0 * C22
        # (assert C12 == 2*C21)
        return dict(sig_r=sig_r, sig_t=sig_t,
                    eps_r=ev, eps_t=et,
                    epsp_r=epsp_r_new, epsp_t=epsp_t_new,
                    D11=D11, D12=D12, D22=D22, yielding=yielding,
                    h=h, r1=r1, r2=r2)

    def assemble(self, r_nodes, state=None):
        """Assemble internal force and tangent stiffness at r_nodes."""
        if state is None:
            state = self.constitutive(r_nodes)
        sig_r = state["sig_r"]
        sig_t = state["sig_t"]
        D11 = state["D11"]
        D12 = state["D12"]
        D22 = state["D22"]
        h = state["h"]  # (ne,)
        r1 = state["r1"]
        r2 = state["r2"]
        rgp = self.N1[None, :] * r1[:, None] + self.N2[None, :] * r2[:, None]
        ngp = self.ngp
        ne = self.ne

        # Gauss weights broadcast
        w = self.w[None, :]
        N1 = self.N1[None, :]
        N2 = self.N2[None, :]
        # volume element at each gp: 4*pi*r^2*h*w
        dV = 4.0 * np.pi * (rgp * rgp) * h[:, None] * w
        # B matrices (per gp)
        invh = (1.0 / h)[:, None]
        Br1 = -invh * np.ones((1, ngp))
        Br2 = invh * np.ones((1, ngp))
        Bt1 = N1 / rgp
        Bt2 = N2 / rgp

        # internal forces per element
        F1 = np.sum((sig_r * Br1 + 2.0 * sig_t * Bt1) * dV, axis=1)
        F2 = np.sum((sig_r * Br2 + 2.0 * sig_t * Bt2) * dV, axis=1)

        # material tangent
        K11 = np.sum((Br1 * (D11 * Br1 + D12 * Bt1) +
                      Bt1 * (D12 * Br1 + D22 * Bt1)) * dV, axis=1)
        K12 = np.sum((Br1 * (D11 * Br2 + D12 * Bt2) +
                      Bt1 * (D12 * Br2 + D22 * Bt2)) * dV, axis=1)
        K21 = np.sum((Br2 * (D11 * Br1 + D12 * Bt1) +
                      Bt2 * (D12 * Br1 + D22 * Bt1)) * dV, axis=1)
        K22 = np.sum((Br2 * (D11 * Br2 + D12 * Bt2) +
                      Bt2 * (D12 * Br2 + D22 * Bt2)) * dV, axis=1)

        # geometric tangent from differentiation of F expression at fixed
        # stress: F_i = 4*pi*int [c_i sig_r r^2 + 2 sig_t N_i r h] dxi
        c1, c2 = -1.0, 1.0
        # per gp, derivatives wrt r_j:
        # Kgeom_ij = 4*pi*w*[2 c_i sig_r r N_j + 2 sig_t N_i N_j h
        #                    + 2 sig_t N_i r c_j]
        Kgeo11 = np.sum(4.0 * np.pi * w * (
            2 * c1 * sig_r * rgp * N1 +
            2 * sig_t * N1 * N1 * h[:, None] +
            2 * sig_t * N1 * rgp * c1), axis=1)
        Kgeo12 = np.sum(4.0 * np.pi * w * (
            2 * c1 * sig_r * rgp * N2 +
            2 * sig_t * N1 * N2 * h[:, None] +
            2 * sig_t * N1 * rgp * c2), axis=1)
        Kgeo21 = np.sum(4.0 * np.pi * w * (
            2 * c2 * sig_r * rgp * N1 +
            2 * sig_t * N2 * N1 * h[:, None] +
            2 * sig_t * N2 * rgp * c1), axis=1)
        Kgeo22 = np.sum(4.0 * np.pi * w * (
            2 * c2 * sig_r * rgp * N2 +
            2 * sig_t * N2 * N2 * h[:, None] +
            2 * sig_t * N2 * rgp * c2), axis=1)

        K11 += Kgeo11
        K12 += Kgeo12
        K21 += Kgeo21
        K22 += Kgeo22

        n = ne + 1
        F = np.zeros(n)
        K = np.zeros((n, n))
        idx = np.arange(ne)
        np.add.at(F, idx, F1)
        np.add.at(F, idx + 1, F2)
        # assemble K (tridiagonal but use dense for simplicity)
        K[idx, idx] += K11
        K[idx, idx + 1] += K12
        K[idx + 1, idx] += K21
        K[idx + 1, idx + 1] += K22
        return F, K, state

    def external_force_outer(self, bcur):
        if self.fixed_outer:
            return 0.0
        return -self.p0 * 4.0 * np.pi * bcur * bcur

    def residual_and_tangent(self, r_nodes, state=None):
        F, K, state = self.assemble(r_nodes, state)
        # external confining pressure at outer boundary
        if not self.fixed_outer:
            b = r_nodes[-1]
            F_ext_val = self.external_force_outer(b)
            F[-1] -= F_ext_val
            # derivative of residual = dF_int/dr - dF_ext/dr
            # dF_ext/db = -p0*8*pi*b -> minus gives +p0*8*pi*b
            K[-1, -1] += self.p0 * 8.0 * np.pi * b
        return F, K, state

    def run(self, verbose=True):
        R = self.R
        r = R.copy()
        # load steps in log(a/a0)
        lam_final = np.log(self.a_final_ratio)
        lams = np.linspace(0.0, lam_final, self.nsteps + 1)[1:]
        a_vals = self.a0 * np.exp(lams)
        history = {"a": [self.a0], "p": [self.p0],
                   "step": [0], "newton_iters": [0],
                   "R_plastic": [self.a0]}
        t0 = time.time()
        for istep, a_target in enumerate(a_vals, start=1):
            # initial guess: previous geometry; shift inner node
            r_trial = r.copy()
            r_trial[0] = a_target
            # simple linear predictor using previous increment if available
            if istep >= 2 and hasattr(self, "_prev_r"):
                dr_prev = r - self._prev_r
                # scale predictor by ratio of cavity increments
                da_prev = r[0] - self._prev_r[0]
                da_now = r_trial[0] - r[0]
                if abs(da_prev) > 0:
                    r_trial = r + dr_prev * (da_now / da_prev)
                    r_trial[0] = a_target
            # Newton iterations
            converged = False
            for it in range(25):
                F, K, state = self.residual_and_tangent(r_trial)
                res = F.copy()
                # free dofs: nodes 1..ne (if fixed_outer: exclude last too?)
                if self.fixed_outer:
                    # last node fixed at R[-1] -> exclude; handled below
                    raise NotImplementedError
                free = slice(1, None)
                rnorm = np.linalg.norm(res[free])
                scale = max(abs(self.p0) * 4 * np.pi * r_trial[0] ** 2, 1.0)
                if rnorm / scale < 1e-9:
                    converged = True
                    break
                Kff = K[free, free]
                try:
                    du = np.linalg.solve(Kff, -res[free])
                except np.linalg.LinAlgError:
                    du = np.linalg.lstsq(Kff, -res[free], rcond=None)[0]
                # backtracking line search
                alpha = 1.0
                base_norm = rnorm
                accepted = False
                for ls in range(12):
                    r_new = r_trial.copy()
                    r_new[1:] += alpha * du
                    if np.any(np.diff(r_new) <= 0):
                        alpha *= 0.5
                        continue
                    try:
                        F2, K2, state2 = self.residual_and_tangent(r_new)
                    except RuntimeError:
                        alpha *= 0.5
                        continue
                    n2 = np.linalg.norm(F2[free])
                    if np.isfinite(n2) and (n2 < base_norm or n2 / scale < 1e-9):
                        r_trial = r_new
                        accepted = True
                        break
                    alpha *= 0.5
                if not accepted:
                    # accept small step anyway if finite
                    if np.isfinite(np.linalg.norm(du)):
                        # try tiny step
                        r_trial[1:] += 1e-4 * du
                    else:
                        raise RuntimeError(f"Newton stalled at step {istep}")
                if np.max(np.abs(alpha * du)) < 1e-14 * self.a0:
                    converged = True
                    break
            if not converged:
                # check residual once more
                F, K, state = self.residual_and_tangent(r_trial)
                rnorm = np.linalg.norm(F[1:])
                scale = max(abs(self.p0) * 4 * np.pi * r_trial[0] ** 2, 1.0)
                if rnorm / scale > 1e-5:
                    if verbose:
                        print(f"  step {istep}: not fully converged, "
                              f"relres={rnorm/scale:.2e}")
            # commit state
            self.epsp_r = state["epsp_r"].copy()
            self.epsp_t = state["epsp_t"].copy()
            self.eps_r = state["eps_r"].copy()
            self.eps_t = state["eps_t"].copy()
            self.sig_r = state["sig_r"].copy()
            self.sig_t = state["sig_t"].copy()
            self._prev_r = r.copy()
            r = r_trial.copy()
            # reaction pressure at inner boundary:
            F_int, _K, _ = self.assemble(r)
            a = r[0]
            p = F_int[0] / (4.0 * np.pi * a * a)
            # find plastic radius (outermost gp with sigma_theta-sigma_r ~ 2su)
            diff = self.sig_t - self.sig_r
            yielding_mask = diff > 2.0 * self.su - 1e-6
            if np.any(yielding_mask):
                # current radial position of outermost yielding gp
                rgp = self.N1[None, :] * r[:-1, None] + \
                    self.N2[None, :] * r[1:, None]
                Rplast = np.max(rgp[yielding_mask])
            else:
                Rplast = a
            history["a"].append(a)
            history["p"].append(p)
            history["step"].append(istep)
            history["newton_iters"].append(it + 1)
            history["R_plastic"].append(Rplast)
            if verbose and (istep % max(1, self.nsteps // 10) == 0 or
                            istep == self.nsteps):
                print(f"step {istep:4d}/{self.nsteps}: a/a0={a/self.a0:7.3f}"
                      f"  p={p:9.3f} kPa  Rpl/a={Rplast/a:6.3f}"
                      f"  nit={it+1:2d}  t={time.time()-t0:6.1f}s")
        self.r_final = r
        return history


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ne", type=int, default=200)
    ap.add_argument("--b0", type=float, default=10.0)
    ap.add_argument("--nsteps", type=int, default=100)
    ap.add_argument("--nu", type=float, default=0.49)
    ap.add_argument("--ratio", type=float, default=10.0)
    ap.add_argument("--ngp", type=int, default=3)
    ap.add_argument("--out", type=str, default="")
    ap.add_argument("--plot", type=str, default="")
    args = ap.parse_args()

    m = Model(ne=args.ne, b0=args.b0, nsteps=args.nsteps, nu=args.nu,
              a_final_ratio=args.ratio, ngp=args.ngp)
    print(f"Running: ne={args.ne}, b0={args.b0}, nsteps={args.nsteps}, "
          f"nu={args.nu}, K={m.Kbulk:.1f} kPa, ratio={args.ratio}")
    h = m.run(verbose=True)
    p = np.array(h["p"])
    a = np.array(h["a"])
    # estimate limit pressure: average/median over last few steps where nearly flat
    k = max(3, len(p) // 10)
    p_last = p[-k:]
    print(f"Final p={p[-1]:.3f}, mean last {k} p={np.mean(p_last):.3f}, "
          f"std={np.std(p_last):.4f}")
    # print plateau increments
    for frac in [0.5, 0.7, 0.85, 0.95, 1.0]:
        idx = int(round(frac * (len(a) - 1)))
        print(f"  a/a0={a[idx]/m.a0:6.2f}  p={p[idx]:.3f}")
    result = {
        "ne": args.ne, "b0": args.b0, "nsteps": args.nsteps,
        "nu": args.nu, "ngp": args.ngp, "ratio": args.ratio,
        "G": m.G, "su": m.su, "p0": m.p0, "Kbulk": m.Kbulk,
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
