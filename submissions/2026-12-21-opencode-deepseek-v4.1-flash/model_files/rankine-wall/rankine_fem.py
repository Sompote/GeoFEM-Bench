"""Custom plane-strain elastoplastic FE (Q4, Mohr-Coulomb associated) for
active/passive thrust on a smooth translating wall.

Units: kN, m, kPa (kN/m^2). Tension positive stress convention.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import sys, time, json


def make_return_map(E, nu, phi_deg, c):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    s = np.sin(np.radians(phi_deg))
    coh_term = 2.0 * c * np.cos(np.radians(phi_deg))
    a_face = np.array([1 + s, 0.0, -(1 - s)])
    a_A = np.array([1 + s, 0.0, -(1 - s)])       # max-min face
    a_B = np.array([0.0, 1 + s, -(1 - s)])       # second-max - min face
    a_C = np.array([1 + s, -(1 - s), 0.0])       # max - second-max face

    def C_apply(v):
        # v shape (...,3) -> lam*tr(v) ones + 2 mu v
        tr = v.sum(axis=-1, keepdims=True)
        return lam * tr + 2.0 * mu * v

    def Cdot(a, b):
        # a,b broadcastable shape (...,3); returns a^T C b
        return np.sum(a * C_apply(b), axis=-1)

    def return_map(trial):
        """trial: (N,4) = [sxx, syy, szz, sxy]. Returns (N,4) new stress."""
        sxx = trial[:, 0]; syy = trial[:, 1]; szz = trial[:, 2]; sxy = trial[:, 3]
        m = 0.5 * (sxx + syy)
        rad = np.sqrt((0.5 * (sxx - syy)) ** 2 + sxy ** 2)
        e_hi = m + rad
        e_lo = m - rad
        theta = 0.5 * np.arctan2(2.0 * sxy, sxx - syy)
        ct = np.cos(theta); st = np.sin(theta)
        # Q columns: (ct,st,0), (-st,ct,0), (0,0,1) for e_hi, e_lo, szz
        vals = np.stack([e_hi, e_lo, szz], axis=1)  # (N,3)
        # sort descending
        order = np.argsort(-vals, axis=1)
        p = np.take_along_axis(vals, order, axis=1)
        # permute eigenvector columns accordingly: build Q (N,3,3)
        Q = np.zeros((trial.shape[0], 3, 3))
        Q[:, 0, 0] = ct; Q[:, 1, 0] = st
        Q[:, 0, 1] = -st; Q[:, 1, 1] = ct
        Q[:, 2, 2] = 1.0
        Qs = np.take_along_axis(Q, order[:, None, :].repeat(3, axis=1), axis=2)

        f_face = p @ a_face - coh_term
        plast = f_face > 1e-12
        p_new = p.copy()
        if np.any(plast):
            idx = np.where(plast)[0]
            pp = p[idx]
            # --- candidate 1: smooth face f13 ---
            denom = Cdot(a_face, a_face)
            lam_f = (pp @ a_face - coh_term) / denom
            Ca = C_apply(a_face)
            p_f = pp - lam_f[:, None] * Ca[None, :]
            ok_f = (p_f[:, 0] >= p_f[:, 1] - 1e-9) & (p_f[:, 1] >= p_f[:, 2] - 1e-9) & (lam_f >= 0)

            # prepare edge solutions only for failed points
            p_out = p_f.copy()
            fail = ~ok_f
            if np.any(fail):
                ppf = pp[fail]
                best = ppf.copy()
                best_ok = np.zeros(len(ppf), dtype=bool)
                edges = [(a_face, a_B), (a_face, a_C)]
                for (a1, a2) in edges:
                    M11 = Cdot(a1, a1); M22 = Cdot(a2, a2)
                    M12 = Cdot(a1, a2)
                    rhs1 = ppf @ a1 - coh_term
                    rhs2 = ppf @ a2 - coh_term
                    det = M11 * M22 - M12 * M12
                    l1 = (M22 * rhs1 - M12 * rhs2) / det
                    l2 = (-M12 * rhs1 + M11 * rhs2) / det
                    p_c = ppf - l1[:, None] * C_apply(a1)[None, :] - l2[:, None] * C_apply(a2)[None, :]
                    # valid if multipliers >=0 and satisfies ordering (with small tol)
                    ok = (l1 >= -1e-10) & (l2 >= -1e-10) & \
                         (p_c[:, 0] >= p_c[:, 1] - 1e-7) & (p_c[:, 1] >= p_c[:, 2] - 1e-7)
                    # check all basic yield constraints f_ij <= tol
                    f01 = (1+s)*p_c[:,0] - (1-s)*p_c[:,1] - coh_term
                    f13 = (1+s)*p_c[:,0] - (1-s)*p_c[:,2] - coh_term
                    f12 = (1+s)*p_c[:,1] - (1-s)*p_c[:,2] - coh_term
                    ok = ok & (f01 <= 1e-6) & (f12 <= 1e-6) & (f13 <= 1e-6)
                    take = ok & (~best_ok)
                    if np.any(take):
                        best[take] = p_c[take]
                        best_ok[take] = True
                # apex fallback: hydrostatic tension c*cot(phi)
                if np.any(~best_ok):
                    apex = c / np.tan(np.radians(phi_deg)) if c > 0 else 0.0
                    best[~best_ok] = ppf[~best_ok].mean(axis=1, keepdims=True)
                    best[~best_ok, 0] = best[~best_ok, 1] = best[~best_ok, 2] = apex
                p_out[fail] = best
            p_new[idx] = p_out

        # reconstruct stress tensor in original x,y,z basis
        Qs_p = Qs * p_new[:, None, :]
        S = np.einsum('nij,nkj->nik', Qs_p, Qs)  # Q diag p Q^T ; Qs_p columns scaled
        # S[:,i,k] = sum_j Qs_p[i,j]*Qs[k,j] = Q p Q^T
        out = np.stack([S[:, 0, 0], S[:, 1, 1], S[:, 2, 2], S[:, 0, 1]], axis=1)
        return out

    return return_map, lam, mu


class FE:
    def __init__(self, nx, ny, L, H, E=20000.0, nu=0.3, phi=30.0, c=0.1,
                 gamma=18.0, K0=0.5):
        self.nx = nx; self.ny = ny; self.L = L; self.H = H
        self.dx = L / nx; self.dy = H / ny
        self.E = E; self.nu = nu; self.gamma = gamma; self.K0 = K0
        self.return_map, self.lam, self.mu = make_return_map(E, nu, phi, c)
        self._build_mesh()
        self._build_basis()
        self.f_ext = self._assemble_body_force()
        self._init_stress()

    def _build_mesh(self):
        nx, ny = self.nx, self.ny
        self.nnodes = (nx + 1) * (ny + 1)
        self.ndof = 2 * self.nnodes
        self.coords = np.zeros((self.nnodes, 2))
        for i in range(nx + 1):
            for j in range(ny + 1):
                n = i * (ny + 1) + j
                self.coords[n] = [i * self.dx, j * self.dy]
        nelem = nx * ny
        self.elem_nodes = np.zeros((nelem, 4), dtype=int)
        self.elem_xy = np.zeros((nelem, 2))
        e = 0
        for ix in range(nx):
            for iy in range(ny):
                n0 = ix * (ny + 1) + iy
                n1 = (ix + 1) * (ny + 1) + iy
                n2 = (ix + 1) * (ny + 1) + iy + 1
                n3 = ix * (ny + 1) + iy + 1
                self.elem_nodes[e] = [n0, n1, n2, n3]
                self.elem_xy[e] = [(ix + 0.5) * self.dx, (iy + 0.5) * self.dy]
                e += 1
        self.nelem = nelem
        # element dofs
        self.edofs = np.zeros((nelem, 8), dtype=int)
        for k in range(4):
            self.edofs[:, 2 * k] = 2 * self.elem_nodes[:, k]
            self.edofs[:, 2 * k + 1] = 2 * self.elem_nodes[:, k] + 1

    def _build_basis(self):
        gp = 1.0 / np.sqrt(3.0)
        gps = [(-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp)]
        self.B = np.zeros((4, 3, 8))
        self.Ngp = np.zeros((4, 4))
        for g, (xi, eta) in enumerate(gps):
            N = 0.25 * np.array([(1-xi)*(1-eta), (1+xi)*(1-eta),
                                 (1+xi)*(1+eta), (1-xi)*(1+eta)])
            dNdxi = 0.25 * np.array([-(1-eta), (1-eta), (1+eta), -(1+eta)])
            dNdeta = 0.25 * np.array([-(1-xi), -(1+xi), (1+xi), (1-xi)])
            dNdx = dNdxi * 2.0 / self.dx
            dNdy = dNdeta * 2.0 / self.dy
            B = np.zeros((3, 8))
            for k in range(4):
                B[0, 2*k] = dNdx[k]
                B[1, 2*k+1] = dNdy[k]
                B[2, 2*k] = dNdy[k]
                B[2, 2*k+1] = dNdx[k]
            self.B[g] = B
            self.Ngp[g] = N
        self.wdet = self.dx * self.dy / 4.0
        self.gp_coords = np.zeros((self.nelem, 4, 2))
        for e in range(self.nelem):
            for g, (xi, eta) in enumerate(gps):
                N = self.Ngp[g]
                self.gp_coords[e, g] = N @ self.coords[self.elem_nodes[e]]

    def _assemble_body_force(self):
        f = np.zeros(self.ndof)
        # body force b=(0,-gamma)
        fe = np.zeros((self.nelem, 8))
        for g in range(4):
            for k in range(4):
                fe[:, 2*k+1] += self.wdet * self.Ngp[g, k] * (-self.gamma)
        rows = self.edofs.ravel()
        np.add.at(f, rows, fe.ravel())
        return f

    def _init_stress(self):
        self.sig = np.zeros((self.nelem, 4, 4))
        self.eps = np.zeros((self.nelem, 4, 3))
        for e in range(self.nelem):
            for g in range(4):
                y = self.gp_coords[e, g, 1]
                syy = -self.gamma * (self.H - y)
                sxx = self.K0 * syy
                szz = self.K0 * syy
                self.sig[e, g] = [sxx, syy, szz, 0.0]

    def elastic_stress(self, eps3):
        """eps3 shape (...,3): exx,eyy,gxy with ezz=0 -> stress (...,4)"""
        lam, mu = self.lam, self.mu
        exx, eyy, gxy = eps3[..., 0], eps3[..., 1], eps3[..., 2]
        sxx = (lam + 2*mu) * exx + lam * eyy
        syy = lam * exx + (lam + 2*mu) * eyy
        szz = lam * (exx + eyy)
        sxy = mu * gxy
        return np.stack([sxx, syy, szz, sxy], axis=-1)

    def strains(self, u):
        ue = u[self.edofs]  # (nelem,8)
        return np.einsum('gij,ej->egi', self.B, ue)  # (nelem,4,3)

    def stress_and_tangent(self, eps_new):
        deps = eps_new - self.eps
        trial = self.sig + self.elastic_stress(deps)
        sig_new = self.return_map(trial.reshape(-1, 4)).reshape(self.nelem, 4, 4)
        # numeric consistent tangent wrt exx,eyy,gxy at fixed previous stress
        h = 1e-6
        lam, mu = self.lam, self.mu
        cols = [
            np.array([lam + 2*mu, lam, lam, 0.0]),
            np.array([lam, lam + 2*mu, lam, 0.0]),
            np.array([0.0, 0.0, 0.0, mu]),
        ]
        D = np.zeros((self.nelem, 4, 3, 3))
        for k, col in enumerate(cols):
            tr_pert = trial + h * col[None, None, :]
            sp_new = self.return_map(tr_pert.reshape(-1, 4)).reshape(self.nelem, 4, 4)
            # outputs sxx, syy, sxy
            for a, comp in enumerate([0, 1, 3]):
                D[:, :, a, k] = (sp_new[:, :, comp] - sig_new[:, :, comp]) / h
        D = 0.5 * (D + np.swapaxes(D, 2, 3))
        return sig_new, D

    def internal_force(self, sig):
        s3 = sig[:, :, [0, 1, 3]]  # (nelem,4,3)
        fe = np.einsum('gai,ega->ei', self.B, s3) * self.wdet
        f = np.zeros(self.ndof)
        np.add.at(f, self.edofs.ravel(), fe.ravel())
        return f

    def stiffness(self, D):
        Ke = np.einsum('gai,egab,gbj->eij', self.B, D, self.B, optimize=True) * self.wdet
        rows = np.repeat(self.edofs, 8, axis=1).ravel()
        cols = np.tile(self.edofs, (1, 8)).ravel()
        K = sp.coo_matrix((Ke.ravel(), (rows, cols)), shape=(self.ndof, self.ndof)).tocsr()
        return K

    def boundary_dofs(self):
        nx, ny = self.nx, self.ny
        bottom_nodes = [i * (ny + 1) + 0 for i in range(nx + 1)]
        right_nodes = [nx * (ny + 1) + j for j in range(ny + 1)]
        left_nodes = [0 * (ny + 1) + j for j in range(ny + 1)]
        bottom_uy = [2 * n + 1 for n in bottom_nodes]
        right_ux = [2 * n for n in right_nodes]
        left_ux = [2 * n for n in left_nodes]
        return np.array(bottom_uy), np.array(right_ux), np.array(left_ux)

    def run(self, wall_disps, verbose=True):
        bottom_uy, right_ux, left_ux = self.boundary_dofs()
        fixed_ux_right_uy_bottom = np.concatenate([bottom_uy, right_ux])
        u = np.zeros(self.ndof)
        results = []
        t0 = time.time()
        # initial wall reaction
        f_int = self.internal_force(self.sig)
        P0 = np.sum(f_int[left_ux])
        if verbose:
            print(f"initial wall reaction P0 = {P0:.4f} (target K0 thrust {0.5*self.K0*self.gamma*self.H**2:.3f})")
        results.append((0.0, P0))
        for step, delta in enumerate(wall_disps):
            u[left_ux] = delta
            # Newton iterations
            for it in range(30):
                eps_new = self.strains(u)
                sig_new, D = self.stress_and_tangent(eps_new)
                f_int = self.internal_force(sig_new)
                r = self.f_ext - f_int
                free = np.ones(self.ndof, dtype=bool)
                free[fixed_ux_right_uy_bottom] = False
                free[left_ux] = False
                rfree = r[free]
                # convergence: force norm relative
                rnorm = np.linalg.norm(rfree)
                if it == 0:
                    rnorm0 = max(rnorm, 1e-9)
                if rnorm < 5e-5 or (it > 0 and rnorm < 1e-7 * rnorm0):
                    break
                K = self.stiffness(D)
                Kff = K[free][:, free]
                du_free = spla.spsolve(Kff.tocsc(), rfree)
                du = np.zeros(self.ndof)
                du[free] = du_free
                u += du
            else:
                print(f"step {step} delta {delta}: Newton did not converge, rnorm={rnorm:.3e}")
            # commit
            self.sig = sig_new
            self.eps = eps_new
            f_int = self.internal_force(self.sig)
            P = np.sum(f_int[left_ux])
            results.append((delta, P))
            if verbose:
                print(f"step {step:3d} delta={delta:+.4f} P={P:8.3f} iters={it+1} rnorm={rnorm:.2e} t={time.time()-t0:.1f}s")
        return results


if __name__ == '__main__':
    nx = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    ny = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    c = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
    fe = FE(nx=nx, ny=ny, L=20.0, H=5.0, c=c)
    # Active: wall away (negative)
    act_disps = -np.array([0.002, 0.004, 0.006, 0.008, 0.010, 0.015, 0.02, 0.03, 0.05])
    print('--- ACTIVE ---')
    ra = fe.run(act_disps)
    # Passive fresh
    fe2 = FE(nx=nx, ny=ny, L=20.0, H=5.0, c=c)
    pas_disps = np.array([0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50])
    print('--- PASSIVE ---')
    rp = fe2.run(pas_disps)
