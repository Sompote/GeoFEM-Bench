#!/usr/bin/env python3
"""Axisymmetric Q4 finite-element triaxial compression test with an
elastic-perfectly plastic Mohr-Coulomb model (compression positive internally).

Problem parameters from instruction.md:
  E = 20000 kPa, nu = 0.3, c' = 10 kPa, phi' = 30 deg, dilatancy psi = 0.
  Isotropic consolidation to 100 kPa, then constant cell pressure 100 kPa
  and axial compression to failure (smooth ends, displacement controlled).

The code uses a triaxial-compression invariant formulation for the Mohr-Coulomb
return mapping (non-associated, psi=0 -> zero plastic volumetric strain), which
is exact for the axisymmetric smooth-end triaxial test.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

# ----------------------------- parameters ---------------------------------
E = 20000.0           # kPa
nu = 0.3
c = 10.0              # kPa
phi = np.deg2rad(30.0)
psi = 0.0             # dilatancy angle (deg -> 0)
p_cell = 100.0        # kPa

K = E / (3.0 * (1.0 - 2.0 * nu))
G = E / (2.0 * (1.0 + nu))
lam = K - 2.0 * G / 3.0

sinphi = np.sin(phi)
cosphi = np.cos(phi)
# Mohr-Coulomb in triaxial compression: f = q - M p - k = 0
M = 6.0 * sinphi / (3.0 - sinphi)
k_coh = 6.0 * c * cosphi / (3.0 - sinphi)

# analytical reference (for verification/plot)
q_exact = 2.0 * c * np.cos(phi) / (1.0 - np.sin(phi)) \
          + 2.0 * p_cell * np.sin(phi) / (1.0 - np.sin(phi))

# isotropic elastic matrix in ordering [eps_r, eps_z, eps_theta, gamma_rz]
D_el = np.zeros((4, 4))
Dn = np.array([[lam + 2 * G, lam, lam],
               [lam, lam + 2 * G, lam],
               [lam, lam, lam + 2 * G]])
D_el[:3, :3] = Dn
D_el[3, 3] = G

# consistent tangent for plastic loading (psi=0, triaxial compression)
D_pl = np.zeros((4, 4))
az = K * (1.0 + 2.0 * M / 3.0)
ar = K * (1.0 - M / 3.0)
# rows: [sigma_r, sigma_z, sigma_theta]
D_pl[0, :3] = ar
D_pl[1, :3] = az
D_pl[2, :3] = ar
D_pl[3, 3] = G


def node_mesh(nr, nz, R=0.05, H=0.10):
    """Structured rectangular Q4 mesh over r in [0,R], z in [0,H]."""
    r = np.linspace(0.0, R, nr + 1)
    z = np.linspace(0.0, H, nz + 1)
    nodes = np.zeros(((nr + 1) * (nz + 1), 2))
    idx = lambda i, j: j * (nr + 1) + i
    for j in range(nz + 1):
        for i in range(nr + 1):
            nodes[idx(i, j)] = [r[i], z[j]]
    elems = []
    for j in range(nz):
        for i in range(nr):
            n1 = idx(i, j)
            n2 = idx(i + 1, j)
            n3 = idx(i + 1, j + 1)
            n4 = idx(i, j + 1)
            elems.append([n1, n2, n3, n4])
    return nodes, np.array(elems, dtype=int)


def shape_Q4(xi, eta):
    N = 0.25 * np.array([(1 - xi) * (1 - eta),
                         (1 + xi) * (1 - eta),
                         (1 + xi) * (1 + eta),
                         (1 - xi) * (1 + eta)])
    dN_dxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
    dN_deta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
    return N, dN_dxi, dN_deta


GP = [(-1 / np.sqrt(3), -1 / np.sqrt(3)),
      (1 / np.sqrt(3), -1 / np.sqrt(3)),
      (1 / np.sqrt(3), 1 / np.sqrt(3)),
      (-1 / np.sqrt(3), 1 / np.sqrt(3))]


def element_kinematics(xy, xi, eta):
    N, dN_dxi, dN_deta = shape_Q4(xi, eta)
    r = N @ xy[:, 0]
    z = N @ xy[:, 1]
    J = np.array([[dN_dxi @ xy[:, 0], dN_dxi @ xy[:, 1]],
                  [dN_deta @ xy[:, 0], dN_deta @ xy[:, 1]]])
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
    return B, r, detJ, N, dN_dxi, dN_deta


def boundary_forces(nodes, elements, nr, nz, R, p):
    """Consistent nodal loads (tension-positive internal force sign convention:
    F_ext = integral N^T t dA with t the applied traction).
    Lateral pressure p on r=R is traction [-p, 0] in (r,z).
    """
    ndof = 2 * len(nodes)
    F = np.zeros(ndof)
    idx = lambda i, j: j * (nr + 1) + i
    # lateral boundary r = R (i = nr), vertical edges
    for j in range(nz):
        n1 = idx(nr, j)
        n2 = idx(nr, j + 1)
        z1, z2 = nodes[n1, 1], nodes[n2, 1]
        L = abs(z2 - z1)
        for xi in (-1 / np.sqrt(3), 1 / np.sqrt(3)):
            N1 = 0.5 * (1 - xi)
            N2 = 0.5 * (1 + xi)
            w = 1.0
            # dA = 2*pi*R * (L/2 dxi)
            fac = 2 * np.pi * R * (L / 2.0) * w
            F[2 * n1] += N1 * (-p) * fac
            F[2 * n2] += N2 * (-p) * fac
    return F


def top_pressure_forces(nodes, nr, R, p):
    """Vertical pressure p on the top face z=H (traction -p in z, compression)."""
    F = np.zeros(2 * len(nodes))
    j = None
    # find top nodes
    zmax = nodes[:, 1].max()
    for i in range(nr):
        # nodes along top row: find indices with z==zmax and r equal grid
        pass
    # use structured ordering: top row indices are nz*(nr+1)+i
    nz = int(round(len(nodes) / (nr + 1))) - 1
    for i in range(nr):
        n1 = nz * (nr + 1) + i
        n2 = nz * (nr + 1) + i + 1
        r1, r2 = nodes[n1, 0], nodes[n2, 0]
        L = abs(r2 - r1)
        for xi in (-1 / np.sqrt(3), 1 / np.sqrt(3)):
            N1 = 0.5 * (1 - xi)
            N2 = 0.5 * (1 + xi)
            r_gp = N1 * r1 + N2 * r2
            fac = 2 * np.pi * r_gp * (L / 2.0)
            F[2 * n1 + 1] += N1 * (-p) * fac
            F[2 * n2 + 1] += N2 * (-p) * fac
    return F


class Model:
    def __init__(self, nr, nz, R=0.05, H=0.10):
        self.nr, self.nz = nr, nz
        self.R, self.H = R, H
        self.nodes, self.elems = node_mesh(nr, nz, R, H)
        self.ne = len(self.elems)
        self.nn = len(self.nodes)
        self.ndof = 2 * self.nn
        # Gauss point data: order elem -> gp
        self.ngp = self.ne * 4
        self.eps_q_p = np.zeros(self.ngp)  # compression-positive plastic deviatoric strain
        self.gp_elem = np.repeat(np.arange(self.ne), 4)
        # precompute B, weight, r, gp global coords
        self.Bs = []
        self.ws = []
        self.gp_r = []
        self.gp_coords = []
        for e in range(self.ne):
            xy = self.nodes[self.elems[e]]
            for (xi, eta) in GP:
                B, r, detJ, N, _, _ = element_kinematics(xy, xi, eta)
                self.Bs.append(B)
                self.ws.append(2 * np.pi * r * detJ)
                self.gp_r.append(r)
                self.gp_coords.append([r, N @ xy[:, 1]])
        self.Bs = np.array(self.Bs)
        self.ws = np.array(self.ws)
        self.gp_coords = np.array(self.gp_coords)
        # global strain-displacement assembly matrix? Assemble per element

    def assemble(self, u, D_tangent=True, commit=False, plastic_freeze=None):
        """Compute internal force, global tangent, stress at GPs.
        eps_q_p are the converged plastic strains at start of step."""
        Fint = np.zeros(self.ndof)
        rows, cols, vals = [], [], []
        stresses = np.zeros((self.ngp, 4))
        tangents = np.zeros((self.ngp, 4, 4))
        eps_q_p_new = self.eps_q_p.copy()
        # per element local dofs
        for e in range(self.ne):
            edofs = np.zeros(8, dtype=int)
            for a in range(4):
                n = self.elems[e, a]
                edofs[2 * a] = 2 * n
                edofs[2 * a + 1] = 2 * n + 1
            ue = u[edofs]
            Ke = np.zeros((8, 8))
            fe = np.zeros(8)
            for q in range(4):
                g = e * 4 + q
                B = self.Bs[g]
                w = self.ws[g]
                eps = B @ ue  # tension-positive [er,ez,etheta,gamma]
                # convert normal strains to compression-positive
                e_r = -eps[0]
                e_z = -eps[1]
                e_theta = -eps[2]
                e_v = e_r + e_z + e_theta
                e_q = (2.0 / 3.0) * (e_z - 0.5 * (e_r + e_theta))
                p = K * e_v
                q_trial = 3.0 * G * (e_q - self.eps_q_p[g])
                f = q_trial - M * p - k_coh
                if f > 0.0:
                    dlam = f / (3.0 * G)
                    q = M * p + k_coh
                    eps_q_p_new[g] = self.eps_q_p[g] + dlam
                    D = D_pl
                    plastic = True
                else:
                    q = q_trial
                    D = D_el
                    plastic = False
                s_r = p - q / 3.0
                s_z = p + 2.0 * q / 3.0
                s_theta = s_r
                # convert compression-positive stress back to tension-positive
                sig_r = -s_r
                sig_z = -s_z
                sig_theta = -s_theta
                tau_rz = G * eps[3]  # elastic shear
                sig = np.array([sig_r, sig_z, sig_theta, tau_rz])
                stresses[g] = sig
                tangents[g] = D
                fe += w * (B.T @ sig)
                Ke += w * (B.T @ D @ B)
            Fint[edofs] += fe
            # assemble global sparse matrix
            for a in range(8):
                for b in range(8):
                    if Ke[a, b] != 0.0:
                        rows.append(edofs[a])
                        cols.append(edofs[b])
                        vals.append(Ke[a, b])
        Kgl = coo_matrix((vals, (rows, cols)), shape=(self.ndof, self.ndof)).tocsc()
        if commit:
            self.eps_q_p = eps_q_p_new
        return Fint, Kgl, stresses, tangents, eps_q_p_new

    def boundary_dofs(self):
        idx = lambda i, j: j * (self.nr + 1) + i
        fixed = {}
        # axis r=0: u_r=0
        for j in range(self.nz + 1):
            fixed[2 * idx(0, j)] = 0.0
        # bottom z=0: u_z=0
        for i in range(self.nr + 1):
            fixed[2 * idx(i, 0) + 1] = 0.0
        # top z=H: u_z prescribed (store indices)
        top_z = [2 * idx(i, self.nz) + 1 for i in range(self.nr + 1)]
        return fixed, top_z


def solve_linear(Kmat, Fext, fixed_values, prescribed):
    """Solve K u = Fext with fixed/prescribed DOFs."""
    n = Kmat.shape[0]
    vals = dict(fixed_values)
    vals.update(prescribed)
    pres = np.array(sorted(vals.keys()), dtype=int)
    free = np.array([i for i in range(n) if i not in vals], dtype=int)
    u = np.zeros(n)
    for d, v in vals.items():
        u[d] = v
    rhs = Fext[free] - Kmat[free, :][:, pres] @ u[pres]
    Kff = Kmat[free, :][:, free]
    u[free] = spsolve(Kff, rhs)
    return u


def run_fem(nr=4, nz=8, nsteps=40, delta_strain_max=0.03, verbose=False):
    R, H = 0.05, 0.10
    model = Model(nr, nz, R, H)
    fixed, top_z = model.boundary_dofs()
    F_lat = boundary_forces(model.nodes, model.elems, nr, nz, R, p_cell)
    F_top = top_pressure_forces(model.nodes, nr, R, p_cell)
    Fext_cons = F_lat + F_top
    # Stage 1: isotropic consolidation (elastic)
    Fint, Kgl, stresses, tangents, _ = model.assemble(np.zeros(model.ndof), commit=False)
    # linear elastic: K is constant, use assemble tangent directly
    # Kgl from initial zero strain is elastic
    u_cons = solve_linear(Kgl, Fext_cons, fixed, {})
    # Verify stresses: assemble at u_cons
    Fint, Kgl, stresses, tangents, epnew = model.assemble(u_cons, commit=True)
    # check equilibrium free residual
    # top displacement
    u_top_cons = np.mean([u_cons[d] for d in top_z])
    # average stress at GPs
    sig_avg = stresses.mean(axis=0)
    if verbose:
        print(f"consolidation: sig_r={sig_avg[0]:.4f}, sig_z={sig_avg[1]:.4f}, "
              f"sig_theta={sig_avg[2]:.4f}, u_top={u_top_cons:.6e}")
    # Stage 2: shear by increasing top axial compression displacement
    u = u_cons.copy()
    # add tiny regularization to tangent? use exact with small elastic blend if needed
    top_vals_cons = u_top_cons
    # We'll store results
    hist_axial_strain = []
    hist_q = []
    hist_reaction_q = []
    # additional compression in length: top z displacement decreases from u_top_cons
    # delta_total = delta_strain_max * H
    delta_max = delta_strain_max * H
    # helper to solve nonlinear step for target top displacement
    def equilibrium_solve(u_init, target_top, plastic_start_eps=None, tol=1e-7, maxit=30):
        # freeze plastic strain at start of step (stored in model.eps_q_p)
        u = u_init.copy()
        for d in top_z:
            u[d] = target_top
        # fixed values dict for other Dirichlet
        prescribed = {d: target_top for d in top_z}
        for it in range(maxit):
            Fint, Kgl, stresses, tangents, epnew = model.assemble(u, commit=False)
            Rvec = Fint - F_lat  # no top pressure in shearing
            # only free dofs residual
            all_fixed = dict(fixed)
            all_fixed.update(prescribed)
            free = np.array([i for i in range(model.ndof) if i not in all_fixed], dtype=int)
            res = Rvec[free]
            normres = np.linalg.norm(res)
            if verbose and it < 2:
                print(f"  it {it}: |R|={normres:.3e}")
            if normres < tol:
                # commit plastic strain
                model.eps_q_p = epnew
                return u, stresses, Fint, epnew, True, it
            # solve Kff du = -res; regularize if needed
            Kff = Kgl[free, :][:, free].tocsc()
            # add tiny diagonal to avoid singular matrix during Newton if necessary
            # Note: tangent is exact rank-deficient in isochoric plastic modes.
            # add a small elastic regularization only to Jacobian (not residual)
            reg = 0.0
            Kff = Kff + reg * coo_matrix((np.ones(len(free)), (np.arange(len(free)), np.arange(len(free)))),
                                          shape=Kff.shape).tocsc()
            du_free = spsolve(Kff, -res)
            du = np.zeros(model.ndof)
            du[free] = du_free
            # update u free only
            u[free] += du_free
            # line search? simple full step
            # enforce top fixed
            for d in top_z:
                u[d] = target_top
            if np.linalg.norm(du_free) < 1e-12 * (1 + np.linalg.norm(u)):
                Fint, Kgl, stresses, tangents, epnew = model.assemble(u, commit=False)
                model.eps_q_p = epnew
                return u, stresses, Fint, epnew, True, it + 1
        # not converged
        return u, stresses, Fint, epnew, False, maxit

    # For each step, target top displacement = u_top_cons - delta
    for step in range(1, nsteps + 1):
        delta = delta_max * step / nsteps
        target_top = top_vals_cons - delta
        u, stresses, Fint, epnew, ok, it = equilibrium_solve(u, target_top)
        if verbose:
            print(f"step {step}/{nsteps} delta_strain={delta/H:.4e} "
                  f"q_gp={(-stresses[:,1].mean()+stresses[:,0].mean()):.4f} ok={ok} it={it}")
        q_gp = -stresses[:, 1].mean() - (-stresses[:, 0].mean())  # s_z - s_r
        # reaction at top z-dofs
        # Fint at top includes only internal; external lateral pressure has no z comp
        # reaction force on sample needed = Fint? Use sum Fint z over top nodes
        idx_top = [d for d in top_z if True]
        # need nodal participation not simple sum because corner nodes also carry lateral pressure? z only no.
        # top axial force = sum of Fint_z at top nodes? Internal nodal forces at top
        # Actually equilibrium at top nodes with prescribed u_z: Fint - Fext = reaction.
        # Fext z at top nodes = 0 (lateral pressure is radial). So reaction = Fint_z.
        Ftop_sum = sum(Fint[d] for d in top_z)
        area = np.pi * R * R
        sigma_axial_comp = -Ftop_sum / area
        q_reaction = sigma_axial_comp - p_cell
        axial_strain_comp = (u_top_cons - target_top) / H
        hist_axial_strain.append(axial_strain_comp)
        hist_q.append(q_gp)
        hist_reaction_q.append(q_reaction)
    return {
        "nr": nr, "nz": nz, "nsteps": nsteps,
        "hist_axial_strain": np.array(hist_axial_strain),
        "hist_q": np.array(hist_q),
        "hist_reaction_q": np.array(hist_reaction_q),
        "q_failure_gp": hist_q[-1],
        "q_failure_reaction": hist_reaction_q[-1],
        "u_cons": u_cons,
        "model": model,
        "stresses_final": stresses,
        "q_exact": q_exact,
    }


if __name__ == "__main__":
    print(f"Analytic q_failure = {q_exact:.6f} kPa")
    for (nr, nz) in [(1, 1), (2, 4), (4, 8)]:
        res = run_fem(nr, nz, nsteps=30, delta_strain_max=0.03, verbose=False)
        print(f"mesh {nr}x{nz}: q_gp={res['q_failure_gp']:.6f}  "
              f"q_reaction={res['q_failure_reaction']:.6f}  "
              f"exact={q_exact:.6f}  err={res['q_failure_gp']-q_exact:.3e}")
