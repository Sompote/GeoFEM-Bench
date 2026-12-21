"""3D quarter-model coupled consolidation FE solver for Muar embankment."""
import json, time, sys, os, gc
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from soft_soil import soft_soil_update, M_from_phi, elastic_D
from mc_model import mc_update, mc_update_tangent

GAMMA_W = 9.81
K_W = 2.2e6
POROSITY = 0.5
S_STORAGE = POROSITY / K_W


def load_problem(path='../data/problem.json'):
    with open(path) as f:
        return json.load(f)


def graded_coords_1d(level='coarse'):
    # Soil vertical coordinates top-down: z=0 at row 0, -22.5 at last soil row
    def add(z0, z1, n):
        pts = np.linspace(z0, z1, n + 1)[1:]
        return list(pts)
    if level == 'coarse':
        z = [0.0]
        z += [-0.8, -1.4, -2.0]
        z += add(-2.0, -8.3, 3)
        z += add(-8.3, -17.8, 4)
        z += add(-17.8, -22.5, 2)
        x = np.array([0.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0,
                      26.0, 34.0, 46.0, 62.0, 80.0], dtype=float)
        y = np.array([0.0, 4.0, 8.0, 12.0, 16.0, 20.0, 24.0, 28.0, 32.0,
                      36.0, 40.0, 44.5, 52.0, 64.0, 85.0], dtype=float)
    elif level == 'medium':
        z = [0.0]
        z += [-0.5, -0.8, -1.4, -2.0]
        z += add(-2.0, -8.3, 4)
        z += add(-8.3, -17.8, 4)
        z += add(-17.8, -22.5, 2)
        x = np.array([0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0,
                      18.0, 20.0, 25.0, 32.0, 42.0, 58.0, 80.0], dtype=float)
        y = np.array([0.0, 3.0, 6.0, 9.0, 12.0, 15.0, 18.0, 21.0, 24.0,
                      27.0, 30.0, 33.0, 36.0, 39.0, 42.0, 44.5, 50.0,
                      60.0, 85.0], dtype=float)
    else:
        raise ValueError(level)
    z_soil = np.array(z, dtype=float)
    z_fill = np.arange(0.5, 7.0 + 1e-9, 0.5)
    z_all = np.concatenate([z_soil, z_fill])
    return x, y, z_soil, z_fill, z_all


def build_mesh_3d(prob, level='coarse'):
    x, y, z_soil, z_fill, z_all = graded_coords_1d(level)
    # Make z layer boundaries exact (should be from graded coords)
    nx, ny, nz_soil, nz_all = len(x), len(y), len(z_soil), len(z_all)
    X, Y, Z = np.meshgrid(x, y, z_all, indexing='ij')  # shape (nx,ny,nz)
    # flatten with node id = (iz*ny + iy)*nx + ix
    # easier build node coords from grid:
    Xg, Yg, Zg = np.meshgrid(x, y, z_all, indexing='ij')  # (nx,ny,nz)
    # reorder to (nz,ny,nx)
    nodes = np.zeros((nz_all, ny, nx, 3))
    XX, YY, ZZ = np.meshgrid(x, y, z_all, indexing='ij')
    # XX[i,j,k]=x[i]; transpose to (k,j,i)
    nodes[:, :, :, 0] = np.transpose(XX, (2, 1, 0))
    nodes[:, :, :, 1] = np.transpose(YY, (2, 1, 0))
    nodes[:, :, :, 2] = np.transpose(ZZ, (2, 1, 0))
    nodes = nodes.reshape(-1, 3)
    nid = lambda iz, iy, ix: (iz * ny + iy) * nx + ix

    elems = []
    kind = []
    mat = []
    lift = []
    cent = []
    # soil elements: iz=0..nz_soil-2; row iz+1 is lower z
    for iz in range(nz_soil - 1):
        z_hi = z_soil[iz]
        z_lo = z_soil[iz + 1]
        zc = 0.5 * (z_hi + z_lo)
        if zc > -2.0:
            mid = 0
        elif zc > -8.3:
            mid = 1
        elif zc > -17.8:
            mid = 2
        else:
            mid = 3
        for iy in range(ny - 1):
            yc = 0.5 * (y[iy] + y[iy + 1])
            for ix in range(nx - 1):
                xc = 0.5 * (x[ix] + x[ix + 1])
                # 8-node ordering: bottom face zmin row iz+1, top face zmax row iz
                b = iz + 1
                t = iz
                e = [nid(b, iy, ix), nid(b, iy, ix + 1),
                     nid(b, iy + 1, ix + 1), nid(b, iy + 1, ix),
                     nid(t, iy, ix), nid(t, iy, ix + 1),
                     nid(t, iy + 1, ix + 1), nid(t, iy + 1, ix)]
                elems.append(e)
                kind.append('soil')
                mat.append(mid)
                lift.append(0)
                cent.append((xc, yc, zc))
    # fill elements, 14 lifts
    for k in range(1, 15):
        z_bot = 0.5 * (k - 1)
        z_top = 0.5 * k
        zc = 0.5 * (z_bot + z_top)
        brow = 0 if k == 1 else nz_soil + (k - 2)
        trow = nz_soil + (k - 1)
        xmax = 20.0 - 2.0 * zc
        ymax = 45.0 - 2.0 * zc
        for iy in range(ny - 1):
            yc = 0.5 * (y[iy] + y[iy + 1])
            if yc >= ymax - 1e-9:
                continue
            for ix in range(nx - 1):
                xc = 0.5 * (x[ix] + x[ix + 1])
                if xc >= xmax - 1e-9:
                    continue
                e = [nid(brow, iy, ix), nid(brow, iy, ix + 1),
                     nid(brow, iy + 1, ix + 1), nid(brow, iy + 1, ix),
                     nid(trow, iy, ix), nid(trow, iy, ix + 1),
                     nid(trow, iy + 1, ix + 1), nid(trow, iy + 1, ix)]
                elems.append(e)
                kind.append('fill')
                mat.append(4)
                lift.append(k)
                cent.append((xc, yc, zc))
    elems = np.array(elems, dtype=np.int32)
    kind = np.array(kind)
    mat = np.array(mat, dtype=np.int32)
    lift = np.array(lift, dtype=np.int32)
    cent = np.array(cent, dtype=float)
    return nodes, elems, kind, mat, lift, cent


def shape_functions_3d(nodes, elements):
    ne = elements.shape[0]
    gp = 1.0 / np.sqrt(3.0)
    # 8 gauss points ordering
    gp_pts = []
    for xi in (-gp, gp):
        for eta in (-gp, gp):
            for zeta in (-gp, gp):
                gp_pts.append((xi, eta, zeta))
    xi_n = np.array([-1, 1, 1, -1, -1, 1, 1, -1], dtype=float)
    eta_n = np.array([-1, -1, 1, 1, -1, -1, 1, 1], dtype=float)
    zeta_n = np.array([-1, -1, -1, -1, 1, 1, 1, 1], dtype=float)

    B = np.zeros((ne, 8, 6, 24))
    Bv = np.zeros((ne, 8, 24))
    Nmat = np.zeros((ne, 8, 8))
    dNdx_all = np.zeros((ne, 8, 8))
    dNdy_all = np.zeros((ne, 8, 8))
    dNdz_all = np.zeros((ne, 8, 8))
    wdet = np.zeros((ne, 8))
    gp_coords = np.zeros((ne, 8, 3))

    coords = nodes[elements]  # (ne,8,3)
    x = coords[:, :, 0]; y = coords[:, :, 1]; z = coords[:, :, 2]
    for g, (xi, eta, zeta) in enumerate(gp_pts):
        N = 0.125 * (1 + xi * xi_n) * (1 + eta * eta_n) * (1 + zeta * zeta_n)
        dN_dxi = 0.125 * xi_n * (1 + eta * eta_n) * (1 + zeta * zeta_n)
        dN_deta = 0.125 * eta_n * (1 + xi * xi_n) * (1 + zeta * zeta_n)
        dN_dzeta = 0.125 * zeta_n * (1 + xi * xi_n) * (1 + eta * eta_n)
        # J[a,b] = d x_a / d xi_b
        J00 = np.sum(dN_dxi[None, :] * x, axis=1)
        J01 = np.sum(dN_dxi[None, :] * y, axis=1)
        J02 = np.sum(dN_dxi[None, :] * z, axis=1)
        J10 = np.sum(dN_deta[None, :] * x, axis=1)
        J11 = np.sum(dN_deta[None, :] * y, axis=1)
        J12 = np.sum(dN_deta[None, :] * z, axis=1)
        J20 = np.sum(dN_dzeta[None, :] * x, axis=1)
        J21 = np.sum(dN_dzeta[None, :] * y, axis=1)
        J22 = np.sum(dN_dzeta[None, :] * z, axis=1)
        det = (J00 * (J11 * J22 - J12 * J21)
               - J01 * (J10 * J22 - J12 * J20)
               + J02 * (J10 * J21 - J11 * J20))
        if np.any(det <= 0):
            print('Warning nonpositive det in 3D', det.min(), np.sum(det <= 0))
        inv00 = (J11 * J22 - J12 * J21) / det
        inv01 = (J02 * J21 - J01 * J22) / det
        inv02 = (J01 * J12 - J02 * J11) / det
        inv10 = (J12 * J20 - J10 * J22) / det
        inv11 = (J00 * J22 - J02 * J20) / det
        inv12 = (J02 * J10 - J00 * J12) / det
        inv20 = (J10 * J21 - J11 * J20) / det
        inv21 = (J01 * J20 - J00 * J21) / det
        inv22 = (J00 * J11 - J01 * J10) / det
        # inv = J^{-1}; grad_x = inv^T grad_xi? Wait grad_ξ = J^T grad_x => grad_x = J^{-T} grad_ξ
        # (J^{-T})_{a,b} = J^{-1}_{b,a}
        # component a: sum_b J^{-1}_{b,a} dN_dξ_b
        dNdx = inv00[:, None] * dN_dxi[None, :] + inv10[:, None] * dN_deta[None, :] + inv20[:, None] * dN_dzeta[None, :]
        dNdy = inv01[:, None] * dN_dxi[None, :] + inv11[:, None] * dN_deta[None, :] + inv21[:, None] * dN_dzeta[None, :]
        dNdz = inv02[:, None] * dN_dxi[None, :] + inv12[:, None] * dN_deta[None, :] + inv22[:, None] * dN_dzeta[None, :]
        Nmat[:, g, :] = N[None, :]
        dNdx_all[:, g, :] = dNdx
        dNdy_all[:, g, :] = dNdy
        dNdz_all[:, g, :] = dNdz
        wdet[:, g] = np.abs(det) * 1.0
        for i in range(8):
            # strain rows: exx,eyy,ezz,gxy,gyz,gzx
            B[:, g, 0, 3 * i] = dNdx[:, i]
            B[:, g, 1, 3 * i + 1] = dNdy[:, i]
            B[:, g, 2, 3 * i + 2] = dNdz[:, i]
            B[:, g, 3, 3 * i] = dNdy[:, i]
            B[:, g, 3, 3 * i + 1] = dNdx[:, i]
            B[:, g, 4, 3 * i + 1] = dNdz[:, i]
            B[:, g, 4, 3 * i + 2] = dNdy[:, i]
            B[:, g, 5, 3 * i + 2] = dNdx[:, i]
            B[:, g, 5, 3 * i] = dNdz[:, i]
            Bv[:, g, 3 * i] = dNdx[:, i]
            Bv[:, g, 3 * i + 1] = dNdy[:, i]
            Bv[:, g, 3 * i + 2] = dNdz[:, i]
        gp_coords[:, g, 0] = np.sum(N[None, :] * x, axis=1)
        gp_coords[:, g, 1] = np.sum(N[None, :] * y, axis=1)
        gp_coords[:, g, 2] = np.sum(N[None, :] * z, axis=1)
    return dict(B=B, Bv=Bv, Nmat=Nmat, dNdx=dNdx_all, dNdy=dNdy_all, dNdz=dNdz_all,
                wdet=wdet, gp_coords=gp_coords)


class Model3D:
    def __init__(self, prob, level='coarse'):
        self.prob = prob
        t0 = time.time()
        self.nodes, self.elements, self.kind, self.mat, self.lift, self.cent = build_mesh_3d(prob, level)
        self.ne = self.elements.shape[0]
        self.nnode = self.nodes.shape[0]
        print(f"mesh: {self.nnode} nodes, {self.ne} elems built in {time.time()-t0:.1f}s")
        t0 = time.time()
        self.mesh = shape_functions_3d(self.nodes, self.elements)
        print(f"shape functions in {time.time()-t0:.1f}s")
        self.soil_mask = (self.kind == 'soil')
        self.fill_mask = (self.kind == 'fill')
        self.soil_elems = np.where(self.soil_mask)[0]
        self.fill_elems = np.where(self.fill_mask)[0]
        self.nsoil = len(self.soil_elems)
        self.nfill = len(self.fill_elems)
        mats = prob['materials']
        self.fill_E = mats[4].get('e', mats[4].get('E', 5100.0))
        self.fill_nu = mats[4]['nu']
        self.fill_c = mats[4]['c']
        self.fill_phi = mats[4]['phi']
        self.fill_psi = mats[4].get('psi', 0.0)
        self.soil_local = -np.ones(self.ne, dtype=np.int32)
        self.soil_local[self.soil_elems] = np.arange(self.nsoil)
        self.fill_local = -np.ones(self.ne, dtype=np.int32)
        self.fill_local[self.fill_elems] = np.arange(self.nfill)

        z = self.nodes[:, 2]
        x = self.nodes[:, 0]
        y = self.nodes[:, 1]
        soil_nodes = np.where(z <= 1e-9)[0]
        self.soil_nodes = soil_nodes
        self.nsoil_nodes = len(soil_nodes)
        self.nsoil_node_index = -np.ones(self.nnode, dtype=np.int32)
        self.nsoil_node_index[soil_nodes] = np.arange(self.nsoil_nodes)

        self.nu_global = 3 * self.nnode
        self.np_global = self.nsoil_nodes
        self.elem_udof = np.zeros((self.ne, 24), dtype=np.int32)
        for i in range(8):
            for c in range(3):
                self.elem_udof[:, 3 * i + c] = 3 * self.elements[:, i] + c
        self.elem_pdof = np.zeros((self.nsoil, 8), dtype=np.int32)
        for i in range(8):
            nid = self.elements[self.soil_elems, i]
            self.elem_pdof[:, i] = self.nsoil_node_index[nid]

        # fixed BCs
        self.fixed_u = np.zeros(self.nu_global, dtype=bool)
        eps = 1e-9
        for i in range(self.nnode):
            xi, yi, zi = x[i], y[i], z[i]
            if abs(xi) < eps:
                self.fixed_u[3 * i] = True
            if abs(yi) < eps:
                self.fixed_u[3 * i + 1] = True
            if abs(xi - 80.0) < eps:
                self.fixed_u[3 * i] = True
            if abs(yi - 85.0) < eps:
                self.fixed_u[3 * i + 1] = True
            if abs(zi + 22.5) < eps:
                self.fixed_u[3 * i] = True
                self.fixed_u[3 * i + 1] = True
                self.fixed_u[3 * i + 2] = True
        self.fixed_p = np.zeros(self.np_global, dtype=bool)
        for idx, nid in enumerate(self.soil_nodes):
            if abs(self.nodes[nid, 2]) < eps:
                self.fixed_p[idx] = True

        t0 = time.time()
        self.initialize_soil_state()
        self.initialize_matrices()
        print(f"matrices in {time.time()-t0:.1f}s")
        self.sig_soil = self.sig0_soil.copy()
        self.pc_soil = self.pc0_soil.copy()
        self.sig_fill = np.zeros((self.nfill * 8, 6))
        self.p_committed = np.zeros(self.np_global)
        self.u_committed = np.zeros(self.nu_global)

    def initialize_soil_state(self):
        prob = self.prob
        mats = prob['materials']
        elems = self.soil_elems
        gx = self.mesh['gp_coords'][elems, :, 0].ravel()
        gy = self.mesh['gp_coords'][elems, :, 1].ravel()
        gz = self.mesh['gp_coords'][elems, :, 2].ravel()
        mat_elem = self.mat[elems]
        mat_gp = np.repeat(mat_elem, 8)
        gamma = np.array([mats[i]['gamma_unsat'] for i in range(4)])
        pop = np.array([mats[i]['soft_soil']['pop'] for i in range(4)])
        ocr = np.array([mats[i]['soft_soil']['ocr'] for i in range(4)])
        k0nc = np.array([mats[i]['soft_soil']['k0_nc'] for i in range(4)])
        phi = np.array([mats[i]['phi'] for i in range(4)])
        Mmat = np.array([M_from_phi(p) for p in phi])
        ztop = [0.0, -2.0, -8.3, -17.8, -22.5]
        # integrate effective vertical stress vectorized per unique z values
        # use loop over gp (27k) is okay in python maybe 0.1s; vectorize with formula
        def sv_eff(z):
            # integrate layer by layer vectorized
            s = np.zeros_like(z)
            # helper integrate segment from z_top to z_bot with special WT -0.8
            def integrate(z0, z1, gam):
                # z0 higher, z1 lower; returns effective stress increment from z0 to z1
                # accounts water table -0.8
                res = np.zeros_like(z)
                # portion above WT
                zmid = np.maximum(z1, -0.8)
                # active if z0 > -0.8 and z1 < z0
                above_len = np.clip(z0 - zmid, 0.0, None)
                below_len = np.clip(np.minimum(z0, z1) - np.minimum(np.maximum(z1, -0.8), z0), 0.0, None)
                # simpler split based on endpoints
                return None
            # direct per gp vectorized via cumulative integration using layer bounds
            # For each layer [z_top, z_bot], portion between z (clamped) and z_top
            for L in range(4):
                za = ztop[L]; zb = ztop[L + 1]
                # only for z below za (z <= za); portion from max(z,zb) to za
                z_low = np.maximum(z, zb)
                valid = z < za
                # integral over segment [z_top_seg=za, z_bot_seg=z_low] when valid
                # split at -0.8
                za_eff = np.minimum(za, z_low)  # dummy
                # integrate gamma*length above -0.8 + (gamma-gw)*length below -0.8
                # segment top=za, bottom=z_low (top > bottom)
                # above WT part: from za down to max(z_low, -0.8), if za > -0.8
                top = np.maximum(z_low, za)  # not used
                # length above = max(0, min(za,?)) : if za > -0.8: min(za,-0.8) - max(z_low,-0.8)? Let's use formula:
                # total segment length Ltot = za - z_low
                Ltot = np.clip(za - z_low, 0.0, None)
                # length below WT: overlap of [z_low, za] with (-inf, -0.8]
                Lbelow = np.clip((-0.8) - z_low, 0.0, None)
                # but cannot exceed Ltot and only if za > -0.8? clip to [0, Ltot]
                Lbelow = np.minimum(np.maximum((-0.8) - z_low, 0.0), Ltot)
                Labove = Ltot - Lbelow
                s += valid * (gamma[L] * Labove + (gamma[L] - GAMMA_W) * Lbelow)
            return s
        sv = sv_eff(gz)
        K0_gp = k0nc[mat_gp]
        sh = K0_gp * sv
        p0 = (sv + 2 * sh) / 3.0
        q0 = sv - sh
        M_gp = Mmat[mat_gp]
        pc = p0 + q0 * q0 / (M_gp * M_gp * np.maximum(p0, 1e-9))
        sp = np.where(pop[mat_gp] > 0, sv + pop[mat_gp], ocr[mat_gp] * sv)
        ratio = np.where(sv > 1e-8, sp / sv, 1.0)
        pc = pc * ratio
        sig0 = np.zeros((len(gz), 6))
        sig0[:, 0] = -sh
        sig0[:, 1] = -sh
        sig0[:, 2] = -sv
        self.sig0_soil = sig0
        self.pc0_soil = pc
        self.pars_soil = {}
        self.pars_soil['lambda_s'] = np.array([mats[m]['soft_soil']['lambda_s'] for m in mat_gp])
        self.pars_soil['kappa_s'] = np.array([mats[m]['soft_soil']['kappa_s'] for m in mat_gp])
        self.pars_soil['M'] = M_from_phi(np.array([mats[m]['phi'] for m in mat_gp]))
        self.pars_soil['nu_ur'] = np.array([mats[m]['soft_soil']['nu_ur'] for m in mat_gp])
        self.gp_z = gz; self.gp_x = gx; self.gp_y = gy
        self.mat_gp = mat_gp

    def initialize_matrices(self):
        mesh = self.mesh
        elems = self.soil_elems
        B = mesh['B'][elems]
        Bv = mesh['Bv'][elems]
        Nmat = mesh['Nmat'][elems]
        dNdx = mesh['dNdx'][elems]
        dNdy = mesh['dNdy'][elems]
        dNdz = mesh['dNdz'][elems]
        wdet = mesh['wdet'][elems]
        nsoil = self.nsoil
        mats = self.prob['materials']
        mat_e = self.mat[elems]
        kh_e = np.array([mats[m]['k_h'] for m in mat_e])[:, None]
        kv_e = np.array([mats[m]['k_v'] for m in mat_e])[:, None]
        # Q_e (nsoil, 8p, 24u) = sum_g N[a] Bv[i] w
        Q_e = np.einsum('ega,egi,eg->eai', Nmat, Bv, wdet)
        # M_e
        M_e = np.einsum('ega,egb,eg->eab', Nmat, Nmat, wdet)
        # flow H: k_h isotropic horizontal x,y and k_v vertical z
        H_e = (np.einsum('ega,egb,eg->eab', dNdx, dNdx, wdet * kh_e / GAMMA_W)
               + np.einsum('ega,egb,eg->eab', dNdy, dNdy, wdet * kh_e / GAMMA_W)
               + np.einsum('ega,egb,eg->eab', dNdz, dNdz, wdet * kv_e / GAMMA_W))
        # assemble Q
        rows = np.repeat(self.elem_pdof[:, :, None], 24, axis=2).ravel()
        cols = np.repeat(self.elem_udof[elems][:, None, :], 8, axis=1).ravel()
        self.Q_full = sp.coo_matrix((Q_e.ravel(), (rows, cols)),
                                    shape=(self.np_global, self.nu_global)).tocsc()
        rows = np.repeat(self.elem_pdof[:, :, None], 8, axis=2).ravel()
        cols = np.repeat(self.elem_pdof[:, None, :], 8, axis=1).ravel()
        self.M_full = sp.coo_matrix((M_e.ravel(), (rows, cols)),
                                    shape=(self.np_global, self.np_global)).tocsc()
        self.H_full = sp.coo_matrix((H_e.ravel(), (rows, cols)),
                                    shape=(self.np_global, self.np_global)).tocsc()

        # body force local soil and fill
        gp_coords = mesh['gp_coords']
        Nmat_all = mesh['Nmat']
        wdet_all = mesh['wdet']
        gamma_arr = np.array([mats[i]['gamma_unsat'] for i in range(4)])
        # soil bz per element gp
        bz_soil = np.zeros((nsoil, 8))
        for g in range(8):
            gz = gp_coords[elems, g, 2]
            gam = gamma_arr[mat_e]
            bz_soil[:, g] = -np.where(gz > -0.8, gam, gam - GAMMA_W)
        fbody_soil = np.zeros((nsoil, 8, 3))
        for g in range(8):
            fbody_soil[:, :, 2] += Nmat_all[elems, g, :] * bz_soil[:, g][:, None] * wdet_all[elems, g][:, None]
        self.fbody_soil_local = fbody_soil
        # fill body
        fill_elems = self.fill_elems
        gamma_f = mats[4]['gamma_unsat']
        fbody_fill = np.zeros((self.nfill, 8, 3))
        for g in range(8):
            fbody_fill[:, :, 2] += Nmat_all[fill_elems, g, :] * (-gamma_f) * wdet_all[fill_elems, g][:, None]
        self.fbody_fill_local = fbody_fill

        # fill elastic stiffness local (nfill,24,24)
        Ef = mats[4].get('e', mats[4].get('E', 5100.0))
        nuf = mats[4]['nu']
        Kf = Ef / (3.0 * (1.0 - 2.0 * nuf))
        Gf = Ef / (2.0 * (1.0 + nuf))
        Df = elastic_D(np.array([Kf]), np.array([Gf]))[0]
        Bf = mesh['B'][fill_elems]
        wf = wdet_all[fill_elems]
        # calculate K_fill_local by BD approach to limit memory
        BD = np.einsum('egai,ab->egib', Bf, Df)
        self.K_fill_local = np.einsum('egib,egbj,eg->eij', BD, Bf, wf)
        del BD, Bf
        self.Df6 = Df

    def setup_stage(self, active_fill_elems, dt, undrained=False,
                    new_fill_elems=None, new_fill_factor=1.0):
        self.active_fill_global = np.array(sorted(active_fill_elems), dtype=np.int32)
        self.new_fill_global = set(int(x) for x in (new_fill_elems if new_fill_elems is not None else []))
        self.new_fill_factor = float(new_fill_factor)
        if len(self.active_fill_global) > 0:
            active_fill_local = self.fill_local[self.active_fill_global]
        else:
            active_fill_local = np.array([], dtype=np.int32)
        self.active_fill_local = active_fill_local
        self.dt = 0.0 if undrained else dt
        self.undrained = undrained

        active_nodes_bool = np.zeros(self.nnode, dtype=bool)
        active_nodes_bool[np.unique(self.elements[self.soil_elems])] = True
        if len(self.active_fill_global) > 0:
            active_nodes_bool[np.unique(self.elements[self.active_fill_global])] = True
        self.active_nodes_bool = active_nodes_bool
        self.active_node_ids = np.where(active_nodes_bool)[0]

        active_u = np.zeros(self.nu_global, dtype=bool)
        for c in range(3):
            active_u[3 * self.active_node_ids + c] = True
        self.free_u_mask_full = active_u & (~self.fixed_u)
        self.free_p_mask_full = ~self.fixed_p
        self.free_u_global = np.where(self.free_u_mask_full)[0]
        self.free_p_global = np.where(self.free_p_mask_full)[0]
        self.nfree_u = len(self.free_u_global)
        self.nfree_p = len(self.free_p_global)
        self.nfree = self.nfree_u + self.nfree_p
        self.g2r_u = -np.ones(self.nu_global, dtype=np.int32)
        self.g2r_u[self.free_u_global] = np.arange(self.nfree_u, dtype=np.int32)
        self.g2r_p = -np.ones(self.np_global, dtype=np.int32)
        self.g2r_p[self.free_p_global] = np.arange(self.nfree_p, dtype=np.int32) + self.nfree_u
        self.Q_sub = self.Q_full[self.free_p_global, :][:, self.free_u_global].tocsc()
        self.M_sub = self.M_full[self.free_p_global, :][:, self.free_p_global].tocsc()
        self.H_sub = self.H_full[self.free_p_global, :][:, self.free_p_global].tocsc()
        self.Jpp_const = (self.dt * self.H_sub + S_STORAGE * self.M_sub).tocsc()
        self.p_start_free = self.p_committed[self.free_p_global].copy()
        self.f_body_free = self.assemble_body_force(active_fill_local)
        self.f_body_scale = max(1.0, np.linalg.norm(self.f_body_free))

    def assemble_body_force(self, active_fill_local):
        vals_u = np.zeros(self.nfree_u)
        local = self.fbody_soil_local.reshape(self.nsoil, 24)
        dof_g = self.elem_udof[self.soil_elems]
        ridx = self.g2r_u[dof_g]
        mask = ridx >= 0
        vals_u += np.bincount(ridx[mask], weights=local[mask], minlength=self.nfree_u)
        if len(active_fill_local) > 0:
            fe = self.active_fill_global
            localf = self.fbody_fill_local[active_fill_local].reshape(len(active_fill_local), 24).copy()
            if self.new_fill_global:
                scale = np.ones(len(fe))
                for i, gid in enumerate(fe):
                    if int(gid) in self.new_fill_global:
                        scale[i] = self.new_fill_factor
                localf *= np.repeat(scale[:, None], 24, axis=1)
            dof_gf = self.elem_udof[fe]
            ridxf = self.g2r_u[dof_gf]
            maskf = ridxf >= 0
            vals_u += np.bincount(ridxf[maskf], weights=localf[maskf], minlength=self.nfree_u)
        return vals_u

    def unpack(self, x):
        v_global = np.zeros(self.nu_global)
        p_global = np.zeros(self.np_global)
        v_global[self.free_u_global] = x[:self.nfree_u]
        p_global[self.free_p_global] = x[self.nfree_u:]
        return v_global, p_global

    def pack_initial(self):
        x = np.zeros(self.nfree)
        x[self.nfree_u:] = self.p_start_free
        return x

    def eval(self, x, need_jac=True):
        v_global, p_global = self.unpack(x)
        free_u_global = self.free_u_global
        free_p_global = self.free_p_global
        wdet = self.mesh['wdet']
        # soil
        B_soil = self.mesh['B'][self.soil_elems]
        dof_soil = self.elem_udof[self.soil_elems]
        u_e_soil = v_global[dof_soil]  # (nsoil,24)
        eps6 = np.einsum('egai,ei->ega', B_soil, u_e_soil)  # (nsoil,8,6)
        n_gp_s = self.nsoil * 8
        eps6f = eps6.reshape(n_gp_s, 6)
        sig_new, pc_new, D6, npl = soft_soil_update(eps6f, self.sig_soil, self.pc_soil,
                                                    self.pars_soil, nsub=1)
        D6e = D6.reshape(self.nsoil, 8, 6, 6)
        sig6e = sig_new.reshape(self.nsoil, 8, 6)
        w_s = wdet[self.soil_elems]

        # fill
        if len(self.active_fill_local) > 0:
            fe = self.active_fill_global
            fl = self.active_fill_local
            B_fill_all = self.mesh['B'][self.fill_elems]
            dof_fill_all = self.elem_udof[self.fill_elems]
            u_e_fill = v_global[dof_fill_all[fl]]
            eps_f = np.einsum('egai,ei->ega', B_fill_all[fl], u_e_fill)
            nf_gp = len(fl) * 8
            eps_f_flat = eps_f.reshape(nf_gp, 6)
            idx_gp = (fl[:, None] * 8 + np.arange(8)[None, :]).ravel()
            sig_f_start = self.sig_fill[idx_gp]
            if need_jac:
                sig_f_new_flat, D6_f = mc_update_tangent(
                    sig_f_start, eps_f_flat, self.fill_E, self.fill_nu,
                    self.fill_c, self.fill_phi, self.fill_psi)
            else:
                sig_f_new_flat = mc_update(
                    sig_f_start, eps_f_flat, self.fill_E, self.fill_nu,
                    self.fill_c, self.fill_phi, self.fill_psi)
                D6_f = None
            sig6_f = sig_f_new_flat.reshape(len(fl), 8, 6)
        else:
            idx_gp = np.array([], dtype=np.int32)
            sig_f_new_flat = np.zeros((0, 6))
            sig6_f = np.zeros((0, 8, 6))
            D6_f = None

        # internal force soil (nsoil,24)
        f_sig_soil = np.einsum('egai,ega,eg->ei', B_soil, sig6e, w_s)
        if need_jac:
            # compute K soil by BD approach
            BD = np.einsum('egai,egab->egib', B_soil, D6e)
            K_e_soil = np.einsum('egib,egbj,eg->eij', BD, B_soil, w_s)
            del BD
        if len(self.active_fill_local) > 0:
            Bf = self.mesh['B'][fe]
            w_f = wdet[fe]
            f_sig_fill = np.einsum('egai,ega,eg->ei', Bf, sig6_f, w_f)
            if need_jac:
                D6_f_e = D6_f.reshape(len(fl), 8, 6, 6)
                BDf = np.einsum('egai,egab->egib', Bf, D6_f_e)
                K_e_fill = np.einsum('egib,egbj,eg->eij', BDf, Bf, w_f)
                del BDf
        else:
            f_sig_fill = np.zeros((0, 24))
            if need_jac:
                K_e_fill = np.zeros((0, 24, 24))

        Ru = np.zeros(self.nfree_u)
        dof_s = self.elem_udof[self.soil_elems]
        ridx_s = self.g2r_u[dof_s]
        mask_s = ridx_s >= 0
        Ru += np.bincount(ridx_s[mask_s],
                          weights=f_sig_soil[mask_s], minlength=self.nfree_u)
        if len(self.active_fill_local) > 0:
            dof_f = self.elem_udof[fe]
            ridx_f = self.g2r_u[dof_f]
            mask_f = ridx_f >= 0
            Ru += np.bincount(ridx_f[mask_f],
                              weights=f_sig_fill[mask_f], minlength=self.nfree_u)
        p_vec = p_global[self.free_p_global]
        Ru += -self.Q_sub.T @ p_vec
        Ru -= self.f_body_free
        v_vec = v_global[self.free_u_global]
        Rp = self.Q_sub @ v_vec + self.Jpp_const @ p_vec
        Rp -= S_STORAGE * (self.M_sub @ self.p_start_free)
        R = np.concatenate([Ru, Rp])

        info = dict(sig_new=sig_new, pc_new=pc_new, sig_f_new=sig_f_new_flat, idx_gp=idx_gp, npl=npl)
        if not need_jac:
            return R, None, info

        # assemble Kuu
        rows_list = []
        cols_list = []
        vals_list = []
        nn = 24
        ii, jj = np.meshgrid(np.arange(nn), np.arange(nn), indexing='ij')
        idx = self.g2r_u[dof_s]
        ridx_el = idx[:, ii]
        cidx_el = idx[:, jj]
        valid = (ridx_el >= 0) & (cidx_el >= 0)
        rows_list.append(ridx_el[valid])
        cols_list.append(cidx_el[valid])
        vals_list.append(K_e_soil[valid])
        if len(self.active_fill_local) > 0:
            idxf = self.g2r_u[self.elem_udof[fe]]
            rif = idxf[:, ii]
            cif = idxf[:, jj]
            validf = (rif >= 0) & (cif >= 0)
            rows_list.append(rif[validf])
            cols_list.append(cif[validf])
            vals_list.append(K_e_fill[validf])
        rows = np.concatenate(rows_list)
        cols = np.concatenate(cols_list)
        vals = np.concatenate(vals_list)
        Kuu = sp.coo_matrix((vals, (rows, cols)), shape=(self.nfree_u, self.nfree_u)).tocsc()
        J = sp.bmat([[Kuu, -self.Q_sub.T], [self.Q_sub, self.Jpp_const]], format='csc')
        return R, J, info

    def commit(self, info, x):
        self.sig_soil = info['sig_new'].copy()
        self.pc_soil = info['pc_new'].copy()
        if len(info['idx_gp']) > 0:
            self.sig_fill[info['idx_gp'], :] = info['sig_f_new']
        v_global, p_global = self.unpack(x)
        self.u_committed += v_global
        self.p_committed = p_global.copy()

    def solve_stage(self, active_fill_elems, dt, undrained=False, max_iter=20, verbose=True,
                    new_fill_elems=None, new_fill_factor=1.0):
        t_setup = time.time()
        self.setup_stage(active_fill_elems, dt, undrained,
                         new_fill_elems=new_fill_elems, new_fill_factor=new_fill_factor)
        x = self.pack_initial()
        t0 = time.time()
        R, J, info = self.eval(x, need_jac=True)
        t_eval = time.time() - t0
        rnorm = np.linalg.norm(R)
        tol = 1e-7 * max(1.0, self.f_body_scale, np.linalg.norm(x[self.nfree_u:]) if self.nfree_p else 1.0)
        if verbose:
            print(f"  setup nfree={self.nfree} ({self.nfree_u}u+{self.nfree_p}p) "
                  f"R0={rnorm:.3e} eval={t_eval:.2f}s setup={t0-t_setup:.2f}s")
        converged = False
        for it in range(max_iter):
            t0 = time.time()
            try:
                dx = spla.spsolve(J, -R)
            except Exception as e:
                print('  spsolve failed', e)
                break
            t_solve = time.time() - t0
            if not np.all(np.isfinite(dx)):
                print('  nonfinite dx')
                break
            alpha = 1.0
            accepted = False
            best = None
            for ls in range(6):
                x_try = x + alpha * dx
                R_try, _, info_try = self.eval(x_try, need_jac=False)
                rn = np.linalg.norm(R_try)
                if best is None or rn < best[0]:
                    best = (rn, x_try, R_try, info_try, alpha)
                if rn < rnorm * (1.0 - 1e-6) or rn < tol:
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                rn, x_try, R_try, info_try, alpha = best
            x = x_try
            R = R_try
            info = info_try
            rnorm = rn
            if verbose:
                print(f"    it {it:2d} a={alpha:.3g} |R|={rnorm:.3e} "
                      f"Ru={np.linalg.norm(R[:self.nfree_u]):.2e} Rp={np.linalg.norm(R[self.nfree_u:]):.2e} "
                      f"dxu={np.max(np.abs(dx[:self.nfree_u])):.2e} dxp={np.max(np.abs(dx[self.nfree_u:])):.2e} solve={t_solve:.2f}s")
            if rnorm < tol and it >= 1:
                converged = True
                break
            t0 = time.time()
            R, J, info = self.eval(x, need_jac=True)
        if not converged and verbose:
            print('  NOT CONVERGED', rnorm, tol)
        return converged, x, info, rnorm

    def run(self, max_lift=14, consolidate=True, verbose=True,
            nload=2, ntime=2, max_iter=20):
        results = []
        active_fill = []
        # centerline ground node x=0,y=0,z=0
        dist = self.nodes[:, 0] ** 2 + self.nodes[:, 1] ** 2 + self.nodes[:, 2] ** 2
        center_node = int(np.argmin(dist))
        self.center_node = center_node
        print('center node', center_node, self.nodes[center_node])
        lift_elems = {k: np.where((self.kind == 'fill') & (self.lift == k))[0] for k in range(1, max_lift + 1)}
        print('fill elems per lift', {k: len(v) for k, v in lift_elems.items()})
        t_start = time.time()
        failed_at = None
        for idx in range(1, max_lift + 1):
            H = idx * 0.5
            new_elems = list(lift_elems[idx])
            active_fill = list(active_fill) + new_elems
            print(f"=== Lift {idx} plastic H={H:.1f} m ===")
            ok = True
            for j in range(1, nload + 1):
                frac = j / nload
                ok, x, info, rn = self.solve_stage(
                    active_fill, dt=0.0, undrained=True, max_iter=max_iter,
                    verbose=verbose, new_fill_elems=new_elems, new_fill_factor=frac)
                if not ok:
                    print(f"Lift {idx} plastic FAILED at load fraction {frac:.3f}")
                    failed_at = (idx, H - 0.5 + 0.5 * (j - 1) / nload, 'plastic')
                    break
                self.commit(info, x)
            if not ok:
                break
            uz = self.u_committed[3 * center_node + 2]
            results.append(dict(stage=f'plastic {idx}', H=H, settlement=-uz,
                                pnorm=np.linalg.norm(self.p_committed), time=time.time() - t_start))
            if consolidate:
                print(f"=== Lift {idx} consolidation H={H:.1f} m ===")
                for jt in range(ntime):
                    ok, x, info, rn = self.solve_stage(
                        active_fill, dt=8.75 / ntime, undrained=False,
                        max_iter=max_iter, verbose=verbose)
                    if not ok:
                        print(f"Lift {idx} consolidation FAILED at time substep {jt+1}")
                        failed_at = (idx, H, 'consolidation')
                        break
                    self.commit(info, x)
                if not ok:
                    break
                uz = self.u_committed[3 * center_node + 2]
                results.append(dict(stage=f'consol {idx}', H=H, settlement=-uz,
                                    pnorm=np.linalg.norm(self.p_committed), time=time.time() - t_start))
        return results, failed_at


if __name__ == '__main__':
    prob = load_problem()
    level = sys.argv[2] if len(sys.argv) > 2 else 'coarse'
    m = Model3D(prob, level)
    print('nodes', m.nnode, 'elems', m.ne, 'soil', m.nsoil, 'fill', m.nfill,
          'nsoil_nodes', m.nsoil_nodes, 'nfill lifts', np.bincount(m.lift[m.fill_mask])[1:])
    m.setup_stage([], 0.0, True)
    x = m.pack_initial()
    R, _, _ = m.eval(x, need_jac=False)
    print('initial residual', np.linalg.norm(R[:m.nfree_u]), np.linalg.norm(R[m.nfree_u:]))
    if len(sys.argv) > 1 and sys.argv[1] == 'test':
        res, fail = m.run(max_lift=1, consolidate=True, verbose=True, nload=1, ntime=1)
        print(res, fail)
