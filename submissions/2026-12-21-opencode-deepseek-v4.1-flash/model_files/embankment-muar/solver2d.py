"""2D plane-strain coupled consolidation FE prototype for Muar embankment."""
import json, time, sys, os
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from soft_soil import soft_soil_update, M_from_phi, elastic_D
from mc_model import mc_update, mc_update_tangent

GAMMA_W = 9.81  # kN/m3
K_W = 2.2e6     # kPa water bulk modulus
POROSITY = 0.5
S_STORAGE = POROSITY / K_W


def load_problem(path='../data/problem.json'):
    with open(path) as f:
        return json.load(f)


def build_mesh_2d(prob, level='fine'):
    # z coordinates soil bottom to top, include water table -0.8 and layer boundaries
    # layer boundaries top-down thicknesses 2.0, 6.3, 9.5, 4.7
    if level == 'veryfine':
        zlist = [0.0]
        pts = sorted(set(list(np.linspace(0, -2, 9)) + [-0.8]), reverse=True)
        zlist = pts[:-1]
        pts = list(np.linspace(-2, -8.3, 10))
        zlist += pts[:-1]
        pts = list(np.linspace(-8.3, -17.8, 11))
        zlist += pts[:-1]
        pts = list(np.linspace(-17.8, -22.5, 6))
        zlist += pts
        z_soil = np.array(zlist)
        z_fill = np.arange(0.5, 7.0 + 1e-9, 0.5)
        z_all = np.concatenate([z_soil, z_fill])
        x1 = np.arange(0.0, 20.0 + 1e-9, 0.25)
        x2 = np.array([22, 24, 27, 30, 34, 39, 45, 52, 60, 70, 80], dtype=float)
        x_all = np.concatenate([x1, x2])
    elif level == 'fine':
        zlist = [0.0]
        pts = sorted(set(list(np.linspace(0, -2, 5)) + [-0.8]), reverse=True)
        zlist = pts[:-1]
        pts = list(np.linspace(-2, -8.3, 10))
        zlist += pts[:-1]
        pts = list(np.linspace(-8.3, -17.8, 11))
        zlist += pts[:-1]
        pts = list(np.linspace(-17.8, -22.5, 6))
        zlist += pts
        z_soil = np.array(zlist)
        z_fill = np.arange(0.5, 7.0 + 1e-9, 0.5)
        z_all = np.concatenate([z_soil, z_fill])
        x1 = np.arange(0.0, 20.0 + 1e-9, 0.5)
        x2 = np.array([22, 24, 27, 30, 34, 39, 45, 52, 60, 70, 80], dtype=float)
        x_all = np.concatenate([x1, x2])
    elif level in ('coarse', 'finex_coarsez'):
        # same vertical resolution as 3D coarse mesh in x-z plane
        zlist = [0.0, -0.8, -1.4, -2.0]
        zlist += list(np.linspace(-2.0, -8.3, 4)[1:])
        zlist += list(np.linspace(-8.3, -17.8, 5)[1:])
        zlist += list(np.linspace(-17.8, -22.5, 3)[1:])
        z_soil = np.array(zlist)
        z_fill = np.arange(0.5, 7.0 + 1e-9, 0.5)
        z_all = np.concatenate([z_soil, z_fill])
        if level == 'coarse':
            x_all = np.array([0.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0,
                              26.0, 34.0, 46.0, 62.0, 80.0], dtype=float)
        else:
            x1 = np.arange(0.0, 20.0 + 1e-9, 0.5)
            x2 = np.array([22, 24, 27, 30, 34, 39, 45, 52, 60, 70, 80], dtype=float)
            x_all = np.concatenate([x1, x2])
    elif level == 'x1_coarsez':
        zlist = [0.0, -0.8, -1.4, -2.0]
        zlist += list(np.linspace(-2.0, -8.3, 4)[1:])
        zlist += list(np.linspace(-8.3, -17.8, 5)[1:])
        zlist += list(np.linspace(-17.8, -22.5, 3)[1:])
        z_soil = np.array(zlist)
        z_fill = np.arange(0.5, 7.0 + 1e-9, 0.5)
        z_all = np.concatenate([z_soil, z_fill])
        # include all lift boundary x lines 6.5..19.5 exactly, ~1 m elsewhere
        x_all = np.array([0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0,
                          6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 13.5,
                          14.5, 15.5, 16.5, 17.5, 18.5, 19.5, 20.5,
                          24.0, 30.0, 40.0, 55.0, 80.0], dtype=float)
    elif level == 'coarsex_finez':
        zlist = [0.0]
        pts = sorted(set(list(np.linspace(0, -2, 5)) + [-0.8]), reverse=True)
        zlist = pts[:-1]
        zlist += list(np.linspace(-2, -8.3, 10))[:-1]
        zlist += list(np.linspace(-8.3, -17.8, 11))[:-1]
        zlist += list(np.linspace(-17.8, -22.5, 6))
        z_soil = np.array(zlist)
        z_fill = np.arange(0.5, 7.0 + 1e-9, 0.5)
        z_all = np.concatenate([z_soil, z_fill])
        x_all = np.array([0.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0,
                          26.0, 34.0, 46.0, 62.0, 80.0], dtype=float)
    else:
        raise ValueError(level)

    nx = len(x_all)
    nz_soil = len(z_soil)
    nz_all = len(z_all)
    # nodes grid indexed (iz, ix) for all z_all,x_all
    X, Z = np.meshgrid(x_all, z_all)  # shape (nz_all, nx)
    nodes = np.column_stack([X.ravel(), Z.ravel()])
    node_id = lambda iz, ix: iz * nx + ix

    elements = []  # list of node ids
    elem_kind = []  # 'soil' or 'fill'
    elem_mat = []   # material index: soil layer 0-3 or fill=4
    elem_lift = []  # lift number 1..14 for fill else 0
    elem_centroid = []

    # soil elements: z intervals below 0 -> iz from 0 to nz_soil-2
    # z_soil descending; layer assignment by centroid
    for iz in range(nz_soil - 1):
        for ix in range(nx - 1):
            n0 = node_id(iz, ix)
            n1 = node_id(iz, ix + 1)
            n2 = node_id(iz + 1, ix + 1)
            n3 = node_id(iz + 1, ix)
            # node ordering: our Q1 expects lower-left(ξ=-1,η=-1), lower-right,
            # upper-right, upper-left in (x,z). Here iz increases downward! z_all
            # soil part is descending (0 -> -22.5), so iz+1 is lower.
            # Let's order by geometric: lower-left = node at (x_i, z_iz+1), etc.
            # We'll define Q1 node order by coordinates below instead; first collect
            # [n0,n1,n2,n3] then reorder later.
            # Reorder to (xmin,zmin),(xmax,zmin),(xmax,zmax),(xmin,zmax):
            # zmin is iz+1 row (more negative), zmax is iz row.
            e = [node_id(iz + 1, ix), node_id(iz + 1, ix + 1),
                 node_id(iz, ix + 1), node_id(iz, ix)]
            elements.append(e)
            elem_kind.append('soil')
            zc = 0.5 * (z_soil[iz] + z_soil[iz + 1])
            xc = 0.5 * (x_all[ix] + x_all[ix + 1])
            if zc > -2.0:
                mat = 0
            elif zc > -8.3:
                mat = 1
            elif zc > -17.8:
                mat = 2
            else:
                mat = 3
            elem_mat.append(mat)
            elem_lift.append(0)
            elem_centroid.append((xc, zc))

    # fill elements: 14 lifts; bottom of lift1 is soil row 0 (z=0);
    # appended fill rows nz_soil + j correspond to z = 0.5*(j+1)
    for lift in range(1, 15):
        z_bot = 0.5 * (lift - 1)
        z_top = 0.5 * lift
        zc = 0.5 * (z_bot + z_top)
        bot_row = 0 if lift == 1 else nz_soil + (lift - 2)
        top_row = nz_soil + (lift - 1)
        xmax = 19.5 - (lift - 1) * 1.0
        for ix in range(nx - 1):
            xc = 0.5 * (x_all[ix] + x_all[ix + 1])
            if xc < xmax - 1e-9:
                e = [node_id(bot_row, ix), node_id(bot_row, ix + 1),
                     node_id(top_row, ix + 1), node_id(top_row, ix)]
                elements.append(e)
                elem_kind.append('fill')
                elem_mat.append(4)
                elem_lift.append(lift)
                elem_centroid.append((xc, zc))

    elements = np.array(elements, dtype=int)
    elem_kind = np.array(elem_kind)
    elem_mat = np.array(elem_mat, dtype=int)
    elem_lift = np.array(elem_lift, dtype=int)
    elem_centroid = np.array(elem_centroid)
    return nodes, elements, elem_kind, elem_mat, elem_lift, elem_centroid


def shape_functions_2d(nodes, elements):
    """Precompute shape derivatives, B matrices etc for all elements.
    Q1 node order: (xmin,zmin),(xmax,zmin),(xmax,zmax),(xmin,zmax).
    Returns dict with B (ne,4,3,8), Bv (ne,4,8), Nmat (ne,4,4),
    dNdx (ne,4,4), dNdz (ne,4,4), wdet (ne,4), gp_coords (ne,4,2).
    """
    ne = elements.shape[0]
    gp = 1.0 / np.sqrt(3.0)
    gp_pts = [(-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp)]
    wts = [1.0, 1.0, 1.0, 1.0]
    xi_nodes = np.array([-1, 1, 1, -1], dtype=float)
    eta_nodes = np.array([-1, -1, 1, 1], dtype=float)

    B = np.zeros((ne, 4, 3, 8))
    Bv = np.zeros((ne, 4, 8))
    Nmat = np.zeros((ne, 4, 4))
    dNdx_all = np.zeros((ne, 4, 4))
    dNdz_all = np.zeros((ne, 4, 4))
    wdet = np.zeros((ne, 4))
    gp_coords = np.zeros((ne, 4, 2))

    coords = nodes[elements]  # (ne,4,2)
    for g, (xi, eta) in enumerate(gp_pts):
        N = 0.25 * (1 + xi * xi_nodes) * (1 + eta * eta_nodes)  # (4,)
        dN_dxi = 0.25 * xi_nodes * (1 + eta * eta_nodes)
        dN_deta = 0.25 * eta_nodes * (1 + xi * xi_nodes)
        # J[a,b] = dx_a/dxi_b? rows x,z; cols xi,eta
        # dx/dxi = sum dN_dxi * x ; dx/deta=...
        x = coords[:, :, 0]
        z = coords[:, :, 1]
        J11 = dN_dxi[None, :] * x  # wait sum over nodes
        J11 = np.sum(dN_dxi[None, :] * x, axis=1)
        J12 = np.sum(dN_dxi[None, :] * z, axis=1)
        J21 = np.sum(dN_deta[None, :] * x, axis=1)
        J22 = np.sum(dN_deta[None, :] * z, axis=1)
        detJ = J11 * J22 - J12 * J21
        # inverse J: [dN/dxi; dN/deta]^T = J * [dN/dx; dN/dz]
        det = detJ[:, None]
        dNdx = (J22[:, None] * dN_dxi[None, :] - J12[:, None] * dN_deta[None, :]) / det
        dNdz = (-J21[:, None] * dN_dxi[None, :] + J11[:, None] * dN_deta[None, :]) / det
        # check: if det negative, handle? Should be positive with our ordering.
        if np.any(detJ <= 0):
            print('Warning negative Jacobian', detJ.min())
        Nmat[:, g, :] = N[None, :]
        dNdx_all[:, g, :] = dNdx
        dNdz_all[:, g, :] = dNdz
        wdet[:, g] = wts[g] * np.abs(detJ)
        # B rows: exx, ezz, gxz
        for i in range(4):
            B[:, g, 0, 2 * i] = dNdx[:, i]
            B[:, g, 1, 2 * i + 1] = dNdz[:, i]
            B[:, g, 2, 2 * i] = dNdz[:, i]
            B[:, g, 2, 2 * i + 1] = dNdx[:, i]
            Bv[:, g, 2 * i] = dNdx[:, i]
            Bv[:, g, 2 * i + 1] = dNdz[:, i]
        # gp coordinates
        gp_coords[:, g, 0] = np.sum(N[None, :] * x, axis=1)
        gp_coords[:, g, 1] = np.sum(N[None, :] * z, axis=1)

    return dict(B=B, Bv=Bv, Nmat=Nmat, dNdx=dNdx_all, dNdz=dNdz_all,
                wdet=wdet, gp_coords=gp_coords)


class Model2D:
    def __init__(self, prob, level='fine', bbar=False):
        self.prob = prob
        self.bbar = bbar
        self.nodes, self.elements, self.kind, self.mat, self.lift, self.cent = build_mesh_2d(prob, level)
        self.ne = self.elements.shape[0]
        self.nnode = self.nodes.shape[0]
        self.mesh = shape_functions_2d(self.nodes, self.elements)
        if bbar:
            # selectively reduced (average) volumetric strain: B-bar
            w = self.mesh['wdet']
            area = w.sum(axis=1)  # (ne,)
            Bv = self.mesh['Bv']
            Bv_avg = np.einsum('egi,eg->ei', Bv, w) / area[:, None]  # (ne,8)
            Bv_avg_gp = np.broadcast_to(Bv_avg[:, None, :], Bv.shape).copy()
            B = self.mesh['B'].copy()
            # plane strain: trace = exx+ezz; replace local div by avg in both normal rows
            B[:, :, 0, :] += -0.5 * Bv + 0.5 * Bv_avg_gp
            B[:, :, 1, :] += -0.5 * Bv + 0.5 * Bv_avg_gp
            self.mesh['B'] = B
            self.mesh['Bv'] = Bv_avg_gp

        self.soil_mask = (self.kind == 'soil')
        self.fill_mask = (self.kind == 'fill')
        self.soil_elems = np.where(self.soil_mask)[0]
        self.fill_elems = np.where(self.fill_mask)[0]
        self.nsoil = len(self.soil_elems)
        self.nfill = len(self.fill_elems)

        # soil material parameters from problem
        mats = prob['materials']
        self.soft_mats = mats[:4]
        self.fill_mat = mats[4]

        # maps element -> soil local index
        self.soil_local = -np.ones(self.ne, dtype=int)
        self.soil_local[self.soil_elems] = np.arange(self.nsoil)
        self.fill_local = -np.ones(self.ne, dtype=int)
        self.fill_local[self.fill_elems] = np.arange(self.nfill)

        # node sets
        z = self.nodes[:, 1]
        x = self.nodes[:, 0]
        # nodes belonging to soil elements (z<=0 grid); but some z=0 fill? all z<=0 nodes
        soil_nodes_bool = z <= 1e-9
        self.soil_nodes = np.where(soil_nodes_bool)[0]
        self.nsoil_nodes = len(self.soil_nodes)
        self.nsoil_node_index = -np.ones(self.nnode, dtype=int)
        self.nsoil_node_index[self.soil_nodes] = np.arange(self.nsoil_nodes)

        # global full dof indexing
        # u dofs: 2 per node (0..2*nnode-1); p dofs: after, for soil nodes
        self.nu_global = 2 * self.nnode
        self.np_global = self.nsoil_nodes
        self.ntot_global = self.nu_global + self.np_global

        # element global u dof indices (ne,8)
        self.elem_udof = np.zeros((self.ne, 8), dtype=int)
        for i in range(4):
            self.elem_udof[:, 2 * i] = 2 * self.elements[:, i]
            self.elem_udof[:, 2 * i + 1] = 2 * self.elements[:, i] + 1
        # element global p dof indices for soil elements (nsoil,4)
        self.elem_pdof = np.zeros((self.nsoil, 4), dtype=int)
        for i in range(4):
            nid = self.elements[self.soil_elems, i]
            self.elem_pdof[:, i] = self.nsoil_node_index[nid]

        # fixed u dofs: x=0 ux, x=80 ux, z=-22.5 ux,uz
        self.fixed_u = np.zeros(self.nu_global, dtype=bool)
        for i in range(self.nnode):
            if abs(x[i]) < 1e-9:
                self.fixed_u[2 * i] = True
            if abs(x[i] - 80.0) < 1e-9:
                self.fixed_u[2 * i] = True
            if abs(z[i] + 22.5) < 1e-9:
                self.fixed_u[2 * i] = True
                self.fixed_u[2 * i + 1] = True
        # fixed p dofs: ground surface z=0
        self.fixed_p = np.zeros(self.np_global, dtype=bool)
        for idx, nid in enumerate(self.soil_nodes):
            if abs(z[nid]) < 1e-9:
                self.fixed_p[idx] = True

        # initial stresses and pc for soil GP
        self.initialize_soil_state()

        # fill material parameters (Mohr-Coulomb, drained)
        self.fill_E = mats[4].get('e', mats[4].get('E', 5100.0))
        self.fill_nu = mats[4]['nu']
        self.fill_c = mats[4]['c']
        self.fill_phi = mats[4]['phi']
        self.fill_psi = mats[4].get('psi', 0.0)

        # element geometry arrays for soil/fill
        self.initialize_matrices()

        # state
        self.sig_soil = self.sig0_soil.copy()  # (nsoil*4,6) committed
        self.pc_soil = self.pc0_soil.copy()
        self.sig_fill = np.zeros((self.nfill * 4, 6))  # committed
        self.p_committed = np.zeros(self.np_global)  # excess pressure at soil nodes
        self.u_committed = np.zeros(self.nu_global)

    def soil_initial_pressure_and_pc(self):
        prob = self.prob
        mats = prob['materials']
        # gp coords for soil elements
        elems = self.soil_elems
        gx = self.mesh['gp_coords'][elems, :, 0].ravel()
        gz = self.mesh['gp_coords'][elems, :, 1].ravel()
        mat_idx = self.mat[elems]  # per elem
        mat_gp = np.repeat(mat_idx, 4)
        gamma = np.array([mats[i]['gamma_unsat'] for i in range(4)])
        pop = np.array([mats[i]['soft_soil']['pop'] for i in range(4)])
        ocr = np.array([mats[i]['soft_soil']['ocr'] for i in range(4)])
        k0nc = np.array([mats[i]['soft_soil']['k0_nc'] for i in range(4)])
        phi = np.array([mats[i]['phi'] for i in range(4)])
        Mmat = np.array([M_from_phi(p) for p in phi])
        # layer boundaries from top
        ztop = np.array([0.0, -2.0, -8.3, -17.8, -22.5])
        # integrate effective vertical stress at each gp depth
        sv = np.zeros_like(gz)
        # water table -0.8
        for i in range(len(gz)):
            z = gz[i]
            # integrate from 0 to z downward
            depth_pts = [0.0, z]
            # simpler loop over layers
            zcur = 0.0
            s = 0.0
            for L in range(4):
                zb = ztop[L + 1]
                if zcur > zb and z < ztop[L] + 1e-12:
                    # portion in this layer from zcur down to max(z,zb)
                    zend = max(z, zb)
                    if zend < zcur:
                        # integrate segment zcur..zend; water table at -0.8
                        # find if crosses -0.8
                        if zcur > -0.8 and zend < -0.8:
                            s += gamma[L] * (zcur - (-0.8))
                            s += (gamma[L] - GAMMA_W) * ((-0.8) - zend)
                        elif zcur <= -0.8:
                            s += (gamma[L] - GAMMA_W) * (zcur - zend)
                        else:
                            s += gamma[L] * (zcur - zend)
                        zcur = zend
                if z >= zb - 1e-12:
                    break
            sv[i] = s
        # K0 = k0nc initially
        K0_gp = k0nc[mat_gp]
        sh = K0_gp * sv
        p0 = (sv + 2 * sh) / 3.0
        q0 = sv - sh
        M_gp = Mmat[mat_gp]
        pc = p0 + q0 * q0 / (M_gp * M_gp * p0)
        # account for POP / OCR: preconsolidation vertical stress
        # sigma_p = sigma_v + POP if POP > 0 else OCR*sigma_v (OCR=1 default)
        sp = np.where(pop[mat_gp] > 0, sv + pop[mat_gp], ocr[mat_gp] * sv)
        # scale pc by sigma_p/sigma_v (same K0 ratio)
        ratio = np.where(sv > 1e-8, sp / sv, 1.0)
        pc = pc * ratio
        # tension-positive stresses
        sig0 = np.zeros((len(gz), 6))
        sig0[:, 0] = -sh
        sig0[:, 1] = -sh
        sig0[:, 2] = -sv
        # store gp coords usable for initial stress
        self.soil_gp_z = gz
        self.soil_gp_x = gx
        return sig0, pc, p0, q0

    def initialize_soil_state(self):
        self.sig0_soil, self.pc0_soil, self.p0_gp, self.q0_gp = self.soil_initial_pressure_and_pc()
        # parameter arrays per soil gp
        prob = self.prob
        mats = prob['materials']
        mat_elem = self.mat[self.soil_elems]
        mat_gp = np.repeat(mat_elem, 4)
        self.soil_mat_gp = mat_gp
        self.pars_soil = {}
        self.pars_soil['lambda_s'] = np.array([mats[m]['soft_soil']['lambda_s'] for m in mat_gp])
        self.pars_soil['kappa_s'] = np.array([mats[m]['soft_soil']['kappa_s'] for m in mat_gp])
        phi = np.array([mats[m]['phi'] for m in mat_gp])
        self.pars_soil['M'] = M_from_phi(phi)
        self.pars_soil['nu_ur'] = np.array([mats[m]['soft_soil']['nu_ur'] for m in mat_gp])
        # permeability per soil element gp: k_h,k_v per material
        kh = np.array([mats[m]['k_h'] for m in mat_gp])
        kv = np.array([mats[m]['k_v'] for m in mat_gp])
        self.kh_gp = kh
        self.kv_gp = kv

    def initialize_matrices(self):
        # Precompute Q, H, M sparse full global matrices for soil
        mesh = self.mesh
        B = mesh['B'][self.soil_elems]
        Bv = mesh['Bv'][self.soil_elems]
        Nmat = mesh['Nmat'][self.soil_elems]
        dNdx = mesh['dNdx'][self.soil_elems]
        dNdz = mesh['dNdz'][self.soil_elems]
        wdet = mesh['wdet'][self.soil_elems]
        nsoil = self.nsoil
        # Q_e (nsoil,4,8) = sum_g N[a] Bv[i] w
        Q_e = np.einsum('ega,egi,eg->eai', Nmat, Bv, wdet)
        # M_e (nsoil,4,4) = sum_g N_a N_b w
        M_e = np.einsum('ega,egb,eg->eab', Nmat, Nmat, wdet)
        # permeability per gp element (nsoil,4)
        kh_e = np.array([self.prob['materials'][m]['k_h'] for m in self.mat[self.soil_elems]])[:, None]
        kv_e = np.array([self.prob['materials'][m]['k_v'] for m in self.mat[self.soil_elems]])[:, None]
        # H_e[a,b] = sum_g (dNa/dx*kx*dNb/dx + dNa/dz*kz*dNb/dz)*w / gamma_w
        H_e = np.einsum('ega,egb,eg->eab', dNdx, dNdx, wdet * kh_e / GAMMA_W) + \
              np.einsum('ega,egb,eg->eab', dNdz, dNdz, wdet * kv_e / GAMMA_W)
        # assemble full sparse matrices
        def assemble_pu(Q_e):
            rows = np.repeat(self.elem_pdof[:, :, None], 8, axis=2).ravel()
            cols = np.repeat(self.elem_udof[self.soil_elems][:, None, :], 4, axis=1).ravel()
            vals = Q_e.ravel()
            return sp.coo_matrix((vals, (rows, cols)), shape=(self.np_global, self.nu_global)).tocsc()
        self.Q_full = assemble_pu(Q_e)
        def assemble_pp(M_e):
            rows = np.repeat(self.elem_pdof[:, :, None], 4, axis=2).ravel()
            cols = np.repeat(self.elem_pdof[:, None, :], 4, axis=1).ravel()
            vals = M_e.ravel()
            return sp.coo_matrix((vals, (rows, cols)), shape=(self.np_global, self.np_global)).tocsc()
        self.M_full = assemble_pp(M_e)
        self.H_full = assemble_pp(H_e)

        # Precompute body force local for all elements (gp based) in full u dofs
        # soil effective unit weight per gp using gp coordinates & mat
        gp_coords = mesh['gp_coords']
        Nmat_all = mesh['Nmat']  # (ne,4,4)
        wdet_all = mesh['wdet']
        # compute bz per element gp
        bz_soil = np.zeros((self.nsoil, 4))
        elems = self.soil_elems
        mat_e = self.mat[elems]
        gamma_arr = np.array([self.prob['materials'][i]['gamma_unsat'] for i in range(4)])
        for g in range(4):
            gz = gp_coords[elems, g, 1]
            gam = gamma_arr[mat_e]
            bz_soil[:, g] = -np.where(gz > -0.8, gam, gam - GAMMA_W)
        # body nodal force local shape (nsoil,4 nodes, 2 dof)
        fbody_soil = np.zeros((self.nsoil, 4, 2))
        for g in range(4):
            fbody_soil[:, :, 1] += Nmat_all[elems, g, :] * bz_soil[:, g][:, None] * wdet_all[elems, g][:, None]
        # fill body per fill element (4,2) constant gamma
        fill_elems = self.fill_elems
        gamma_f = self.prob['materials'][4]['gamma_unsat']
        bz_fill = -gamma_f
        fbody_fill = np.zeros((self.nfill, 4, 2))
        for g in range(4):
            fbody_fill[:, :, 1] += Nmat_all[fill_elems, g, :] * bz_fill * wdet_all[fill_elems, g][:, None]
        self.fbody_soil_local = fbody_soil
        self.fbody_fill_local = fbody_fill

        # fill elastic stiffness local (nfill,8,8)
        Ef = self.prob['materials'][4]['e'] if 'e' in self.prob['materials'][4] else self.prob['materials'][4]['E']
        nuf = self.prob['materials'][4]['nu']
        Kf = Ef / (3.0 * (1.0 - 2.0 * nuf))
        Gf = Ef / (2.0 * (1.0 + nuf))
        Df3 = elastic_D(np.array([Kf]), np.array([Gf]))[0][np.ix_([0, 2, 5], [0, 2, 5])]
        Bf = mesh['B'][fill_elems]  # (nfill,4,3,8)
        wf = wdet_all[fill_elems]
        self.K_fill_local = np.einsum('egai,ab,egbj,eg->eij', Bf, Df3, Bf, wf)
        self.Df3 = Df3

        # soil gp weights? not needed

    def setup_stage(self, active_fill_elems, dt, undrained=False,
                    new_fill_elems=None, new_fill_factor=1.0):
        """Build active mask, free dof mapping, sliced sparse matrices, body force."""
        self.active_fill_global = np.array(sorted(active_fill_elems), dtype=int)
        self.new_fill_global = set(int(x) for x in (new_fill_elems if new_fill_elems is not None else []))
        self.new_fill_factor = float(new_fill_factor)
        if len(self.active_fill_global) > 0:
            active_fill_local = self.fill_local[self.active_fill_global]
        else:
            active_fill_local = np.array([], dtype=int)
        self.active_fill_local = active_fill_local
        self.dt = 0.0 if undrained else dt
        self.undrained = undrained

        # active nodes: all soil nodes + nodes of active fill
        active_nodes_bool = np.zeros(self.nnode, dtype=bool)
        # nodes of soil elements (equals z<=0 grid? include all soil element nodes)
        active_nodes_bool[np.unique(self.elements[self.soil_elems])] = True
        if len(self.active_fill_global) > 0:
            active_nodes_bool[np.unique(self.elements[self.active_fill_global])] = True
        self.active_nodes_bool = active_nodes_bool
        self.active_node_ids = np.where(active_nodes_bool)[0]

        # free u global dof mask: active nodes and not fixed
        active_u = np.zeros(self.nu_global, dtype=bool)
        for comp in range(2):
            active_u[2 * self.active_node_ids + comp] = True
        self.free_u_mask_full = active_u & (~self.fixed_u)
        # free p: all soil p not fixed (soil nodes all active)
        self.free_p_mask_full = ~self.fixed_p
        self.free_u_global = np.where(self.free_u_mask_full)[0]
        self.free_p_global = np.where(self.free_p_mask_full)[0]
        self.nfree_u = len(self.free_u_global)
        self.nfree_p = len(self.free_p_global)
        self.nfree = self.nfree_u + self.nfree_p
        # g2r maps global dof -> reduced index
        self.g2r_u = -np.ones(self.nu_global, dtype=int)
        self.g2r_u[self.free_u_global] = np.arange(self.nfree_u)
        self.g2r_p = -np.ones(self.np_global, dtype=int)
        self.g2r_p[self.free_p_global] = np.arange(self.nfree_p) + self.nfree_u
        # sliced linear matrices
        self.Q_sub = self.Q_full[self.free_p_global, :][:, self.free_u_global].tocsc()
        self.M_sub = self.M_full[self.free_p_global, :][:, self.free_p_global].tocsc()
        self.H_sub = self.H_full[self.free_p_global, :][:, self.free_p_global].tocsc()
        self.Jpp_const = (self.dt * self.H_sub + S_STORAGE * self.M_sub).tocsc()

        # p_start free
        self.p_start_free = self.p_committed[self.free_p_global].copy()
        # body force free vector: soil + active fill
        self.f_body_free = self.assemble_body_force(active_fill_local)
        self.f_body_scale = max(1.0, np.linalg.norm(self.f_body_free))

    def assemble_body_force(self, active_fill_local):
        vals_u = np.zeros(self.nfree_u)
        # soil elements: local fbody shape (nsoil,4,2) mapped to elem_udof
        local = self.fbody_soil_local.reshape(self.nsoil, 8)
        dof_g = self.elem_udof[self.soil_elems]  # (nsoil,8)
        ridx = self.g2r_u[dof_g]
        mask = ridx >= 0
        vals_u += np.bincount(ridx[mask], weights=local[mask], minlength=self.nfree_u)
        if len(active_fill_local) > 0:
            fe = self.active_fill_global
            localf = self.fbody_fill_local[active_fill_local].reshape(len(active_fill_local), 8).copy()
            if self.new_fill_global:
                scale = np.ones(len(fe))
                for i, gid in enumerate(fe):
                    if int(gid) in self.new_fill_global:
                        scale[i] = self.new_fill_factor
                localf *= np.repeat(scale[:, None], 8, axis=1)
            dof_gf = self.elem_udof[fe]
            ridxf = self.g2r_u[dof_gf]
            maskf = ridxf >= 0
            vals_u += np.bincount(ridxf[maskf], weights=localf[maskf], minlength=self.nfree_u)
        return vals_u.astype(float)

    def unpack(self, x):
        """x free vector length nfree -> v_global u dofs, p_new_global p dofs"""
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
        """Return residual vector (nfree,) and optional sparse Jacobian, plus info."""
        v_global, p_global = self.unpack(x)
        free_u_global = self.free_u_global
        free_p_global = self.free_p_global
        # ---- soil constitutive ----
        B_soil = self.mesh['B'][self.soil_elems]  # (nsoil,4,3,8)
        dof_soil = self.elem_udof[self.soil_elems]  # (nsoil,8)
        u_e_soil = v_global[dof_soil]  # (nsoil,8)
        eps2 = np.einsum('egai,ei->ega', B_soil, u_e_soil)  # (nsoil,4,3)
        n_gp_s = self.nsoil * 4
        eps6 = np.zeros((n_gp_s, 6))
        eps2f = eps2.reshape(n_gp_s, 3)
        eps6[:, 0] = eps2f[:, 0]
        eps6[:, 2] = eps2f[:, 1]
        eps6[:, 5] = eps2f[:, 2]
        sig_start = self.sig_soil
        pc_start = self.pc_soil
        t0 = time.time()
        sig_new, pc_new, D6, npl = soft_soil_update(eps6, sig_start, pc_start,
                                                    self.pars_soil, nsub=1)
        self.last_soil_time = time.time() - t0
        D2 = D6[:, [0, 2, 5], :][:, :, [0, 2, 5]]  # (ngp,3,3)
        sig2 = sig_new[:, [0, 2, 5]]  # (ngp,3)
        D2e = D2.reshape(self.nsoil, 4, 3, 3)
        sig2e = sig2.reshape(self.nsoil, 4, 3)

        # ---- fill constitutive (elastic for now) ----
        if len(self.active_fill_local) > 0:
            fe = self.active_fill_global
            fl = self.active_fill_local
            B_fill_all = self.mesh['B'][self.fill_elems]  # (nfill,4,3,8)
            dof_fill_all = self.elem_udof[self.fill_elems]
            u_e_fill = v_global[dof_fill_all[fl]]  # (naf,8)
            eps2_f = np.einsum('egai,ei->ega', B_fill_all[fl], u_e_fill)
            nf_gp = len(fl) * 4
            eps6_f = np.zeros((nf_gp, 6))
            eps2ff = eps2_f.reshape(nf_gp, 3)
            eps6_f[:, 0] = eps2ff[:, 0]
            eps6_f[:, 2] = eps2ff[:, 1]
            eps6_f[:, 5] = eps2ff[:, 2]
            # strain increment relative to activation; for already active fill,
            # stress starts from committed; for newly active committed zero
            idx_gp = (fl[:, None] * 4 + np.arange(4)[None, :]).ravel()
            sig_f_start = self.sig_fill[idx_gp]
            # Mohr-Coulomb elastoplastic update for fill
            if need_jac:
                sig_f_new_flat, D6_f = mc_update_tangent(
                    sig_f_start, eps6_f, self.fill_E, self.fill_nu,
                    self.fill_c, self.fill_phi, self.fill_psi)
            else:
                sig_f_new_flat = mc_update(
                    sig_f_start, eps6_f, self.fill_E, self.fill_nu,
                    self.fill_c, self.fill_phi, self.fill_psi)
                D6_f = None
            sig2_f = sig_f_new_flat[:, [0, 2, 5]].reshape(len(fl), 4, 3)
            if need_jac:
                D2_f = D6_f[:, [0, 2, 5], :][:, :, [0, 2, 5]]
                D2_f_e = D2_f.reshape(len(fl), 4, 3, 3)
            else:
                D2_f_e = None
        else:
            idx_gp = np.array([], dtype=int)
            sig_f_new_flat = np.zeros((0, 6))
            sig2_f = np.zeros((0, 4, 3))
            D2_f_e = np.zeros((0, 4, 3, 3))

        wdet = self.mesh['wdet']
        # internal force soil: f_sig (nsoil,8)
        Bs = B_soil
        w_s = wdet[self.soil_elems]
        f_sig_soil = np.einsum('egai,ega,eg->ei', Bs, sig2e, w_s)
        # tangent
        if need_jac:
            BDB = np.einsum('egai,egab,egbj->egij', Bs, D2e, Bs)
            K_e_soil = np.einsum('egij,eg->eij', BDB, w_s)
        if len(self.active_fill_local) > 0:
            Bf = self.mesh['B'][fe]
            w_f = wdet[fe]
            f_sig_fill = np.einsum('egai,ega,eg->ei', Bf, sig2_f, w_f)
            if need_jac:
                BDB_f = np.einsum('egai,egab,egbj->egij', Bf, D2_f_e, Bf)
                K_e_fill = np.einsum('egij,eg->eij', BDB_f, w_f)
                del BDB_f
        else:
            f_sig_fill = np.zeros((0, 8))
            if need_jac:
                K_e_fill = np.zeros((0, 8, 8))

        # ---- assemble residual ----
        Ru = np.zeros(self.nfree_u)
        # soil internal
        dof_s = self.elem_udof[self.soil_elems]
        ridx_s = self.g2r_u[dof_s]
        mask_s = ridx_s >= 0
        Ru += np.bincount(ridx_s[mask_s], weights=f_sig_soil[mask_s], minlength=self.nfree_u)
        if len(self.active_fill_local) > 0:
            dof_f = self.elem_udof[fe]
            ridx_f = self.g2r_u[dof_f]
            mask_f = ridx_f >= 0
            Ru += np.bincount(ridx_f[mask_f], weights=f_sig_fill[mask_f], minlength=self.nfree_u)
        # pressure coupling equilibrium -Q^T p and body
        p_vec = p_global[self.free_p_global]
        Ru += -self.Q_sub.T @ p_vec
        Ru -= self.f_body_free
        # continuity
        v_vec = v_global[self.free_u_global]
        Rp = self.Q_sub @ v_vec + self.Jpp_const @ p_vec
        # storage term subtract S*M*p_start? Our Jpp_const includes S*M*p_new; residual storage S(p_new-p_start)
        # so add -S M p_start
        if self.undrained or self.dt >= 0:
            Rp -= S_STORAGE * (self.M_sub @ self.p_start_free)
        R = np.concatenate([Ru, Rp])

        if not need_jac:
            return R, None, dict(sig_new=sig_new, pc_new=pc_new, sig_f_new=sig_f_new_flat,
                                 idx_gp=idx_gp, npl=npl)

        # ---- assemble Jacobian ----
        # K_uu from soil + fill
        rows_list, cols_list, vals_list = [], [], []
        # soil
        idx = self.g2r_u[dof_s]  # (nsoil,8)
        ii, jj = np.meshgrid(np.arange(8), np.arange(8), indexing='ij')
        ridx_el = idx[:, ii]  # (nsoil,8,8) row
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
        # full Jacobian blocks
        Juu = Kuu
        Jup = -self.Q_sub.T
        Jpu = self.Q_sub
        Jpp = self.Jpp_const
        J = sp.bmat([[Juu, Jup], [Jpu, Jpp]], format='csc')
        return R, J, dict(sig_new=sig_new, pc_new=pc_new, sig_f_new=sig_f_new_flat,
                          idx_gp=idx_gp, npl=npl)

    def commit(self, info, x):
        self.sig_soil = info['sig_new'].copy()
        self.pc_soil = info['pc_new'].copy()
        if len(info['idx_gp']) > 0:
            self.sig_fill[info['idx_gp'], :] = info['sig_f_new']
        v_global, p_global = self.unpack(x)
        self.u_committed += v_global
        self.p_committed = p_global.copy()

    def solve_stage(self, active_fill_elems, dt, undrained=False, max_iter=25, verbose=True,
                    new_fill_elems=None, new_fill_factor=1.0):
        self.setup_stage(active_fill_elems, dt, undrained,
                         new_fill_elems=new_fill_elems, new_fill_factor=new_fill_factor)
        x = self.pack_initial()
        R, J, info = self.eval(x, need_jac=True)
        rnorm = np.linalg.norm(R)
        # scaling criterion
        tol = 1e-7 * max(1.0, self.f_body_scale, np.linalg.norm(x[self.nfree_u:]) if self.nfree_p else 1.0)
        # separate scales: use residual norm relative to first
        r0 = rnorm
        if verbose:
            print(f"  stage setup nfree={self.nfree} nfree_u={self.nfree_u} nfree_p={self.nfree_p} "
                  f"dt={dt} undr={undrained} R0={rnorm:.3e} R0u={np.linalg.norm(R[:self.nfree_u]):.3e} "
                  f"R0p={np.linalg.norm(R[self.nfree_u:]):.3e}")
        converged = False
        for it in range(max_iter):
            # compute step
            try:
                dx = spla.spsolve(J, -R)
            except Exception as e:
                print('spsolve failed', e)
                break
            # check finite
            if not np.all(np.isfinite(dx)):
                print('  nonfinite dx')
                break
            # line search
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
                print(f"    it {it:2d} alpha={alpha:.3g} |R|={rnorm:.3e} "
                      f"|Ru|={np.linalg.norm(R[:self.nfree_u]):.3e} "
                      f"|Rp|={np.linalg.norm(R[self.nfree_u:]):.3e} "
                      f"|dxu|={np.max(np.abs(dx[:self.nfree_u])):.3e} "
                      f"|dxp|={np.max(np.abs(dx[self.nfree_u:])):.3e}")
            # convergence test
            du = np.max(np.abs(x[:self.nfree_u])) if self.nfree_u else 0.0
            dp = np.max(np.abs(x[self.nfree_u:])) if self.nfree_p else 0.0
            if rnorm < tol and it >= 1:
                converged = True
                break
            # also accept if increments tiny after residual decent
            # recompute J/info at x
            R, J, info = self.eval(x, need_jac=True)
        if not converged and verbose:
            print('  NOT CONVERGED', rnorm, tol)
        return converged, x, info, rnorm

    def run(self, max_lift=14, consolidate=True, verbose=True,
            nload=4, ntime=4, max_iter=25):
        prob = self.prob
        results = []
        active_fill = []
        # node at x=0,z=0
        dist = self.nodes[:, 0] ** 2 + self.nodes[:, 1] ** 2
        center_node = int(np.argmin(dist))
        self.center_node = center_node
        print('center node', center_node, self.nodes[center_node])

        lift_elems = {k: np.where((self.kind == 'fill') & (self.lift == k))[0] for k in range(1, max_lift + 1)}

        t_start = time.time()
        failed_at = None
        for idx in range(1, max_lift + 1):
            H = idx * 0.5
            new_elems = list(lift_elems[idx])
            active_fill = list(active_fill) + new_elems
            print(f"=== Lift {idx} plastic H={H:.1f} m ({nload} load substeps) ===")
            ok = True
            last_x = None
            last_info = None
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
                last_x = x; last_info = info
            if not ok:
                break
            uz = self.u_committed[2 * center_node + 1]
            results.append(dict(stage=f'plastic {idx}', H=H, settlement=-uz,
                                pnorm=np.linalg.norm(self.p_committed), time=time.time() - t_start))
            if consolidate:
                print(f"=== Lift {idx} consolidation H={H:.1f} m ({ntime} time substeps) ===")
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
                uz = self.u_committed[2 * center_node + 1]
                results.append(dict(stage=f'consol {idx}', H=H, settlement=-uz,
                                    pnorm=np.linalg.norm(self.p_committed), time=time.time() - t_start))
        return results, failed_at


if __name__ == '__main__':
    prob = load_problem()
    model = Model2D(prob)
    print('nodes', model.nnode, 'elems', model.ne, 'soil', model.nsoil, 'fill', model.nfill,
          'nsoil_nodes', model.nsoil_nodes)
    # quick initial residual check in soil stage
    model.setup_stage([], 0.0, undrained=True)
    x = model.pack_initial()
    R, _, _ = model.eval(x, need_jac=False)
    print('initial soil residual norms', np.linalg.norm(R[:model.nfree_u]),
          np.linalg.norm(R[model.nfree_u:]))
    print('max initial Ru', np.max(np.abs(R[:model.nfree_u])),
          'max Rp', np.max(np.abs(R[model.nfree_u:])))
    # run maybe 1 lift for test if flag
    if len(sys.argv) > 1 and sys.argv[1] == 'test':
        res, failed = model.run(max_lift=1, consolidate=True, verbose=True)
        print(res, failed)
