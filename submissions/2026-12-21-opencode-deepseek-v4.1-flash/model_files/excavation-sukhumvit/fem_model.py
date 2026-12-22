import json, math, time, sys, os
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# -----------------------------------------------------------------------------
# Load problem
# -----------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
with open(os.path.join(ROOT, 'data', 'problem.json')) as f:
    prob = json.load(f)
MESH_FACTOR = float(os.environ.get('MESH_FACTOR', '1.0'))
XMAX = float(os.environ.get('XMAX', '71.5'))
ZMIN = float(os.environ.get('ZMIN', '-45.0'))
DIG_DZ = float(os.environ.get('DIG_DZ', '1.0'))
K_PEN = float(os.environ.get('K_PEN', '1.0e6'))
TAG = os.environ.get('TAG', '')

materials = prob['materials']
thicknesses = prob['boreholes'][0]['thicknesses']
layer_order = prob['layer_materials_top_down']

# layer top depths
layer_tops = np.concatenate(([0.0], np.cumsum(thicknesses)[:-1]))
layer_bots = np.cumsum(thicknesses)

def build_material_props():
    nmat = len(materials)
    keys = ['e50_ref','eoed_ref','eur_ref','m','c','phi','k0_nc','r_f','pref','nu_ur']
    props = {k: np.zeros(nmat) for k in keys}
    und = np.zeros(nmat, dtype=bool)
    gamma = np.zeros(nmat)
    for i, mat in enumerate(materials):
        hs = mat['hardening_soil']
        props['e50_ref'][i] = hs['e50_ref']
        props['eoed_ref'][i] = hs['eoed_ref']
        props['eur_ref'][i] = hs['eur_ref']
        props['m'][i] = hs['m']
        props['c'][i] = mat['c']
        props['phi'][i] = mat['phi']
        props['k0_nc'][i] = hs['k0_nc']
        props['r_f'][i] = hs['r_f']
        props['pref'][i] = hs['p_ref']
        props['nu_ur'][i] = hs['nu_ur']
        und[i] = (mat['drainage'].lower() == 'undrained')
        gamma[i] = mat['gamma_sat']
    phi = np.deg2rad(props['phi'])
    sinphi = np.sin(phi)
    props['sinphi'] = sinphi
    props['cosphi'] = np.cos(phi)
    props['tanphi'] = np.tan(phi)
    props['ccot'] = props['c'] / np.where(sinphi > 1e-12, np.tan(phi), 1.0)
    # for phi=0 fallback (none here)
    props['M_f'] = 2.0 * sinphi / (1.0 - sinphi)
    props['M_a'] = props['M_f'] / props['r_f']
    props['S_ref'] = props['ccot'] + props['pref']
    props['is_undrained'] = und
    props['gamma'] = gamma
    return props

MP = build_material_props()
E50_MULT = float(os.environ.get('E50_MULT', '1.0'))
EUR_MULT = float(os.environ.get('EUR_MULT', '1.0'))
EOED_MULT = float(os.environ.get('EOED_MULT', '1.0'))
BAR_FACTOR = float(os.environ.get('BAR_FACTOR', '1.0'))
WALL_WEIGHT = os.environ.get('WALL_WEIGHT', '0') == '1'
SMALL_STRAIN = os.environ.get('SMALL_STRAIN', '0') == '1'
G0_REF_MULT = float(os.environ.get('G0_MULT', '1.0'))
# build G0 and gamma07 per GP later from MP materials
MP['e50_ref'] = MP['e50_ref'] * E50_MULT
MP['eoed_ref'] = MP['eoed_ref'] * EOED_MULT
MP['eur_ref'] = MP['eur_ref'] * EUR_MULT
if SMALL_STRAIN:
    g0s = np.array([m['hardening_soil'].get('g0_ref', 0.0) for m in materials], dtype=float) * G0_REF_MULT
    gam07s = np.array([m['hardening_soil'].get('gamma_07', 2e-4) for m in materials], dtype=float)
    MP['g0_ref'] = g0s
    MP['gamma_07'] = gam07s

# -----------------------------------------------------------------------------
# Mesh
# -----------------------------------------------------------------------------
def make_1d_segments(segments, zero=0.0):
    edges = [zero]
    for a, b, h in segments:
        n = max(1, int(math.ceil((b - a) / h - 1e-9)))
        edges.extend(list(np.linspace(a, b, n + 1)[1:]))
    # unique sorted
    arr = np.array(edges)
    arr = np.unique(np.round(arr, 8))
    return arr

# x edges: [0, 11.5] excavation interior, then behind wall
x_inside_h = 0.55 * MESH_FACTOR
x_segments = [
    (0.0, 11.5, x_inside_h),
    (11.5, 14.5, 0.35 * MESH_FACTOR),
    (14.5, 20.0, 0.7 * MESH_FACTOR),
    (20.0, 32.0, 1.4 * MESH_FACTOR),
    (32.0, 45.0, 2.5 * MESH_FACTOR),
    (45.0, XMAX, 4.0 * MESH_FACTOR),
]
x_edges = make_1d_segments(x_segments, 0.0)
# ensure exact key x
x_edges = np.unique(np.concatenate([x_edges, [0.0, 11.5, XMAX]]))

# z edges ascending from bottom to top; construct top-down key segments
z_key = [0.0, -1.5, -2.5, -7.5, -12.0, -12.5, -14.0, -20.0, -21.0, -21.5, -26.0, -27.9, -45.0]
if ZMIN < -45.0 - 1e-6:
    z_key.append(ZMIN)
z_h = [0.5, 0.5, 0.55, 0.55, 0.5, 0.5, 0.75, 0.55, 0.5, 1.0, 1.0, 1.5]
if ZMIN < -45.0 - 1e-6:
    z_h.append(1.5)
z_desc = [0.0]
for i in range(len(z_key) - 1):
    a, b = z_key[i], z_key[i+1]
    h = z_h[i] * MESH_FACTOR
    n = max(1, int(math.ceil((a - b) / h - 1e-9)))
    seg = np.linspace(a, b, n + 1)
    z_desc.extend(list(seg[1:]))
z_edges = np.unique(np.round(np.array(z_desc), 8))  # ascending
# sort ascending
z_edges = np.sort(z_edges)
# ensure key exactly included
z_edges = np.unique(np.concatenate([z_edges, np.array(z_key)]))

nx = len(x_edges) - 1
nz = len(z_edges) - 1
nnx = nx + 1
nnz = nz + 1
Nnodes = nnx * nnz

# node coordinates: node id = iz*nnx + ix
Xnode = np.zeros(Nnodes); Znode = np.zeros(Nnodes)
for iz in range(nnz):
    for ix in range(nnx):
        nid = iz*nnx + ix
        Xnode[nid] = x_edges[ix]
        Znode[nid] = z_edges[iz]

# elements: e = iz*nx + ix, nodes CCW bottom-left, bottom-right, top-right, top-left
Nelem = nx * nz
elem_ix = np.zeros(Nelem, dtype=int); elem_iz = np.zeros(Nelem, dtype=int)
elem_nodes = np.zeros((Nelem,4), dtype=int)
xc = np.zeros(Nelem); zc = np.zeros(Nelem); dx = np.zeros(Nelem); dz = np.zeros(Nelem)
e = 0
for iz in range(nz):
    for ix in range(nx):
        n0 = iz*nnx + ix
        n1 = iz*nnx + ix + 1
        n2 = (iz+1)*nnx + ix + 1
        n3 = (iz+1)*nnx + ix
        elem_nodes[e] = [n0,n1,n2,n3]
        xc[e] = 0.5*(x_edges[ix]+x_edges[ix+1])
        zc[e] = 0.5*(z_edges[iz]+z_edges[iz+1])
        dx[e] = x_edges[ix+1]-x_edges[ix]
        dz[e] = z_edges[iz+1]-z_edges[iz]
        elem_ix[e]=ix; elem_iz[e]=iz
        e += 1
area = dx*dz

# material index per element from borehole layers
def depth_to_layer(depth):
    for k in range(len(thicknesses)):
        if depth <= layer_bots[k] + 1e-9:
            return k
    return len(thicknesses)-1
depth_c = -zc
mat_elem = np.array([layer_order[depth_to_layer(d)] for d in depth_c], dtype=int)

# element DOFs (8 local: u0,w0,u1,w1,...)
elem_dofs = np.zeros((Nelem,8), dtype=int)
for i in range(4):
    elem_dofs[:,2*i] = 2*elem_nodes[:,i]
    elem_dofs[:,2*i+1] = 2*elem_nodes[:,i]+1

# Gauss points / shape functions / B-bar
ngp = 4
gp_xi = np.array([-1.0,-1.0,1.0,1.0])/math.sqrt(3.0)
gp_eta = np.array([-1.0,1.0,1.0,-1.0])/math.sqrt(3.0)
# Reference shape derivatives dN/dxi, dN/deta for nodes [(-1,-1),(1,-1),(1,1),(-1,1)]
def shape_ref(xi, eta):
    N = np.array([(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)])/4.0
    dN_dxi = np.array([-(1-eta), (1-eta), (1+eta), -(1+eta)])/4.0
    dN_deta = np.array([-(1-xi), -(1+xi), (1+xi), (1-xi)])/4.0
    return N, dN_dxi, dN_deta

B_all = np.zeros((Nelem, ngp, 3, 8))
Bv_all = np.zeros((Nelem, ngp, 8))
wdet_all = np.zeros((Nelem, ngp))
for g in range(ngp):
    N, dN_dxi, dN_deta = shape_ref(gp_xi[g], gp_eta[g])
    # for each element vectorized
    dN_dx = dN_dxi[None,:] * (2.0/dx[:,None])
    dN_dz = dN_deta[None,:] * (2.0/dz[:,None])
    # B rows
    B = np.zeros((Nelem,3,8))
    for i in range(4):
        B[:,0,2*i] = dN_dx[:,i]
        B[:,1,2*i+1] = dN_dz[:,i]
        B[:,2,2*i] = dN_dz[:,i]
        B[:,2,2*i+1] = dN_dx[:,i]
    B_all[:,g,:,:] = B
    Bv_all[:,g,:] = B[:,0,:] + B[:,1,:]
    wdet_all[:,g] = area/4.0  # weight 1 * detJ (area/4)
B_std_all = B_all.copy()
# B-bar modify volumetric part using mean over 4 GP
Bv_mean = Bv_all.mean(axis=1)  # (Nelem,8)
for g in range(ngp):
    delta = Bv_mean - Bv_all[:,g,:]
    B_all[:,g,0,:] += 0.5*delta
    B_all[:,g,1,:] += 0.5*delta
    # update Bv used for penalty = row0+row1 = Bv_mean (same all g)
    Bv_all[:,g,:] = Bv_mean

# GP arrays for all elements (E*4)
Nallgp = Nelem*ngp
gp_elem = np.repeat(np.arange(Nelem), ngp)
gp_local = np.tile(np.arange(ngp), Nelem)
gp_mat = np.repeat(mat_elem, ngp)
gp_x = np.repeat(xc, ngp)
gp_z = np.repeat(zc, ngp)
gp_dx = np.repeat(dx, ngp)
gp_dz = np.repeat(dz, ngp)
# use actual Gauss point coordinates for initial stress? use z of GP
gp_x = np.repeat(xc, ngp) + np.tile(gp_xi, Nelem)*np.repeat(dx/2.0, ngp)
gp_z = np.repeat(zc, ngp) + np.tile(gp_eta, Nelem)*np.repeat(dz/2.0, ngp)

# Material property arrays per GP
def gp_prop(name):
    return MP[name][gp_mat]
P_e50 = gp_prop('e50_ref'); P_eoed = gp_prop('eoed_ref'); P_eur = gp_prop('eur_ref')
P_m = gp_prop('m'); P_c = gp_prop('c'); P_phi = gp_prop('phi'); P_sin = gp_prop('sinphi')
P_ccot = gp_prop('ccot'); P_pref = gp_prop('pref'); P_rf = gp_prop('r_f')
P_Mf = gp_prop('M_f'); P_Ma = gp_prop('M_a'); P_Sref = gp_prop('S_ref')
P_nuur = gp_prop('nu_ur'); P_k0 = gp_prop('k0_nc'); P_gamma = gp_prop('gamma')
P_und = MP['is_undrained'][gp_mat]
P_e50ref = P_e50; P_eurref = P_eur
if SMALL_STRAIN:
    P_g0ref = gp_prop('g0_ref')
    P_gam07 = gp_prop('gamma_07')
else:
    P_g0ref = None; P_gam07 = None

# -----------------------------------------------------------------------------
# Pore pressure profile and initial stress
# -----------------------------------------------------------------------------
pp_z = np.array([p[0] for p in prob['pore_pressure_profile_z_kPa']], dtype=float)
pp_u = np.array([p[1] for p in prob['pore_pressure_profile_z_kPa']], dtype=float)
# build depth (positive down) profile; add surface if needed
depth_pp = -pp_z
# sort ascending depth
order = np.argsort(depth_pp)
depth_pp = depth_pp[order]; u_pp = pp_u[order]
# enforce u=0 at depth <= 2 (head -2)
def pore_pressure(z):
    depth = -z
    # for depth < first point (2m) -> 0
    d_ext = np.concatenate(([0.0], depth_pp, [100.0]))
    u_ext = np.concatenate(([0.0], u_pp, [u_pp[-1] + (u_pp[-1]-u_pp[-2])/(depth_pp[-1]-depth_pp[-2])* (100.0-depth_pp[-1])]))
    return np.interp(depth, d_ext, u_ext)

u0_gp = pore_pressure(gp_z)

def material_unit_weight(mat_id):
    return MP['gamma'][mat_id]

def sigma_v_total_at(z):
    # z negative or zero, depth positive
    depth = -np.asarray(z)
    # integrate gamma piecewise top-down
    out = np.zeros_like(depth, dtype=float)
    rem = depth.copy()
    for k in range(len(thicknesses)):
        g = MP['gamma'][layer_order[k]]
        h = thicknesses[k]
        part = np.clip(rem, 0.0, h)
        out += part * g
        rem = rem - part
    # if below last (shouldn't happen)
    if np.any(rem > 0):
        out += rem * MP['gamma'][layer_order[-1]]
    return out

sigv_tot_gp = sigma_v_total_at(gp_z)
sigv_eff_gp = sigv_tot_gp - u0_gp
sigv_eff_gp = np.maximum(sigv_eff_gp, 0.1)
sigh_eff_gp = P_k0 * sigv_eff_gp

# State arrays: compression positive effective stress components [xx,zz,xz,yy]
state_s = np.zeros((Nallgp,4))
state_s[:,0] = sigh_eff_gp
state_s[:,1] = sigv_eff_gp
state_s[:,2] = 0.0
state_s[:,3] = sigh_eff_gp
state_kappa = np.zeros(Nallgp)
state_pp = np.zeros(Nallgp)  # excess pore pressure (compression positive), undrained only
state_gamma = np.zeros(Nallgp)  # max strain amplitude for optional HSsmall

# initial kappa so yield cone passes through initial stress
def principal3(s):
    sxx = s[:,0]; szz = s[:,1]; sxz = s[:,2]; syy = s[:,3]
    tr = 0.5*(sxx+szz)
    diff = 0.5*(sxx-szz)
    R = np.sqrt(diff*diff + sxz*sxz)
    ea = tr + R; eb = tr - R
    # sort three values ea, eb, syy
    s1 = np.maximum(np.maximum(ea, eb), syy)
    s3 = np.minimum(np.minimum(ea, eb), syy)
    s2 = ea + eb + syy - s1 - s3
    return s1, s2, s3

s1i, s2i, s3i = principal3(state_s)
q0 = s1i - s3i
S0 = s3i + P_ccot
M0 = q0 / S0
# clamp M0 a bit below M_f
M0 = np.minimum(M0, 0.98*P_Mf)
Kfac0 = (S0**(1.0-P_m)) * (P_Sref**P_m)
A0 = 1.0/(2.0*P_e50ref)
B0 = 1.0/P_eurref
state_kappa = Kfac0 * (A0*M0/(1.0 - M0/P_Ma) - B0*M0)
state_kappa = np.maximum(state_kappa, 0.0)

# -----------------------------------------------------------------------------
# Constitutive update (simplified Hardening Soil: stress-dependent stiffness,
# hyperbolic shear hardening, Mohr-Coulomb cone, non-associated von Mises flow)
# -----------------------------------------------------------------------------
# (penalty value and mesh/tag options read at top)

def hardening_M(kappa, S, e50_ref, eur_ref, m, S_ref, M_f, M_a, need_deriv=False):
    # clamp S
    S = np.maximum(S, 1e-4)
    Kfac = (S**(1.0-m)) * (S_ref**m)
    A0 = 1.0/(2.0*e50_ref)
    B0 = 1.0/eur_ref
    kb = kappa / Kfac
    aa = B0/M_a
    bb = (A0 - B0) + kb/M_a
    cc = -kb
    disc = bb*bb - 4.0*aa*cc
    Mq = (-bb + np.sqrt(np.maximum(disc, 0.0)))/(2.0*aa)
    capped = Mq >= M_f
    M = np.minimum(M_f, Mq)
    if not need_deriv:
        return M
    # dM/dkappa at fixed S
    denom_N = A0/(1.0 - M/M_a)**2 - B0
    dMdk = 1.0/(Kfac * denom_N)
    dMdk = np.where(capped, 0.0, dMdk)
    # dM/dS at fixed kappa
    Nval = A0*M/(1.0 - M/M_a) - B0*M
    dMdS = -(1.0-m)/S * Nval / denom_N
    dMdS = np.where(capped, 0.0, dMdS)
    return M, dMdk, dMdS

def plastic_update(s_old, kappa_old, eps_inc, midx, Efac=None):
    """Update effective stress (compression positive) for strain increment
    eps_inc (tension positive) components [eps_xx, eps_zz, gamma_xz].
    s_old, kappa_old, eps_inc have N rows; midx gives global GP index for props.
    """
    e50 = P_e50ref[midx]; eur = P_eurref[midx]; m = P_m[midx]; Sref = P_Sref[midx]
    Mf = P_Mf[midx]; Ma = P_Ma[midx]; ccot = P_ccot[midx]; nuur = P_nuur[midx]
    kappa = kappa_old
    s = s_old
    eps = eps_inc
    # old minor principal compression
    s1o, s2o, s3o = principal3(s)
    S_old = s3o + ccot
    S_min = 0.02*Sref
    S_for_E = np.maximum(S_old, S_min)
    E = eur * (S_for_E/Sref)**m
    if Efac is not None:
        E = E * Efac
    nu = nuur
    lam = E*nu/((1.0+nu)*(1.0-2.0*nu))
    G = E/(2.0*(1.0+nu))
    # strain increment in compression positive
    dec_xx = -eps[:,0]; dec_zz = -eps[:,1]; dgam = -eps[:,2]
    vol = dec_xx + dec_zz
    sxx = s[:,0] + (lam+2.0*G)*dec_xx + lam*dec_zz
    szz = s[:,1] + lam*dec_xx + (lam+2.0*G)*dec_zz
    syy = s[:,3] + lam*vol
    sxz = s[:,2] + G*dgam
    s_tr = np.column_stack((sxx,szz,sxz,syy))
    if os.environ.get('PURE_ELASTIC') == '1':
        return s_tr, kappa.copy()
    s1, s2, s3 = principal3(s_tr)
    qtri = s1 - s3
    S_tr = s3 + ccot
    M_tr = hardening_M(kappa, S_tr, e50, eur, m, Sref, Mf, Ma)
    f_tr = qtri - M_tr*S_tr
    yielded = f_tr > 1e-9
    s_new = s_tr.copy()
    kappa_new = kappa.copy()
    if np.any(yielded):
        ix = np.where(yielded)[0]
        # subset arrays
        s_t = s_tr[ix]
        s1t = s1[ix]; s2t = s2[ix]; s3t = s3[ix]
        qtr = qtri[ix]; Str = S_tr[ix]
        p = (s_t[:,0] + s_t[:,1] + s_t[:,3])/3.0
        dev1 = s1t - p; dev2 = s2t - p; dev3 = s3t - p
        qgen = np.sqrt(1.5*(dev1*dev1 + dev2*dev2 + dev3*dev3))
        qgen = np.maximum(qgen, 1e-12)
        Gs = G[ix]; cc = ccot[ix]; m_s = m[ix]; Sref_s = Sref[ix]
        e50s = e50[ix]; eurs = eur[ix]; Mfs = Mf[ix]; Mas = Ma[ix]
        kold = kappa[ix]
        maxdl = qgen/(3.0*Gs)*(1.0 - 1e-7)
        lo = np.zeros_like(qtr)
        hi = maxdl.copy()
        # initial guess from elastic stiffness
        dl = np.maximum((qtr - M_tr[ix]*Str)/(3.0*Gs + 1e-9), 0.0)
        dl = np.minimum(np.maximum(dl, 1e-12), maxdl*0.5)
        dscale = -3.0*Gs/qgen
        for it in range(25):
            scale = 1.0 - 3.0*Gs*dl/qgen
            scale = np.maximum(scale, 1e-10)
            s3n = p + scale*dev3
            Sn = s3n + cc
            qtrin = scale*qtr
            kn = kold + dl
            Mn, dMdk, dMdS = hardening_M(kn, Sn, e50s, eurs, m_s, Sref_s, Mfs, Mas, need_deriv=True)
            f = qtrin - Mn*Sn
            dqtri = dscale*qtr
            ds3 = dscale*dev3
            dSn = ds3
            dMn = dMdk + dMdS*dSn
            df = dqtri - (dMn*Sn + Mn*dSn)
            # bracket update: f>0 -> increase dl
            lo = np.where(f > 0.0, np.maximum(lo, dl), lo)
            hi = np.where(f <= 0.0, np.minimum(hi, dl), hi)
            # Newton proposal
            df_safe = np.where(np.abs(df) < 1e-12, -3.0*Gs, df)
            dl_new = dl - f/df_safe
            # safeguard: fall back to bisection if outside bracket or nonfinite
            bad = (~np.isfinite(dl_new)) | (dl_new <= lo) | (dl_new >= hi)
            dl_bis = 0.5*(lo + hi)
            dl_new = np.where(bad, dl_bis, dl_new)
            # avoid sitting exactly at bracket edge
            stepmax = np.max(np.abs(dl_new - dl))
            dl = dl_new
            if stepmax < 1e-13 and np.max(np.abs(f)) < 1e-7:
                break
        # final ensure within bracket
        dl = np.clip(dl, lo, hi)
        scale = 1.0 - 3.0*Gs*dl/qgen
        scale = np.maximum(scale, 1e-8)
        # update tensor
        p_tr = p
        dev_xx = s_t[:,0] - p_tr
        dev_zz = s_t[:,1] - p_tr
        dev_yy = s_t[:,3] - p_tr
        s_upd = np.empty_like(s_t)
        s_upd[:,0] = p_tr + scale*dev_xx
        s_upd[:,1] = p_tr + scale*dev_zz
        s_upd[:,2] = scale*s_t[:,2]
        s_upd[:,3] = p_tr + scale*dev_yy
        s_new[ix] = s_upd
        kappa_new[ix] = kold + dl
    return s_new, kappa_new

# -----------------------------------------------------------------------------
# Structural beams / bars / rotation DOFs
# -----------------------------------------------------------------------------
# rotation dof map
rot_nodes = set()
nelem_beam_defs = []  # (node1,node2,EA,EI,stage,type/name)
# helper to find exact node id from x,z
def node_at(ix,iz):
    return iz*nnx + ix

# wall at x=11.5 from z=-27.9 to 0
ix_wall = int(np.argmin(np.abs(x_edges-11.5)))
# find z index range
wall_z_idx = np.where((z_edges >= -27.9-1e-7) & (z_edges <= 1e-7))[0]
E_c = 28.0e6  # kPa
nu_c = 0.15
for a,b in zip(wall_z_idx[:-1], wall_z_idx[1:]):
    n1 = node_at(ix_wall, a); n2 = node_at(ix_wall, b)
    d = 1.0
    EA = E_c*d
    EI = E_c*d**3/12.0
    nelem_beam_defs.append((n1,n2,EA,EI,1,'wall'))
    rot_nodes.add(n1); rot_nodes.add(n2)

# slabs:
slab_defs = [(-1.5, 1.0, 3,'roof'), (-7.5,1.0,5,'access'), (-12.5,1.0,7,'concourse'), (-21.0,1.8,9,'base')]
slab_x_idx = np.where((x_edges >= -1e-7) & (x_edges <= 11.5+1e-7))[0]
for zlev, dslab, stage, nm in slab_defs:
    iz = int(np.argmin(np.abs(z_edges - zlev)))
    if abs(z_edges[iz]-zlev)>1e-5:
        raise RuntimeError('missing slab z '+str(zlev))
    for a,b in zip(slab_x_idx[:-1], slab_x_idx[1:]):
        n1 = node_at(a, iz); n2 = node_at(b, iz)
        EA = E_c*dslab
        EI = E_c*dslab**3/12.0
        nelem_beam_defs.append((n1,n2,EA,EI,stage,nm))
        rot_nodes.add(n1); rot_nodes.add(n2)

rot_nodes = sorted(rot_nodes)
Nbeamnodes = len(rot_nodes)
rot_map = {nid: 2*Nnodes + j for j,nid in enumerate(rot_nodes)}
Ndof = 2*Nnodes + Nbeamnodes

nbeams = len(nelem_beam_defs)
beam_n1 = np.array([d[0] for d in nelem_beam_defs], dtype=int)
beam_n2 = np.array([d[1] for d in nelem_beam_defs], dtype=int)
beam_EA = np.array([d[2] for d in nelem_beam_defs], dtype=float)
beam_EI = np.array([d[3] for d in nelem_beam_defs], dtype=float)
beam_stage = np.array([d[4] for d in nelem_beam_defs], dtype=int)
beam_names = [d[5] for d in nelem_beam_defs]

# beam dof indices (6 per element): [ux1,uz1,rot1, ux2,uz2,rot2]
beam_dofs = np.zeros((nbeams,6), dtype=int)
for i in range(nbeams):
    n1,n2 = beam_n1[i], beam_n2[i]
    beam_dofs[i] = [2*n1, 2*n1+1, rot_map[n1], 2*n2, 2*n2+1, rot_map[n2]]

# beam local stiffness and global K
def beam_K_local(EA, EI, L):
    k = np.zeros((6,6))
    k[0,0]=EA/L; k[0,3]=-EA/L; k[3,0]=-EA/L; k[3,3]=EA/L
    a=12*EI/L**3; b=6*EI/L**2; c=4*EI/L; d=2*EI/L
    k[1,1]=a; k[1,2]=b; k[1,4]=-a; k[1,5]=b
    k[2,1]=b; k[2,2]=c; k[2,4]=-b; k[2,5]=d
    k[4,1]=-a; k[4,2]=-b; k[4,4]=a; k[4,5]=-b
    k[5,1]=b; k[5,2]=d; k[5,4]=-b; k[5,5]=c
    return k

beam_Kglob = np.zeros((nbeams,6,6))
beam_len = np.zeros(nbeams)
for i in range(nbeams):
    n1,n2 = beam_n1[i], beam_n2[i]
    x1,z1 = Xnode[n1], Znode[n1]
    x2,z2 = Xnode[n2], Znode[n2]
    L = math.hypot(x2-x1, z2-z1)
    beam_len[i] = L
    c = (x2-x1)/L; s = (z2-z1)/L
    T = np.zeros((6,6))
    # local u = c*ux + s*uz; local v = -s*ux + c*uz; theta same
    T[0,0]=c; T[0,1]=s; T[1,0]=-s; T[1,1]=c; T[2,2]=1.0
    T[3,3]=c; T[3,4]=s; T[4,3]=-s; T[4,4]=c; T[5,5]=1.0
    kl = beam_K_local(beam_EA[i], beam_EI[i], L)
    beam_Kglob[i] = T.T @ kl @ T
    # store length maybe not needed

beam_fprev = np.zeros((nbeams,6))
beam_active = np.zeros(nbeams, dtype=bool)

# bars (columns/piles) at x=0
bar_defs = []
ix0 = 0
col_plate = [p for p in prob['plates'] if p['name']=='Columns'][0]
pile_plate = [p for p in prob['plates'] if p['name']=='Bored piles'][0]
EA_col = col_plate['e']*col_plate['d'] * BAR_FACTOR
EA_pile = pile_plate['e']*pile_plate['d'] * BAR_FACTOR
# columns z -21 to -1.5
col_idx = np.where((z_edges >= -21.0-1e-7) & (z_edges <= -1.5+1e-7))[0]
for a,b in zip(col_idx[:-1], col_idx[1:]):
    n1=node_at(0,a); n2=node_at(0,b)
    bar_defs.append((n1,n2,EA_col,1,'column'))
pile_idx = np.where((z_edges >= -45.0-1e-7) & (z_edges <= -21.0+1e-7))[0]
for a,b in zip(pile_idx[:-1], pile_idx[1:]):
    n1=node_at(0,a); n2=node_at(0,b)
    bar_defs.append((n1,n2,EA_pile,1,'pile'))
nbars = len(bar_defs)
bar_n1 = np.array([b[0] for b in bar_defs]); bar_n2 = np.array([b[1] for b in bar_defs])
bar_EA = np.array([b[2] for b in bar_defs]); bar_stage=np.array([b[3] for b in bar_defs])
bar_names=[b[4] for b in bar_defs]
# bar local dof = vertical translation dofs (w) at n1,n2
bar_dofs = np.zeros((nbars,2), dtype=int)
bar_k = np.zeros((nbars,2,2))
bar_L = np.zeros(nbars)
for i in range(nbars):
    n1,n2=bar_n1[i],bar_n2[i]
    L = abs(Znode[n2]-Znode[n1])
    bar_L[i]=L
    bar_dofs[i]=[2*n1+1, 2*n2+1]  # uz
    kk = bar_EA[i]/L
    bar_k[i]=[[kk,-kk],[-kk,kk]]
bar_fprev = np.zeros((nbars,2))
bar_active = np.zeros(nbars, dtype=bool)

# -----------------------------------------------------------------------------
# DOF constraints
# -----------------------------------------------------------------------------
fixed_dofs = set()
# symmetry x=0: ux=0
xi0_nodes = np.array([node_at(0,iz) for iz in range(nnz)])
for nid in xi0_nodes:
    fixed_dofs.add(2*nid)
# bottom z=-45: ux=uz=0
bot_nodes = np.array([node_at(ix,0) for ix in range(nnx)])
for nid in bot_nodes:
    fixed_dofs.add(2*nid); fixed_dofs.add(2*nid+1)
# right boundary x=71.5: ux=0
right_nodes = np.array([node_at(nnx-1,iz) for iz in range(nnz)])
for nid in right_nodes:
    fixed_dofs.add(2*nid)
# slab beam rotation at x=0: theta=0 (also wall? wall x=11.5 no)
for nid in rot_nodes:
    if abs(Xnode[nid]) < 1e-8:
        fixed_dofs.add(rot_map[nid])
# any isolated rotational dof? all rot nodes belong to beam; okay
fixed_mask = np.zeros(Ndof, dtype=bool)
for d in fixed_dofs:
    fixed_mask[d]=True
free_dofs = np.where(~fixed_mask)[0]
free_map = -np.ones(Ndof, dtype=int)
free_map[free_dofs] = np.arange(len(free_dofs))
Nfree = len(free_dofs)

print(f"Mesh: nx={nx}, nz={nz}, elems={Nelem}, nodes={Nnodes}, beams={nbeams}, bars={nbars}, dof={Ndof}, free={Nfree}")

# -----------------------------------------------------------------------------
# Assemble helpers
# -----------------------------------------------------------------------------
# Active elements mask
elem_removal = np.full(Nelem, -1, dtype=int)  # stage 2,4,6,8 or -1
inside = xc < 11.5 - 1e-9
# assign removal stage by zc
mask = inside & (zc > -1.5)
elem_removal[mask] = 2
mask = inside & (zc > -7.5) & (zc <= -1.5)
elem_removal[mask] = 4
mask = inside & (zc > -12.5) & (zc <= -7.5)
elem_removal[mask] = 6
mask = inside & (zc > -21.0) & (zc <= -12.5)
elem_removal[mask] = 8
# elements with centroid exactly boundary? grid aligned; check none
print('removal counts', [(s, int(np.sum(elem_removal==s))) for s in [2,4,6,8]])

active_soil = np.ones(Nelem, dtype=bool)
# GP active derived from active_soil

# Precompute element-local GP index array
gp_elem_flat = gp_elem
gp_idx_4 = (np.arange(Nelem)[:,None]*4 + np.arange(4)[None,:])  # (Nelem,4)

def get_active_gp_indices(active_mask):
    ae = np.where(active_mask)[0]
    gpind = (ae[:,None]*4 + np.arange(4)[None,:]).ravel()
    return ae, gpind

def assemble_soil(active_mask, u_step, need_tangent=True, tangent_only_yielded=True):
    """Return fint_global (Ndof,), Ksparse (Nfree x Nfree), and trial state arrays
    for active GPs."""
    ae, gpind = get_active_gp_indices(active_mask)
    nA = len(ae)
    if nA == 0:
        return np.zeros(Ndof), sp.csr_matrix((Nfree,Nfree)), None
    # element displacement increments
    ud = u_step[elem_dofs[ae]]  # (nA,8)
    Bsel = B_all[ae]  # (nA,4,3,8)
    deps = np.einsum('egij,ej->egi', Bsel, ud)  # (nA,4,3) tension positive
    deps_flat = deps.reshape(nA*4,3)
    s_old = state_s[gpind]
    k_old = state_kappa[gpind]
    # optional HSsmall strain-dependent stiffness factor
    Efac = None
    gamma_new = None
    if SMALL_STRAIN:
        utot = (u_total + u_step)[elem_dofs[ae]]  # (nA,8)
        eps_tot = np.einsum('egij,ej->egi', Bsel, utot).reshape(nA*4,3)
        ex = eps_tot[:,0]; ez = eps_tot[:,1]; gxz = eps_tot[:,2]
        tr = (ex + ez)/3.0
        dex = ex - tr; dez = ez - tr; dey = -tr; dxz = 0.5*gxz
        sum_dev2 = dex*dex + dez*dez + dey*dey + 2.0*dxz*dxz
        gamma_amp = np.sqrt(2.0*np.maximum(sum_dev2, 0.0))
        gamma_eff = np.maximum(state_gamma[gpind], gamma_amp)
        gamma_new = gamma_eff
        ratio = P_g0ref[gpind]*2.0*(1.0+P_nuur[gpind])/P_eurref[gpind]
        ratio = np.maximum(ratio, 1.0)
        Efac = ratio / (1.0 + 0.385*(gamma_eff/np.maximum(P_gam07[gpind], 1e-12)))
        Efac = np.maximum(1.0, Efac)
    # base update
    s_new, k_new = plastic_update(s_old, k_old, deps_flat, gpind, Efac=Efac)
    # total stresses tension positive (exclude effective stress conversion)
    # sigma_tot_tens = sigma_eff_tens - u0 - pp = -s_new - u0 - pp
    pp_new = state_pp[gpind].copy()
    # determine undrained per gp
    und = P_und[gpind]
    if np.any(und):
        # volumetric strain increment tension positive = deps_xx + deps_zz
        evol = deps_flat[:,0] + deps_flat[:,1]
        # compression positive volume = -evol
        pp_new[und] = pp_new[und] + K_PEN * (-evol[und])
    u0_here = u0_gp[gpind]
    sig_eff_tens = -s_new  # (N,4) but only xx,zz,xz,yy
    # total stress vector in FEM: normal xx,zz; shear xz (tension positive)
    sig_tot = np.empty((nA*4,3))
    sig_tot[:,0] = -(s_new[:,0] + u0_here + pp_new)
    sig_tot[:,1] = -(s_new[:,1] + u0_here + pp_new)
    sig_tot[:,2] = -s_new[:,2]
    sig4 = sig_tot.reshape(nA,4,3)
    wdet = wdet_all[ae]
    fe = np.einsum('eg,egik,egi->ek', wdet, Bsel, sig4)  # (nA,8)
    fint = np.zeros(Ndof)
    np.add.at(fint, elem_dofs[ae].ravel(), fe.ravel())
    if not need_tangent:
        return fint, None, (ae, gpind, s_new, k_new, pp_new, sig_tot, gamma_new)
    # tangent: elastic for non-yielded, numeric for yielded
    # Need yielded mask from base update; recompute quick using old/new? We'll compute
    # elastic tangent D_el from state old E_ur
    s1o, s2o, s3o = principal3(s_old)
    S_old = s3o + P_ccot[gpind]
    Smin = 0.02*P_Sref[gpind]
    E = P_eurref[gpind] * (np.maximum(S_old, Smin)/P_Sref[gpind])**P_m[gpind]
    if Efac is not None:
        E = E * Efac
    nu = P_nuur[gpind]
    lam = E*nu/((1+nu)*(1-2*nu))
    G = E/(2*(1+nu))
    D = np.zeros((nA*4,3,3))
    D[:,0,0] = lam+2*G; D[:,0,1]=lam
    D[:,1,0] = lam; D[:,1,1]=lam+2*G
    D[:,2,2] = G
    # identify yielded points: compare k_new != k_old (plastic) or stress diff
    yielded = np.abs(k_new - k_old) > 1e-14
    # Also points where trial f >0 but dl tiny; check via recompute base trial? use k diff okay
    if np.any(yielded):
        # numeric differentiation for yielded points only
        iy = np.where(yielded)[0]
        sy_old = s_old[iy]; ky_old = k_old[iy]; deps_y = deps_flat[iy].copy()
        # call plastic_update with subset arrays: pass idx=gpind? If idx not None, plastic_update
        # expects arrays indexed by global GP and eps_inc subset? Our plastic_update idx branch
        # uses e50[idx] and s_old[idx] AND eps=eps_inc unchanged, kappa_old[idx].
        # Easier: write temporary subset by passing full length arrays? We'll implement a helper
        # by creating sub-index local mapping: call with idx=None but swap globals not good.
        # Instead call plastic_update with idx=gpind[iy] where s_old/kappa_old are full arrays.
        # Need full s_old for that; we have state_s.
        h = 1e-6
        sel_gp = gpind[iy]
        Efac_y = None if Efac is None else Efac[iy]
        for j in range(3):
            deps_p = deps_y.copy()
            deps_p[:,j] += h
            s_pert, _ = plastic_update(state_s[sel_gp], state_kappa[sel_gp], deps_p, sel_gp, Efac=Efac_y)
            # D[:,i,j] = (s_new - sp)/h for effective tension stress = -s
            D[iy,:,j] = (s_new[iy,:3] - s_pert[:,:3])/h
    # add penalty tangent for undrained
    und_flat = und
    if np.any(und_flat):
        # D_pen = K_PEN * v v^T with v=[1,1,0]
        D[und_flat,0,0] += K_PEN
        D[und_flat,0,1] += K_PEN
        D[und_flat,1,0] += K_PEN
        D[und_flat,1,1] += K_PEN
    D = D.reshape(nA,4,3,3)
    Ke = np.einsum('eg,egia,egij,egjb->eab', wdet, Bsel, D, Bsel)  # (nA,8,8)
    # scatter sparse
    edofs = elem_dofs[ae]
    rows = np.repeat(edofs, 8, axis=1).ravel()
    cols = np.tile(edofs, (1,8)).ravel()
    vals = Ke.ravel()
    # map to free
    fr = free_map[rows]; fc = free_map[cols]
    keep = (fr >= 0) & (fc >= 0)
    K = sp.coo_matrix((vals[keep], (fr[keep], fc[keep])), shape=(Nfree,Nfree)).tocsr()
    return fint, K, (ae, gpind, s_new, k_new, pp_new, sig_tot, gamma_new)

def assemble_beams(beam_active, bar_active, u_step, need_tangent=True):
    fint = np.zeros(Ndof)
    rows=[]; cols=[]; vals=[]
    # beams
    bi = np.where(beam_active)[0]
    if len(bi):
        ud = u_step[beam_dofs[bi]]  # (nb,6)
        fe = beam_fprev[bi] + np.einsum('bij,bj->bi', beam_Kglob[bi], ud)
        np.add.at(fint, beam_dofs[bi].ravel(), fe.ravel())
        if need_tangent:
            Kb = beam_Kglob[bi]
            ed = beam_dofs[bi]
            rows.append(np.repeat(ed,6,axis=1).ravel())
            cols.append(np.tile(ed,(1,6)).ravel())
            vals.append(Kb.ravel())
    # bars
    bj = np.where(bar_active)[0]
    if len(bj):
        ud = u_step[bar_dofs[bj]]
        fe = bar_fprev[bj] + np.einsum('bij,bj->bi', bar_k[bj], ud)
        np.add.at(fint, bar_dofs[bj].ravel(), fe.ravel())
        if need_tangent:
            ed = bar_dofs[bj]
            rows.append(np.repeat(ed,2,axis=1).ravel())
            cols.append(np.tile(ed,(1,2)).ravel())
            vals.append(bar_k[bj].ravel())
    if need_tangent and rows:
        rows=np.concatenate(rows); cols=np.concatenate(cols); vals=np.concatenate(vals)
        fr=free_map[rows]; fc=free_map[cols]
        keep=(fr>=0)&(fc>=0)
        K=sp.coo_matrix((vals[keep],(fr[keep],fc[keep])),shape=(Nfree,Nfree)).tocsr()
    else:
        K = sp.csr_matrix((Nfree,Nfree))
    if need_tangent:
        # stabilize rotation DOFs of inactive beams (negligible artificial stiffness)
        stab = np.zeros(Nfree)
        for r in rot_map.values():
            fr = free_map[r]
            if fr >= 0:
                stab[fr] += 1e-3
        K = K + sp.diags(stab, format='csr')
    return fint, K

def external_load(active_soil):
    f = np.zeros(Ndof)
    ae = np.where(active_soil)[0]
    if len(ae):
        # vertical body force: -gamma*area/4 per node
        fz_e = -P_gamma[ae*4] * area[ae]  # total weight element
        nd = elem_nodes[ae]
        np.add.at(f, (2*nd+1).ravel(), (fz_e[:,None]/4.0).repeat(4,axis=1).ravel())
    if WALL_WEIGHT:
        bi = np.where(beam_active & (np.array(beam_names) == 'wall'))[0]
        if len(bi):
            wline = 16.5 * 1.0  # kN/m (plate w=16.5, d=1)
            w_e = wline * beam_len[bi]
            n1 = beam_n1[bi]; n2 = beam_n2[bi]
            np.add.at(f, 2*n1+1, -0.5*w_e)
            np.add.at(f, 2*n2+1, -0.5*w_e)
    if os.environ.get('DIAG'):
        f2 = np.zeros(Ndof)
        for e in range(Nelem):
            if active_soil[e]:
                g = MP['gamma'][mat_elem[e]]
                for n in elem_nodes[e]:
                    f2[2*n+1] += -g*area[e]/4.0
        print('external check max diff', np.max(np.abs(f2-f)), 'f2[4745]', f2[4745], 'f[4745]', f[4745])
    return f

u_total = np.zeros(Ndof)
# initial residual check (fixed loads)
fext0 = external_load(active_soil)
fint0, K0, _ = assemble_soil(active_soil, np.zeros(Ndof), need_tangent=False)
# compute residual on free
res_init = (fint0 - fext0)[free_dofs]
print('initial soil residual norm (free):', np.linalg.norm(res_init), 'max:', np.max(np.abs(res_init)))
print('initial external norm:', np.linalg.norm(fext0[free_dofs]))
if os.environ.get('DIAG'):
    sys.exit()

# -----------------------------------------------------------------------------
# Staged excavation
# -----------------------------------------------------------------------------
history = []  # per dig step wall profile

# activate stage 1 structures
beam_active[beam_stage <= 1] = True
bar_active[bar_stage <= 1] = True
# beam activation stages >1 later

def solve_step(active_soil, beam_active, bar_active, maxit=30, tol=1e-6, verbose=True):
    global u_total
    fext = external_load(active_soil)
    fscale = max(1.0, np.linalg.norm(fext[free_dofs]))
    du = np.zeros(Ndof)  # increment for this step
    # assemble constant beam/bar tangent once
    _, Kbeam = assemble_beams(beam_active, bar_active, np.zeros(Ndof), need_tangent=True)
    # evaluate residual and tangent/aux at a trial du
    def eval_state(du_try, need_tan=True):
        fint_s, Ks, aux = assemble_soil(active_soil, du_try, need_tangent=need_tan)
        fint_b, _ = assemble_beams(beam_active, bar_active, du_try, need_tangent=False)
        res = (fint_s + fint_b - fext)[free_dofs]
        return res, Ks, aux
    res, Ks, aux = eval_state(du, need_tan=True)
    rnorm = np.linalg.norm(res)
    for it in range(maxit):
        if verbose:
            print(f"  it {it:2d} |res|={rnorm:.4e}")
        if not np.isfinite(rnorm):
            return du, aux, False, it+1, rnorm
        if rnorm < tol*fscale or rnorm < 1e-7:
            return du, aux, True, it+1, rnorm
        K = Ks + Kbeam
        # tiny stabilization for orphaned DOFs of removed soil elements
        K = K + sp.diags(np.full(Nfree, 1.0e-3), format='csr')
        try:
            ddu_free = spla.spsolve(K, -res)
        except Exception as ex:
            print('spsolve failed', ex)
            return du, aux, False, it+1, rnorm
        if not np.all(np.isfinite(ddu_free)):
            print('nonfinite solve')
            return du, aux, False, it+1, rnorm
        ddu = np.zeros(Ndof); ddu[free_dofs] = ddu_free
        # backtracking line search on residual norm (full Newton accepted normally)
        alpha = 1.0
        accepted = False
        for ls in range(10):
            du_try = du + alpha*ddu
            res_try, Ks_try, aux_try = eval_state(du_try, need_tan=True)
            rnorm_try = np.linalg.norm(res_try)
            if np.isfinite(rnorm_try) and (rnorm_try <= rnorm*(1.0 - 1e-4*alpha) or rnorm_try < tol*fscale):
                du = du_try; res = res_try; rnorm = rnorm_try; Ks = Ks_try; aux = aux_try
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            # take the best small step anyway to avoid stalling
            du = du + alpha*ddu
            res, Ks, aux = eval_state(du, need_tan=True)
            rnorm = np.linalg.norm(res)
            if verbose:
                print(f"   line search failed, alpha={alpha}, rnorm={rnorm:.3e}")
    return du, aux, False, maxit, rnorm

# initial state variables
dig_steps = []  # (stage_index, target_depth)
# Stage 2 dig to -1.5: substeps
def add_dig_stage(stage_num, from_depth, to_depth, max_dz=1.0):
    # depths positive downward
    d = from_depth
    while d < to_depth - 1e-9:
        d = min(d + max_dz, to_depth)
        dig_steps.append((stage_num, -d))

add_dig_stage(2, 0.0, 1.5, 1.5)  # one step 1.5m? maybe 2 substeps .75
# We'll modify: stage2 0.75 steps
dig_steps = []
def add_dig_stage2(stage_num, from_depth, to_depth, max_dz=1.0):
    d=from_depth
    while d < to_depth-1e-9:
        d=min(d+max_dz,to_depth)
        dig_steps.append((stage_num,-d))
add_dig_stage2(2, 0.0, 1.5, 0.75)
add_dig_stage2(4, 1.5, 7.5, DIG_DZ)
add_dig_stage2(6, 7.5, 12.5, DIG_DZ)
add_dig_stage2(8, 12.5, 21.0, DIG_DZ)

print('dig steps:', len(dig_steps))

stage_activated = {1}
current_stage = 1
t0=time.time()
if WALL_WEIGHT:
    # Stage 1: install wall / columns / piles and apply wall self-weight
    du, aux, ok, nit, rnorm = solve_step(active_soil, beam_active, bar_active, maxit=30, tol=2e-6, verbose=False)
    print(f"Stage 1 wall installation: converged={ok} iters={nit} rnorm={rnorm:.3e} maxdu={np.max(np.abs(du)):.4e}")
    ae, gpind, s_new, k_new, pp_new, sig_tot, gamma_new = aux
    state_s[gpind] = s_new; state_kappa[gpind] = k_new; state_pp[gpind] = pp_new
    if gamma_new is not None: state_gamma[gpind] = gamma_new
    bi = np.where(beam_active)[0]
    if len(bi):
        ud = du[beam_dofs[bi]]; beam_fprev[bi] += np.einsum('bij,bj->bi', beam_Kglob[bi], ud)
    bj = np.where(bar_active)[0]
    if len(bj):
        ud = du[bar_dofs[bj]]; bar_fprev[bj] += np.einsum('bij,bj->bi', bar_k[bj], ud)
    u_total += du
for k,(stg, ztarget) in enumerate(dig_steps):
    # activate structures for stages <= stg (slabs at 3,5,7,9 happen before dig 4,6,8)
    # note dig step stg=2 occurs after stage1; stg=4 after stage3; etc.
    if stg == 2 and 3 not in stage_activated:
        # roof slab stage 3 should activate before digging below -1.5, i.e. between
        # stage2 (to -1.5) and stage4. Handled when leaving stage2 target -1.5;
        # but our first stg=4 dig step comes after stage2 complete; activate then.
        pass
    # activate any beam stages that must occur before this dig stage
    for bstage in range(1, stg):
        if bstage not in stage_activated:
            # activate slabs with beam_stage==bstage
            beam_active[beam_stage == bstage] = True
            stage_activated.add(bstage)
    # deactivate soil elements whose removal stage <= stg and whose top is above target?
    # Actually remove all inside elements with centroid z > ztarget that still active and stage<=stg.
    new_removed = active_soil & (elem_removal > 0) & (elem_removal <= stg) & (zc > ztarget - 1e-9)
    if np.any(new_removed):
        active_soil[new_removed] = False
    nact = int(active_soil.sum())
    print(f"Step {k+1}/{len(dig_steps)} stage {stg} target z={ztarget:.2f} active elems={nact} t={time.time()-t0:.1f}s")
    du, aux, ok, nit, rnorm = solve_step(active_soil, beam_active, bar_active, maxit=30, tol=2e-6, verbose=False)
    print(f"   converged={ok} iters={nit} rnorm={rnorm:.3e} maxdu={np.max(np.abs(du)):.4e}")
    if not ok:
        print('WARNING not converged at step', k)
    # commit state for active gps
    ae, gpind, s_new, k_new, pp_new, sig_tot, gamma_new = aux
    state_s[gpind] = s_new
    state_kappa[gpind] = k_new
    state_pp[gpind] = pp_new
    if gamma_new is not None:
        state_gamma[gpind] = gamma_new
    # update beam fprev and bar fprev
    bi = np.where(beam_active)[0]
    if len(bi):
        ud = du[beam_dofs[bi]]
        beam_fprev[bi] += np.einsum('bij,bj->bi', beam_Kglob[bi], ud)
    bj = np.where(bar_active)[0]
    if len(bj):
        ud = du[bar_dofs[bj]]
        bar_fprev[bj] += np.einsum('bij,bj->bi', bar_k[bj], ud)
    u_total += du
    # record wall profile
    wall_nodes = np.array([node_at(ix_wall,iz) for iz in wall_z_idx])
    # sort by z descending (top to bottom)
    order = np.argsort(-Znode[wall_nodes])
    wall_nodes = wall_nodes[order]
    prof = -u_total[2*wall_nodes]  # towards excavation positive
    history.append((k,stg,ztarget,Znode[wall_nodes].copy(),prof.copy()))
    print(f"   wall max={np.max(np.abs(prof))*1000:.3f} mm at depth={-zprof_tmp if False else -Znode[wall_nodes][np.argmax(np.abs(prof))]:.2f} m; top={prof[0]*1000:.3f} mm")

# final wall profile
wall_nodes = np.array([node_at(ix_wall,iz) for iz in wall_z_idx])
order = np.argsort(-Znode[wall_nodes]); wall_nodes=wall_nodes[order]
zprof = Znode[wall_nodes]
deflect = -u_total[2*wall_nodes]  # positive towards excavation
imax = np.argmax(np.abs(deflect))
print('FINAL max wall deflection (towards excavation) =', deflect[imax]*1000.0, 'mm at z=', zprof[imax], 'depth=', -zprof[imax])
print('full wall profile:')
for zz, dd in zip(zprof, deflect):
    print(f"  z={zz:7.2f} depth={-zz:6.2f} ux_towards_exc={dd*1000:8.3f} mm")

state_file = os.path.join(HERE, f'last_state{TAG}.npz')
np.savez(state_file, u_total=u_total, state_s=state_s,
         state_kappa=state_kappa, state_pp=state_pp, active_soil=active_soil,
         beam_active=beam_active, beam_fprev=beam_fprev, bar_active=bar_active,
         bar_fprev=bar_fprev, zprof=zprof, deflect=deflect,
         hist_k=np.array([h[0] for h in history]),
         hist_stg=np.array([h[1] for h in history]),
         hist_zt=np.array([h[2] for h in history]),
         hist_z=np.array([h[3] for h in history]),
         hist_prof=np.array([h[4] for h in history]))
print('done total time', time.time()-t0)
