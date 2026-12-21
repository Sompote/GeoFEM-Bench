import numpy as np, json, time, os, sys
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve

# ---------------- options ----------------
use_bouss = int(os.environ.get('BOUSS', '1'))
topbc = os.environ.get('TOPBC', 'vac')
botbc = os.environ.get('BOTBC', 'closed')
ocrmode = os.environ.get('OCRMODE', 'pop')
dz = float(os.environ.get('DZ', '0.25'))
nr1 = int(os.environ.get('NR1', '14'))
nr2 = int(os.environ.get('NR2', '20'))
tag = os.environ.get('TAG', '')
verbose = int(os.environ.get('VERBOSE', '0'))

base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
with open(os.path.join(base, 'data', 'problem.json')) as f:
    prob = json.load(f)

nr = nr1 + nr2
z_bottom = -18.0
nz = int(round(-z_bottom / dz))
zc = -dz * (np.arange(nz) + 0.5)
zface = np.linspace(0.0, z_bottom, nz + 1)

mats = prob['materials']
thick = prob['boreholes'][0]['thicknesses']
zb = np.concatenate(([0.0], -np.cumsum(thick)))
layer_idx = np.zeros(nz, dtype=int)
for k in range(nz):
    for j in range(len(thick)):
        if zc[k] <= zb[j] + 1e-9 and zc[k] > zb[j+1] - 1e-9:
            layer_idx[k] = j
            break

gamma = np.zeros(nz); lam = np.zeros(nz); kap = np.zeros(nz); pop = np.zeros(nz)
kh = np.zeros(nz); kv = np.zeros(nz); ocr = np.zeros(nz)
for k in range(nz):
    m = mats[prob['layer_materials_top_down'][layer_idx[k]]]
    gamma[k] = m['gamma_sat']
    ss = m['soft_soil']
    lam[k] = ss['lambda_s']; kap[k] = ss['kappa_s']
    pop[k] = ss['pop']; ocr[k] = ss['ocr']
    kh[k] = m['k_h']; kv[k] = m['k_v']

def integrate_weight(s):
    val = 0.0
    for j in range(len(thick)):
        zt = -zb[j]; zbdeep = -zb[j+1]
        if s <= zt: break
        d = min(s, zbdeep) - zt
        if d <= 0: continue
        m = mats[prob['layer_materials_top_down'][j]]
        val += m['gamma_sat'] * d
    return val
sig_v0 = np.array([integrate_weight(-zface[k] + dz/2) for k in range(nz)])

prof = np.array(prob['pore_pressure_profile_z_kPa'], dtype=float)
pz = prof[:, 0]; pu = prof[:, 1]
def interp_u(z):
    z = np.asarray(z)
    u = np.interp(z, pz[::-1], pu[::-1])
    mask = z > pz[0]
    u = np.where(mask, 10.0*(pz[0] - z), u)
    mask2 = z < pz[-1]
    u = np.where(mask2, pu[-1], u)
    return u
u0 = interp_u(zc)
sigv0_eff = sig_v0 - u0
if ocrmode == 'pop':
    sigp0 = sigv0_eff + pop
else:
    sigp0 = sigv0_eff * ocr + 0.0
print(f'EDITIONS bouss={use_bouss} top={topbc} bot={botbc} ocrmode={ocrmode} dz={dz} nr={nr1}+{nr2}')
print('sigv0_eff range', sigv0_eff.min(), sigv0_eff.max())

# Boussinesq vertical stress influence at center
def Icorner(a, b, z):
    if z <= 1e-9:
        return 0.25
    R = np.sqrt(a*a + b*b + z*z)
    return (1/(2*np.pi))*(np.arctan(a*b/(z*R)) + a*b*z/R*(1/(a*a+z*z)+1/(b*b+z*z)))
def Icent_sq(B, z):
    if z <= 1e-9:
        return 1.0
    return 4*Icorner(B/2, B/2, z)
# returns stress increment at cell centers due to box with full side B, elevations s0..s1 above ground, gamma 18
xs, ws_g = np.polynomial.legendre.leggauss(5)
def box_stress(B, s0, s1):
    if not use_bouss:
        return np.full(nz, 18.0*(s1-s0))
    depth = -zc  # positive
    s = 0.5*(s1-s0)*xs + 0.5*(s1+s0)
    val = np.zeros(nz)
    for si, wi in zip(s, ws_g):
        for k in range(nz):
            val[k] += 0.5*(s1-s0)*wi*Icent_sq(B, depth[k] + si)
    return 18.0*val

# radial grid
rw = prob['drains'][0]['dw'] / 2.0 * float(os.environ.get('DWFACTOR', '1.0'))
smear_ratio = prob['drains'][0]['smear_ratio']
rs = rw * smear_ratio
spacing = prob['drains'][0]['spacing']
Re = np.sqrt((np.sqrt(3)/2.0) * spacing**2 / np.pi)
rfaces1 = np.geomspace(rw, rs, nr1 + 1)
rfaces2 = np.geomspace(rs, Re, nr2 + 1)
rfaces = np.concatenate([rfaces1, rfaces2[1:]])
rnode = np.sqrt(rfaces[:-1] * rfaces[1:])
Aann = np.pi * (rfaces[1:]**2 - rfaces[:-1]**2)
Vcell = Aann[None, :] * dz
in_smear = rnode < rs * (1 + 1e-9)
kh_ks = prob['drains'][0]['kh_ks']
kh_cell = kh[:, None] * np.where(in_smear[None, :], 1.0/kh_ks, 1.0) * np.ones((nz, nr))
kv_cell = kv[:, None] * np.ones((1, nr))

Gr = np.zeros((nz, nr - 1))
for i in range(nr - 1):
    rf = rfaces[i + 1]
    S = np.log(rf / rnode[i]) / kh_cell[:, i] + np.log(rnode[i + 1] / rf) / kh_cell[:, i + 1]
    Gr[:, i] = 2 * np.pi * dz / (10.0 * S)
qw = prob['drains'][0]['qw'] * float(os.environ.get('QWSCALE', '1.0'))
Nd = int(round(12.0 / dz))
Gax = qw / (10.0 * dz)
Gtop = qw / (10.0 * (dz / 2.0))
Sd = np.log(rnode[0] / rw) / kh_cell[:Nd, 0]
Gd = 2 * np.pi * dz / (10.0 * Sd)
kveff = 2 * kv_cell[:-1] * kv_cell[1:] / (kv_cell[:-1] + kv_cell[1:])
Gz = Aann[None, :] * kveff / (10.0 * dz)

# boundary conductances if open
Gtop_bc = Aann * kv[0] / (10.0 * (dz/2.0)) if topbc in ('open', 'vac') else None
Gbot_bc = Aann * kv[-1] / (10.0 * (dz/2.0)) if botbc == 'open' else None

Nsoil = nz * nr
Ntot = Nsoil + Nd
def sidx(k, i):
    return k * nr + i
didx = np.arange(Nsoil, Ntot)

sv_old = np.tile(sigv0_eff[:, None], (1, nr))
sp_old = np.tile(sigp0[:, None], (1, nr))
eps_old = np.zeros((nz, nr))
lam2 = np.tile(lam[:, None], (1, nr))
kap2 = np.tile(kap[:, None], (1, nr))
q_load = np.zeros(nz)
w_soil = np.zeros((nz, nr))
w_drain = np.zeros(Nd)
w_top = 0.0

def update_state_eval(w_trial, sv_old, sp_old, eps_old):
    sv = sigv0_eff[:, None] + q_load[:, None] - w_trial
    sv = np.maximum(sv, 1e-4)
    plastic = sv > sp_old + 1e-12
    eps = np.where(plastic,
                   eps_old + kap2 * np.log(sp_old / sv_old) + lam2 * np.log(sv / sp_old),
                   eps_old + kap2 * np.log(sv / sv_old))
    sp_new = np.where(plastic, sv, sp_old)
    C = np.where(plastic, lam2 / sv, kap2 / sv)
    return eps, sp_new, C, sv, plastic

def compute_residual_jac(w_soil_v, w_drain_v, dt, sv_old, sp_old, eps_old):
    eps, sp_new, C, sv, plastic = update_state_eval(w_soil_v, sv_old, sp_old, eps_old)
    R = np.zeros(Ntot)
    dEdt = (eps - eps_old) / dt
    Rsoil = Vcell * dEdt
    diff_r = w_soil_v[:, :-1] - w_soil_v[:, 1:]
    Rsoil[:, :-1] -= Gr * diff_r
    Rsoil[:, 1:] += Gr * diff_r
    diff_z = w_soil_v[:-1, :] - w_soil_v[1:, :]
    Rsoil[:-1, :] -= Gz * diff_z
    Rsoil[1:, :] += Gz * diff_z
    if Gtop_bc is not None:
        wb = w_top if topbc == 'vac' else 0.0
        Rsoil[0, :] -= Gtop_bc * (w_soil_v[0, :] - wb)
    if Gbot_bc is not None:
        Rsoil[-1, :] -= Gbot_bc * w_soil_v[-1, :]
    diff_d = w_soil_v[:Nd, 0] - w_drain_v
    Rsoil[:Nd, 0] -= Gd * diff_d
    R[:Nsoil] = Rsoil.ravel()
    Rd = np.zeros(Nd)
    Rd[0] += Gtop * (w_top - w_drain_v[0])
    if Nd > 1:
        qax = Gax * (w_drain_v[:-1] - w_drain_v[1:])
        Rd[:-1] -= qax
        Rd[1:] += qax
    Rd += Gd * (w_soil_v[:Nd, 0] - w_drain_v)
    R[Nsoil:] = Rd

    diag_soil = -(Vcell * C / dt)
    diag_soil[:, :-1] -= Gr
    diag_soil[:, 1:] -= Gr
    diag_soil[:-1, :] -= Gz
    diag_soil[1:, :] -= Gz
    if Gtop_bc is not None:
        diag_soil[0, :] -= Gtop_bc
    if Gbot_bc is not None:
        diag_soil[-1, :] -= Gbot_bc
    diag_soil[:Nd, 0] -= Gd
    # use lil; optimize via coo triplets
    # Build sparse with COO arrays
    rows = []; cols = []; vals = []
    r_flat = np.arange(Nsoil)
    rows.append(r_flat); cols.append(r_flat); vals.append(diag_soil.ravel())
    # radial offdiag (nz*(nr-1)) each yields two entries
    kk, ii = np.meshgrid(np.arange(nz), np.arange(nr - 1), indexing='ij')
    a = (kk * nr + ii).ravel(); b = (kk * nr + ii + 1).ravel(); g = Gr.ravel()
    rows += [a, b]; cols += [b, a]; vals += [g, g]
    kk, ii = np.meshgrid(np.arange(nz - 1), np.arange(nr), indexing='ij')
    a = (kk * nr + ii).ravel(); b = ((kk + 1) * nr + ii).ravel(); g = Gz.ravel()
    rows += [a, b]; cols += [b, a]; vals += [g, g]
    a = np.arange(Nd) * nr + 0
    d = np.arange(Nsoil, Ntot)
    rows += [a, d]; cols += [d, a]; vals += [Gd, Gd]
    # drain diag/offdiag
    dd = np.zeros(Nd)
    dd[:] = -Gd
    dd[0] -= Gtop
    dd[1:] -= Gax
    dd[:-1] -= Gax
    rows.append(d); cols.append(d); vals.append(dd)
    if Nd > 1:
        a = d[:-1]; b = d[1:]
        rows += [a, b]; cols += [b, a]; vals += [np.full(Nd-1, Gax), np.full(Nd-1, Gax)]
    from scipy.sparse import coo_matrix
    J = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(Ntot, Ntot)).tocsr()
    return R, J, eps, sp_new, C, sv, plastic

# stage1 platform box
q_load += box_stress(40.0, 0.0, 0.8)
w_soil += q_load[:, None]
w_drain[:] = 0.0
w_top = 0.0
day = 0.0
t0 = time.time()
stages = prob['stages']
history = []  # (day, surf, s3, s6, stage)
def calc_sett():
    edm = (eps_old * Aann[None, :]).sum(axis=1) / Aann.sum()
    k3 = int(round(3.0 / dz)); k6 = int(round(6.0 / dz))
    return (np.sum(edm)*dz, np.sum(edm[k3:])*dz, np.sum(edm[k6:])*dz)
history.append((0.0,) + calc_sett() + (0,))
fill_boxes = {
    'Fill to 1.3': (38.0, 0.8, 1.3),
    'Fill to 1.8': (36.0, 1.3, 1.8),
    'Fill to 2.5': (34.0, 1.8, 2.5),
}
for st in stages:
    idx = st['index']
    if idx == 1:
        continue
    if st['type'] == 'plastic':
        ch = ' '.join(st['changes'])
        dq = np.zeros(nz)
        for key, box in fill_boxes.items():
            if key in ch:
                dq = box_stress(*box)
        q_load += dq
        w_soil += dq[:, None]
        print(f'stage {idx} plastic day {day} q0 {q_load[0]:.2f} q18 {q_load[-1]:.2f}')
        history.append((day,) + calc_sett() + (idx,))
        continue
    dur = st['time_days']
    vac = 0.0
    for c in st['changes']:
        if 'vacuum' in c:
            for p in c.replace(',', ' ').split():
                try:
                    vac = float(p); break
                except:
                    pass
    w_top = -vac
    if day < 25:
        dtmax = 0.25
    elif day < 60:
        dtmax = 0.5
    elif day < 100:
        dtmax = 0.5
    else:
        dtmax = 1.0
    if os.environ.get('DTMAX'):
        dtmax = float(os.environ['DTMAX'])
    nsteps = max(1, int(np.ceil(dur / dtmax)))
    for isub in range(nsteps):
        dt = dur / nsteps
        w_s = w_soil.copy(); w_d = w_drain.copy()
        converged = False
        for it in range(40):
            R, J, eps, sp_new, C, sv, plastic = compute_residual_jac(w_s, w_d, dt, sv_old, sp_old, eps_old)
            resnorm = np.max(np.abs(R))
            if resnorm < 1e-8:
                converged = True
                break
            delta = spsolve(J, -R)
            alpha = 1.0
            wnew_s = w_s + alpha * delta[:Nsoil].reshape(nz, nr)
            if np.min(sigv0_eff[:, None] + q_load[:, None] - wnew_s) < 0.5:
                for _ in range(15):
                    alpha *= 0.5
                    wnew_s = w_s + alpha * delta[:Nsoil].reshape(nz, nr)
                    if np.min(sigv0_eff[:, None] + q_load[:, None] - wnew_s) > 0.5:
                        break
            wnew_d = w_d + alpha * delta[Nsoil:]
            w_s = wnew_s; w_d = wnew_d
        if not converged:
            print('WARNING Newton not converged stage', idx, 'dt', dt, 'res', resnorm)
        R, J, eps, sp_new, C, sv, plastic = compute_residual_jac(w_s, w_d, dt, sv_old, sp_old, eps_old)
        w_soil = w_s; w_drain = w_d
        sv_old = sv; sp_old = sp_new; eps_old = eps
        day += dt
    history.append((day,) + calc_sett() + (idx,))
    print(f'stage {idx} day {day:.2f} vac {vac:.3f} wd_bot {w_drain[-1]:.2f} surf {np.sum((eps_old*Aann[None,:]).sum(axis=1)/Aann.sum())*dz:.4f} t {time.time()-t0:.1f}')

eps_depth_mean = (eps_old * Aann[None, :]).sum(axis=1) / Aann.sum()
surf = np.sum(eps_depth_mean) * dz
k3 = int(round(3.0 / dz)); k6 = int(round(6.0 / dz))
s3 = np.sum(eps_depth_mean[k3:]) * dz
s6 = np.sum(eps_depth_mean[k6:]) * dz
print(f'RESULT {tag} day {day}')
print(f'settlement surface {surf:.5f}')
print(f'settlement 3m {s3:.5f}')
print(f'settlement 6m {s6:.5f}')
hist_arr = np.array(history, dtype=float)
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'final{tag}.npz'),
         zc=zc, eps_mean=eps_depth_mean, eps=eps_old, w=w_soil, q_load=q_load,
         history=hist_arr, rnode=rnode)
