import numpy as np, json, time, os, sys
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve

# ---------------- load problem ----------------
base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
with open(os.path.join(base, 'data', 'problem.json')) as f:
    prob = json.load(f)

# geometry / grids
dz = float(os.environ.get('DZ', '0.25'))
nr1 = int(os.environ.get('NR1', '8'))
nr2 = int(os.environ.get('NR2', '12'))
nr = nr1 + nr2
z_bottom = -18.0
nz = int(round(-z_bottom / dz))
zc = -dz * (np.arange(nz) + 0.5)
zface = np.linspace(0.0, z_bottom, nz + 1)  # negative increasing down

# materials
mats = prob['materials']
# layer boundaries top down
thick = prob['boreholes'][0]['thicknesses']
zb = np.concatenate(([0.0], -np.cumsum(thick)))  # 0,-1,...,-18
layer_idx = np.zeros(nz, dtype=int)
for k in range(nz):
    # find layer
    for j in range(len(thick)):
        if zc[k] <= zb[j] + 1e-9 and zc[k] > zb[j+1] - 1e-9:
            layer_idx[k] = j
            break

gamma = np.zeros(nz); lam = np.zeros(nz); kap = np.zeros(nz); pop = np.zeros(nz)
kh = np.zeros(nz); kv = np.zeros(nz)
for k in range(nz):
    m = mats[prob['layer_materials_top_down'][layer_idx[k]]]
    gamma[k] = m['gamma_sat']
    ss = m['soft_soil']
    lam[k] = ss['lambda_s']; kap[k] = ss['kappa_siple'] if False else ss['kappa_s']
    pop[k] = ss['pop']
    kh[k] = m['k_h']; kv[k] = m['k_v']

# initial total vertical stress at cell centers
sig_v0 = np.zeros(nz)
# integrate from surface using layer gammas (cell-wise exact: uniform gamma per layer but cell may cross boundary? dz=0.25 aligns with layers)
cum = 0.0
for k in range(nz):
    # depth from top to cell center
    top = -zface[k]; bot = -zface[k+1]
    # integrate gamma over 0..depth
    zmid = -(top + dz/2.0)
    s = top + dz/2.0
    # sum layer contributions
    val = 0.0
    for j in range(len(thick)):
        zt = -zb[j]; zbdeep = -zb[j+1]
        if s <= zt: break
        d = min(s, zbdeep) - zt
        m = mats[prob['layer_materials_top_down'][j]]
        val += m['gamma_sat'] * d
    sig_v0[k] = val

# pore pressure profile
prof = np.array(prob['pore_pressure_profile_z_kPa'], dtype=float)
pz = prof[:, 0]; pu = prof[:, 1]
# linear interpolation, constant extrapolation below last, linear slope above first
def interp_u(z):
    z = np.asarray(z)
    u = np.interp(z, pz[::-1], pu[::-1])
    # above first point (z > -0.5): use slope 10 kPa/m downward
    # slope between -0.5 and -3 = -10 kPa per m in z, i.e. u = -10*(z+0.5)
    mask = z > pz[0]
    u = np.where(mask, 10.0*(pz[0] - z), u)
    # below last constant
    mask2 = z < pz[-1]
    u = np.where(mask2, pu[-1], u)
    return u
u0 = interp_u(zc)
sigv0_eff = sig_v0 - u0
sigp0 = sigv0_eff + pop
print('z range', zc[0], zc[-1], 'nz', nz)
print('sig_v0 eff min/max', sigv0_eff.min(), sigv0_eff.max())
for j in range(nz):
    if j % 8 == 0 or j == nz-1:
        print(f'z={zc[j]:6.2f} layer={layer_idx[j]} sv0={sig_v0[j]:7.2f} u0={u0[j]:6.2f} sv0eff={sigv0_eff[j]:7.2f} sp0={sigp0[j]:7.2f}')

# radial grid
rw = prob['drains'][0]['dw'] / 2.0
smear_ratio = prob['drains'][0]['smear_ratio']
rs = rw * smear_ratio
spacing = prob['drains'][0]['spacing']
# triangular equivalent radius
Re = np.sqrt((np.sqrt(3)/2.0) * spacing**2 / np.pi)
rfaces1 = np.geomspace(rw, rs, nr1 + 1)
rfaces2 = np.geomspace(rs, Re, nr2 + 1)
rfaces = np.concatenate([rfaces1, rfaces2[1:]])
rnode = np.sqrt(rfaces[:-1] * rfaces[1:])
dr = rfaces[1:] - rfaces[:-1]
Aann = np.pi * (rfaces[1:]**2 - rfaces[:-1]**2)  # area per unit dz
Vcell = Aann[None, :] * dz  # (nz,nr)
in_smear = rnode < rs * (1 + 1e-9)
kh_ks = prob['drains'][0]['kh_ks']
# permeability at each z,r cell (radial and maybe vertical)
kh_cell = kh[:, None] * np.where(in_smear[None, :], 1.0/kh_ks, 1.0) * np.ones((nz, nr))
kv_cell = kv[:, None] * np.ones((1, nr))

# conductances radial between cells i and i+1 at each z
# S = ln(rf/r_i)/k_i + ln(rf/r_j)/k_j
Gr = np.zeros((nz, nr - 1))
for i in range(nr - 1):
    rf = rfaces[i + 1]
    S = np.log(rf / rnode[i]) / kh_cell[:, i] + np.log(rnode[i + 1] / rf) / kh_cell[:, i + 1]
    Gr[:, i] = 2 * np.pi * dz / (10.0 * S)
# wait the formula above: S already ln/k (day/m), gamma_w=10 kPa/m -> G = 2*pi*dz/(gamma*S)? check units yes
# drain axial conductance
qw = prob['drains'][0]['qw']  # m3/day
Nd = int(round(12.0 / dz))
Gax = qw / (10.0 * dz)  # between centers distance dz
Gtop = qw / (10.0 * (dz / 2.0))
# drain boundary conductance soil cell 0 to drain node
Sd = np.log(rnode[0] / rw) / kh_cell[:Nd, 0]  # only drain length cells
Gd = 2 * np.pi * dz / (10.0 * Sd)
# vertical conductance between z cells k and k+1 for each r
kveff = 2 * kv_cell[:-1] * kv_cell[1:] / (kv_cell[:-1] + kv_cell[1:])  # (nz-1,nr)
Gz = Aann[None, :] * kveff / (10.0 * dz)

# index maps
Nsoil = nz * nr
Ntot = Nsoil + Nd
def sidx(k, i):
    return k * nr + i
didx = np.arange(Nsoil, Ntot)

# storage / history arrays (nz,nr)
sv_old = np.tile(sigv0_eff[:, None], (1, nr))
sp_old = np.tile(sigp0[:, None], (1, nr))
eps_old = np.zeros((nz, nr))
lam2 = np.tile(lam[:, None], (1, nr))
kap2 = np.tile(kap[:, None], (1, nr))

# fill load q(z) 1D uniform over depth (initial)
q_load = np.zeros(nz)
w_soil = np.zeros((nz, nr))
w_drain = np.zeros(Nd)
day = 0.0

def update_state_eval(w_trial, sv_old, sp_old, eps_old):
    # sigma_v = sigv0_eff + q - w
    sv = sigv0_eff[:, None] + q_load[:, None] - w_trial
    sv = np.maximum(sv, 1e-4)
    plastic = sv > sp_old + 1e-12
    # eps function
    eps = np.where(plastic,
                   eps_old + kap2 * np.log(sp_old / sv_old) + lam2 * np.log(sv / sp_old),
                   eps_old + kap2 * np.log(sv / sv_old))
    sp_new = np.where(plastic, sv, sp_old)
    C = np.where(plastic, lam2 / sv, kap2 / sv)
    return eps, sp_new, C, sv, plastic

def compute_residual_jac(w_soil_v, w_drain_v, dt, sv_old, sp_old, eps_old):
    eps, sp_new, C, sv, plastic = update_state_eval(w_soil_v, sv_old, sp_old, eps_old)
    R = np.zeros(Ntot)
    # soil residual
    dEdt = (eps - eps_old) / dt
    Rsoil = Vcell * dEdt
    # radial neighbor outflows: subtract G*(w_i - w_j)
    # between i and i+1: contribution to cell i: -G*(w_i - w_{i+1}); to cell i+1: -G*(w_{i+1}-w_i)
    diff_r = w_soil_v[:, :-1] - w_soil_v[:, 1:]
    Rsoil[:, :-1] -= Gr * diff_r
    Rsoil[:, 1:] += Gr * diff_r
    # vertical
    diff_z = w_soil_v[:-1, :] - w_soil_v[1:, :]
    Rsoil[:-1, :] -= Gz * diff_z
    Rsoil[1:, :] += Gz * diff_z
    # drain coupling for k<48
    diff_d = w_soil_v[:Nd, 0] - w_drain_v
    Rsoil[:Nd, 0] -= Gd * diff_d
    R[:Nsoil] = Rsoil.ravel()
    # drain equations
    Rd = np.zeros(Nd)
    # top boundary inflow from top fixed w_top (passed via global? use closure variable)
    # Q_down from upper to lower = Gax*(w_j - w_{j+1})
    Rd[0] += Gtop * (w_top - w_drain_v[0])  # into node 0 from above
    # between j and j+1
    if Nd > 1:
        qax = Gax * (w_drain_v[:-1] - w_drain_v[1:])  # downward flow from j to j+1
        Rd[:-1] -= qax  # outflow from j downward
        Rd[1:] += qax   # inflow to j+1 from above
    Rd += Gd * (w_soil_v[:Nd, 0] - w_drain_v)  # inflow from soil
    R[Nsoil:] = Rd
    # assemble Jacobian
    J = lil_matrix((Ntot, Ntot))
    # soil diagonal
    diag_soil = -(Vcell * C / dt)
    # subtract sum G diag
    # radial interior
    diag_soil[:, :-1] -= Gr
    diag_soil[:, 1:] -= Gr
    diag_soil[:-1, :] -= Gz
    diag_soil[1:, :] -= Gz
    diag_soil[:Nd, 0] -= Gd
    # set soil diag
    rows = np.arange(Nsoil)
    J[rows, rows] = diag_soil.ravel()
    # radial offdiag
    for k in range(nz):
        for i in range(nr - 1):
            g = Gr[k, i]
            a = sidx(k, i); b = sidx(k, i + 1)
            J[a, b] += g
            J[b, a] += g
    # vertical offdiag
    for k in range(nz - 1):
        for i in range(nr):
            g = Gz[k, i]
            a = sidx(k, i); b = sidx(k + 1, i)
            J[a, b] += g
            J[b, a] += g
    # soil-drain coupling
    for k in range(Nd):
        a = sidx(k, 0); d = didx[k]; g = Gd[k]
        J[a, d] += g
        J[d, a] += g
    # drain diag/offdiag
    for k in range(Nd):
        d = didx[k]
        diag = -Gd[k]
        if k == 0:
            diag -= Gtop
        if k > 0:
            diag -= Gax
            J[d, didx[k - 1]] += Gax
        if k < Nd - 1:
            diag -= Gax
            J[d, didx[k + 1]] += Gax
        J[d, d] = diag
    return R, J.tocsr(), eps, sp_new, C, sv, plastic

# initialize stage1
q_platform = 0.8 * 18.0
q_load += q_platform
w_soil += q_platform  # undrained
w_drain[:] = 0.0
w_top = 0.0
print('initialized stage1 q=', q_load[0], 'w_soil mean', w_soil.mean())

stages = prob['stages']
# stage 1 already applied; loop stages index>=2
out_snapshots = {}
t0 = time.time()
for st in stages:
    idx = st['index']
    if idx == 1:
        continue
    typ = st['type']
    if typ == 'plastic':
        # find added fill load from change text
        ch = ' '.join(st['changes'])
        if "Fill to 1.3" in ch:
            dq = 0.5 * 18.0
        elif "Fill to 1.8" in ch:
            dq = 0.5 * 18.0
        elif "Fill to 2.5" in ch:
            dq = 0.7 * 18.0
        else:
            dq = 0.0
        q_load += dq
        w_soil += dq
        print(f'stage {idx} plastic day {day} dq {dq} q {q_load[0]}')
        continue
    # consolidation stage
    dur = st['time_days']
    # extract vacuum
    vac = None
    for c in st['changes']:
        if 'vacuum' in c:
            # e.g. "drains 'PVD' active, vacuum 40.0 kPa (suction) applied at the drains"
            parts = c.split()
            for p in parts:
                try:
                    val = float(p)
                    vac = val
                    break
                except:
                    pass
    if vac is None:
        vac = 0.0
    w_top = -vac
    # time discretization: choose substeps adaptive
    # use dt max 0.5 d early up to day 25, then 1.0, 2.0 later? choose based on stage
    if day < 25:
        dtmax = 0.25
    elif day < 60:
        dtmax = 0.5
    elif day < 100:
        dtmax = 0.5
    else:
        dtmax = 1.0
    nsteps = max(1, int(np.ceil(dur / dtmax)))
    dts = np.full(nsteps, dur / nsteps)
    for isub, dt in enumerate(dts):
        # Newton solve for w
        w_s = w_soil.copy()
        w_d = w_drain.copy()
        for it in range(30):
            R, J, eps, sp_new, C, sv, plastic = compute_residual_jac(w_s, w_d, dt, sv_old, sp_old, eps_old)
            resnorm = np.max(np.abs(R))
            # scale residual for convergence: relative to typical flow maybe
            if resnorm < 1e-8:
                break
            delta = spsolve(J, -R)
            # damping line search to ensure effective stress positive and convergence
            alpha = 1.0
            # limit step if would make sv <= 0
            wnew_s = w_s + alpha * delta[:Nsoil].reshape(nz, nr)
            wnew_d = w_d + alpha * delta[Nsoil:]
            sv_test = sigv0_eff[:, None] + q_load[:, None] - wnew_s
            if np.min(sv_test) < 0.5:
                # reduce alpha until positive
                minw = np.min(w_s)
                # simple damping
                for _ in range(10):
                    alpha *= 0.5
                    wnew_s = w_s + alpha * delta[:Nsoil].reshape(nz, nr)
                    if np.min(sigv0_eff[:, None] + q_load[:, None] - wnew_s) > 0.5:
                        break
                wnew_d = w_d + alpha * delta[Nsoil:]
            w_s = wnew_s
            w_d = wnew_d
        else:
            print('WARNING Newton not converged stage', idx, 'dt', dt, 'res', resnorm)
        # accept
        R, J, eps, sp_new, C, sv, plastic = compute_residual_jac(w_s, w_d, dt, sv_old, sp_old, eps_old)
        w_soil = w_s; w_drain = w_d
        sv_old = sv; sp_old = sp_new; eps_old = eps
        day += dt
        if isub == nsteps - 1 or (day in [10,17,25,60,85,100,120,145]):
            pass
    print(f'stage {idx} day {day:.2f} vac {vac:.3f} w_top {w_top:.3f} wd_bot {w_drain[-1]:.2f} eps_surf_mean {np.sum((eps_old*Aann[None,:]).sum(axis=1)/Aann.sum())*dz:.3f} ittime {time.time()-t0:.1f}')

# final settlement
eps_depth_mean = (eps_old * Aann[None, :]).sum(axis=1) / Aann.sum()
# integrate from bottom up: displacement at z = integral from z to -18 of eps dz
# cells ordered top->bottom; for surface: sum all eps*dz
surf = np.sum(eps_depth_mean) * dz
# at -3: cells with z <= -3 (depth >=3) i.e. k index >= 3/dz
k3 = int(round(3.0 / dz))
k6 = int(round(6.0 / dz))
s3 = np.sum(eps_depth_mean[k3:]) * dz
s6 = np.sum(eps_depth_mean[k6:]) * dz
print('FINAL day', day)
print('settlement surface', surf)
print('settlement 3m', s3)
print('settlement 6m', s6)
# save profiles
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fv_result.npz'),
         zc=zc, eps_mean=eps_depth_mean, eps=eps_old, w=w_soil)
