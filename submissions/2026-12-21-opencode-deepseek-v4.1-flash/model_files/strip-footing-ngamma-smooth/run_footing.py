"""Adaptive displacement-controlled loading driver for elastoplastic FE models."""
import numpy as np
import scipy.sparse.linalg as spla
from scipy.sparse import eye as sp_eye
import time
import json
import sys
import fe_mc
from fe_mc import D, return_map


def load_gravity_with_surcharge(m, q0=0.0, surcharge_sides='both'):
    """Build fbody = gravity (already in m.fbody from gamma) + optional
    uniform surface pressure q0 on top.  If uniform all top edges are loaded.
    """
    # Note: for gravity model this is already m.fbody; for surcharge we add.
    pass


def adaptive_loading(m, targets, tol=1e-3, maxit=80, max_cut=8,
                     min_inc=1e-4, verbose=True, max_disp=2.0):
    """Run displacement-controlled loading.

    targets: list of desired footing displacement increments from the current
    state. Each is attempted; on Newton failure the increment is halved and
    retried from the last converged state.
    """
    fixed_base = set(m.get_fixed_dofs().tolist())
    foot_nodes = m.top_footing_nodes()
    foot_uy = 2 * foot_nodes + 1
    u = m.u_g.copy()
    sig = m.sig_g.copy()
    reaction_prev = 0.0
    total_disp = 0.0
    records = []
    queue = list(targets)
    t_start = time.time()
    while queue:
        ddisp = queue.pop(0)
        if total_disp + ddisp > max_disp + 1e-9:
            ddisp = max_disp - total_disp
            if ddisp <= 1e-9:
                break
        t0 = time.time()
        u_prev = u.copy()
        sig_prev = sig.copy()
        constrained = np.zeros(m.ndof, dtype=bool)
        constrained[list(fixed_base)] = True
        constrained[foot_uy] = True
        free = np.where(~constrained)[0]
        d = np.zeros(m.ndof)
        d[foot_uy] = -ddisp
        converged = False
        it = 0
        rn = 1e300
        last_rn = None
        for it in range(maxit):
            strain_d = np.einsum('egab,eb->ega', m.B, d[m.edofs])
            sig_tr = sig_prev + np.einsum('ac,egc->ega', D, strain_d)
            sig_new, Dep, yld = return_map(sig_tr)
            dsig = sig_new - sig_prev
            f_int, K = m.assemble(dsig, Dep, need_K=True)
            res = f_int[free]
            load_scale = max(1.0, abs(reaction_prev) + np.linalg.norm(f_int[foot_uy]))
            rn = np.linalg.norm(res)
            if rn < tol * load_scale or rn < 1e-9:
                converged = True
                break
            Kff = K[free][:, free]
            reg = 1e-10 * max(1.0, np.max(np.abs(K.diagonal())))
            Kff = Kff + reg * sp_eye(Kff.shape[0], format='csr')
            try:
                dd = spla.spsolve(Kff, -res)
            except Exception:
                dd = spla.lsqr(Kff, -res, atol=1e-10, btol=1e-10)[0]
            if not np.all(np.isfinite(dd)):
                break
            alpha = 1.0
            # Mild backtracking only if residual grows dramatically after
            # the first few iterations
            if it > 2 and last_rn is not None and rn > 3.0 * last_rn:
                base_rn = rn
                for ls in range(3):
                    d_try = d.copy(); d_try[free] += alpha * dd
                    strain_try = np.einsum('egab,eb->ega', m.B, d_try[m.edofs])
                    sig_tr_try = sig_prev + np.einsum('ac,egc->ega', D, strain_try)
                    sig_try, Dep_try, _ = return_map(sig_tr_try)
                    f_try, _ = m.assemble(sig_try - sig_prev, Dep_try, need_K=False)
                    if np.linalg.norm(f_try[free]) < base_rn:
                        break
                    alpha *= 0.5
            last_rn = rn
            d[free] += alpha * dd
        if not converged:
            if ddisp / 2.0 >= min_inc:
                if verbose:
                    print(f"  cutback disp_inc {ddisp:.5f} -> {ddisp/2:.5f} (res={rn:.3g})", flush=True)
                queue.insert(0, ddisp / 2.0)
                queue.insert(0, ddisp / 2.0)
                continue
            else:
                if verbose:
                    print(f"  ACCEPT unconverged tiny step res={rn:.3g}", flush=True)
        strain_d = np.einsum('egab,eb->ega', m.B, d[m.edofs])
        sig_tr = sig_prev + np.einsum('ac,egc->ega', D, strain_d)
        sig_new, Dep, yld = return_map(sig_tr)
        u = u_prev + d
        sig = sig_new
        dsig_tot = sig - m.sig_g
        f_tot, _ = m.assemble(dsig_tot, Dep, need_K=False)
        reaction = -np.sum(f_tot[foot_uy])
        q = reaction / fe_mc.halfB
        total_disp += ddisp
        reaction_prev = reaction
        rec = {'disp': float(total_disp), 'disp_inc': float(ddisp),
               'q': float(q), 'reaction': float(reaction),
               'n_yield_gp': int(np.sum(yld)),
               'n_gp': int(m.ne * m.w.shape[1]),
               'it': it + 1, 'converged': bool(converged),
               'res': float(rn), 'wall': time.time() - t0}
        records.append(rec)
        if verbose:
            print(f"disp={total_disp:7.4f} d={ddisp:6.4f} q={q:8.2f} "
                  f"yld={rec['n_yield_gp']}/{rec['n_gp']} it={it+1:2d} "
                  f"conv={converged} t={rec['wall']:.2f}s", flush=True)
    return records, sig, u
