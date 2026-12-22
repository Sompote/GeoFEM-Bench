"""Vectorized Soft Soil (modified Cam-clay type) constitutive integration.

Stress convention: tension positive, Voigt order [xx, yy, zz, xy, yz, zx].
Strain convention: engineering shear, tension positive.
Internally p (compression positive) = -(sxx+syy+szz)/3, q = sqrt(3/2 s:s).

The stress update is implicit backward-Euler radial return mapping in p-q space
with the modified Cam-clay yield ellipse and volumetric hardening.  A single
strain increment should be kept small by the global load/time stepping so that
the constant-modulus-per-step approximation is accurate; the consistent
tangent of the return mapping is returned for Newton iterations.
"""
import numpy as np

NU_UR = 0.15


def M_from_phi(phi_deg):
    return 6.0 * np.sin(np.deg2rad(phi_deg)) / (3.0 - np.sin(np.deg2rad(phi_deg)))


def elastic_D(K, G):
    """Isotropic elastic 6x6 in Voigt engineering convention for arrays K,G."""
    K = np.asarray(K, dtype=float)
    G = np.asarray(G, dtype=float)
    shape = K.shape + (6, 6)
    D = np.zeros(shape, dtype=float)
    lam = K - 2.0 / 3.0 * G
    for i in range(3):
        for j in range(3):
            D[..., i, j] = lam + (2.0 * G if i == j else 0.0)
    for i in range(3, 6):
        D[..., i, i] = G
    return D


def soft_soil_step(eps, sig0, pc0, pars):
    """One implicit return mapping step with constant elastic moduli per point.

    eps: (n,6) strain increment (tension pos, engineering shear)
    sig0: (n,6) stress tension pos at start of step
    pc0: (n,) preconsolidation pressure compression pos at start of step
    pars: dict of arrays lambda_s, kappa_s, M, nu_ur

    Returns sig_new (n,6), pc_new (n,), D_alg (n,6,6), plast (n, bool).
    """
    kap = np.asarray(pars["kappa_s"], dtype=float)
    lam_s = np.asarray(pars["lambda_s"], dtype=float)
    M = np.asarray(pars["M"], dtype=float)
    nu = np.asarray(pars.get("nu_ur", NU_UR), dtype=float)
    gr = 3.0 * (1.0 - 2.0 * nu) / (2.0 * (1.0 + nu))
    A = np.maximum(lam_s - kap, 1e-9)

    n = sig0.shape[0]
    p_old = -(sig0[:, 0] + sig0[:, 1] + sig0[:, 2]) / 3.0
    p_floor = 0.05
    p_eff = np.maximum(p_old, p_floor)
    K = p_eff / kap
    G = gr * K

    tr = eps[:, 0] + eps[:, 1] + eps[:, 2]
    p_tr = p_old - K * tr

    # deviatoric strain tensor
    e_n = eps[:, :3] - tr[:, None] / 3.0
    e_s = eps[:, 3:6] * 0.5
    s_n_old = sig0[:, :3] + p_old[:, None]
    s_s_old = sig0[:, 3:6]
    s_n_tr = s_n_old + 2.0 * G[:, None] * e_n
    s_s_tr = s_s_old + 2.0 * G[:, None] * e_s
    q2_tr = 1.5 * (np.sum(s_n_tr * s_n_tr, axis=1) + 2.0 * np.sum(s_s_tr * s_s_tr, axis=1))
    q_tr = np.sqrt(np.maximum(q2_tr, 0.0))

    f_tr = q2_tr / (M * M) + p_tr * (p_tr - pc0)

    sig_new = sig0.copy()
    pc_new = pc0.copy()
    elastic = (f_tr <= 0.0) | (p_tr <= 1e-8)
    pl = ~elastic

    # arrays for final state / tangent
    D_alg = elastic_D(K, G)

    # elastic points
    if np.any(elastic):
        idx = np.where(elastic)[0]
        p = p_tr[idx]
        sig_new[idx, 0:3] = s_n_tr[idx] - p[:, None]
        sig_new[idx, 3:6] = s_s_tr[idx]

    if np.any(pl):
        idx = np.where(pl)[0]
        ptr = p_tr[idx]
        qtr = q_tr[idx]
        pc0p = pc0[idx]
        Kp = K[idx]
        Gp = G[idx]
        Mp = M[idx]
        Ap = A[idx]
        B = 6.0 * Gp / (Mp * Mp)

        # initial guess
        lamd = f_tr[idx] / np.maximum(
            (2.0 * ptr) * ptr + (2.0 * qtr / Mp) * (B * qtr), 1e-6
        )
        lamd = np.maximum(lamd, 0.0)

        for it in range(50):
            Dden = 1.0 + 2.0 * Kp * lamd
            pc = pc0p.copy()
            for _ in range(10):
                expo = lamd * (2.0 * ptr - pc) / (Dden * Ap)
                pc = pc0p * np.exp(np.clip(expo, -30.0, 30.0))
            p = (ptr + Kp * lamd * pc) / Dden
            q = qtr / (1.0 + B * lamd)
            f = q * q / (Mp * Mp) + p * (p - pc)

            dpc_dlam = (
                pc * (2.0 * ptr - pc) / (Ap * Dden * Dden)
                / (1.0 + pc * lamd / (Ap * Dden))
            )
            dp_dlam = (Kp / Dden) * (pc + lamd * dpc_dlam - 2.0 * p)
            dq_dlam = -B * q / (1.0 + B * lamd)
            df = (2.0 * q / (Mp * Mp)) * dq_dlam + (2.0 * p - pc) * dp_dlam - p * dpc_dlam

            step = np.zeros_like(lamd)
            good = np.abs(df) > 1e-20
            step[good] = f[good] / df[good]
            newlam = lamd - step
            neg = newlam < 0.0
            if np.any(neg):
                newlam[neg] = np.maximum(0.0, lamd[neg] - 0.5 * step[neg])
            maxstep = np.maximum(1e-8, 0.5 * np.maximum(lamd, 1e-6))
            jump = newlam - lamd
            big = np.abs(jump) > maxstep
            newlam[big] = lamd[big] + np.sign(jump[big]) * maxstep[big]
            newlam = np.maximum(newlam, 0.0)
            lamd = newlam
            scale = pc * pc + q * q / (Mp * Mp) + 1.0
            conv = np.abs(f) < 1e-11 * scale
            if np.all(conv | (lamd == 0.0)):
                break

        # final state
        Dden = 1.0 + 2.0 * Kp * lamd
        pc = pc0p.copy()
        for _ in range(14):
            expo = lamd * (2.0 * ptr - pc) / (Dden * Ap)
            pc = pc0p * np.exp(np.clip(expo, -30.0, 30.0))
        p = (ptr + Kp * lamd * pc) / Dden
        q = qtr / (1.0 + B * lamd)
        alpha = 1.0 / (1.0 + B * lamd)
        qfac = np.where(qtr > 1e-12, q / np.maximum(qtr, 1e-12), 1.0)
        qfac = np.minimum(qfac, 1.0)
        s_n = s_n_tr[idx] * qfac[:, None]
        s_s = s_s_tr[idx] * qfac[:, None]
        sig_new[idx, 0:3] = s_n - p[:, None]
        sig_new[idx, 3:6] = s_s
        pc_new[idx] = pc

    # ---- consistent tangent of the return mapping ----
    # For elastic trial points that are sitting on the yield surface (very
    # common for normally consolidated soil at the start of a new stage, where
    # the trial strain increment is zero), use the elastoplastic tangent for a
    # plastic loading direction rather than the elastic unloading tangent.
    lam_all = np.zeros(n)
    if np.any(pl):
        lam_all[pl] = lamd
    scale_y = pc0 * pc0 + q2_tr / (M * M) + 1.0
    on_yield_el = (~pl) & (f_tr > -1e-6 * scale_y) & (p_tr > 1e-8) & (q_tr > 1e-10) & False  # disabled test
    tan_idx = np.where(pl | on_yield_el)[0]
    if len(tan_idx) > 0:
        it = tan_idx
        lam_t = lam_all[it]
        pc_t = pc_new[it]
        p_t = -(sig_new[it, 0] + sig_new[it, 1] + sig_new[it, 2]) / 3.0
        s_n_t = sig_new[it, :3] + p_t[:, None]
        s_s_t = sig_new[it, 3:6]
        q2_t = 1.5 * (np.sum(s_n_t * s_n_t, axis=1) + 2.0 * np.sum(s_s_t * s_s_t, axis=1))
        q_t = np.sqrt(np.maximum(q2_t, 0.0))
        K_t = K[it]
        G_t = G[it]
        M_t = M[it]
        A_t = A[it]
        qtr_t = q_tr[it]
        ptr_t = p_tr[it]
        pc0_t = pc0[it]
        B_t = 6.0 * G_t / (M_t * M_t)
        Dden = 1.0 + 2.0 * K_t * lam_t
        alpha_t = 1.0 / (1.0 + B_t * lam_t)
        denom1 = 1.0 + pc_t * lam_t / (A_t * Dden)
        dpc_dlam = pc_t * (2.0 * ptr_t - pc_t) / (A_t * Dden * Dden) / denom1
        dp_dlam = (K_t / Dden) * (pc_t + lam_t * dpc_dlam - 2.0 * p_t)
        dq_dlam = -B_t * q_t * alpha_t
        df_dlam = ((2.0 * q_t / (M_t * M_t)) * dq_dlam
                   + (2.0 * p_t - pc_t) * dp_dlam - p_t * dpc_dlam)
        df_dlam = np.where(np.abs(df_dlam) < 1e-12, -1e-12, df_dlam)
        dpc_dptr = pc_t * (2.0 * lam_t / (Dden * A_t)) / denom1
        dp_dptr_fixed = (1.0 + K_t * lam_t * dpc_dptr) / Dden
        f_ptr_fixed = (2.0 * p_t - pc_t) * dp_dptr_fixed - p_t * dpc_dptr
        f_qtr_fixed = (2.0 * q_t / (M_t * M_t)) * alpha_t
        dlam_dptr = -f_ptr_fixed / df_dlam
        dlam_dqtr = -f_qtr_fixed / df_dlam
        alpha_p = -B_t * alpha_t * alpha_t * dlam_dptr
        alpha_q = -B_t * alpha_t * alpha_t * dlam_dqtr
        p_p = dp_dptr_fixed + dp_dlam * dlam_dptr
        p_q = dp_dlam * dlam_dqtr

        m_dev = np.zeros((6, 6))
        m_dev[0:3, 0:3] = np.eye(3) - np.ones((3, 3)) / 3.0
        m_dev[3:6, 3:6] = np.eye(3)
        e_norm = np.zeros(6)
        e_norm[0:3] = 1.0
        dv = np.zeros(6)
        dv[0:3] = -1.0 / 3.0

        nn = len(it)
        Nq = np.zeros((nn, 6))
        qtr_safe = np.maximum(qtr_t, 1e-12)
        Nq[:, 0:3] = 1.5 * s_n_tr[it] / qtr_safe[:, None]
        Nq[:, 3:6] = 3.0 * s_s_tr[it] / qtr_safe[:, None]
        s_vec = np.zeros((nn, 6))
        s_vec[:, 0:3] = s_n_tr[it]
        s_vec[:, 3:6] = s_s_tr[it]

        row_vec = alpha_p[:, None] * dv[None, :] + alpha_q[:, None] * Nq
        col_vec = p_p[:, None] * dv[None, :] + p_q[:, None] * Nq
        A_mat = alpha_t[:, None, None] * m_dev[None, :, :] \
            + s_vec[:, :, None] * row_vec[:, None, :] \
            - e_norm[None, :, None] * col_vec[:, None, :]
        De = elastic_D(K_t, G_t)
        Dt = np.einsum('nij,njk->nik', A_mat, De)
        D_alg[it] = Dt

    return sig_new, pc_new, D_alg, pl


def soft_soil_update(eps_total, sig_start, pc_start, pars, nsub=1):
    """Integrate a total strain increment. If nsub>1, subdivide equally and
    return the tangent of the last substep (use nsub=1 with global substeps for
    exact Newton tangents)."""
    eps_total = np.asarray(eps_total, dtype=float)
    sig = sig_start.copy()
    pc = pc_start.copy()
    d_eps = eps_total / nsub
    for s in range(nsub):
        sig, pc, D, plast = soft_soil_step(d_eps, sig, pc, pars)
    return sig, pc, D, int(np.sum(plast))


def mc_elastic_update(eps_total, sig_start, E, nu):
    n = sig_start.shape[0]
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    D = elastic_D(np.full(n, K), np.full(n, G))
    dsig = np.einsum('nij,nj->ni', D, eps_total)
    return sig_start + dsig, D
