"""Vectorized 3D Mohr-Coulomb elastic-perfectly-plastic return mapping.

Uses compression-positive principal stresses internally for the plastic
correction, with non-associated flow (dilatancy angle psi = 0 assumed; the
provided fill has psi=0).  Input/output stresses and strains are in the
tension-positive Voigt convention used by the rest of the solver.
"""
import numpy as np


def _voigt_to_tensor(v):
    n = v.shape[0]
    T = np.zeros((n, 3, 3))
    T[:, 0, 0] = v[:, 0]
    T[:, 1, 1] = v[:, 1]
    T[:, 2, 2] = v[:, 2]
    T[:, 0, 1] = T[:, 1, 0] = v[:, 3]
    T[:, 1, 2] = T[:, 2, 1] = v[:, 4]
    T[:, 2, 0] = T[:, 0, 2] = v[:, 5]
    return T


def _tensor_to_voigt(T):
    n = T.shape[0]
    v = np.zeros((n, 6))
    v[:, 0] = T[:, 0, 0]
    v[:, 1] = T[:, 1, 1]
    v[:, 2] = T[:, 2, 2]
    v[:, 3] = T[:, 0, 1]
    v[:, 4] = T[:, 1, 2]
    v[:, 5] = T[:, 0, 2]
    return v


def mc_update(sig_start, eps_inc, E, nu, c, phi_deg, psi_deg=0.0):
    """Return updated stress (n,6) tension-positive for Mohr-Coulomb fill.

    sig_start: (n,6) tension-positive Voigt stress
    eps_inc: (n,6) tension-positive engineering strain increment
    """
    n = sig_start.shape[0]
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    D = np.zeros((6, 6))
    lam = K - 2.0 / 3.0 * G
    for i in range(3):
        for j in range(3):
            D[i, j] = lam + (2.0 * G if i == j else 0.0)
    for i in range(3, 6):
        D[i, i] = G
    sig_tr_t = sig_start + eps_inc @ D.T
    if n == 0:
        return sig_tr_t
    # compression-positive trial stress tensor
    T_tr = -_voigt_to_tensor(sig_tr_t)
    w, V = np.linalg.eigh(T_tr)  # w ascending: w0=s3 (least comp), w2=s1
    s3 = w[:, 0]; s2 = w[:, 1]; s1 = w[:, 2]
    sp = np.sin(np.deg2rad(phi_deg))
    cp = np.cos(np.deg2rad(phi_deg))
    # non-associated flow with psi=0; if psi != 0 could be added
    twoc = 2.0 * c * cp
    f = (s1 - s3) - (s1 + s3) * sp - twoc
    pl = f > 0.0
    sig_out_t = sig_tr_t.copy()
    if np.any(pl):
        idx = np.where(pl)[0]
        s1p = s1[idx]; s2p = s2[idx]; s3p = s3[idx]; fp = f[idx]
        p = (s1p + s2p + s3p) / 3.0
        # smooth plane candidates
        n1 = s1p - fp / 2.0
        n3 = s3p + fp / 2.0
        n2 = s2p
        # valid smooth if ordering preserved
        valid_smooth = (n1 >= n2 - 1e-12) & (n2 >= n3 - 1e-12)
        # edge s1=s2 (two largest) where n2 > n1
        sa_e12 = (3.0 * p * (1.0 + sp) + 2.0 * c * cp) / (3.0 + sp)
        sb_e12 = 3.0 * p - 2.0 * sa_e12
        # edge s2=s3 (two smallest) where n2 < n3
        sa_e23 = (3.0 * p * (1.0 + sp) + 4.0 * c * cp) / (3.0 - sp)
        sb_e23 = (3.0 * p - sa_e23) / 2.0
        # apex hydrostatic tension
        p_apex = -c / np.tan(np.deg2rad(phi_deg)) if c > 0 else 0.0
        use_apex = p <= p_apex
        # choose arrays
        s1_f = n1.copy(); s2_f = n2.copy(); s3_f = n3.copy()
        # edge 12
        m_e12 = (n2 > n1) & (~use_apex)
        s1_f[m_e12] = sa_e12[m_e12]
        s2_f[m_e12] = sa_e12[m_e12]
        s3_f[m_e12] = sb_e12[m_e12]
        # edge 23
        m_e23 = (n2 < n3) & (~use_apex) & (~m_e12)
        s1_f[m_e23] = sa_e23[m_e23]
        s2_f[m_e23] = sb_e23[m_e23]
        s3_f[m_e23] = sb_e23[m_e23]
        # apex
        s1_f[use_apex] = p_apex
        s2_f[use_apex] = p_apex
        s3_f[use_apex] = p_apex
        # ensure any edge formula unexpectedly violates order -> clamp/project
        bad12 = m_e12 & (sa_e12 < sb_e12)
        if np.any(bad12):
            s1_f[bad12] = p_apex; s2_f[bad12] = p_apex; s3_f[bad12] = p_apex
        bad23 = m_e23 & (sa_e23 < sb_e23)
        if np.any(bad23):
            s1_f[bad23] = p_apex; s2_f[bad23] = p_apex; s3_f[bad23] = p_apex
        # reconstruct tensor in ascending eigen-order [s3,s2,s1]
        vals = np.stack([s3_f, s2_f, s1_f], axis=1)  # (np,3)
        T_c_new = np.einsum('nij,nj,nkj->nik', V[idx], vals, V[idx])
        sig_p_t = -_tensor_to_voigt(T_c_new)
        # sig_out_t[idx,:] = sig_p_t (replace only yielded)
        sig_out_t[idx, :] = sig_p_t
    return sig_out_t


def mc_update_tangent(sig_start, eps_inc, E, nu, c, phi_deg, psi_deg=0.0, h=1e-7):
    """Return stress and numerical tangent (n,6,6) for MC fill."""
    sig_new = mc_update(sig_start, eps_inc, E, nu, c, phi_deg, psi_deg)
    n = sig_start.shape[0]
    D_t = np.zeros((n, 6, 6))
    if n == 0:
        return sig_new, D_t
    for j in range(6):
        ep = eps_inc.copy()
        ep[:, j] += h
        s2 = mc_update(sig_start, ep, E, nu, c, phi_deg, psi_deg)
        D_t[:, :, j] = (s2 - sig_new) / h
    return sig_new, D_t
