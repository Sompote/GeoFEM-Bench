"""
Undrained triaxial compression test on a normally consolidated Modified Cam-Clay
soil element.  Isotropic consolidation to p'=200 kPa on the yield surface is the
initial state; shearing is strain controlled and isochoric (undrained), with
constant total cell pressure sigma_3 = 200 kPa.

Stress/strain conventions: compression positive.
    p' = (sigma_1' + 2 sigma_3')/3,  q = sigma_1' - sigma_3'
    eps_v = eps_1 + 2 eps_3,          eps_q = (2/3)(eps_1 - eps_3)
Under isochoric conditions eps_3 = -eps_1/2 and d eps_q = d eps_1.

Constitutive model (Modified Cam-Clay):
    yield:      f = q^2 + M^2 p'(p' - p_c) = 0
    flow:       d eps_v^p = dlam * M^2 (2 p' - p_c)
                d eps_q^p = dlam * 2 q
    hardening:  d ln p_c = d eps_v^p / (lambda* - kappa*)
    elasticity: d eps_v^e = kappa* d ln p',  d eps_q^e = dq / (3G)
                K = p'/kappa*,  G = 3 K (1 - 2 nu) / (2 (1 + nu))

Backward-Euler return mapping with exponential integration of the volumetric
elastic and hardening laws.  Each loading increment solves four nonlinear
equations (yield, elastic volumetric, elastic deviatoric, hardening) for
(p', q, p_c, dlam) with scipy.optimize.root.
"""
import json
import sys
import numpy as np
from scipy.optimize import root

LAM = 0.1       # modified compression index lambda*
KAP = 0.02      # modified swelling index kappa*
M = 1.0         # critical state stress ratio
NU = 0.2        # Poisson's ratio
P0 = 200.0      # initial p' = preconsolidation pressure (kPa)
SIG3_TOT = 200.0  # constant total cell pressure (kPa)


def elastic_moduli(p):
    K = p / KAP
    G = 3.0 * K * (1.0 - 2.0 * NU) / (2.0 * (1.0 + NU))
    return K, G


def return_map(state, deps_v, deps_q):
    """Advance (p', q, p_c) by a strain increment using backward Euler."""
    p_n, q_n, pc_n = state
    # trial elastic state (only used for scaling initial guess)
    p_tr = p_n * np.exp(deps_v / KAP)
    _, G_tr = elastic_moduli(p_tr)
    q_tr = q_n + 3.0 * G_tr * deps_q

    def residuals(x):
        lnp, q, lnpc, dlam = x
        p = np.exp(lnp)
        pc = np.exp(lnpc)
        K, G = elastic_moduli(p)
        # plastic strain increments
        devp = dlam * M * M * (2.0 * p - pc)
        deqp = dlam * 2.0 * q
        # volumetric elastic relation integrated exponentially
        r1 = lnp - np.log(p_n) - (deps_v - devp) / KAP
        # hardening integrated exponentially
        r2 = lnpc - np.log(pc_n) - devp / (LAM - KAP)
        # deviatoric elasticity (backward Euler)
        r3 = q - q_n - 3.0 * G * (deps_q - deqp)
        # yield surface
        r4 = q * q + M * M * p * (p - pc)
        return np.array([r1, r2, r3, r4])

    # initial guess: elastic trial, small plastic multiplier
    x0 = np.array([np.log(p_tr), max(q_tr, 1e-6), np.log(pc_n), 1e-8])
    sol = root(residuals, x0, method='hybr', options={'xtol': 1e-12, 'maxfev': 2000})
    if not sol.success or np.max(np.abs(residuals(sol.x))) > 1e-8:
        # fallback with slightly perturbed initial guess
        sol = root(residuals, x0 * np.array([1.0, 1.0, 1.0, 1.0]) + 1e-6,
                   method='lm', options={'xtol': 1e-12, 'ftol': 1e-12, 'maxiter': 5000})
    if np.max(np.abs(residuals(sol.x))) > 1e-7:
        raise RuntimeError(f'return mapping failed: {sol.message}, res={residuals(sol.x)}')
    lnp, q, lnpc, dlam = sol.x
    return np.array([np.exp(lnp), q, np.exp(lnpc)]), dlam


def run(nsteps=2000, eps1_max=0.30, verbose=False):
    state = np.array([P0, 0.0, P0])
    deps1 = eps1_max / nsteps
    # isochoric triaxial compression: eps_v = 0, eps_q = eps1
    deps_v, deps_q = 0.0, deps1
    hist = {'eps1': [0.0], 'eps_q': [0.0], 'p': [state[0]], 'q': [state[1]],
            'pc': [state[2]], 'u': [0.0], 'sig3': [P0 - 0.0],
            'eps_vp': [0.0], 'dlam': [0.0]}
    eps_vp_total = 0.0
    for i in range(nsteps):
        new_state, dlam = return_map(state, deps_v, deps_q)
        # plastic volumetric increment from state change (hardening relation)
        devp = (LAM - KAP) * np.log(new_state[2] / state[2])
        eps_vp_total += devp
        p, q, pc = new_state
        sig3_eff = p - q / 3.0
        u = SIG3_TOT - sig3_eff
        state = new_state
        hist['eps1'].append((i + 1) * deps1)
        hist['eps_q'].append((i + 1) * deps1)
        hist['p'].append(p)
        hist['q'].append(q)
        hist['pc'].append(pc)
        hist['u'].append(u)
        hist['sig3'].append(sig3_eff)
        hist['eps_vp'].append(eps_vp_total)
        hist['dlam'].append(dlam)
        if verbose and (i + 1) % max(1, nsteps // 10) == 0:
            print(f'step {i+1:5d} eps1={hist["eps1"][-1]:.4f} '
                  f'p={p:.4f} q={q:.4f} pc={pc:.4f} u={u:.4f} eps_vp={eps_vp_total:.5f}')
    return {k: np.array(v) for k, v in hist.items()}


if __name__ == '__main__':
    result = run(nsteps=4000, eps1_max=0.30, verbose=True)
    p_f = result['p'][-1]
    q_f = result['q'][-1]
    u_f = result['u'][-1]
    print('\nFinal state (eps1 = %.3f):' % result['eps1'][-1])
    print('p_f =', p_f)
    print('q_f =', q_f)
    print('u_f =', u_f)
    # analytical
    x = 0.5 ** ((LAM - KAP) / LAM)
    pf_ex = P0 * x
    qf_ex = M * pf_ex
    uf_ex = SIG3_TOT - pf_ex * (1.0 - M / 3.0)
    print('Analytical: p_f = %.6f q_f = %.6f u_f = %.6f' % (pf_ex, qf_ex, uf_ex))
    print('Relative diff q: %.3e, u: %.3e' % (abs(q_f - qf_ex) / qf_ex,
                                              abs(u_f - uf_ex) / uf_ex))
