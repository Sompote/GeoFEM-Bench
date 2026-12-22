"""1D spherically symmetric radial FE check (same constitutive model)."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
import axisym_fem as af

def radial_run(ne=200, delta_max=0.05, nsteps=25, verbose=False):
    E, nu = af.E, af.nu
    D = af.D_el
    nodes = np.linspace(1.0, 2.0, ne + 1)
    # 2-point Gauss
    gp = np.array([-1/np.sqrt(3), 1/np.sqrt(3)])
    gw = np.array([1.0, 1.0])
    el_nodes = np.column_stack([np.arange(ne), np.arange(1, ne + 1)])
    edof = el_nodes  # scalar dof per node
    ndof = ne + 1
    # precompute B (M,4,2), weights (M,)
    B = np.zeros((ne * 2, 4, 2))
    W = np.zeros(ne * 2)
    RG = np.zeros(ne * 2)
    for e in range(ne):
        r1, r2 = nodes[e], nodes[e + 1]
        h = r2 - r1
        for g in range(2):
            xi = gp[g]
            N1 = 0.5 * (1 - xi)
            N2 = 0.5 * (1 + xi)
            r = N1 * r1 + N2 * r2
            dr = (r2 - r1) / 2.0
            B[e * 2 + g, 0, :] = [-1.0 / h, 1.0 / h]
            B[e * 2 + g, 1, :] = [N1 / r, N2 / r]
            B[e * 2 + g, 2, :] = [N1 / r, N2 / r]
            # row3 zero
            W[e * 2 + g] = 4.0 * np.pi * r * r * dr * gw[g]
            RG[e * 2 + g] = r
    epsp = np.zeros((ne * 2, 4))
    u = np.zeros(ndof)
    hist = []
    for step in range(1, nsteps + 1):
        delta = delta_max * step / nsteps
        u[0] = delta
        for it in range(30):
            ue = u[edof]  # (ne,2)
            eps = np.einsum('mij,mj->mi', B, np.repeat(ue, 2, axis=0))
            sig, epsp_new, C = af.return_map(eps, epsp, True)
            f_gp = np.einsum('mij,mi->mj', B, sig) * W[:, None]
            f_e = f_gp.reshape(ne, 2, 2).sum(axis=1)
            f = np.zeros(ndof)
            np.add.at(f, edof.ravel(), f_e.ravel())
            res = f[1:]
            if np.linalg.norm(res) < 1e-8 * max(1.0, abs(f[0])):
                break
            K_gp = np.einsum('m,mai,mab,mbj->mij', W, B, C, B)
            K_e = K_gp.reshape(ne, 2, 2, 2).sum(axis=1)
            rows = np.repeat(edof, 2, axis=1).ravel()
            cols = np.tile(edof, (1, 2)).ravel()
            K = coo_matrix((K_e.ravel(), (rows, cols)), shape=(ndof, ndof)).tocsr()
            du = spsolve(K[1:, 1:].tocsc(), -res)
            u[1:] += du
        epsp = epsp_new
        p = f[0] / (4.0 * np.pi * 1.0**2) * -1.0
        # check sign: inner reaction at node 0? f[0] perhaps positive? print abs
        p = abs(f[0]) / (4.0 * np.pi)
        hist.append((delta, p, it + 1))
        if verbose and (step % 5 == 0 or step == nsteps):
            print(step, delta, p, it + 1)
    return dict(nodes=nodes, B=B, W=W, RG=RG, sig=sig, eps=eps, u=u,
                hist=hist, epsp=epsp)

if __name__ == '__main__':
    out = radial_run(ne=200, delta_max=0.05, nsteps=25, verbose=True)
    # radial stress profile: sigma_r = sig[:,0]
    r = out['RG']; sr = out['sig'][:, 0]
    print('p final', out['hist'][-1])
    print('sr near 1', np.mean(sr[r < 1.03]), 'expect -138.6')
    print('sr near 2', np.mean(sr[r > 1.97]))
    print('diff range interior', np.ptp((out['sig'][:,2]-sr)))
