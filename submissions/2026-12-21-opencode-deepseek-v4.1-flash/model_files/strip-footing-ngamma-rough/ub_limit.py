#!/usr/bin/env python3
"""
Kinematic (upper bound) finite element limit analysis for a rough rigid strip
footing on associated Mohr-Coulomb sand with self-weight, plane strain.

Velocity field linear on triangular elements. Associated plane-strain MC flow
constraint (tension-positive, tr = ex+ey >= 0):
    tr >= sin(phi) * sqrt((ex-ey)^2 + gxy^2)
approximated from the inside by a regular polygonal cone (strict upper bound).

Objective: q*B_half*V = D_plastic + gamma * integral(u_y dA), with V=1 downward
on the footing (u_y=-1).
"""
import argparse, json, time
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.optimize import linprog


def build_tri_mesh(segx, segd):
    xs = [segx[0][0]]
    for s, e, n in segx:
        xs.extend(list(np.linspace(s, e, n + 1)[1:]))
    ds = [segd[0][0]]
    for s, e, n in segd:
        ds.extend(list(np.linspace(s, e, n + 1)[1:]))
    xs = np.array(xs); ds = np.array(ds)
    nx = len(xs) - 1; ny = len(ds) - 1
    XX, DD = np.meshgrid(xs, ds)
    nodes = np.column_stack((XX.ravel(), -DD.ravel()))
    nid = lambda i, j: j * (nx + 1) + i
    tris = []
    for j in range(ny):
        for i in range(nx):
            A = nid(i, j); B = nid(i + 1, j)
            C = nid(i, j + 1); D = nid(i + 1, j + 1)
            if (i + j) % 2 == 0:
                tris.append((A, C, B))
                tris.append((B, C, D))
            else:
                tris.append((A, C, D))
                tris.append((A, D, B))
    tris = np.array(tris, dtype=np.int64)
    return nodes, tris


def triangle_geometry(nodes, tris):
    p = nodes[tris]  # (nel,3,2)
    x1 = p[:, 0, 0]; y1 = p[:, 0, 1]
    x2 = p[:, 1, 0]; y2 = p[:, 1, 1]
    x3 = p[:, 2, 0]; y3 = p[:, 2, 1]
    area2 = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    area = 0.5 * area2
    # ensure positive orientation
    neg = area < 0
    if np.any(neg):
        # swap nodes 1,2
        tris[neg] = tris[neg][:, [0, 2, 1]]
        p = nodes[tris]
        x1 = p[:, 0, 0]; y1 = p[:, 0, 1]
        x2 = p[:, 1, 0]; y2 = p[:, 1, 1]
        x3 = p[:, 2, 0]; y3 = p[:, 2, 1]
        area2 = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
        area = 0.5 * area2
    # derivatives of shape functions N1=(1, at node1)
    dN1dx = (y2 - y3) / area2
    dN1dy = (x3 - x2) / area2
    dN2dx = (y3 - y1) / area2
    dN2dy = (x1 - x3) / area2
    dN3dx = (y1 - y2) / area2
    dN3dy = (x2 - x1) / area2
    dNdx = np.column_stack((dN1dx, dN2dx, dN3dx))  # (nel,3)
    dNdy = np.column_stack((dN1dy, dN2dy, dN3dy))
    # B ex,ey,gxy for dofs [ux1,uy1,ux2,uy2,ux3,uy3]
    B = np.zeros((len(tris), 3, 6))
    for a in range(3):
        B[:, 0, 2 * a] = dNdx[:, a]
        B[:, 1, 2 * a + 1] = dNdy[:, a]
        B[:, 2, 2 * a] = dNdy[:, a]
        B[:, 2, 2 * a + 1] = dNdx[:, a]
    return tris, area, B, dNdx, dNdy


def solve_ub(nodes, tris, phi_deg=30.0, c=0.0, gamma=18.0, nfac=16, verbose=True, method='highs', rough=True):
    t0 = time.time()
    phi = np.deg2rad(phi_deg)
    sn = np.sin(phi)
    cs = np.cos(phi)
    tris, area, B, dNdx, dNdy = triangle_geometry(nodes, tris)
    nel = len(tris)
    nnode = len(nodes)
    ndof = 2 * nnode
    edofs = np.empty((nel, 6), dtype=np.int64)
    for a in range(3):
        edofs[:, 2 * a] = 2 * tris[:, a]
        edofs[:, 2 * a + 1] = 2 * tris[:, a] + 1

    X = nodes[:, 0]; Y = nodes[:, 1]
    xmin, xmax = X.min(), X.max(); ymin, ymax = Y.min(), Y.max()
    left = np.isclose(X, xmin, atol=1e-9)
    right = np.isclose(X, xmax, atol=1e-9)
    bottom = np.isclose(Y, ymin, atol=1e-9)
    top = np.isclose(Y, ymax, atol=1e-9)
    foot_nodes = np.nonzero(top & (X <= 1.0 + 1e-9))[0]

    fixed_val = np.full(ndof, np.nan)  # nan = free
    for n in np.nonzero(bottom)[0]:
        fixed_val[2 * n] = 0.0; fixed_val[2 * n + 1] = 0.0
    for n in np.nonzero(left | right)[0]:
        fixed_val[2 * n] = 0.0
    for n in foot_nodes:
        if rough:
            fixed_val[2 * n] = 0.0
        fixed_val[2 * n + 1] = -1.0
    fixed_mask = ~np.isnan(fixed_val)
    free_mask = ~fixed_mask
    free_dofs = np.nonzero(free_mask)[0]
    nfree = len(free_dofs)
    u_fix = np.where(fixed_mask, fixed_val, 0.0)
    map_free = np.full(ndof, -1, dtype=np.int64)
    map_free[free_dofs] = np.arange(nfree)

    # full objective vector g: q = g . u
    g_full = np.zeros(ndof)
    # gravity term: gamma * integral u_y dA = gamma * A/3 * sum uy nodes
    for a in range(3):
        dof = 2 * tris[:, a] + 1
        np.add.at(g_full, dof, gamma * area / 3.0)
    # cohesion dissipation: c*cot(phi) * tr * A
    if c > 0.0:
        coef = c / np.tan(phi) * area  # (nel,)
        trB = B[:, 0, :] + B[:, 1, :]  # (nel,6)
        contrib = coef[:, None] * trB
        rows = np.repeat(edofs, 6, axis=1).ravel() if False else None
        # accumulate element matrix to global
        np.add.at(g_full, edofs.ravel(), contrib.ravel())
    g_free = g_full[free_dofs]
    q0 = float(g_full @ u_fix)
    if verbose:
        print(f"UB mesh: {nnode} nodes, {nel} tris, {nfree} free dofs, "
              f"cohesion c={c} kPa, nfac={nfac}", flush=True)

    # constraints: tr - K * n.v >= 0 for directions n around circle
    K = sn / np.cos(np.pi / nfac)
    # use nfac directions uniformly in [0, 2pi)
    ang = 2.0 * np.pi * np.arange(nfac) / nfac
    nxv = np.cos(ang); nyv = np.sin(ang)
    # B rows: ex = B[:,0,:], ey=B[:,1,:], gxy=B[:,2,:]
    Bex = B[:, 0, :]; Bey = B[:, 1, :]; Bg = B[:, 2, :]
    # We will assemble A_ub for all constraints, in chunks over facets
    rows_list = []
    cols_list = []
    data_list = []
    b_ub_list = []
    row_offset = 0
    # precompute local constraint rows for each facet: (nel,6)
    local_fixed = np.zeros((nel, 6))
    # fixed values at element dofs
    u_fix_e = u_fix[edofs]  # (nel,6)
    for k in range(nfac):
        cex = 1.0 - K * nxv[k]
        cey = 1.0 + K * nxv[k]
        cg = -K * nyv[k]
        C_local = cex * Bex + cey * Bey + cg * Bg  # (nel,6), require >=0
        # fixed contribution -> C_local . u_e = C_free x + C_local . u_fix_e >=0
        bfix = np.einsum('ei,ei->e', C_local, u_fix_e)  # (nel,)
        # rows for each element, cols for each of 6 dofs
        # We can loop over the 6 local positions efficiently
        r_el = np.arange(row_offset, row_offset + nel)
        for a in range(6):
            dof = edofs[:, a]
            coeff = -C_local[:, a]  # move to LHS: -C_free x <= C_fixed ufix? 
            # Wait require C_local . u >=0; C_local u = C_local_free x + bfix >=0
            # => -C_local_free x <= bfix
            # only add entries for free dofs
            fm = free_mask[dof]
            if np.any(fm):
                rows_list.append(r_el[fm])
                cols_list.append(map_free[dof[fm]])
                data_list.append(coeff[fm])
        b_ub_list.append(bfix)
        row_offset += nel
    nrows = row_offset
    rows = np.concatenate(rows_list)
    cols = np.concatenate(cols_list)
    data = np.concatenate(data_list)
    A_ub = csr_matrix((data, (rows, cols)), shape=(nrows, nfree))
    b_ub = np.concatenate(b_ub_list)
    if verbose:
        print(f"LP: {nrows} constraints, {A_ub.nnz} nonzeros; setup {time.time()-t0:.2f}s", flush=True)

    res = linprog(g_free, A_ub=A_ub, b_ub=b_ub, bounds=(None, None),
                  method=method, options={'presolve': True, 'disp': False})
    if verbose:
        print(f"LP status {res.status} {res.message}; time {time.time()-t0:.2f}s", flush=True)
    if res.status != 0:
        return None
    q = res.fun + q0
    u_full = u_fix.copy()
    u_full[free_dofs] = res.x
    result = {
        'phi_deg': phi_deg, 'c_kPa': c, 'gamma': gamma, 'nfac': nfac,
        'nnode': nnode, 'nel': nel, 'q_ub_kPa': float(q),
        'Ngamma_equiv': (float(q / (0.5 * gamma * 2.0)) if gamma != 0 else None),
        'lp_fun': float(res.fun), 'q0': q0,
        'elapsed_s': time.time() - t0,
        'u_full': u_full, 'tris': tris, 'nodes': nodes,
    }
    if verbose:
        print(json.dumps({k: v for k, v in result.items()
                          if k not in ('u_full', 'tris', 'nodes')}, indent=2), flush=True)
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--mesh', default='coarse')
    p.add_argument('--phi', type=float, default=30.0)
    p.add_argument('--c', type=float, default=0.0)
    p.add_argument('--gamma', type=float, default=18.0)
    p.add_argument('--nfac', type=int, default=16)
    p.add_argument('--method', default='highs')
    p.add_argument('--smooth', action='store_true')
    p.add_argument('--out_prefix', default='agent-temp/ub')
    args = p.parse_args()
    if args.mesh == 'coarse':
        segx = [(0.0, 1.0, 16), (1.0, 2.0, 8), (2.0, 4.0, 6), (4.0, 8.0, 6)]
        segd = [(0.0, 1.0, 16), (1.0, 2.0, 8), (2.0, 4.0, 6), (4.0, 8.0, 6)]
    elif args.mesh == 'medium':
        segx = [(0.0, 1.0, 24), (1.0, 2.0, 12), (2.0, 4.0, 10), (4.0, 8.0, 8)]
        segd = [(0.0, 1.0, 24), (1.0, 2.0, 12), (2.0, 4.0, 10), (4.0, 8.0, 8)]
    elif args.mesh == 'small':
        segx = [(0.0, 1.0, 8), (1.0, 2.0, 4), (2.0, 4.0, 3), (4.0, 8.0, 3)]
        segd = segx
    elif args.mesh == 'fine':
        segx = [(0.0, 1.0, 32), (1.0, 2.0, 16), (2.0, 4.0, 12), (4.0, 8.0, 10)]
        segd = [(0.0, 1.0, 32), (1.0, 2.0, 16), (2.0, 4.0, 12), (4.0, 4.0, 0)]
        segd = [(0.0, 1.0, 32), (1.0, 2.0, 16), (2.0, 4.0, 12), (4.0, 8.0, 10)]
    else:
        raise ValueError(args.mesh)
    nodes, tris = build_tri_mesh(segx, segd)
    res = solve_ub(nodes, tris, phi_deg=args.phi, c=args.c,
                   gamma=args.gamma, nfac=args.nfac, method=args.method,
                   rough=(not args.smooth))
    if res is not None:
        with open(args.out_prefix + '_ub.json', 'w') as f:
            json.dump({k: v for k, v in res.items()
                       if k not in ('u_full', 'tris', 'nodes')}, f, indent=2)
        np.savez_compressed(args.out_prefix + '_sol.npz',
                            u=res['u_full'], tris=res['tris'], nodes=res['nodes'])

if __name__ == '__main__':
    main()
