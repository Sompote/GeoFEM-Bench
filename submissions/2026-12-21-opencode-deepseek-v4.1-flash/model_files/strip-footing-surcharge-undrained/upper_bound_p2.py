#!/usr/bin/env python3
"""Upper-bound finite-element limit analysis (P2 velocity, 3-point quadrature)
for a smooth rigid strip footing on weightless undrained Tresca clay with
uniform surface surcharge.

Plane strain, associated Tresca flow (incompressible).
Half-domain by symmetry; footing half-width = 1 m; applied surcharge q = 20 kPa.
The output p_ub = D_half / (v0 * half_width) + q is a rigorous upper bound
(D_half evaluated with accurate quadrature on the admissible velocity field).
"""
import argparse, json, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

CU = 30.0
Q = 20.0
HALF_B = 1.0


def build_axis(fine_end, fine_h, total, growth=1.18, max_dx=0.8):
    vals = [0.0]
    dx = fine_h
    while True:
        nxt = vals[-1] + dx
        if nxt >= total - 1e-12:
            vals.append(total)
            break
        vals.append(nxt)
        if vals[-1] >= fine_end - 1e-12:
            dx = min(dx * growth, max_dx)
    return np.array(vals)


def make_p2_mesh(h=0.1, fine_end=1.8, L=6.0, H=6.0, growth=1.18):
    x = build_axis(fine_end, h, L, growth)
    ya = build_axis(fine_end, h, H, growth)
    y = -ya[::-1]
    nx, ny = len(x), len(y)
    xx, yy = np.meshgrid(x, y, indexing='ij')
    vcoords = np.column_stack([xx.ravel(), yy.ravel()])
    vid = np.arange(nx * ny).reshape(nx, ny)
    tris_v = []
    for i in range(nx - 1):
        for j in range(ny - 1):
            bl = vid[i, j]; br = vid[i + 1, j]
            tl = vid[i, j + 1]; tr = vid[i + 1, j + 1]
            tris_v.append((bl, br, tr))
            tris_v.append((bl, tr, tl))
    tris_v = np.array(tris_v, dtype=int)
    nv = len(vcoords)
    edge_map = {}
    mid_coords = []
    tris_p2 = np.empty((len(tris_v), 6), dtype=int)
    for e, (a, b, c) in enumerate(tris_v):
        tris_p2[e, 0:3] = (a, b, c)
        for k, (i, j) in enumerate(((a, b), (b, c), (c, a))):
            key = (i, j) if i < j else (j, i)
            if key not in edge_map:
                edge_map[key] = nv + len(mid_coords)
                mid_coords.append(0.5 * (vcoords[i] + vcoords[j]))
            tris_p2[e, 3 + k] = edge_map[key]
    coords = np.vstack([vcoords, np.array(mid_coords)]) if mid_coords else vcoords
    return coords, tris_p2


# Local P2 shape data at nq quadrature points (barycentric coordinates)
def p2_basis_derivs(b, c, lam):
    """b,c: (ne,3) P1 gradients for local vertices 0,1,2; lam: (nq,3)
    Returns dNdx, dNdy arrays (ne,nq,6) for nodes [v0,v1,v2,m01,m12,m20]."""
    ne = b.shape[0]; nq = lam.shape[0]
    gx = np.empty((ne, nq, 6)); gy = np.empty((ne, nq, 6))
    L = lam[None, :, :]  # (1,nq,3)
    # vertex nodes
    for i in range(3):
        fac = 4.0 * L[:, :, i] - 1.0
        gx[:, :, i] = fac * b[:, None, i]
        gy[:, :, i] = fac * c[:, None, i]
    # mid-side nodes: pairs (0,1), (1,2), (2,0)
    pairs = ((0, 1), (1, 2), (2, 0))
    for k, (i, j) in enumerate(pairs):
        gx[:, :, 3 + k] = 4.0 * (L[:, :, i] * b[:, None, j] + L[:, :, j] * b[:, None, i])
        gy[:, :, 3 + k] = 4.0 * (L[:, :, i] * c[:, None, j] + L[:, :, j] * c[:, None, i])
    return gx, gy


def shape_at(lam):
    """P2 shape values (nq,6) for local nodes."""
    out = np.empty((lam.shape[0], 6))
    for i in range(3):
        out[:, i] = lam[:, i] * (2 * lam[:, i] - 1)
    pairs = ((0, 1), (1, 2), (2, 0))
    for k, (i, j) in enumerate(pairs):
        out[:, 3 + k] = 4.0 * lam[:, i] * lam[:, j]
    return out


def solve(h=0.1, K=16, fine_end=1.8, L=6.0, H=6.0, growth=1.18,
          quad3=True, verbose=True, method='highs'):
    t0 = time.time()
    coords, tris = make_p2_mesh(h, fine_end, L, H, growth)
    nn = len(coords); ne = len(tris)
    p = coords[tris[:, 0:3]]  # vertices only for geometry
    x0, y0 = p[:, 0, 0], p[:, 0, 1]
    x1, y1 = p[:, 1, 0], p[:, 1, 1]
    x2, y2 = p[:, 2, 0], p[:, 2, 1]
    det = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)
    area = 0.5 * det
    assert np.all(area > 0)
    b = np.column_stack([(y1 - y2), (y2 - y0), (y0 - y1)]) / det[:, None]
    c = np.column_stack([(x2 - x1), (x0 - x2), (x1 - x0)]) / det[:, None]

    # 3-point Gauss interior rule (barycentric), weights 1/3 each
    lam3 = np.array([[1/6, 1/6, 2/3],
                     [1/6, 2/3, 1/6],
                     [2/3, 1/6, 1/6]])
    if quad3:
        lam = lam3; wq = np.full(3, 1/3)
    else:
        # 7-point degree-5 rule (barycentric, weights sum to 1)
        a1 = 0.059715871789770; b1 = 0.470142064105115; w1 = 0.132394152788506
        a2 = 0.797426985353087; b2 = 0.101286507323456; w2 = 0.125939180544827
        lam = np.array([[1/3, 1/3, 1/3],
                        [a1, b1, b1], [b1, a1, b1], [b1, b1, a1],
                        [a2, b2, b2], [b2, a2, b2], [b2, b2, a2]])
        wq = np.array([0.225, w1, w1, w1, w2, w2, w2])
    nq = len(wq)
    gx, gy = p2_basis_derivs(b, c, lam)  # (ne,nq,6)
    # node velocity dofs indices: for local P2 node k -> 2*tris[:,k], +1
    node_ids = tris  # (ne,6)
    Np = nn
    nvel = 2 * Np
    # variables: velocity dofs + one t per (element, quad point)
    nq_el = ne * nq
    nvar = nvel + nq_el

    # --- incompressibility at quadrature points (exact since div is linear) ---
    rows = np.repeat(np.arange(nq_el), 12)
    cols = np.empty(nq_el * 12, dtype=int)
    vals = np.empty(nq_el * 12)
    # build for each quadrature q, local node a
    for q in range(nq):
        rid = np.arange(ne) * nq + q
        for a in range(6):
            idx_u = rid * 12 + 2 * a
            idx_v = rid * 12 + 2 * a + 1
            cols[idx_u] = 2 * tris[:, a]
            cols[idx_v] = 2 * tris[:, a] + 1
            vals[idx_u] = gx[:, q, a]
            vals[idx_v] = gy[:, q, a]
    A_eq = coo_matrix((vals, (rows, cols)), shape=(nq_el, nvar)).tocsr()
    b_eq = np.zeros(nq_el)

    # --- norm linearization: (exx,exy).dir - t <= 0 at every quad point ---
    angles = np.linspace(0, 2 * np.pi, K, endpoint=False)
    cosA, sinA = np.cos(angles), np.sin(angles)
    # each row has 12 velocity coeffs + 1 t => 13 nnz
    nrows = nq_el * K
    row_list = np.repeat(np.arange(nrows), 13)
    cols_ub = np.empty(nrows * 13, dtype=int)
    vals_ub = np.empty(nrows * 13)
    t_idx_all = nvel + np.arange(nq_el)
    # Fill by looping over quadrature and direction, vectorised over elements
    for q in range(nq):
        qel_rid = np.arange(ne) * nq + q  # element-point id 0..nq_el-1
        for kd in range(K):
            ca, sa = cosA[kd], sinA[kd]
            # row id = kd*nq_el + qel_rid? use ordering kd*nq_el + pid
            # Need contiguous within (kd,pid). We'll define row = kd*nq_el + pid.
            pass
    # simpler: row ordering r = (kd*nq + q)*ne + e
    row_list = np.repeat(np.arange(nrows), 13)
    for kd in range(K):
        ca, sa = cosA[kd], sinA[kd]
        for q in range(nq):
            r0 = (kd * nq + q) * ne
            rid = r0 + np.arange(ne)
            pids = np.arange(ne) * nq + q
            for a in range(6):
                cols_ub[rid * 13 + 2 * a] = 2 * tris[:, a]
                vals_ub[rid * 13 + 2 * a] = gx[:, q, a] * ca + 0.5 * gy[:, q, a] * sa
                cols_ub[rid * 13 + 2 * a + 1] = 2 * tris[:, a] + 1
                vals_ub[rid * 13 + 2 * a + 1] = 0.5 * gx[:, q, a] * sa
            cols_ub[rid * 13 + 12] = nvel + pids
            vals_ub[rid * 13 + 12] = -1.0
    A_ub = coo_matrix((vals_ub, (row_list, cols_ub)), shape=(nrows, nvar)).tocsr()
    b_ub = np.zeros(nrows)

    # objective
    cost = np.zeros(nvar)
    # t for element e, quad q weight = area[e]*wq[q] * 2 cu
    coeff_t = (2.0 * CU) * (area[:, None] * wq[None, :]).ravel()
    cost[nvel:] = coeff_t

    # bounds / BCs
    lb = np.full(nvar, -np.inf); ub = np.full(nvar, np.inf)
    lb[nvel:] = 0.0
    x = coords[:, 0]; y = coords[:, 1]
    tol = 1e-9
    sym = np.abs(x) < tol
    si = np.where(sym)[0]
    lb[2 * si] = 0.0; ub[2 * si] = 0.0
    far = (np.abs(x - L) < tol) | (np.abs(y + H) < tol)
    fi = np.where(far)[0]
    for comp in (0, 1):
        lb[2 * fi + comp] = 0.0; ub[2 * fi + comp] = 0.0
    foot = (np.abs(y) < tol) & (x <= HALF_B + tol)
    fdi = np.where(foot)[0]
    lb[2 * fdi + 1] = -1.0; ub[2 * fdi + 1] = -1.0
    if verbose:
        print(f"P2 mesh h={h}: P2 nodes={nn}, elements={ne}, nq={nq}, "
              f"vars={nvar}, eq={nq_el}, ub={nrows}, nnz={A_eq.nnz+A_ub.nnz}, "
              f"assembly {time.time()-t0:.1f}s", flush=True)
    t_lp = time.time()
    res = linprog(cost, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=np.column_stack([lb, ub]), method=method,
                  options={'presolve': True})
    if verbose:
        print(f"  LP status={res.status} {res.message} time={time.time()-t_lp:.1f}s "
              f"obj={res.fun}", flush=True)
    if not res.success:
        raise RuntimeError(res.message)
    vel = res.x[:nvel].reshape(nn, 2)

    # evaluate strains and accurate (7-point) dissipation
    def eval_diss(lam_eval, w_eval):
        gxe, gye = p2_basis_derivs(b, c, lam_eval)
        ux = vel[tris, 0]; uy = vel[tris, 1]  # (ne,6)
        exx = np.einsum('eqa,ea->eq', gxe, ux)
        eyy = np.einsum('eqa,ea->eq', gye, uy)
        exy = 0.5 * (np.einsum('eqa,ea->eq', gye, ux) +
                     np.einsum('eqa,ea->eq', gxe, uy))
        D = np.sum((area[:, None] * w_eval[None, :]) *
                   2.0 * CU * np.sqrt(exx**2 + exy**2))
        return D, exx, eyy, exy

    D_true, exx7, eyy7, exy7 = eval_diss(lam7 if False else None, None) if False else (None,)*4
    # define 7-pt rule always for postprocessing
    a1 = 0.059715871789770; b1 = 0.470142064105115; w1 = 0.132394152788506
    a2 = 0.797426985353087; b2 = 0.101286507323456; w2 = 0.125939180544827
    lam7 = np.array([[1/3, 1/3, 1/3],
                     [a1, b1, b1], [b1, a1, b1], [b1, b1, a1],
                     [a2, b2, b2], [b2, a2, b2], [b2, b2, a2]])
    w7 = np.array([0.225, w1, w1, w1, w2, w2, w2])
    gx7, gy7 = p2_basis_derivs(b, c, lam7)
    ux = vel[tris, 0]; uy = vel[tris, 1]
    exx7 = np.einsum('eqa,ea->eq', gx7, ux)
    eyy7 = np.einsum('eqa,ea->eq', gy7, uy)
    exy7 = 0.5 * (np.einsum('eqa,ea->eq', gy7, ux) + np.einsum('eqa,ea->eq', gx7, uy))
    D_true = np.sum((area[:, None] * w7[None, :]) *
                    2.0 * CU * np.sqrt(exx7**2 + exy7**2))
    div7 = np.max(np.abs(exx7 + eyy7))
    D_LP = float(res.fun)
    # flux upward along top free surface (x >= 1), quadratic edge integration
    # find top P2 nodes; integrate using edge segments from x=1..L.
    # For P2 velocity along each top edge, use nodal values at ends and midpoint.
    # Reconstruct top edge segments from vcoords grid? easier: use all P2 nodes
    # with y=0 sorted, but P2 nodes along top are vertices + midpoints; midpoints
    # interleave. Build integral via quadrature on top segments from grid.
    # We can compute by looping over triangles adjacent to top? simpler:
    # use 3-pt Gauss on each top interval using PP2 shape values of edge midpoints.
    # Extract top vertices and edge midpoints ordered along x.
    # Since y=0 edge segments exist on footing and free surface; integrate free part.
    top_idx = np.where(np.abs(y) < tol)[0]
    # sorted x; includes vertices and midpoints (grid is structured)
    top_idx = top_idx[np.argsort(x[top_idx])]
    xt = x[top_idx]; uyt = vel[top_idx, 1]
    # identify original vertex grid spacing: vertices at x in grid x; midpoint at
    # half positions. Walk points and for each pair of consecutive grid vertices.
    # Use trapezoid/Simpson over groups; easiest: all top nodes sorted, integrate
    # with composite Simpson on each edge using 3 points (vertex, midpoint, vertex).
    flux_up = 0.0
    i = 0
    while i < len(xt) - 2:
        xa, xm, xb = xt[i], xt[i+1], xt[i+2]
        # check midpoint; pick triplets starting from grid vertex (x=0)
        if abs(xm - 0.5*(xa+xb)) < 1e-7 and abs(xa - 2*xm + xb) < 1e-7:
            if xa >= HALF_B - 1e-9:
                hseg = xb - xa
                flux_up += hseg/6.0 * (uyt[i] + 4*uyt[i+1] + uyt[i+2])
            i += 2
        else:
            i += 1
    p_ub = D_true + Q * flux_up
    p_lp = D_LP + Q * flux_up
    out = dict(h=h, K=K, P2_nodes=int(nn), elements=int(ne), vars=int(nvar),
               eq=int(nq_el), ub=int(nrows), D_true=float(D_true),
               D_LP=float(D_LP), flux_up=float(flux_up),
               max_abs_div7=float(div7), p_ub=float(p_ub),
               p_ub_LP=float(p_lp), elapsed=float(time.time()-t0))
    if verbose:
        print(f"  D_true(7pt)={D_true:.4f}, D_LP(3pt)={D_LP:.4f}, "
              f"flux_up={flux_up:.6f}, max|div|={div7:.2e}, "
              f"p_ub={p_ub:.4f} kPa (LP objective {p_lp:.4f})", flush=True)
    return out, coords, tris, vel


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--h', type=float, default=0.1)
    ap.add_argument('--K', type=int, default=16)
    ap.add_argument('--fine-end', type=float, default=1.8)
    ap.add_argument('--L', type=float, default=6.0)
    ap.add_argument('--H', type=float, default=6.0)
    ap.add_argument('--growth', type=float, default=1.18)
    ap.add_argument('--out', default=None)
    ap.add_argument('--method', default='highs')
    args = ap.parse_args()
    out, coords, tris, vel = solve(args.h, args.K, args.fine_end, args.L, args.H,
                                   args.growth, method=args.method)
    if args.out:
        with open(args.out, 'w') as f:
            json.dump(out, f, indent=2)
