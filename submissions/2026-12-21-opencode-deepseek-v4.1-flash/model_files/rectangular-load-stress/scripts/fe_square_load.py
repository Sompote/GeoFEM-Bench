#!/usr/bin/env python3
"""
3D linear-elastic finite element analysis of a uniform vertical pressure
p = 100 kPa on a flexible 2 m x 2 m square area of a homogeneous half-space.

Quarter symmetry is used: x >= 0, y >= 0, z >= 0, loaded area [0,1]x[0,1].
Trilinear hexahedral elements (scikit-fem MeshHex1 / ElementVector(ElementHex1)).
"""
import argparse, json, time, os
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from skfem import MeshHex1, ElementHex1, ElementVector, Basis, asm
from skfem.models.elasticity import linear_elasticity, lame_parameters

p_load = 100.0          # kPa
E = 20000.0            # kPa
nu = 0.3
L_far = 50.0           # m, truncated half-space lateral/bottom extent
lam, mu = lame_parameters(E, nu)


def make_axes(n_load, n_z_per_m, L=L_far, z_fine=3.0, far_growth=1.45):
    """Graded tensor axes.
    x,y: n_load uniform cells on [0,1], then geometric grading to L.
    z:   n_z_per_m cells per metre on [0,z_fine] (so z=1,2 are nodes),
         then geometric grading to L.
    """
    # horizontal: uniform [0,1]
    x_fine = np.linspace(0.0, 1.0, n_load + 1)
    # geometric exterior cells from 1 to L; first exterior step ~ h_load
    h0 = 1.0 / n_load
    xs = [x_fine]
    cur = 1.0
    step = h0
    while cur < L - 1e-9:
        cur = min(L, cur + step)
        xs.append(np.array([cur]))
        step *= far_growth
    x = np.concatenate(xs)
    y = x.copy()
    # vertical: uniform [0,z_fine] with spacing 1/n_z_per_m
    nzf = int(round(z_fine * n_z_per_m))
    z_fine_arr = np.linspace(0.0, z_fine, nzf + 1)
    zs = [z_fine_arr]
    cur = z_fine
    step = 1.0 / n_z_per_m
    while cur < L - 1e-9:
        # don't make first far step too tiny; allow growth
        cur = min(L, cur + step)
        zs.append(np.array([cur]))
        step *= far_growth
    z = np.concatenate(zs)
    return x, y, z


def solve_case(n_load, n_z_per_m, L=L_far, z_fine=3.0, verbose=True,
               solver="direct", far_growth=1.45):
    t0 = time.time()
    x, y, z = make_axes(n_load, n_z_per_m, L=L, z_fine=z_fine, far_growth=far_growth)
    mesh = MeshHex1.init_tensor(x, y, z)
    # remove duplicated nodes? init_tensor expects strictly increasing;
    # check no duplicates
    assert len(np.unique(np.round(x, 12))) == len(x)
    assert len(np.unique(np.round(y, 12))) == len(y)
    assert len(np.unique(np.round(z, 12))) == len(z)
    elem = ElementVector(ElementHex1())
    basis = Basis(mesh, elem, intorder=2)
    ndof = basis.N
    if verbose:
        print(f"mesh x:{len(x)} y:{len(y)} z:{len(z)}  elems:{mesh.t.shape[1]}  nodes:{mesh.p.shape[1]}  dofs:{ndof}", flush=True)

    K = asm(linear_elasticity(lam, mu), basis)
    f = np.zeros(ndof)

    P = mesh.p
    T = mesh.t
    Nnodes = P.shape[1]

    # ---- equivalent nodal loads on top facets in [0,1]^2 at z=0 ----
    # top face nodes have z ~ 0 and x<=1, y<=1
    loaded_facets = 0
    for e in range(T.shape[1]):
        verts = T[:, e]
        coords = P[:, verts]
        top_mask = np.abs(coords[2, :]) < 1e-9
        if not np.any(top_mask):
            continue
        xmax = coords[0, :].max()
        ymax = coords[1, :].max()
        if xmax <= 1.0 + 1e-9 and ymax <= 1.0 + 1e-9:
            top_nodes = verts[top_mask]
            tc = P[:, top_nodes]
            area = (tc[0].max() - tc[0].min()) * (tc[1].max() - tc[1].min())
            # uniform pressure downward: consistent Q4 nodal forces
            nload_nodes = len(top_nodes)
            for n in top_nodes:
                f[3 * n + 2] += -p_load * area / nload_nodes
            loaded_facets += 1
    if verbose:
        print(f"loaded top facets: {loaded_facets}, total applied force {f[2::3].sum():.6f} kN (expected -100)", flush=True)
    assert abs(f[2::3].sum() + 100.0) < 1e-6

    # ---- Dirichlet constraints ----
    D = np.zeros(ndof, dtype=bool)
    tol = 1e-9
    # symmetry x=0 -> ux=0 ; y=0 -> uy=0
    nodes_x0 = np.where(np.abs(P[0, :]) < tol)[0]
    nodes_y0 = np.where(np.abs(P[1, :]) < tol)[0]
    D[3 * nodes_x0 + 0] = True
    D[3 * nodes_y0 + 1] = True
    # far boundaries: zero normal displacement (roller)
    nodes_xL = np.where(np.abs(P[0, :] - L) < 1e-6)[0]
    nodes_yL = np.where(np.abs(P[1, :] - L) < 1e-6)[0]
    nodes_zL = np.where(np.abs(P[2, :] - L) < 1e-6)[0]
    D[3 * nodes_xL + 0] = True
    D[3 * nodes_yL + 1] = True
    D[3 * nodes_zL + 2] = True
    free = np.where(~D)[0]
    if verbose:
        print(f"constrained dofs: {D.sum()}, free: {len(free)}", flush=True)

    # ---- solve reduced system ----
    t1 = time.time()
    Kff = K[free][:, free].tocsc()
    u = np.zeros(ndof)
    if solver == "direct":
        u[free] = spla.spsolve(Kff, f[free])
    elif solver == "cg":
        M = sp.diags(1.0 / Kff.diagonal())
        ufree, info = spla.cg(Kff, f[free], M=M, rtol=1e-8, atol=0.0, maxiter=20000)
        if verbose:
            print("CG info", info, flush=True)
        u[free] = ufree
    elif solver == "spilu":
        ilu = spla.spilu(Kff, drop_tol=1e-3, fill_factor=15)
        M = spla.LinearOperator(Kff.shape, ilu.solve)
        ufree, info = spla.cg(Kff, f[free], M=M, rtol=1e-8, atol=0.0, maxiter=2000)
        if verbose:
            print("CG(spilu) info", info, flush=True)
        u[free] = ufree
    else:
        raise ValueError(solver)
    t2 = time.time()
    if verbose:
        print(f"stiffness assembly done before solve; solve {t2-t1:.2f}s total {t2-t0:.2f}s", flush=True)

    # ---- recover sigma_zz at Gauss points, extrapolate to nodes ----
    w = basis.interpolate(u)
    grad = w.grad  # (comp, deriv, nelem, nqp)
    div = grad[0, 0] + grad[1, 1] + grad[2, 2]
    szz_qp = lam * div + 2.0 * mu * grad[2, 2]   # (nelem, nqp)

    # Build extrapolation matrix from Gauss points (b.X) to local vertices (ElementHex1.doflocs)
    X = basis.X
    nq = len(X[0])
    verts_ref = ElementHex1.doflocs  # (8,3), coordinates in [0,1]^3
    # unique coords per axis and 1D Lagrange basis values at vertices
    def lagrange_matrix(gauss_coords):
        uniq = np.unique(np.round(gauss_coords, 12))
        # for each Gauss point, find its index in uniq
        idx = np.array([np.argmin(np.abs(uniq - g)) for g in gauss_coords])
        # L[j, k] = value of 1D Lagrange basis for node j at candidate coordinate uniq[k]
        # We need evaluate basis defined on uniq at vertex coordinate v
        return uniq, idx
    uniq_x, ix = lagrange_matrix(X[0])
    uniq_y, iy = lagrange_matrix(X[1])
    uniq_z, iz = lagrange_matrix(X[2])
    def Lval(v, uniq, k):
        val = 1.0
        for j in range(len(uniq)):
            if j == k:
                continue
            val *= (v - uniq[j]) / (uniq[k] - uniq[j])
        return val
    # E[v, q] for vertex v and Gauss point q
    Eext = np.zeros((8, nq))
    for v in range(8):
        vx, vy, vz = verts_ref[v]
        for q in range(nq):
            Eext[v, q] = (Lval(vx, uniq_x, ix[q]) *
                          Lval(vy, uniq_y, iy[q]) *
                          Lval(vz, uniq_z, iz[q]))

    # element volumes (rectangular boxes)
    coords_el = P[:, T]  # (3, 8, nelem)
    vol = ((coords_el[0].max(axis=0) - coords_el[0].min(axis=0)) *
           (coords_el[1].max(axis=0) - coords_el[1].min(axis=0)) *
           (coords_el[2].max(axis=0) - coords_el[2].min(axis=0)))
    S_v = szz_qp @ Eext.T  # (nelem, 8)
    # arithmetic nodally averaged stress
    S_sum = np.zeros(Nnodes)
    S_cnt = np.zeros(Nnodes)
    W_sum = np.zeros(Nnodes)
    W_cnt = np.zeros(Nnodes)
    for lv in range(8):
        nodes = T[lv, :]
        np.add.at(S_sum, nodes, S_v[:, lv])
        np.add.at(S_cnt, nodes, 1.0)
        np.add.at(W_sum, nodes, S_v[:, lv] * vol)
        np.add.at(W_cnt, nodes, vol)
    S_node_avg = S_sum / np.maximum(S_cnt, 1)
    S_node_vol = W_sum / np.maximum(W_cnt, 1e-30)

    # find nodes at (0,0,1) and (0,0,2)
    results = {}
    for zq in [1.0, 2.0]:
        dist = np.sqrt(P[0]**2 + P[1]**2 + (P[2] - zq)**2)
        n = int(np.argmin(dist))
        assert dist[n] < 1e-8, (zq, dist[n], P[:, n])
        results[f"sigma_z_{int(zq)}m"] = float(S_node_avg[n])
        results[f"sigma_z_{int(zq)}m_vol"] = float(S_node_vol[n])
        results[f"node_{int(zq)}"] = n
        results[f"displacement_z_{int(zq)}m"] = float(u[3 * n + 2])
    # also sample nearby nodes along z axis to see profiles
    axis_nodes = np.where((np.abs(P[0]) < 1e-9) & (np.abs(P[1]) < 1e-9))[0]
    order = np.argsort(P[2, axis_nodes])
    axis_nodes = axis_nodes[order]
    profile = [(float(P[2, n]), float(S_node_avg[n])) for n in axis_nodes if P[2, n] <= 4.01]
    return results, profile, mesh, u, S_node_avg, (t2 - t0), Kff.nnz


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-load", type=int, default=12)
    ap.add_argument("--n-z", type=int, default=8)
    ap.add_argument("--L", type=float, default=50.0)
    ap.add_argument("--solver", type=str, default="direct", choices=["direct", "cg", "spilu"])
    ap.add_argument("--far-growth", type=float, default=1.45)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    res, profile, mesh, u, S_node, elapsed, nnz = solve_case(
        args.n_load, args.n_z, L=args.L, solver=args.solver, far_growth=args.far_growth)
    print(json.dumps(res, indent=2))
    print("axis stress profile z<=4:")
    for zz, ss in profile:
        print(f"  z={zz:7.3f}  sigma_zz={ss:10.4f}")
    if args.out:
        out = {"results": res, "profile": profile, "elapsed_s": elapsed, "nnz": int(nnz),
               "n_load": args.n_load, "n_z_per_m": args.n_z, "L": args.L,
               "n_nodes": int(mesh.p.shape[1]), "n_elems": int(mesh.t.shape[1])}
        with open(args.out, "w") as fh:
            json.dump(out, fh, indent=2)
