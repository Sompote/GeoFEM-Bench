#!/usr/bin/env python3
"""Steady seepage inflow to a drained circular tunnel via P1 FEM (Gmsh + SciPy).

Geometry and sign conventions
-----------------------------
Half-domain x in [0, W], y in [0, D] with y measured downward from the ground
surface.  A semicircular tunnel of radius r is cut out of the symmetry boundary
x = 0, centred at (0, H).

Drawdown variable s = h_surface - h_total (so s = 0 far from the tunnel and
s = H on the drained tunnel wall), hydraulic conductivity k = 1e-6 m/s.
Top (y=0), right (x=W) and bottom (y=D) boundaries: s=0 (far-field approximation
or exact analytical values in the verification run).  Symmetry line x=0:
natural zero-flux condition.  Tunnel wall: Dirichlet s=H.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import gmsh

k = 1.0e-6       # hydraulic conductivity [m/s]
r = 3.0          # tunnel radius [m]
H = 20.0         # depth of tunnel axis below ground surface [m] = head drop [m]
A_EXACT = H / np.arccosh(H / r)


def exact_drawdown(x, y):
    """Analytical drawdown s = -h_phys from conformal mapping (semi-infinite aquifer)."""
    a = np.sqrt(H * H - r * r)
    z = np.asarray(x) + 1j * np.asarray(y)
    w = (z - 1j * a) / (z + 1j * a)
    return -A_EXACT * np.log(np.abs(w))


def exact_inflow():
    """Exact steady inflow per unit tunnel length [m3/s per m]."""
    return 2.0 * np.pi * k * H / np.arccosh(H / r)


def make_mesh(W, D, h_near, h_far, dmax, save_path=None):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("tunnel_half")
    rect = gmsh.model.occ.addRectangle(0.0, 0.0, 0.0, W, D)
    disk = gmsh.model.occ.addDisk(0.0, H, 0.0, r, r)
    gmsh.model.occ.cut([(2, rect)], [(2, disk)])
    gmsh.model.occ.synchronize()

    tunnel_curves = []
    for dim, tag in gmsh.model.getEntities(1):
        bb = gmsh.model.getBoundingBox(dim, tag)
        if bb[3] > 1e-9 and bb[3] <= r + 1e-6 and bb[1] >= H - r - 1e-6 and bb[4] <= H + r + 1e-6:
            tunnel_curves.append(tag)
    assert len(tunnel_curves) >= 2, tunnel_curves

    gmsh.model.mesh.field.add("Distance", 1)
    gmsh.model.mesh.field.setNumbers(1, "CurvesList", tunnel_curves)
    gmsh.model.mesh.field.setNumber(1, "Sampling", 200)
    gmsh.model.mesh.field.add("Threshold", 2)
    gmsh.model.mesh.field.setNumber(2, "InField", 1)
    gmsh.model.mesh.field.setNumber(2, "SizeMin", h_near)
    gmsh.model.mesh.field.setNumber(2, "SizeMax", h_far)
    gmsh.model.mesh.field.setNumber(2, "DistMin", 0.0)
    gmsh.model.mesh.field.setNumber(2, "DistMax", dmax)
    gmsh.model.mesh.field.setAsBackgroundMesh(2)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)  # Frontal-Delaunay
    gmsh.model.mesh.generate(2)
    if save_path is not None:
        gmsh.write(save_path)

    nodeTags, coords, _ = gmsh.model.mesh.getNodes()
    coords = np.asarray(coords, dtype=float).reshape(-1, 3)[:, :2]
    nodeTags = np.asarray(nodeTags, dtype=np.int64)
    lut = np.full(nodeTags.max() + 1, -1, dtype=np.int64)
    lut[nodeTags] = np.arange(len(nodeTags))
    etypes, etags, enodes = gmsh.model.mesh.getElements(2)
    tri = None
    for et, en in zip(etypes, enodes):
        if et == 2:
            tri = lut[np.asarray(en, dtype=np.int64).reshape(-1, 3)]
            break
    assert tri is not None
    gmsh.finalize()
    return coords, tri


def solve_fem(coords, tri, exact_outer=False):
    """Solve P1 FEM. Returns (inflow_boundary_integral, inflow_reaction, info, s_nodal)."""
    p = coords
    t = tri
    N = len(p); M = len(t)
    x1, y1 = p[t[:, 0], 0], p[t[:, 0], 1]
    x2, y2 = p[t[:, 1], 0], p[t[:, 1], 1]
    x3, y3 = p[t[:, 2], 0], p[t[:, 2], 1]
    det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    area = 0.5 * np.abs(det)
    sgn = np.sign(det)
    b = sgn[:, None] * np.stack([y2 - y3, y3 - y1, y1 - y2], axis=1)
    c = sgn[:, None] * np.stack([x3 - x2, x1 - x3, x2 - x1], axis=1)
    Ke = k * (b[:, :, None] * b[:, None, :] + c[:, :, None] * c[:, None, :]) / (4.0 * area[:, None, None])

    rows = np.repeat(t, 3, axis=1).ravel()
    cols = np.tile(t, (1, 3)).ravel()
    vals = Ke.ravel()
    K = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsr()

    edges = np.vstack([np.sort(t[:, [0, 1]], axis=1),
                       np.sort(t[:, [1, 2]], axis=1),
                       np.sort(t[:, [2, 0]], axis=1)])
    etri = np.tile(np.arange(M), 3)
    key = edges[:, 0].astype(np.int64) * N + edges[:, 1]
    order = np.argsort(key)
    key_s = key[order]
    uniq, start, cnt = np.unique(key_s, return_index=True, return_counts=True)
    bidx = order[start[cnt == 1]]
    bedges = edges[bidx]
    btri = etri[bidx]

    tol = 1e-5
    W = p[:, 0].max(); D = p[:, 1].max()
    pa = p[bedges[:, 0]]; pb = p[bedges[:, 1]]
    ra = np.hypot(pa[:, 0], pa[:, 1] - H)
    rb = np.hypot(pb[:, 0], pb[:, 1] - H)
    is_tunnel = ((np.abs(ra - r) < 1e-4) & (np.abs(rb - r) < 1e-4)
                 & (pa[:, 0] >= -1e-9) & (pb[:, 0] >= -1e-9))
    is_top = (np.abs(pa[:, 1]) < tol) & (np.abs(pb[:, 1]) < tol)
    is_bottom = (np.abs(pa[:, 1] - D) < tol) & (np.abs(pb[:, 1] - D) < tol)
    is_right = (np.abs(pa[:, 0] - W) < tol) & (np.abs(pb[:, 0] - W) < tol)

    dirichlet = {}
    outer_nodes = np.unique(bedges[is_top | is_bottom | is_right])
    if exact_outer:
        vals_outer = exact_drawdown(p[outer_nodes, 0], p[outer_nodes, 1])
    else:
        vals_outer = np.zeros(len(outer_nodes))
    for n, val in zip(outer_nodes, vals_outer):
        dirichlet[int(n)] = float(val)
    tunnel_edges = bedges[is_tunnel]
    tunnel_tri = btri[is_tunnel]
    assert len(tunnel_edges) > 0
    tunnel_nodes = np.unique(tunnel_edges)
    for n in tunnel_nodes:
        dirichlet[int(n)] = H

    dnodes = np.array(sorted(dirichlet.keys()), dtype=np.int64)
    dvals = np.array([dirichlet[int(n)] for n in dnodes])
    mask = np.ones(N, dtype=bool); mask[dnodes] = False
    fnodes = np.where(mask)[0]

    u = np.zeros(N)
    u[dnodes] = dvals
    Kff = K[fnodes][:, fnodes]
    Kfc = K[fnodes][:, dnodes]
    u[fnodes] = spla.spsolve(Kff.tocsc(), -(Kfc @ dvals))

    # Consistent (reaction) flux on tunnel boundary
    R = K @ u
    inflow_reaction = 2.0 * R[tunnel_nodes].sum()

    # Direct boundary integral of k * grad(s) . n on tunnel edges
    grad = np.zeros((M, 2))
    ue = u[t]
    grad[:, 0] = np.sum(ue * b, axis=1) / (2.0 * area * sgn)
    grad[:, 1] = np.sum(ue * c, axis=1) / (2.0 * area * sgn)
    flux_half = 0.0
    cen = p[t].mean(axis=1)
    for e, el in zip(tunnel_edges, tunnel_tri):
        pa_, pb_ = p[e[0]], p[e[1]]
        mid = 0.5 * (pa_ + pb_)
        ev = pb_ - pa_
        L = np.hypot(ev[0], ev[1])
        nv = np.array([ev[1], -ev[0]]) / L
        if np.dot(nv, mid - cen[el]) < 0:
            nv = -nv
        if np.dot(nv, np.array([0.0, H]) - mid) < 0:
            nv = -nv
        flux_half += k * np.dot(grad[el], nv) * L
    inflow_boundary = 2.0 * flux_half

    info = dict(n_nodes=int(N), n_tri=int(M), n_tunnel_edges=int(len(tunnel_edges)),
                tunnel_nodes=int(len(tunnel_nodes)), W=float(W), D=float(D))
    return inflow_boundary, inflow_reaction, info, u


if __name__ == "__main__":
    coords, tri = make_mesh(200.0, 200.0, 0.2, 2.0, 100.0)
    inflow_b, inflow_r, info, u = solve_fem(coords, tri)
    print("exact      :", exact_inflow())
    print("boundary   :", inflow_b, info)
    print("reaction   :", inflow_r)
