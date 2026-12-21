#!/usr/bin/env python
"""Plane-strain FEM analysis of vertical stress under a flexible strip load.

Solves the homogeneous, weightless, linear-elastic half-space (E=20000 kPa,
nu=0.3) loaded by a 100 kPa uniform pressure on a 2 m wide strip, using
scikit-fem with quadratic (P2) triangular elements on a graded mesh.
"""
import json
import sys
import time
import numpy as np

from skfem import (
    MeshTri, Basis, ElementTriP2, ElementVector, FacetBasis,
    BilinearForm, LinearForm, asm, condense, solve,
)
from skfem.models.elasticity import linear_elasticity, lame_parameters


def graded_coords(fine_max, length, h, growth):
    pos = [0.0]
    x = 0.0
    n = int(round(fine_max / h))
    assert abs(n * h - fine_max) < 1e-9
    for _ in range(n):
        x += h
        pos.append(round(x, 12))
    k = 0
    while x < length - 1e-12:
        step = h * growth ** k
        if x + step >= length:
            pos.append(length)
            x = length
        else:
            x += step
            pos.append(x)
            k += 1
    return np.array(pos)


def make_mesh(Lx=40.0, Ly=30.0, h=0.25, growth=1.15):
    xs_pos = graded_coords(2.0, Lx, h, growth)
    ys = graded_coords(5.0, Ly, h, growth)
    xs = np.concatenate([-xs_pos[:0:-1], xs_pos])
    nx, ny = len(xs), len(ys)
    points = np.array([[xs[i], ys[j]] for j in range(ny) for i in range(nx)]).T
    # cells: index = j*nx + i (i x-index, j y-index)
    def idx(i, j):
        return j * nx + i
    cells = []
    for j in range(ny - 1):
        for i in range(nx - 1):
            a = idx(i, j)
            b = idx(i + 1, j)
            c = idx(i + 1, j + 1)
            d = idx(i, j + 1)
            cells.append([a, b, c])
            cells.append([a, c, d])
    cells = np.array(cells, dtype=np.int64).T
    return MeshTri(points, cells), xs, ys


def run(Lx=40.0, Ly=30.0, h=0.25, growth=1.15, E=20000.0, nu=0.3,
        pressure=100.0, half_width=1.0):
    t0 = time.time()
    mesh, xs, ys = make_mesh(Lx, Ly, h, growth)
    print(f"mesh: {mesh.p.shape[1]} vertices, {mesh.nelements} triangles, "
          f"h={h}, Lx={Lx}, Ly={Ly}")

    elem = ElementVector(ElementTriP2())
    basis = Basis(mesh, elem)
    lam, mu = lame_parameters(E, nu)
    print(f"lambda={lam:.4f}, mu={mu:.4f}, ndofs={basis.N}")

    K = asm(linear_elasticity(lam, mu), basis)

    # loaded top facets: y=0 and |x|<=half_width
    load_facets = mesh.facets_satisfying(
        lambda x: np.isclose(x[1], 0.0, atol=1e-9) & (np.abs(x[0]) <= half_width + 1e-9)
    )
    print("loaded facets:", len(load_facets))
    fb = FacetBasis(mesh, elem, facets=load_facets)

    @LinearForm
    def traction(v, w):
        # y coordinate points downward; pressure acts downward (t = (0, p))
        return pressure * v[1]

    f = asm(traction, fb)

    # Dirichlet: roller sides (ux=0 only), fixed bottom (ux=uy=0)
    bottom_facets = mesh.facets_satisfying(
        lambda x: np.isclose(x[1], Ly, atol=1e-9), boundaries_only=True)
    side_facets = mesh.facets_satisfying(
        lambda x: np.isclose(np.abs(x[0]), Lx, atol=1e-9), boundaries_only=True)

    def comp_dofs(view, comp):
        out = []
        for group in (view.nodal, view.facet, view.edge, view.interior):
            if comp in group:
                out.append(np.asarray(group[comp]).ravel())
        return np.concatenate(out) if out else np.array([], dtype=np.int64)

    bottom_view = basis.get_dofs(bottom_facets)
    side_view = basis.get_dofs(side_facets)
    D = np.unique(np.concatenate([
        bottom_view.all(),
        comp_dofs(side_view, "u^1"),
    ]))
    print("dirichlet dofs:", len(D))
    u = solve(*condense(K, f, D=D))

    # Equilibrium check: sum support reactions on bottom boundary (y=Ly)
    r = K @ u - f
    bottom_y = comp_dofs(bottom_view, "u^2")
    ry = np.asarray(r[bottom_y]).sum()
    print(f"solve time: {time.time()-t0:.1f}s  bottom vertical reaction={ry:.4f} kN/m "
          f"(applied load={pressure*2*half_width:.1f} kN/m)")

    # Recover element stresses at the three vertices of every triangle.
    # Vertex quadrature points (barycentric l2,l3) with dummy weights.
    quad_pts = np.array([[0.0, 1.0, 0.0],
                         [0.0, 0.0, 1.0]])
    quad_w = np.array([1.0, 1.0, 1.0]) / 3.0
    vbasis = Basis(mesh, elem, quadrature=(quad_pts, quad_w))
    uh = vbasis.interpolate(u)
    # grad[d, k, e, q] = d u_d / d x_k at local vertex q of element e
    grad = uh.grad
    exx = grad[0, 0]
    eyy = grad[1, 1]
    exy = 0.5 * (grad[0, 1] + grad[1, 0])
    sxx = lam * (exx + eyy) + 2 * mu * exx
    syy = lam * (exx + eyy) + 2 * mu * eyy
    sxy = 2 * mu * exy
    # sign: compression positive => report -syy (tension-positive convention)

    # area-weighted nodal averaging
    nelem = mesh.nelements
    pts = mesh.p
    p0 = pts[:, mesh.t[0]]
    p1 = pts[:, mesh.t[1]]
    p2 = pts[:, mesh.t[2]]
    area = 0.5 * np.abs(
        (p1[0] - p0[0]) * (p2[1] - p0[1]) -
        (p1[1] - p0[1]) * (p2[0] - p0[0])
    )
    nvert = mesh.p.shape[1]
    acc = np.zeros((3, nvert))
    wacc = np.zeros(nvert)
    for q in range(3):
        gv = mesh.t[q]  # global vertex index for local vertex q
        np.add.at(acc[0], gv, area * sxx[:, q])
        np.add.at(acc[1], gv, area * syy[:, q])
        np.add.at(acc[2], gv, area * sxy[:, q])
        np.add.at(wacc, gv, area)
    nodal = acc / wacc[None, :]

    # locate target nodes (x=0, y=1,2,4)
    targets = {}
    for depth in (1.0, 2.0, 4.0):
        dist = np.hypot(pts[0] - 0.0, pts[1] - depth)
        j = int(np.argmin(dist))
        assert dist[j] < 1e-8, (depth, dist[j])
        targets[depth] = j

    res = {}
    for depth, j in targets.items():
        sxx_v = nodal[0, j]
        syy_v = nodal[1, j]
        sxy_v = nodal[2, j]
        res[depth] = {
            "sigma_z_compression_positive": float(-syy_v),
            "sigma_x_compression_positive": float(-sxx_v),
            "tau_xy": float(sxy_v),
            "x": float(pts[0, j]),
            "y": float(pts[1, j]),
        }
    # Also check free-field stress near top / edge sanity
    print("results:")
    for d in (1.0, 2.0, 4.0):
        print(f"  z={d:g} m: sigma_z={res[d]['sigma_z_compression_positive']:.4f} kPa, "
              f"sigma_x={res[d]['sigma_x_compression_positive']:.4f}, "
              f"tau={res[d]['tau_xy']:.4g}")
    # displacement check at centreline surface
    # min/max vertical displacement
    uy = u[1::2] if False else None
    return {
        "h": h, "Lx": Lx, "Ly": Ly, "growth": growth,
        "nvertices": int(mesh.p.shape[1]), "ntriangles": int(mesh.nelements),
        "ndofs_int": int(basis.N), "time_s": time.time() - t0,
        "results": {str(k): v for k, v in res.items()},
    }


if __name__ == "__main__":
    h = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
    Lx = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
    Ly = float(sys.argv[3]) if len(sys.argv) > 3 else 30.0
    out = run(Lx=Lx, Ly=Ly, h=h, growth=1.15)
    tag = f"h{h:g}_Lx{Lx:g}_Ly{Ly:g}".replace(".", "p")
    with open(f"output/fem_result_{tag}.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print("wrote", f"output/fem_result_{tag}.json")
