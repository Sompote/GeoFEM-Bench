#!/usr/bin/env python3
"""2D plane-strain FEM analysis of a circular tunnel (Kirsch problem).

Quarter-annulus model with symmetry boundary conditions, isoparametric
biquadratic (9-node) quadrilateral elements on a graded polar mesh.
"""
import argparse, json, time
import numpy as np
from skfem import (MeshQuad2, Basis, FacetBasis, ElementQuad2, ElementVector,
                   asm, condense, solve, LinearForm)
from skfem.models.elasticity import linear_elasticity, lame_parameters
from skfem.helpers import dot, ddot, sym_grad, trace, eye

A = 3.0                 # tunnel radius, m
E = 500.0e3             # Young modulus, kPa (500 MPa)
NU = 0.25
SIG_H = 1000.0          # horizontal far-field compression, kPa
SIG_V = 2000.0          # vertical far-field compression, kPa


def radial_grid(a, R, nr, growth=1.0, h0=None):
    """Return nr+1 radial coordinates from a to R."""
    L = R - a
    if h0 is None:
        # geometric spacing with ratio q
        if nr == 1:
            return np.array([a, R])
        # find q by bisection
        lo, hi = 1.0, 5.0
        for _ in range(100):
            q = 0.5 * (lo + hi)
            s = (q**nr - 1.0) / (q - 1.0)
            if s * (1.0) < 1e9:
                pass
            # choose h0 = L / s
            if (q - 1.0) / (q**nr - 1.0) * L > 0:
                pass
            # solve h0 = L*(q-1)/(q^nr-1); we want fixed ratio selected via growth
            break
        # use explicit geometric with h0 chosen from growth parameter? simpler:
    if h0 is None:
        # geometric sequence with ratio = growth? treat growth as q directly
        q = growth
        if abs(q - 1.0) < 1e-12:
            dr = np.full(nr, L / nr)
        else:
            s = (q**nr - 1.0) / (q - 1.0)
            dr = (L / s) * q**np.arange(nr)
    else:
        # h0 given: find geometric ratio q matching sum h0*(q^nr-1)/(q-1)=L
        if nr == 1:
            dr = np.array([L])
        else:
            lo, hi = 1.0 + 1e-12, 10.0
            for _ in range(100):
                q = 0.5 * (lo + hi)
                total = h0 * (q**nr - 1.0) / (q - 1.0)
                if total < L:
                    lo = q
                else:
                    hi = q
            q = 0.5 * (lo + hi)
            dr = h0 * q**np.arange(nr)
            dr *= L / dr.sum()
    r = np.concatenate(([a], a + np.cumsum(dr)))
    r[-1] = R
    return r


def make_mesh(a, R, nr, nt, growth=1.15, h0=None):
    re = radial_grid(a, R, nr, growth=growth, h0=h0)
    # expand element-end radii to quadratic-node radii by inserting midpoints
    rr = np.empty(2 * nr + 1)
    rr[0::2] = re
    rr[1::2] = 0.5 * (re[:-1] + re[1:])
    tt = np.linspace(0.0, 0.5 * np.pi, 2 * nt + 1)
    RR, TT = np.meshgrid(rr, tt, indexing='ij')
    P = np.vstack([RR.ravel() * np.cos(TT.ravel()),
                   RR.ravel() * np.sin(TT.ravel())])
    stride = 2 * nt + 1

    def nid(i, j):
        return i * stride + j

    elems = []
    for ir in range(nr):
        for it in range(nt):
            i0, j0 = 2 * ir, 2 * it
            # local order must match ElementQuad2.doflocs:
            # 00,10,11,01, bottom-mid, right-mid, top-mid, left-mid, center
            conn = [
                nid(i0, j0), nid(i0 + 2, j0), nid(i0 + 2, j0 + 2), nid(i0, j0 + 2),
                nid(i0 + 1, j0), nid(i0 + 2, j0 + 1), nid(i0 + 1, j0 + 2), nid(i0, j0 + 1),
                nid(i0 + 1, j0 + 1),
            ]
            elems.append(conn)
    T = np.array(elems, dtype=np.int32).T
    mesh = MeshQuad2(P, T)
    # keep track of original logical element ordering? mesh elements remain same order.
    return mesh


def solve_case(R, nr, nt, growth=1.15, verbose=False, h0=None):
    mesh = make_mesh(A, R, nr, nt, growth=growth, h0=h0)
    basis = Basis(mesh, ElementVector(ElementQuad2()), intorder=6)

    lam, mu = lame_parameters(E, NU)

    @LinearForm
    def outer_traction(v, w):
        # tension-positive far-field stress: sigma_xx=-SIG_H, sigma_yy=-SIG_V
        nx = w.n.value[0]
        ny = w.n.value[1]
        return (-SIG_H * nx) * v[0] + (-SIG_V * ny) * v[1]

    # classify boundary facets using vertex coordinates
    bf = mesh.boundary_facets()
    fp = mesh.p[:, mesh.facets[:, bf]]  # (2, 2, nbf)
    r = np.linalg.norm(fp, axis=0)      # (2, nbf)
    tolR = 1e-7 * max(R, 1.0)
    outer_idx = np.where(np.all(np.abs(r - R) < tolR, axis=0))[0]
    inner_idx = np.where(np.all(np.abs(r - A) < 1e-7 * A, axis=0))[0]
    bottom_idx = np.where(np.all(np.abs(fp[1]) < 1e-9 * R, axis=0))[0]
    left_idx = np.where(np.all(np.abs(fp[0]) < 1e-9 * R, axis=0))[0]
    outer_facets = bf[outer_idx]
    bottom_facets = bf[bottom_idx]
    left_facets = bf[left_idx]
    if verbose:
        print(f'R={R} nr={nr} nt={nt}: nelem={mesh.nelements}, ndofs={basis.N}, '
              f'facets outer={len(outer_facets)} inner={len(inner_idx)} '
              f'bottom={len(bottom_facets)} left={len(left_facets)}')

    fb = FacetBasis(mesh, ElementVector(ElementQuad2()), facets=outer_facets, intorder=6)
    K = asm(linear_elasticity(lam, mu), basis)
    f = asm(outer_traction, fb)
    db = basis.get_dofs(facets=bottom_facets).all(['u^2'])
    dl = basis.get_dofs(facets=left_facets).all(['u^1'])
    D = np.union1d(db, dl).astype(np.int32)
    t0 = time.time()
    u = solve(*condense(K, f, D=D))
    if verbose:
        print(f'  solve done in {time.time()-t0:.2f}s, |u|max={np.abs(u).max():.4g}')

    # Evaluate stress at boundary target points using element local derivatives.
    # element index = it (since loop ir outer, it inner -> index = ir*nt + it)
    # springline: element (ir=0, it=0), reference (xi=0, eta=0)
    # crown: element (ir=0, it=nt-1), reference (xi=0, eta=1)
    results = {}
    for name, elem_idx, Xref in [
        ('springline', 0, np.array([[0.0], [0.0]])),
        ('crown', nt - 1, np.array([[0.0], [1.0]])),
    ]:
        tind = np.array([elem_idx], dtype=np.int32)
        grad = np.zeros((2, 2))
        # number of vector basis functions = 2 * 9 = 18
        nbfun = basis.element_dofs.shape[0]
        edofs = basis.element_dofs[:, elem_idx]
        for i in range(nbfun):
            df = basis.elem.gbasis(basis.mapping, Xref, i, tind=tind)[0]
            g = df.grad  # shape (2,2,1,1)
            if g is not None:
                grad += u[edofs[i]] * np.asarray(g).reshape(2, 2)
        eps = 0.5 * (grad + grad.T)
        tr = eps[0, 0] + eps[1, 1]
        sigma = 2.0 * mu * eps + lam * tr * np.eye(2)
        if verbose:
            print(name, 'sigma=\n', sigma, 'eps=\n', eps)
        # hoop direction at springline is y; at crown is x
        theta = 0.0 if name == 'springline' else 0.5 * np.pi
        tang = np.array([-np.sin(theta), np.cos(theta)])
        hoop_tension = tang @ sigma @ tang
        results[name] = -hoop_tension  # compression positive
        if verbose:
            print(f'  {name}: hoop_tension={hoop_tension:.6f} kPa -> compression positive {-hoop_tension:.6f}')
    return results, mesh, basis, u


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--R', type=float, default=60.0)
    ap.add_argument('--nr', type=int, default=24)
    ap.add_argument('--nt', type=int, default=16)
    ap.add_argument('--growth', type=float, default=1.15)
    args = ap.parse_args()
    res, *_ = solve_case(args.R, args.nr, args.nt, args.growth, verbose=True)
    print(json.dumps(res, indent=2))
