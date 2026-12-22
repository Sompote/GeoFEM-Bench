"""2D plane-strain FEM analysis of a soil column under gravity.

Geometry: width B = 1 m, height H = 20 m.
BCs: bottom u_y = 0 (and u_x = 0 for one corner to remove rigid translation),
     left/right vertical boundaries u_x = 0 (smooth rigid walls, 1D conditions),
     top free.
Loading: gravity body force b_y = -gamma (applied in one step from stress-free).
Constitutive: linear elastic plane strain, E = 10000 kPa, nu = 0.3.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H = 20.0
B = 1.0
E = 10000.0
nu = 0.3
gamma = 18.0
z_target = 10.0

# Plane strain elasticity matrix (compression-negative convention internally;
# stress will be negated when reporting compression-positive).
lam = E * nu / ((1 + nu) * (1 - 2 * nu))
mu = E / (2 * (1 + nu))
D = np.array([
    [lam + 2 * mu, lam, 0.0],
    [lam, lam + 2 * mu, 0.0],
    [0.0, 0.0, mu],
])


def solve(nx, ny, graded=False):
    """Bilinear Q1 quad mesh, full integration, solve plane strain."""
    if graded:
        # slightly graded towards top/bottom not needed; uniform for simplicity
        pass
    xs = np.linspace(0.0, B, nx + 1)
    ys = np.linspace(0.0, H, ny + 1)
    X, Y = np.meshgrid(xs, ys, indexing="ij")  # shape (nx+1, ny+1)
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    nn = nodes.shape[0]

    def nid(i, j):
        return i * (ny + 1) + j

    elems = []
    for i in range(nx):
        for j in range(ny):
            elems.append([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)])
    elems = np.array(elems)
    ne = elems.shape[0]

    # 2x2 Gauss quadrature on reference square [-1,1]^2
    gp = np.array([-1 / np.sqrt(3), 1 / np.sqrt(3)])
    gauss = [(xi, eta, 1.0, 1.0) for xi in gp for eta in gp]

    # Precompute shape function derivatives at Gauss points
    def shape(xi, eta):
        N = 0.25 * np.array([(1 - xi) * (1 - eta), (1 + xi) * (1 - eta),
                             (1 + xi) * (1 + eta), (1 - xi) * (1 + eta)])
        dN_dxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
        dN_deta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
        return N, dN_dxi, dN_deta

    rows = []
    cols = []
    vals = []
    F = np.zeros(2 * nn)

    # Mesh geometry: uniform rectangles; compute Jacobian once (constant)
    dx = B / nx
    dy = H / ny

    # Element stiffness matrices (all identical for uniform mesh, except
    # we still loop to keep code transparent)
    Ke_all = np.zeros((ne, 8, 8))
    fe_all = np.zeros((ne, 8))

    for e in range(ne):
        en = elems[e]
        coords = nodes[en]  # (4,2)
        Ke = np.zeros((8, 8))
        fe = np.zeros(8)
        for xi, eta, wx, wy in gauss:
            N, dN_dxi, dN_deta = shape(xi, eta)
            J = np.array([
                [dN_dxi @ coords[:, 0], dN_dxi @ coords[:, 1]],
                [dN_deta @ coords[:, 0], dN_deta @ coords[:, 1]],
            ])
            detJ = np.linalg.det(J)
            dN_dxy = np.linalg.solve(J, np.vstack([dN_dxi, dN_deta]))  # (2,4)
            dNx, dNy = dN_dxy[0], dN_dxy[1]
            Bmat = np.zeros((3, 8))
            Bmat[0, 0::2] = dNx
            Bmat[1, 1::2] = dNy
            Bmat[2, 0::2] = dNy
            Bmat[2, 1::2] = dNx
            Ke += (Bmat.T @ D @ Bmat) * detJ * wx * wy
            # body force in y direction = -gamma (downwards)
            fe[1::2] += N * (-gamma) * detJ * wx * wy
        # larger/smaller? Note N are per node; detJ*weight sum = area
        Ke_all[e] = Ke
        fe_all[e] = fe

    # Assemble
    for e in range(ne):
        en = elems[e]
        dofs = np.empty(8, dtype=int)
        dofs[0::2] = 2 * en
        dofs[1::2] = 2 * en + 1
        rows.append(np.repeat(dofs, 8))
        cols.append(np.tile(dofs, 8))
        vals.append(Ke_all[e].ravel())
        F[dofs] += fe_all[e]

    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(2 * nn, 2 * nn))

    # Dirichlet BCs:
    # bottom (y=0): u_y=0 all, u_x=0 for all bottom nodes too (rough? smooth
    #   rigid base with smooth vertical? Problem says rests on rigid base;
    #   1D conditions -> fix u_y=0 at base, and smooth walls fix u_x=0 along sides)
    # sides (x=0 and x=B): u_x = 0
    fixed = np.zeros(2 * nn, dtype=bool)
    tol = 1e-9
    for k in range(nn):
        x, y = nodes[k]
        # u_x fixed on lateral boundaries
        if abs(x) < tol or abs(x - B) < tol:
            fixed[2 * k] = True
        # u_y fixed on bottom
        if abs(y) < tol:
            fixed[2 * k + 1] = True
    # also fix bottom corners u_x already fixed by sides; add one bottom node
    # horizontal fix at bottom-left already via side BC. Prevent any x tether error.

    free = ~fixed
    Kff = K[free][:, free]
    Ff = F[free]
    u = np.zeros(2 * nn)
    u[free] = spla.spsolve(Kff.tocsc(), Ff)

    # Compute element stresses at element centers (or interpolate to depth 10)
    # Use Gauss-point stresses averaged to element; then depth interpolation.
    elem_stress = np.zeros((ne, 3))
    elem_centroid = np.zeros((ne, 2))
    for e in range(ne):
        en = elems[e]
        coords = nodes[en]
        ue = np.zeros(8)
        ue[0::2] = u[2 * en]
        ue[1::2] = u[2 * en + 1]
        stress_avg = np.zeros(3)
        # evaluate at element center xi=eta=0 -> use average over gauss points
        for xi, eta, wx, wy in gauss:
            N, dN_dxi, dN_deta = shape(xi, eta)
            J = np.array([
                [dN_dxi @ coords[:, 0], dN_dxi @ coords[:, 1]],
                [dN_deta @ coords[:, 0], dN_deta @ coords[:, 1]],
            ])
            detJ = np.linalg.det(J)
            dN_dxy = np.linalg.solve(J, np.vstack([dN_dxi, dN_deta]))
            Bmat = np.zeros((3, 8))
            Bmat[0, 0::2] = dN_dxy[0]
            Bmat[1, 1::2] = dN_dxy[1]
            Bmat[2, 0::2] = dN_dxy[1]
            Bmat[2, 1::2] = dN_dxy[0]
            stress_avg += D @ Bmat @ ue * detJ * wx * wy
        elem_stress[e] = stress_avg / (dx * dy)
        elem_centroid[e] = coords.mean(axis=0)

    # top settlement: average u_y at top nodes (positive down)
    top_nodes = np.where(np.abs(nodes[:, 1] - H) < tol)[0]
    uy_top = -np.mean(u[2 * top_nodes + 1])  # internal y-up, downward positive

    # sigma_h at depth 10 m: sample stress sx at y=10. Element centroids
    # for ny even: elements span 10 if ny odd? Interpolate along column centerline
    # Find element centroids nearest y_surface=10 and average across x and nearby y
    # Better: evaluate stress field directly at nodes by averaging adjacent elements,
    # then interpolate. Simpler: use element centroids and linear interpolation in y.
    yc = elem_centroid[:, 1]
    sx_c = elem_stress[:, 0]  # compression negative -> negate
    # average over elements whose centroid y is closest to 10 on both sides
    # linear regression/interp across all (x,y) via grouping by unique y
    ys_unique = np.unique(np.round(yc, 8))
    sx_by_y = np.array([np.mean(sx_c[np.abs(yc - yy) < 1e-6]) for yy in ys_unique])
    sx_10 = np.interp(z_target, ys_unique, sx_by_y)
    sigma_h_10 = -sx_10  # compression positive

    # vertical displacement profile at centerline (x=0.5)
    xmid_idx = np.argmin(np.abs(nodes[:, 0] - B / 2))
    # nodes on that column
    col_nodes = np.where(np.abs(nodes[:, 0] - nodes[xmid_idx, 0]) < tol)[0]
    order = np.argsort(nodes[col_nodes, 1])
    col_nodes = col_nodes[order]

    return {
        "nx": nx, "ny": ny, "nn": nn, "ne": ne,
        "uy_top": uy_top,
        "sigma_h_10": sigma_h_10,
        "max_sx_abs_err": None,
        "nodes": nodes, "u": u, "elems": elems,
        "elem_stress": elem_stress, "elem_centroid": elem_centroid,
        "ys_unique": ys_unique, "sx_by_y": sx_by_y,
        "col_nodes": col_nodes,
    }


if __name__ == "__main__":
    # Analytical reference
    M = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
    s_exact = gamma * H**2 / (2 * M)
    sh_exact = nu / (1 - nu) * gamma * z_target
    print(f"Analytical: M={M:.4f} kPa, settlement={s_exact:.6f} m, "
          f"sigma_h(10m)={sh_exact:.6f} kPa")

    results = []
    for nx, ny in [(1, 20), (1, 40), (1, 80), (2, 160), (4, 160), (4, 320)]:
        r = solve(nx, ny)
        results.append(r)
        print(f"nx={nx:2d} ny={ny:3d}: top settlement={r['uy_top']:.6f} m, "
              f"sigma_h(10m)={r['sigma_h_10']:.6f} kPa")

    # Also check stress distribution vertical vs analytical
    r = results[-1]
    ys = r["ys_unique"]
    sig_v = -r["elem_stress"][:, 1]
    # sigma_v by y
    yc = r["elem_centroid"][:, 1]
    sv_by_y = np.array([np.mean(sig_v[np.abs(yc - yy) < 1e-6]) for yy in ys])
    sx_by_y = r["sx_by_y"]

    # Plot displaced shape + stress profile
    fig, axes = plt.subplots(1, 3, figsize=(14, 7))
    ax = axes[0]
    nodes = r["nodes"]; u = r["u"]
    scale = 5.0  # exaggerate displacement
    # boundary of mesh (left, right, top, bottom)
    nx, ny = r["nx"], r["ny"]
    def node_ij(i, j):
        return i * (ny + 1) + j
    for i in range(nx + 1):
        js = np.arange(ny + 1)
        idx = [node_ij(i, j) for j in js]
        xplot = nodes[idx, 0] + scale * u[2 * np.array(idx)]
        yplot = nodes[idx, 1] + scale * u[2 * np.array(idx) + 1]
        ax.plot(xplot, yplot, "k-", lw=0.5)
    for j in range(0, ny + 1, max(1, ny // 10)):
        idx = [node_ij(i, j) for i in range(nx + 1)]
        xplot = nodes[idx, 0] + scale * u[2 * np.array(idx)]
        yplot = nodes[idx, 1] + scale * u[2 * np.array(idx) + 1]
        ax.plot(xplot, yplot, "k-", lw=0.5)
    ax.set_title(f"Deformed mesh (x{scale:.0f} exaggeration)")
    ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)")

    ax = axes[1]
    col_nodes = r["col_nodes"]
    ycol = nodes[col_nodes, 1]
    uycol = -u[2 * col_nodes + 1]
    ax.plot(uycol, ycol, "o-", ms=3, label="FEM")
    yy = np.linspace(0, H, 100)
    # 1D analytical vertical displacement measured downward from the fixed base:
    # u(y) = integral_0^y gamma*(H-y')/M dy' = gamma/M*(H*y - y^2/2)
    u_analytic = gamma / M * (H * yy - yy**2 / 2)
    ax.plot(u_analytic, yy, "r--", label="analytical")
    ax.set_xlabel("vertical displacement, downward (m)")
    ax.set_ylabel("height y (m)")
    ax.set_title("Vertical displacement profile")
    ax.legend()

    ax = axes[2]
    ax.plot(sv_by_y, ys, "b-", label=r"$\sigma_v$ FEM")
    ax.plot(sx_by_y * -1, ys, "g-", label=r"$\sigma_h$ FEM (compression +)")
    ax.plot(gamma * (H - ys), ys, "b--", label=r"$\sigma_v = \gamma z$")
    ax.plot(nu / (1 - nu) * gamma * (H - ys), ys, "g--",
            label=r"$\sigma_h = \nu/(1-\nu)\sigma_v$")
    ax.set_xlabel("stress, compression positive (kPa)")
    ax.set_ylabel("height y (m)")
    ax.set_title("Stress profiles")
    ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("output/stress_displacement_profiles.png", dpi=150)
    print("Saved output/stress_displacement_profiles.png")
