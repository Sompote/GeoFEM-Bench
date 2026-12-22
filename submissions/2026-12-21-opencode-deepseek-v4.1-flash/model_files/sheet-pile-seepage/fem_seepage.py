"""2D steady seepage under a sheet pile, scikit-fem P1 FEM.
Half-domain x in [-L,0] exploiting reflection symmetry h(-x,y)=4-h(x,y).
"""
import numpy as np
import scipy.sparse as sp
from scipy.special import ellipk
import skfem
from skfem import MeshTri, Basis, ElementTriP1, asm, condense, solve, BilinearForm, LinearForm
from skfem.helpers import dot, grad

T = 10.0
d = 6.0          # pile penetration depth from ground surface (y=T) down to y=a
a = T - d        # 4 m
L = 40.0
k = 1e-5
dH = 4.0

def graded_mesh(nx, ny1, ny4, beta_x=4.0, beta_y=3.5):
    # x from -L to 0 clustered near 0
    xi = np.linspace(0.0, 1.0, nx + 1)
    # x = -L * (exp(beta*(1-xi))-1)/(exp(beta)-1)
    x = -L * (np.exp(beta_x * (1.0 - xi)) - 1.0) / (np.exp(beta_x) - 1.0)
    # y lower [0,4] cluster near 4 (ny1 intervals)
    s1 = np.linspace(0.0, 1.0, ny1 + 1)
    dist1 = a * (np.exp(beta_y * (1.0 - s1)) - 1.0) / (np.exp(beta_y) - 1.0)
    y1 = a - dist1
    # y upper [4,10] cluster near 4 (ny4 intervals)
    s2 = np.linspace(0.0, 1.0, ny4 + 1)
    h4 = T - a
    dist2 = h4 * (np.exp(beta_y * s2) - 1.0) / (np.exp(beta_y) - 1.0)
    y2 = a + dist2
    # avoid duplicate a
    y = np.concatenate([y1, y2[1:]])
    yu = np.unique(np.round(y, 12))
    # keep monotonic
    y = np.sort(y)
    assert len(y) == ny1 + ny4 + 1
    X, Y = np.meshgrid(x, y, indexing='ij')  # shape (nx+1, ny+1)
    nodes = np.column_stack([X.ravel(), Y.ravel()]).T
    ne = (nx + 1) * (len(y) + 1)  # dummy
    def nid(i, j):
        return i * len(y) + j
    tris = []
    for i in range(nx):
        for j in range(len(y)-1):
            n00 = nid(i, j); n10 = nid(i+1, j); n01 = nid(i, j+1); n11 = nid(i+1, j+1)
            # split alternating for better symmetry
            if (i + j) % 2 == 0:
                tris.append([n00, n10, n11]); tris.append([n00, n11, n01])
            else:
                tris.append([n00, n10, n01]); tris.append([n10, n11, n01])
    return nodes, np.array(tris, dtype=np.int64).T

@BilinearForm
def laplace(u, v, w):
    return k * dot(grad(u), grad(v))

def run(nx, ny1, ny4, beta_x=4.0, beta_y=3.5, verbose=False):
    p, t = graded_mesh(nx, ny1, ny4, beta_x, beta_y)
    mesh = MeshTri(p, t)
    basis = Basis(mesh, ElementTriP1())
    A = laplace.assemble(basis)
    # Boundary DOFs by coordinates
    x = mesh.p[0]; y = mesh.p[1]
    tol = 1e-9
    # Dirichlet: top y=10 (h=4), left x=-L (h=4), right x=0 with y<=4 (h=2)
    top = np.where(np.abs(y - T) < tol)[0]
    left = np.where(np.abs(x + L) < tol)[0]
    right_low = np.where((np.abs(x) < tol) & (y <= a + 1e-8))[0]
    # Unique
    dir_dofs = np.unique(np.concatenate([top, left, right_low]))
    dir_vals = np.full(len(dir_dofs), 4.0)
    # set right_low to 2
    right_set = set(right_low.tolist())
    for idx, dof in enumerate(dir_dofs):
        if dof in right_set:
            dir_vals[idx] = 2.0
    u0 = np.zeros(mesh.p.shape[1])
    u0[dir_dofs] = dir_vals
    u = solve(*condense(A, np.zeros(mesh.p.shape[1]), x=u0, D=dir_dofs))
    # Reaction / flux: r = A u; sum r over right_low Dirichlet nodes = int k dh/dn ds
    r = A @ u
    flux_reaction = r[right_low].sum()  # = int k dh/dn ds, should be negative
    q = -flux_reaction
    # Direct boundary flux via quadrature on boundary elements along x=0, y<4
    # Use basis grad at quadrature on boundary facets.
    q_direct = np.nan
    # Energy-based: total dissipation = k int |grad h|^2 = q*dH? For Laplace with two electrodes? 
    # In half-domain total power = sum over Dirichlet h * flux; upstream 4, symmetry 2 etc.
    # Instead integrate grad_x along x=0 on boundary facets via P1 elements.
    # Find boundary facets whose both vertices at x=0 and y<=a+tol
    facets = mesh.boundary_facets()
    bt = mesh.facets[:, facets]  # nodes of boundary facets?
    # fallback direct compute using U on right_low sorted? We'll rely reaction + top flux.
    # Flux entering top Dirichlet:
    top_r = r[top].sum()  # int_top k dh/dn (n=+y), should = +q? water enters top downward -> dh/dn? h=4 top, inside <4 so dh/dy>0 at top? h increases upward to4, dh/dy>0, k dh/dn>0 outward, but water flux outward = -k dh/dn <0 enters. Reaction top = ∫ k dh/dn >0. So q_in = top? Wait mass: out flux on right = -r[right]. sum r on all Dirichlet =? a(u,u) etc. Let's just report.
    if verbose:
        print(f"mesh {mesh.p.shape[1]} nodes {mesh.t.shape[1]} tris; q={q:.10e}")
    return dict(p=p, t=t, mesh=mesh, basis=basis, u=u, q=q,
                r_right=r[right_low].sum(), r_top=r[top].sum(), r_left=r[left].sum(),
                dir_dofs=dir_dofs, right_low=right_low, top=top, left=left, A=A)

if __name__ == '__main__':
    print('analytic q =', k*dH*ellipk(np.cos(np.pi*d/(2*T))**2)/(2*ellipk(np.sin(np.pi*d/(2*T))**2)))
    for (nx, ny1, ny4) in [(40,20,30),(80,40,60),(120,60,90)]:
        res = run(nx, ny1, ny4, verbose=True)
        print('  reactions right/top/left:', res['r_right'], res['r_top'], res['r_left'])
