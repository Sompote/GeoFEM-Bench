"""2D steady seepage under a single sheet pile -- scikit-fem convergence study."""
import numpy as np
from scipy.special import ellipk
from skfem import MeshTri, Basis, ElementTriP1, ElementTriP2, asm, condense, solve, BilinearForm
from skfem.helpers import dot, grad

T=10.0; d=6.0; a=T-d; L=40.0; k=1e-5; dH=4.0

def graded_mesh(nx, ny1, ny4, beta_x=4.0, beta_y=3.5):
    xi = np.linspace(0.0, 1.0, nx + 1)
    x = -L * (np.exp(beta_x * (1.0 - xi)) - 1.0) / (np.exp(beta_x) - 1.0)
    s1 = np.linspace(0.0, 1.0, ny1 + 1)
    dist1 = a * (np.exp(beta_y * (1.0 - s1)) - 1.0) / (np.exp(beta_y) - 1.0)
    y1 = a - dist1
    s2 = np.linspace(0.0, 1.0, ny4 + 1)
    h4 = T - a
    dist2 = h4 * (np.exp(beta_y * s2) - 1.0) / (np.exp(beta_y) - 1.0)
    y2 = a + dist2
    y = np.concatenate([y1, y2[1:]])
    ny = len(y)
    X, Y = np.meshgrid(x, y, indexing='ij')
    nodes = np.column_stack([X.ravel(), Y.ravel()]).T
    def nid(i, j): return i * ny + j
    tris=[]
    for i in range(nx):
        for j in range(ny-1):
            n00=nid(i,j); n10=nid(i+1,j); n01=nid(i,j+1); n11=nid(i+1,j+1)
            if (i+j)%2==0:
                tris.append([n00,n10,n11]); tris.append([n00,n11,n01])
            else:
                tris.append([n00,n10,n01]); tris.append([n10,n11,n01])
    return nodes, np.array(tris, dtype=np.int64).T

@BilinearForm
def laplace(u, v, w):
    return k * dot(grad(u), grad(v))

def run(nx, ny1, ny4, beta_x=4.0, beta_y=3.5, order=2):
    p,t = graded_mesh(nx,ny1,ny4,beta_x,beta_y)
    mesh = MeshTri(p,t)
    elem = ElementTriP1() if order==1 else ElementTriP2()
    basis = Basis(mesh, elem)
    A = laplace.assemble(basis)
    el = basis.doflocs
    x=el[0]; y=el[1]
    tol=1e-8
    top = np.where(np.abs(y-T)<tol)[0]
    left = np.where(np.abs(x+L)<tol)[0]
    right_low = np.where((np.abs(x)<tol) & (y<=a+tol))[0]
    dir_dofs = np.unique(np.concatenate([top,left,right_low]))
    u0 = np.zeros(basis.N)
    u0[top]=4.0; u0[left]=4.0; u0[right_low]=2.0
    u = solve(*condense(A, np.zeros(basis.N), x=u0, D=dir_dofs))
    r = A @ u
    # flux crossing symmetry plane into downstream
    q_right = -r[right_low].sum()
    q_top = -r[top].sum()
    q_left = -r[left].sum()
    return dict(mesh=mesh,basis=basis,u=u,q=q_right,q_top=q_top,q_left=q_left,
                ndof=basis.N, ntris=mesh.t.shape[1])

if __name__=='__main__':
    q_ex = k*dH*ellipk(np.cos(np.pi*d/(2*T))**2)/(2*ellipk(np.sin(np.pi*d/(2*T))**2))
    print(f'analytic q = {q_ex:.12e}')
    cases=[(40,20,30,4.0,3.5,2),(80,40,60,4.0,3.5,2),(120,60,90,4.0,3.5,2),
           (160,80,120,4.0,3.5,2),(200,100,150,4.0,3.5,2)]
    for c in cases:
        res=run(*c)
        q=res['q']
        print(f"P{c[5]} nx={c[0]:4d} ny={c[1]+c[2]:4d} ndof={res['ndof']:6d} q={q:.10e} err={(q/q_ex-1)*100:+.4f}%  q_top={res['q_top']:.8e} q_left={res['q_left']:.3e}")
