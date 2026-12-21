"""Q9 (biquadratic) plane-strain elastoplastic Mohr-Coulomb FE.
Reuses material return map and generic solver methods from fe_mc.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import time
import fe_mc
from fe_mc import (D, gamma, halfB, return_map, Model, make_grid)


class Q9Model(Model):
    def __init__(self, x, y, c_val=None):
        global_gamma = gamma
        # store original element grid
        if c_val is not None:
            fe_mc.c = c_val
        self.x = x
        self.y = y
        self.nx = len(x) - 1
        self.ny = len(y) - 1
        # fine quadratic node grid
        xq = np.empty(2 * self.nx + 1)
        yq = np.empty(2 * self.ny + 1)
        xq[0::2] = x
        xq[1::2] = 0.5 * (x[:-1] + x[1:])
        yq[0::2] = y
        yq[1::2] = 0.5 * (y[:-1] + y[1:])
        self.xq = xq
        self.yq = yq
        self.nxn = len(xq)
        self.nyn = len(yq)
        self.nnode = self.nxn * self.nyn
        self.X = np.tile(xq, self.nyn)
        self.Y = np.repeat(yq, self.nxn)
        # element connectivity: local node k = a*3+b (a x-index 0..2, b y-index 0..2)
        ne = self.nx * self.ny
        self.ne = ne
        self.elems = np.zeros((ne, 9), dtype=np.int64)
        e = 0
        for j in range(self.ny):
            for i in range(self.nx):
                for a in range(3):
                    for b in range(3):
                        ii = 2 * i + a
                        jj = 2 * j + b
                        self.elems[e, a * 3 + b] = jj * self.nxn + ii
                e += 1
        # dof indices per element
        dofs = np.zeros((ne, 18), dtype=np.int64)
        for k in range(9):
            dofs[:, 2 * k] = 2 * self.elems[:, k]
            dofs[:, 2 * k + 1] = 2 * self.elems[:, k] + 1
        self.edofs = dofs
        self.ndof = 2 * self.nnode
        self.rows = np.repeat(dofs, 18, axis=1).ravel()
        self.cols = np.tile(dofs, (1, 18)).ravel()
        # 3x3 Gauss
        gp = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)])
        gw = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
        # 1D quadratic Lagrange at nodes -1,0,1
        # L_a(xi)
        L = np.zeros((3, 3))  # [node a, eval point]
        dL = np.zeros((3, 3))
        for ig, xi in enumerate(gp):
            L[0, ig] = 0.5 * xi * (xi - 1.0)
            L[1, ig] = 1.0 - xi * xi
            L[2, ig] = 0.5 * xi * (xi + 1.0)
            dL[0, ig] = xi - 0.5
            dL[1, ig] = -2.0 * xi
            dL[2, ig] = xi + 0.5
        # element sizes
        dx = np.diff(x)
        dy = np.diff(y)
        el_dx = np.zeros(ne); el_dy = np.zeros(ne)
        e = 0
        for j in range(self.ny):
            for i in range(self.nx):
                el_dx[e] = dx[i]
                el_dy[e] = dy[j]
                e += 1
        ngp = 9
        B = np.zeros((ne, ngp, 3, 18))
        w = np.zeros((ne, ngp))
        Nmat = np.zeros((ngp, 9))
        g = 0
        for bx in range(3):
            for by in range(3):
                # shape and derivatives at this gp
                Lx = L[bx, :] * 0 + 0  # placeholder
                # careful: L indexed [node, gp]; we need value for node b
                # compute at gauss point coordinates gp[bx], gp[by]
                xi = gp[bx]; eta = gp[by]
                Lxv = np.array([0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)])
                dLxv = np.array([xi - 0.5, -2.0 * xi, xi + 0.5])
                Lyv = np.array([0.5 * eta * (eta - 1.0), 1.0 - eta * eta, 0.5 * eta * (eta + 1.0)])
                dLyv = np.array([eta - 0.5, -2.0 * eta, eta + 0.5])
                wgt = gw[bx] * gw[by]
                for a in range(3):
                    for b in range(3):
                        k = a * 3 + b
                        Nv = Lxv[a] * Lyv[b]
                        Nmat[g, k] = Nv
                        dNdx = (dLxv[a] / (el_dx * 0.5)) * Lyv[b]
                        dNdy = Lxv[a] * (dLyv[b] / (el_dy * 0.5))
                        B[:, g, 0, 2 * k] = dNdx
                        B[:, g, 1, 2 * k + 1] = dNdy
                        B[:, g, 2, 2 * k] = dNdy
                        B[:, g, 2, 2 * k + 1] = dNdx
                w[:, g] = (el_dx * el_dy / 4.0) * wgt
                g += 1
        self.B = B
        self.w = w
        self.Nmat = Nmat
        # body force consistent nodal loads
        self.fbody = np.zeros(self.ndof)
        by = -gamma
        for k in range(9):
            # integral N_k * by dA summed over gp
            fe_y = np.einsum('g,eg,eg->e', Nmat[:, k], np.ones((ne, ngp)) * by, w)
            np.add.at(self.fbody, 2 * self.elems[:, k] + 1, fe_y)

    def get_fixed_dofs(self, gravity=False):
        fixed = set()
        nxn, nyn = self.nxn, self.nyn
        # bottom j=0
        for i in range(nxn):
            n = i
            fixed.add(2 * n); fixed.add(2 * n + 1)
        # left i=0 ux
        for j in range(nyn):
            n = j * nxn
            fixed.add(2 * n)
        # right i=nxn-1 ux
        for j in range(nyn):
            n = j * nxn + (nxn - 1)
            fixed.add(2 * n)
        return np.array(sorted(fixed), dtype=np.int64)

    def top_footing_nodes(self):
        nxn, nyn = self.nxn, self.nyn
        j = nyn - 1
        ids = []
        for i in range(nxn):
            if self.xq[i] <= halfB + 1e-9:
                ids.append(j * nxn + i)
        return np.array(ids, dtype=np.int64)
