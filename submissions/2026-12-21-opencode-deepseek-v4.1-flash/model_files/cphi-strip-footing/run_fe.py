import os, sys, time, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fe_mc as f

if __name__ == '__main__':
    scale = float(sys.argv[1]) if len(sys.argv) > 1 else 0.7
    outname = sys.argv[2] if len(sys.argv) > 2 else 'results.npz'
    dmax = float(sys.argv[3]) if len(sys.argv) > 3 else 0.20
    L = float(sys.argv[4]) if len(sys.argv) > 4 else 10.0
    H = float(sys.argv[5]) if len(sys.argv) > 5 else 8.0
    t0 = time.time()
    nodes, tris, xs, ys = f.build_mesh2(L=L, H=H, scale=scale)
    data = f.setup_problem(nodes, tris)
    print(f"mesh scale={scale}: {data['Nn']} nodes, {data['Ne']} elements, "
          f"{len(data['free'])} free dofs, foot nodes {len(data['foot'])}", flush=True)
    sigma = np.zeros((data['Ne'], 4))
    eps = np.zeros((data['Ne'], 3))
    u = np.zeros(data['ndof'])
    # initial state: surcharge q on surface outside footing, represented by a
    # uniform K0 stress field (equilibrium, inside yield); footing contact
    # pressure then starts at q (consistent with Prandtl-Reussner limit).
    sxx0 = -f.NU / (1.0 - f.NU) * f.Q_SUR
    sigma[:, 0] = sxx0
    sigma[:, 1] = -f.Q_SUR
    sigma[:, 2] = sxx0
    # verify initial residual
    sig, ep, pl, D3 = f.compute_stress_tangent(data, u, sigma, eps, need_tangent=True)
    fint0, _ = f.assemble(data, sig, None)
    R0 = fint0 - data['f_ext']
    P0 = -np.sum(R0[data['footing_uy_dofs']])
    print(f"Initial state: |Rfree|={np.linalg.norm(R0[data['free']]):.2e}, "
          f"P0={P0:.4f} kN/m, plastic={pl.sum()}", flush=True)
    u_prev, sig_prev, eps_prev = u.copy(), sigma.copy(), eps.copy()

    # displacement sequence (m), progressively coarser far into plateau
    ds = []
    d = 0.0
    while d < min(0.03, dmax):
        d = round(d + 0.002, 6); ds.append(d)
    while d < min(0.08, dmax):
        d = round(d + 0.005, 6); ds.append(d)
    while d < min(dmax, 0.100001):
        d = round(d + 0.01, 6); ds.append(d)
    while d < dmax - 1e-9:
        d = round(d + 0.02, 6); ds.append(d)

    rows = []
    tstage = time.time()
    for d in ds:
        u, sig, eps, pl, P, nit, ok = f.solve_step(
            data, u_prev, sig_prev, eps_prev, d, max_iter=25, verbose=False, tol=1e-5)
        rows.append((d, P, nit, int(ok), int(pl.sum())))
        print(f"d={d:.4f} P={P:.4f} kPa nit={nit:2d} ok={ok} pl={pl.sum()}"
              f" t={time.time()-t0:.1f}s", flush=True)
        np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), outname),
                 rows=np.array(rows), P0=P0, scale=scale, L=L, H=H)
        if ok:
            u_prev, sig_prev, eps_prev = u.copy(), sig.copy(), eps.copy()
        else:
            print("  step did not converge, stopping", flush=True)
            break
    print("done total time", time.time()-t0, flush=True)
