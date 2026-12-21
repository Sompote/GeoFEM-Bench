import numpy as np, fe_mc, time, json
from fe_q9 import Q9Model
from fe_mc import make_grid
from run_footing import adaptive_loading

fe_mc.gamma = 18.0
fe_mc.sinp = np.sin(np.deg2rad(35.0))
fe_mc.cosp = np.cos(np.deg2rad(35.0))
nx, ny, grade = 18, 24, 1.5
x, y = make_grid(grade=grade, nx_fine=nx, ny_fine=ny, xmax=8.0, depth=8.0,
                 fine_x=1.0, fine_y=2.0)
m = Q9Model(x, y, c_val=0.0)
m.solve_gravity()
t0 = time.time()
targets = [0.005]*25 + [0.01]*25 + [0.02]*20
recs, sig, u = adaptive_loading(m, targets, tol=1e-3, maxit=100, max_cut=6,
                                max_disp=0.6, verbose=False)
print('done time', time.time()-t0, 'nrec', len(recs), 'lastq', recs[-1]['q'])
json.dump(recs, open('q9_nx18_c0_long.json', 'w'))
np.savez('q9_nx18_c0_long_state.npz', sig=sig, u=u)
for r in recs[::max(1,len(recs)//15)]:
    print(round(r['disp'],3), round(r['q'],2), r['converged'], r['it'])
