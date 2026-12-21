from solver3d import *
import pickle, numpy as np, time
prob=load_problem(); m=Model3D(prob, level='coarse')
with open('run3d_coarse_mc.pkl','rb') as f: st=pickle.load(f)
m.sig_soil=st['sig_soil'].copy(); m.pc_soil=st['pc_soil'].copy(); m.sig_fill=st['sig_fill'].copy()
m.p_committed=st['p'].copy(); m.u_committed=st['u'].copy()
m.center_node=int(np.argmin(m.nodes[:,0]**2+m.nodes[:,1]**2+m.nodes[:,2]**2)); cn=m.center_node
active_fill=[]
for idx in range(1,11):
    active_fill += list(np.where((m.kind=='fill')&(m.lift==idx))[0])
t0=time.time()
print('restored H5 plastic set',-m.u_committed[3*cn+2], flush=True)
# consolidate lift10 with 4 time substeps
for jt in range(4):
    ok,x,info,rn=m.solve_stage(active_fill,8.75/4,False,max_iter=40,verbose=False)
    if not ok: print('FAIL consol lift10',jt,rn,flush=True); break
    m.commit(info,x)
print('after consol H5',-m.u_committed[3*cn+2],'t',time.time()-t0,flush=True)
for idx in range(11,15):
    le=list(np.where((m.kind=='fill')&(m.lift==idx))[0]); active_fill += le
    f=0.0; df=0.25
    while f < 1.0-1e-9:
        fnew=min(1.0,f+df)
        ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=40,verbose=False,
                                   new_fill_elems=le,new_fill_factor=fnew)
        if ok:
            m.commit(info,x); f=fnew
            print(f'lift{idx} H={5+(idx-11)*0.5+0.5*f:.3f} f={f:.3f} set={-m.u_committed[3*cn+2]:.4f} rn={rn:.1e} t={time.time()-t0:.0f}',flush=True)
            df=min(0.25,df*1.5)
        else:
            print(f'FAIL attempt lift{idx} f={fnew:.3f} rn={rn:.2e}',flush=True)
            df*=0.5
            if df<0.02:
                print('GAVE UP H',5+(idx-11)*0.5+0.5*f,flush=True)
                with open('run3d_coarse_mc_cont.pkl','wb') as fh:
                    pickle.dump(dict(u=m.u_committed,p=m.p_committed,sig_soil=m.sig_soil,pc_soil=m.pc_soil,sig_fill=m.sig_fill,active=active_fill),fh)
                raise SystemExit
    for jt in range(4):
        ok,x,info,rn=m.solve_stage(active_fill,8.75/4,False,max_iter=40,verbose=False)
        if not ok:
            print('FAIL consolidation lift',idx,jt,rn,flush=True)
            with open('run3d_coarse_mc_cont.pkl','wb') as fh:
                pickle.dump(dict(u=m.u_committed,p=m.p_committed,sig_soil=m.sig_soil,pc_soil=m.pc_soil,sig_fill=m.sig_fill,active=active_fill),fh)
            raise SystemExit
        m.commit(info,x)
    print(f'after consol lift{idx} H={5+(idx-11)*0.5+0.5:.2f} set={-m.u_committed[3*cn+2]:.4f} t={time.time()-t0:.0f}',flush=True)
with open('run3d_coarse_mc_cont.pkl','wb') as fh:
    pickle.dump(dict(u=m.u_committed,p=m.p_committed,sig_soil=m.sig_soil,pc_soil=m.pc_soil,sig_fill=m.sig_fill,active=active_fill),fh)
print('done all')
