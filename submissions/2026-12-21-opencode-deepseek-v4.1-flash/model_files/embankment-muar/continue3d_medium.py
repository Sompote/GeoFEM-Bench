from solver3d import *
import pickle, numpy as np, time
prob=load_problem(); m=Model3D(prob, level='medium')
with open('run3d_medium_h4.pkl','rb') as f: st=pickle.load(f)
m.sig_soil=st['sig_soil'].copy(); m.pc_soil=st['pc_soil'].copy(); m.sig_fill=st['sig_fill'].copy()
m.p_committed=st['p'].copy(); m.u_committed=st['u'].copy()
m.center_node=int(np.argmin(m.nodes[:,0]**2+m.nodes[:,1]**2+m.nodes[:,2]**2)); cn=m.center_node
results=list(st['res']); failed=st['failed']
active_fill=[]
for idx in range(1,9):
    active_fill += list(np.where((m.kind=='fill')&(m.lift==idx))[0])
t0=time.time()
print('restored H4 set',-m.u_committed[3*cn+2], flush=True)
for idx in range(9,15):
    H=idx*0.5
    le=list(np.where((m.kind=='fill')&(m.lift==idx))[0])
    active_fill += le
    print(f'=== Lift {idx} plastic H={H:.1f} ===', flush=True)
    ok=True
    for j in range(1,3):
        frac=j/2
        ok,x,info,rn=m.solve_stage(active_fill,0.0,True,max_iter=20,verbose=False,
                                   new_fill_elems=le,new_fill_factor=frac)
        if not ok:
            print('FAIL plastic lift',idx,'frac',frac,'rn',rn, flush=True)
            failed=(idx,H-0.5+0.5*(j-1)/2,'plastic'); break
        m.commit(info,x)
    if not ok: break
    uz=m.u_committed[3*cn+2]
    results.append(dict(stage=f'plastic {idx}',H=H,settlement=-uz,pnorm=np.linalg.norm(m.p_committed),time=time.time()-t0))
    print(f'  plastic done set={-uz:.4f} t={time.time()-t0:.0f}', flush=True)
    print(f'=== Lift {idx} consolidation H={H:.1f} ===', flush=True)
    ok,x,info,rn=m.solve_stage(active_fill,8.75,False,max_iter=20,verbose=False)
    if not ok:
        print('FAIL consol lift',idx,'rn',rn, flush=True)
        failed=(idx,H,'consolidation'); break
    m.commit(info,x)
    uz=m.u_committed[3*cn+2]
    results.append(dict(stage=f'consol {idx}',H=H,settlement=-uz,pnorm=np.linalg.norm(m.p_committed),time=time.time()-t0))
    print(f'  consol done set={-uz:.4f} t={time.time()-t0:.0f}', flush=True)
print('DONE failed',failed)
with open('run3d_medium_full.pkl','wb') as f:
    pickle.dump(dict(res=results,failed=failed,u=m.u_committed,p=m.p_committed,
                     sig_soil=m.sig_soil,pc_soil=m.pc_soil,sig_fill=m.sig_fill),f)
