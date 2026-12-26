from circuit import *
conditions={'read':(0,0,.02,0,0,0),'gate':(.015,.001,.02,0,0,0),'moderate':(.015,.001,.02,.1,.02,.03),'stress':(.04,.005,.04,.35,.08,.1)}
name=sys.argv[1]
pop,out=run(*conditions[name])
held='--held' in sys.argv
with open(('hold_' if held else '')+name+'_adaptive.csv','w') as f:
 w=csv.writer(f);w.writerow('trial budget shots settings cx_per_setting sign_accuracy weighted_sign_accuracy seed_error residual6 residual10'.split())
 for rep in (range(100,300) if held else range(100)):
  rng=np.random.default_rng([90,rep])
  X=np.sqrt(rng.multinomial(1100,pop)[:,b]*allowed/1100)
  i,j=np.where((X>0)&(np.arange(m)!=X.argmax(1)[:,None]))
  k=X.argmax(1)[i]
  probs=out[i,k,j]
  for budget in (([16] if name=='moderate' else [256]) if held else (16,64,256)):
   rng=np.random.default_rng([90,rep,budget])
   weight=np.abs(lam[i])*X[i,j]
   quota=weight*(budget-4)*len(i)/weight.sum()
   shots=4+np.floor(quota).astype(int)
   shots[np.argsort(np.floor(quota)-quota)[:budget*len(i)-shots.sum()]]+=1
   assert shots.sum()==budget*len(i)
   c=rng.multinomial(shots,np.column_stack([probs,1-probs.sum(1)]))
   sign=np.where(c[:,0]>=c[:,1],1,-1)
   ok=sign==np.sign(Q[i,j]*Q[i,k])
   Y=X.copy()
   Y[i,j]*=sign
   u,s,v=np.linalg.svd(Y,full_matrices=False)
   frame=u@v
   start=((frame.T*lam)@frame).reshape(1,-1)
   _,a=ritz(start/np.linalg.norm(start),10)
   w.writerow([rep,budget,22000+budget*len(i),len(i),(pc[b[j]^b[k]]-1).mean(),ok.mean(),np.average(ok,weights=(lam[i]*Q[i,j])**2),a[0],a[6],a[10]])
