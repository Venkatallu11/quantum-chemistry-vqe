from native import *
name=sys.argv[1]
data=np.load(name+'.npz')
pop,mix=data['pop'],data['mix']
diag=(F.diagonal()[:,None]+F.diagonal()+N+np.einsum('iaa,ibb->ab',D,D)).ravel()
def extend(B,A,depth,pre):
 for k in range(depth+1):
  e,U=np.linalg.eigh(B@A.T)
  if k==depth:return (e[0]-ref)*627.509,B,A
  r=U[:,0]@(A-e[0]*B)
  if pre:r/=np.maximum(diag-e[0],.2)
  for _ in range(2):r-=(B@r)@B
  r/=np.linalg.norm(r)
  B=np.vstack([B,r]);A=np.vstack([A,H(r)])
_,B,A=extend(hf,H(hf[0])[None],3,early)
def solve(x):
 for _ in range(2):x=x-(B@x)@B
 x/=np.linalg.norm(x)
 C=np.vstack([B,x]);G=np.vstack([A,H(x)])
 return [extend(C,G,6,p)[0] for p in (False,True)]
def build(X):
 Y=X/np.maximum(np.linalg.norm(X,axis=1,keepdims=True),1e-12)
 return ((Y.T*lam)@Y).ravel()
print('HF10pre',extend(B,A,6,True)[0],name,'HF11,HF11pre,seed',base[10],extend(B,A,7,True)[0],solve(build(Q)),flush=True)
def trial(rep):
 rng=np.random.default_rng([92 if early else 91,rep])
 X=np.sqrt(rng.multinomial(700,pop)[:,code]*allowed/700)
 k=X.argmax(1)
 valid=(X>0)&(np.arange(m)!=k[:,None])
 i,j=np.where(valid)
 weights=abs(lam[i])*X[i,j]
 take=np.argsort(-weights)[:120];i,j,weights=i[take],j[take],weights[take]
 quota=weights*(15999-4*len(i))/weights.sum()
 shots=4+np.floor(quota).astype(int)
 shots[np.argsort(np.floor(quota)-quota)[:15999-shots.sum()]]+=1
 assert shots.sum()==15999
 a=code[k[i]];delta=a^code[j]
 pos=a&~(delta&-delta)
 q=mix[i,delta]
 p=q[np.arange(len(i)),pos];t=q[np.arange(len(i)),pos|(delta&-delta)]
 draws=rng.multinomial(shots,np.column_stack([p,t,1-p-t]))
 Y=np.zeros_like(X)
 Y[np.arange(20),k]=X[np.arange(20),k]
 Y[i,j]=X[i,j]*np.where(draws[:,0]>=draws[:,1],1,-1)
 return Y,rng
def score(rep):
 Y,rng=trial(rep)
 x=build(Y)
 _,restart=ritz((x/np.linalg.norm(x))[None],6)
 return [rep,120,restart[-1],*solve(x),*solve(build(abs(Y))),*solve(build(Y*rng.choice([-1,1],Y.shape)))]
if __name__=='__main__':
 with open(name+'.csv','w') as f:
  w=csv.writer(f);w.writerow('trial extra restart recycle precondition positive positive_pre shuffled shuffled_pre'.split())
  for rep in range(1000,1000+int(sys.argv[2])):w.writerow(score(rep))
