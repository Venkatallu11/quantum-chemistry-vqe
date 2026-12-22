from circuit import *
def twirl(rho,t):
 rho=rho*((z[:,None]^z)&t==0)
 return (rho+rho[np.ix_(z^t,z^t)])/2
p2,p1,r,prep,phase,drift=.04,.005,.04,.35,.08,.1
_,out=run(p2,p1,r,prep,phase,drift)
errors=[]
for i in range(10):
 k=np.argmax(abs(Q[i]))
 for length in [2,4,6,8]:
  js=np.where((pc[b^b[k]]==length)&allowed[i])[0]
  j=js[np.argmax(abs(Q[i,js]))]
  pivot,ts=compile_pair(b[k],b[j])
  rho=np.outer(diag[i],diag[i])*(1-2*phase)**pc[z[:,None]^z]
  rho=rho*(1-prep)+prep*np.eye(size)/size
  plus=int(b[k])
  for t in ts:
   perm=z^np.where(z&pivot,t,0)
   plus=perm[plus]
   rho=rho[np.ix_(perm,perm)]
   rot=np.exp(1j*drift*((z&pivot)>0))
   rho=rho*rot[:,None]*rot.conj()
   rho=(1-p2)*rho+p2*twirl(twirl(rho,t),pivot)
  h=(np.diag(np.where(z&pivot,-1.,1.))+np.eye(size)[z^pivot])/np.sqrt(2)
  rho=h@rho@h.T
  rho=(1-p1)*rho+p1*twirl(rho,pivot)
  P=read(rho.diagonal().real[None,:],r)[0]
  errors.append(max(abs(P[[plus&~pivot,plus|pivot]]-out[i,k,j])))
print(len(errors),max(errors))
assert max(errors)<1e-12
