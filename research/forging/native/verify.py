from native import *
# Check virtual Rz compilation by pushing phases through equatorial pulses
# and omitting the final diagonal frame just before computational readout.
def pulses(ops):
 frame=np.zeros(6)
 for op,i,t in native(ops):
  if op=='rz':frame[i]+=t
  elif op=='gpi2':yield (op,i,(t-frame[i]/(2*np.pi))%1)
  else:yield (op,i,t,.25)
def simulate(ops):
 x=np.eye(1,64)[0].astype(complex)
 for op,i,t,*rest in pulses(ops):
  s=1-2*((z>>i)&1)
  if op=='zz':x*=np.exp(-1j*np.pi*rest[0]*s*(1-2*((z>>t)&1)))
  else:x=(x-1j*np.exp(-2j*np.pi*t*s)*x[z^(1<<i)])/np.sqrt(2)
 return abs(x)**2
check=np.load('ideal.npz')
errors=[]
for i,s in enumerate(allowed):
 x=np.zeros(64);x[code[s]]=Q[i,s]
 g=prep(x)
 errors.append(max(abs(simulate(g)-check['pop'][i])))
 for delta in range(1,64):
  errors.append(max(abs(simulate(g+mixer(delta))-check['mix'][i,delta])))
print('Frames',len(errors),max(errors))
assert max(errors)<1e-10
