import numpy as np
from scipy.integrate import quad
# Candidate A: degree-six triangle-free graph selection.
rows=[]
for L in [6,8,10,12,16,20]:
 N=L**3; k=np.arange(1,N)
 # Ring links at offsets +/-1,+/-3,+/-5: connected, bipartite, degree six.
 vals=sum(4*np.sin(np.pi*r*k/N)**2 for r in [1,3,5])
 gap1=float(vals.min());gap3=4*np.sin(np.pi/L)**2
 rows.append((N,gap1,gap3))
 # Triangles cannot occur because every edge flips vertex parity.
 assert N%2==0 and len({1,3,5,N-1,N-3,N-5})==6
N=np.array([r[0] for r in rows]);a=np.array([r[1] for r in rows]);b=np.array([r[2] for r in rows])
slope1=np.polyfit(np.log(N),np.log(a),1)[0];slope3=np.polyfit(np.log(N),np.log(b),1)[0]
assert abs(slope1+2)<.01 and abs(slope3+2/3)<.04
print('Graph gap rows (N, ring gap, cubic-torus gap):',rows)
print('Gap exponents:',slope1,slope3)
# Candidate B: reversible diffusion vs real-time quantum oscillator.
# Units m=hbar=omega=1, nu=1/2, stationary variance=1/2.
var=quad(lambda q:q*q*np.exp(-q*q)/np.sqrt(np.pi),-np.inf,np.inf)[0]
assert abs(var-.5)<1e-12
for t in [0,np.pi/2,np.pi,2*np.pi]:
 stochastic=.5*np.exp(-t);quantum=.5*np.exp(-1j*t)
 print('Oscillator (t, Markov correlation, quantum Wightman):',t,stochastic,quantum)
assert .5*np.exp(-np.pi)>0 and .5*np.cos(np.pi)<0
# Nelson symmetric acceleration for same OU trajectories and V=q²/2.
# b=-q,b*=+q. D_-b=-q, D_+b*=-q; mean acceleration=-q.
q=np.array([-.7,0.,.3,1.]);bforward=-q;bback=q
acc=.5*(-bback+bforward)
assert np.allclose(acc,-q)
# Dirichlet identity for reversible finite Markov example (ring random walk).
n=8;Q=np.zeros((n,n))
for i in range(n):Q[i,(i-1)%n]=Q[i,(i+1)%n]=1;Q[i,i]=-2
f=np.arange(n,dtype=float)**2
lhs=f@Q@f/n
rhs=-sum(Q[i,j]*(f[j]-f[i])**2 for i in range(n) for j in range(n) if i!=j)/(2*n)
assert np.isclose(lhs,rhs) and max(np.linalg.eigvalsh(Q))<1e-12
print('PASS graph counterexamples, oscillator variance, Nelson acceleration and Markov Dirichlet identity.')
