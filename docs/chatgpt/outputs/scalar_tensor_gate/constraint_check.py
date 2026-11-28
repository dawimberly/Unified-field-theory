import numpy as np
from scipy.linalg import null_space
basis=[]
for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
 h=np.zeros((3,3));h[i,j]=h[j,i]=1 if i==j else 1/np.sqrt(2);basis.append(h)
pack=lambda h:np.array([np.sum(h*x) for x in basis]);tr=pack(np.eye(3))
rng=np.random.default_rng(271127)
for j in range(10):
 k=rng.normal(size=3);k2=k@k
 G=np.column_stack([h@k for h in basis]);C=pack(np.outer(k,k)-k2*np.eye(3))
 # First-class C,G brackets vanish.
 assert np.max(abs(C@G.T))<1e-13
 M=np.eye(6)-.5*np.outer(tr,tr)
 # {C,Hkin}=k dot G, without extra secondary trace constraint.
 assert np.max(abs(C@M-k@G))<1e-13
 QT=null_space(np.vstack([G,tr]))
 assert QT.shape==(6,2)
 assert np.max(abs(QT.T@M@QT-np.eye(2)))<1e-13
 def O(h):
  v=h@k;return k2*h-np.outer(k,v)-np.outer(v,k)+np.outer(k,k)*np.trace(h)+np.eye(3)*(k@h@k-k2*np.trace(h))
 Op=np.column_stack([pack(O(h)) for h in basis])
 assert np.max(abs(G@Op))<1e-12
 assert np.max(abs(QT.T@Op@QT-k2*np.eye(2)))<1e-12
 # Positive E:E kinetic without the trace subtraction fails scalar-constraint preservation.
 E=np.eye(3)-np.outer(k,k)/k2
 assert np.linalg.norm(E@k)<1e-13
 assert abs(C@pack(E)+2*k2)<1e-12
print('PASS: 10 momenta, first-class linear constraint brackets, unique lambda=1/2 preservation, and 2 positive linear-wave modes.')
