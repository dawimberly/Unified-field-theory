import numpy as np
N=256;mu=.1;nu=.5
k=2*np.pi*np.arange(N)/N
K=mu*mu+4*np.sin(k/2)**2
B=np.sqrt(K);coeff=np.fft.ifft(B).real
assert abs(coeff[2])>.01
# Lyapunov covariance: B C + C B = 2 nu I.
C=nu/B
assert np.max(abs(2*B*C-2*nu))<1e-14
# Reconstructed oscillator stiffness from stationary wavefunction.
assert np.max(abs(B*B-K))<1e-14
# In contrast nearest-neighbor drift B=K reconstructs stiffness K².
assert np.max(abs(K*K-K))>1
mom=np.array([.0001,.0002,.0004,.0008])
lap=4*np.sin(mom/2)**2
zlocal=np.polyfit(np.log(mom),np.log(lap),1)[0]
zsqrt=np.polyfit(np.log(mom),np.log(np.sqrt(lap)),1)[0]
assert abs(zlocal-2)<1e-6 and abs(zsqrt-1)<1e-6
# Squaring nonlocal sqrt kernel returns local nearest-neighbor stencil.
recon=np.fft.ifft(B*B).real
assert abs(recon[0]-(2+mu*mu))<1e-13
assert abs(recon[1]+1)<1e-13
assert np.max(abs(recon[2:N-1]))<1e-13
print('Square-root drift coefficients distances 0..8:',coeff[:9].tolist())
print('Small-momentum dynamical exponents, local drift and sqrt drift:',zlocal,zsqrt)
print('PASS: covariance, reconstructed local quantum stiffness, nonlocal hidden drift.')
