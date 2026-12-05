import sys; sys.path.insert(0,'/tmp/uft/docs/chatgpt/physics')
import numpy as np, string_net_photon_test as m
L=6; rng=np.random.default_rng(1); th=rng.uniform(-np.pi,np.pi,(4,L,L,L,L))
X=np.indices((L,)*4).sum(0)%2; masks=[X==0,X==1]
def S(th): return sum(np.cos(m.plaq(th,a,b)).sum() for a in range(4) for b in range(a+1,4))
for nor in (0,1,2,3):
    t=th.copy(); r=np.random.default_rng(5)
    # isolate OR: Metropolis with delta=0 -> proposals equal current
    for mu in range(4):
        for mk in masks:
            Z=m.staple(t,mu); phi=np.angle(Z); tt=t[mu]
            for _ in range(nor): tt[mk]=(-tt-2*phi)[mk]
            t[mu]=m.wrap(tt)
    d=np.abs(m.wrap(t-th)).max(); print('n_or',nor,'max|change|',round(d,3),'action change',S(t)-S(th))
