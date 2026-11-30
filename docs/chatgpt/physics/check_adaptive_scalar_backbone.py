"""Adaptive common scalar state for the connected cycle-backbone trial (Candidate A).

ASSUMED: Candidate A, U=mu=K=tau=1, t_N=1/sqrt(N-1), W>=0 (W=1 for finite-N numbers),
N=12F. Trial graph states are independent edge products; the scalar state is ONE common
state (graph-independent), so the full state is |graph> (x) |chi>, no graph-scalar entanglement.
DERIVED (checked here): <H_phi(G)> averaged over the graph product state equals the scalar
Hamiltonian with MEAN stiffness S_bar = I + E[L_G]; its exact optimum over all scalar states
is the Gaussian ground state, energy Tr sqrt(S_bar)/2.
Three states, same Hamiltonian, same parameters, same N, same scalar optimization:
  B  : cycle backbone on, all N-7 nonedges/vertex dressed with p=alpha/(N-7)
  Fp : K66 fragments on, all N-7 nonedges/vertex dressed (same D as B)   [exact control]
  F  : repo fragment product trial, internal nonedges off, N-12 external edges dressed
plus the original frozen-scalar product benchmark and the frozen backbone (repo values).
Only numpy + stdlib. Local CPU, seconds.
"""
from fractions import Fraction as R
from math import sqrt, pi, sin
import numpy as np

W = 1.0

# ---------------------------------------------------------------- graphs
def backbone(F):
    n = 12 * F; A = np.zeros((n, n), dtype=np.int64)
    for a in range(F):
        for i in range(6):
            for j in range(6):
                if i == j == 0: continue
                u = 12*a+i; v = 12*a+6+j; A[u, v] = A[v, u] = 1
        u = 12*a; v = 12*((a+1) % F)+6; A[u, v] = A[v, u] = 1
    return A

def fragments(F):
    n = 12 * F; A = np.zeros((n, n), dtype=np.int64)
    for a in range(F):
        for i in range(6):
            for j in range(6):
                u = 12*a+i; v = 12*a+6+j; A[u, v] = A[v, u] = 1
    return A

def lap(A): return np.diag(A.sum(1)) - A

def bloch_adj(F):
    out = []
    for j in range(F):
        k = 2*pi*j/F; t = sqrt(324-100*sin(k/2)**2)
        sp = sqrt(18+t); sm = sqrt(max(0., 18-t))
        out += [0.]*8 + [sp, -sp, sm, -sm]
    return np.array(out)

def components(A):
    n = len(A); seen = [-1]*n; sizes = []
    for s in range(n):
        if seen[s] >= 0: continue
        stack = [s]; seen[s] = len(sizes); c = 0
        while stack:
            i = stack.pop(); c += 1
            for j in np.flatnonzero(A[i]):
                if seen[j] < 0: seen[j] = len(sizes); stack.append(j)
        sizes.append(c)
    return sizes

# ---------------------------------------------------------------- 1. mean stiffness
for F in (2, 3, 4):
    n = 12*F; alpha = 0.37
    # backbone, all nonedges dressed
    A = backbone(F); D = n-7; p = alpha/D
    nonedge = np.ones((n, n)) - np.eye(n) - A
    Sdirect = np.eye(n) + lap(A) + p*lap(nonedge)        # E[n_ij]=1 on B, p elsewhere
    Shand = np.eye(n) + (1-p)*lap(A) + p*(n*np.eye(n) - np.ones((n, n)))
    assert np.allclose(Sdirect, Shand)
    ev = np.sort(np.linalg.eigvalsh(Sdirect))
    x = np.sort(bloch_adj(F)); x = np.delete(x, np.argmin(abs(x-6)))   # drop uniform mode
    pred = np.sort(np.r_[1.0, 1+p*n+(1-p)*(6-x)])
    assert np.allclose(ev, pred)
    assert components(A) == [n]
    # fragment Fp (all nonedges dressed, D=n-7)
    Af = fragments(F)
    Sfp = np.eye(n) + lap(Af) + p*lap(np.ones((n, n))-np.eye(n)-Af)
    predfp = np.sort(np.r_[1.0, [1+p*n]*(F-1), [1+p*n+(1-p)*6]*(10*F), [1+p*n+(1-p)*12]*F])
    assert np.allclose(np.sort(np.linalg.eigvalsh(Sfp)), predfp)
    # repo fragment F (internal nonedges OFF, D=n-12)
    Dq = n-12; q = alpha/Dq
    Jb = np.kron(np.eye(F), np.ones((12, 12)))
    ext = np.ones((n, n)) - Jb
    Sf = np.eye(n) + lap(Af) + q*lap(ext)
    predf = np.sort(np.r_[1.0, [1+q*n]*(F-1), [7+q*Dq]*(10*F), [13+q*Dq]*F])
    assert np.allclose(np.sort(np.linalg.eigvalsh(Sf)), predf)
print('1. S_bar = I+(1-p)L_B+p(NI-J) verified; full spectra = Bloch/closed forms (F=2,3,4)')

# ---------------------------------------------------------------- 2. scalar optimum
# For product state |g>(x)|chi>: <H> = <g|H_graph|g> + <chi| (1/2)sum p^2 + (1/2) q^T S_bar q |chi>
# since H_phi(G) is linear in the occupation numbers n_ij and diagonal in the graph basis.
# Min over chi = ground energy of quadratic H = Tr sqrt(S_bar)/2 (normal modes).
# Check: any other Gaussian with covariance <qq>=G/2 has energy (Tr G^-1 + Tr S G)/4 >= Tr sqrt(S)/2.
rng = np.random.default_rng(1)
A = backbone(2); n = 24; p = 0.2/(n-7)
S = np.eye(n)+(1-p)*lap(A)+p*(n*np.eye(n)-np.ones((n, n)))
w, V = np.linalg.eigh(S); E0 = 0.5*np.sqrt(w).sum()
Om = (V*np.sqrt(w))@V.T
assert abs((np.trace(Om)+np.trace(S@np.linalg.inv(Om)))/4 - E0) < 1e-12
for _ in range(20):
    X = rng.normal(size=(n, n)); G = np.linalg.inv(Om) + 0.05*X@X.T
    assert (np.trace(np.linalg.inv(G))+np.trace(S@G))/4 > E0
# frozen backbone vacuum is one such Gaussian -> adaptive <= frozen at every alpha
wB, VB = np.linalg.eigh(np.eye(n)+lap(A)); OmB = (VB*np.sqrt(wB))@VB.T
assert (np.trace(OmB)+np.trace(S@np.linalg.inv(OmB)))/4 >= E0
print('2. adaptive scalar energy Tr sqrt(S_bar)/2 is the exact product-family optimum; <= frozen vacuum')

# ---------------------------------------------------------------- 3. degree / flip / triangle
def deg_exact(D, p):            # E[(Bin(D,p))^2] exactly
    from math import comb
    return sum(comb(D, k)*p**k*(1-p)**(D-k)*k*k for k in range(D+1))
for D in (5, 17, 41):
    p = R(3, 97); a = D*p
    assert deg_exact(D, p) == a*(1-p)+a*a
F = 2; n = 24; p = R(1, 50)
for A, D in ((backbone(F), n-7), (fragments(F), n-7)):
    tri = R(0)
    for i in range(n):
        for j in range(i+1, n):
            for k in range(j+1, n):
                tri += (1 if A[i, j] else p)*(1 if A[i, k] else p)*(1 if A[j, k] else p)
    assert tri == n*(15*p+3*(n-12)*p*p+(R((n-1)*(n-2), 6)-15-3*(n-12))*p**3)
# repo fragment trial: internal nonedges off
A = fragments(F); tri = R(0); blk = lambda i: i//12
for i in range(n):
    for j in range(i+1, n):
        for k in range(j+1, n):
            def occ(u, v): return R(1) if A[u, v] else (p if blk(u) != blk(v) else R(0))
            tri += occ(i, j)*occ(i, k)*occ(j, k)
Dq = n-12; assert tri == n*(3*Dq*p*p+R(Dq*(n-24), 6)*p**3)
print('3. degree E[(d-6)^2]=alpha(1-p)+alpha^2, triangle expectations (B, Fp, F) verified exactly')
# flip: (#dressed edges) * 2 sqrt(p(1-p)) * t_N / N = sqrt(D/(N-1)) sqrt(alpha(1-p)) (algebraic identity)

# ---------------------------------------------------------------- 4. finite-N energies
def e_backbone_adapt(F, alpha, W=W):
    n = 12*F; D = n-7; p = alpha/D
    x = bloch_adj(F); x = np.delete(x, np.argmin(abs(x-6)))
    scal = (1+np.sqrt(1+p*n+(1-p)*(6-x)).sum())/(2*n)
    tri = 15*p+3*(n-12)*p*p+((n-1)*(n-2)/6-15-3*(n-12))*p**3
    return scal+alpha*(1-p)+alpha**2+W*tri-sqrt(D/(n-1))*sqrt(alpha*(1-p))

def e_fragp_adapt(F, alpha, W=W):
    n = 12*F; D = n-7; p = alpha/D; c = 1+p*n
    scal = (1+(F-1)*sqrt(c)+F*(10*sqrt(c+6*(1-p))+sqrt(c+12*(1-p))))/(2*n)
    tri = 15*p+3*(n-12)*p*p+((n-1)*(n-2)/6-15-3*(n-12))*p**3
    return scal+alpha*(1-p)+alpha**2+W*tri-sqrt(D/(n-1))*sqrt(alpha*(1-p))

def e_frag_adapt(F, alpha, W=W):
    n = 12*F; D = n-12; p = alpha/D
    scal = (1+(F-1)*sqrt(1+p*n)+F*(10*sqrt(7+alpha)+sqrt(13+alpha)))/(2*n)
    tri = 3*D*p*p+D*(n-24)*p**3/6
    return scal+alpha*(1-p)+alpha**2+W*tri-sqrt(D/(n-1))*sqrt(alpha*(1-p))

ef = (1+10*sqrt(7)+sqrt(13))/24; sf = (1+10/sqrt(7)+1/sqrt(13))/12
def e_frag_frozen(F, alpha, W=W):      # repo eq. (2) of normalized-flips verdict
    n = 12*F; D = n-12; p = alpha/D
    return ef+alpha*(1-p)+alpha**2+sf*alpha/4+W*(3*D*p*p+D*(n-24)*p**3/6)-sqrt(D/(n-1))*sqrt(alpha*(1-p))

# cross-check finite-N closed forms against full diagonalisation at F=2,3
for F in (2, 3):
    n = 12*F; a = 0.21
    for Agen, f, D in ((backbone, e_backbone_adapt, n-7), (fragments, e_fragp_adapt, n-7)):
        A = Agen(F); p = a/D
        S = np.eye(n)+lap(A)+p*lap(np.ones((n, n))-np.eye(n)-A)
        tri = 15*p+3*(n-12)*p*p+((n-1)*(n-2)/6-15-3*(n-12))*p**3
        e = 0.5*np.sqrt(np.linalg.eigvalsh(S)).sum()/n+a*(1-p)+a*a+W*tri-sqrt(D/(n-1))*sqrt(a*(1-p))
        assert abs(e-f(F, a)) < 1e-12
print('4. finite-N closed-form energies agree with full diagonalisation (F=2,3)')

def argmin(f, lo=1e-9, hi=1.0, it=200):     # golden section; f strictly convex (see doc)
    g = (sqrt(5)-1)/2
    a, b = lo, hi; c = b-g*(b-a); d = a+g*(b-a); fc, fd = f(c), f(d)
    for _ in range(it):
        if fc < fd: b, d, fd = d, c, fc; c = b-g*(b-a); fc = f(c)
        else: a, c, fc = c, d, fd; d = a+g*(b-a); fd = f(d)
    x = (a+b)/2; return x, f(x)

print('\n   finite-N optimised energies per site (W=1):')
print('   F      e_B(adapt)          e_Fp(adapt)         e_F(adapt)          e_F(frozen)         B-Fp           B-F')
for F in (2, 8, 64, 1024):
    rB = argmin(lambda a: e_backbone_adapt(F, a)); rP = argmin(lambda a: e_fragp_adapt(F, a))
    rF = argmin(lambda a: e_frag_adapt(F, a)); r0 = argmin(lambda a: e_frag_frozen(F, a))
    print(f'   {F:<6d} {rB[1]:.15f} {rP[1]:.15f} {rF[1]:.15f} {r0[1]:.15f} {rB[1]-rP[1]:.3e} {rB[1]-rF[1]:.3e}')
    assert rB[1] > rP[1] and rB[1] > rF[1]

# ---------------------------------------------------------------- 5. large-F limit
# B: (1/2)<sqrt(7+alpha-x)>_Bloch ; pair +-sigma so the k-integrand is analytic & periodic
def bloch_mean(g, M):
    from math import fsum
    terms = []
    for j in range(M):
        k = 2*pi*(j+0.5)/M; t = sqrt(324-100*sin(k/2)**2)
        for s2 in (18+t, 100*sin(k/2)**2/(18+t)):   # 18-t without cancellation
            s = sqrt(s2); terms += [g(s), g(-s)]
        terms.append(8*g(0.))
    return fsum(terms)/(12*M)
def EB(a, M=4096): return 0.5*bloch_mean(lambda x: sqrt(7+a-x), M)+a+a*a-sqrt(a)
def EF(a): return (sqrt(1+a)+10*sqrt(7+a)+sqrt(13+a))/24+a+a*a-sqrt(a)
def E0(a): return ef+a*(1+sf/4)+a*a-sqrt(a)
def EBfroz(a, M=4096):
    return 0.5*bloch_mean(lambda x: sqrt(7-x)+a/(2*sqrt(7-x)), M)+a+a*a-sqrt(a)
# quadrature error control: analytic periodic integrand -> compare M and 2M
for a in (0.0, 0.13, 1.0):     # converged to roundoff already by M=32
    assert abs(EB(a, 32)-EB(a, 4096)) < 1e-14 and abs(EB(a, 2048)-EB(a, 4096)) < 1e-14
def root(dE, lo=1e-12, hi=1.0):   # strictly convex functionals: unique zero of dE/dalpha
    for _ in range(200):
        m = (lo+hi)/2
        if dE(m) < 0: lo = m
        else: hi = m
    return (lo+hi)/2
kin = lambda a: 1+2*a-0.5/sqrt(a)
aB = root(lambda a: 0.25*bloch_mean(lambda x: (7+a-x)**-0.5, 256)+kin(a))
aF = root(lambda a: ((1+a)**-0.5+10*(7+a)**-0.5+(13+a)**-0.5)/48+kin(a))
a0 = root(lambda a: sf/4+kin(a))
aBf = root(lambda a: 0.25*bloch_mean(lambda x: (7-x)**-0.5, 256)+kin(a))
eB, eF_, e0, eBf = EB(aB), EF(aF), E0(a0), EBfroz(aBf)
for f, a in ((EB, aB), (EF, aF), (E0, a0)):
    assert abs(argmin(f)[1]-f(a)) < 1e-14     # golden-section agrees on the minimum value
y = sqrt(a0); assert abs(4*y**3+2*(1+sf/4)*y-1) < 1e-14   # repo cubic for the benchmark
print('\n5. large-F limit (triangles vanish; W-independent):')
print(f'   original product benchmark (frozen frag scalar): alpha*={a0:.15f}  e={e0:.15f}')
print(f'   frozen backbone (repo check):                    alpha*={aBf:.15f}  e={eBf:.15f}')
print(f'   fragment trial, adaptive scalar:                 alpha*={aF:.15f}  e={eF_:.15f}')
print(f'   cycle backbone, adaptive scalar:                 alpha*={aB:.15f}  e={eB:.15f}')
print(f'   backbone_adapt - fragment_adapt = {eB-eF_:.15f}')
print(f'   backbone_adapt - original benchmark = {eB-e0:.15f}')
print(f'   fragment_adapt - original benchmark = {eF_-e0:.15f}')
print(f'   scalar-adaptation gain: backbone {eBf-eB:.3e}, fragment {e0-eF_:.3e}')
assert abs(e0-1.094303780941144) < 1e-12 and abs(eBf-1.095106733340645) < 1e-12
print(f'   C_12 limit for fragment trial exp(-12 alpha_F*) = {np.exp(-12*aF):.12f}; backbone C_M=0, Pr(connected)=1')
print(f'   mean degree: backbone 6+{aB:.6f}, fragment 6+{aF:.6f}')

# ---------------------------------------------------------------- 6. rigorous gap
# Delta(alpha) = (1/2N)[Tr h(A_B)-Tr h(A_f)] >= (125/384)(13+alpha)^(-7/2)   (large F)
for a in (0.0, 0.05, aB, 0.5, 1.0, 3.0):
    lhs = 0.5*bloch_mean(lambda x: sqrt(7+a-x), 4096)-(sqrt(1+a)+10*sqrt(7+a)+sqrt(13+a))/24
    assert lhs >= 125/384*(13+a)**-3.5 > 0
# finite-N exact version (B vs Fp, same D): >= (125/384)(1-p)^4(13+p(N-12))^(-7/2)
for F in (2, 3, 8, 64):
    n = 12*F
    for a in (0.01, 0.13, 1.0, 5.0):
        p = a/(n-7); d = e_backbone_adapt(F, a)-e_fragp_adapt(F, a)
        assert d >= 125/384*(1-p)**4*(13+p*(n-12))**-3.5 > 0
# alpha >= 1 : E_F increasing there, E_F(1)-E_F* large; alpha<=1 : Delta >= (125/384)14^-3.5
gamma = R(125, 384*10290)      # 14^3.5 < 2744*3.75 = 10290
assert R(14)**7 < R(10290)**2
assert EF(1.0)-eF_ > float(gamma)
print(f'\n6. rigorous large-F gap: min_alpha E_B_adapt - min_alpha E_F_adapt >= {gamma} = {float(gamma):.6e} > 0')
print('   (any connected triangle-free 6-regular backbone: Delta(alpha) >= (25/128)(13+alpha)^(-7/2))')
print('ALL CHECKS PASSED')
