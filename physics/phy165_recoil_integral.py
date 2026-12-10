# PHY-165: elastic xenon recoil effect on the profile E near-cone integral (ChatGPT reply to PHY-164). PRELIMINARY.
# hbar = c = 1, lengths in 1/eV. mpmath high precision.
import mpmath as mp, json
mp.mp.dps = 40
m = mp.mpf
# constants (NIST CODATA / CIAAW, fetched in PHY-164 2026-12-09; CITED)
hbarc_eVm = m('1.054571817e-34')*m('299792458')/m('1.602176634e-19')   # eV m
u_eV = m('931.49410372e6'); ArXe = m('131.293')
M = ArXe*u_eV
k = m(30e3)
l_m = m(50e-6); l = l_m/hbarc_eVm
out = {'M_Xe_eV': mp.nstr(M, 10), 'k_eV': 30000, 'l_um': 50, 'k_over_M': mp.nstr(k/M, 6), 'l_k': mp.nstr(l*k, 6)}

def omega(q, mu):
    return k + mp.sqrt(M**2 + q*q + k*k - 2*q*k*mu) - M
def qstar(mu):
    return M*k/(M - k*(1-mu))

# integrate in z: dq/dz = 1/(2q - 2 omega domega/dq); q(z) via z = q^2 - omega^2
def q_of_z(z, mu, recoil=True):
    if not recoil:
        return mp.sqrt(z + k*k)
    # solve q^2 - omega(q)^2 = z, omega = k - M + S, S = sqrt(M^2 + q^2 + k^2 - 2qk mu)
    # analytic: let a = k - M. omega = a + S. q^2 - (a+S)^2 = z
    # S^2 = M^2 + q^2 + k^2 - 2 q k mu
    # expand: q^2 - a^2 - 2 a S - S^2 = z -> -a^2 - 2aS - M^2 - k^2 + 2qk mu = z
    # 2 a S = -a^2 - M^2 - k^2 + 2 q k mu - z
    # square both sides. Use numeric root with good bracket.
    qs = qstar(mu) if recoil else k
    f = lambda q: q*q - omega(q, mu)**2 - z
    lo = qs; hi = qs + mp.sqrt(z + 1) + 1
    while f(hi) < 0: hi = qs + 2*(hi-qs) + 1
    return mp.findroot(f, (lo, hi), solver='anderson')
def jac(q, mu, recoil=True):
    if not recoil:
        return 1/(2*q)
    S = mp.sqrt(M**2 + q*q + k*k - 2*q*k*mu)
    domdq = (q - k*mu)/S
    w = k - M + S
    return 1/(2*q - 2*w*domdq)

def integrand_z(z, mu, recoil):
    q = q_of_z(z, mu, recoil)
    return q**4*mp.exp(-l*l*z)*jac(q, mu, recoil)

def I_inner(mu, recoil):
    # exponential decay scale 1/l^2; integrate 0..60/l^2 in pieces
    L2 = 1/(l*l)
    pts = [0, L2, 5*L2, 20*L2, 60*L2]
    return mp.quad(lambda z: integrand_z(z, mu, recoil), pts)

def I_total(recoil):
    return mp.quad(lambda mu: (1-mu*mu)*I_inner(mu, recoil), [-1, -0.5, 0, 0.5, 1])

Ir = I_total(True); I0 = I_total(False)
frac = Ir/I0 - 1
out['I_recoil'] = mp.nstr(Ir, 15); out['I_recoilfree'] = mp.nstr(I0, 15)
out['fractional_change_W1'] = mp.nstr(frac, 6)
out['fractional_change_ppm'] = mp.nstr(frac*m(1e6), 6)
out['k_over_4M_ppm'] = mp.nstr(k/(4*M)*m(1e6), 6)

# check qstar formula: z at qstar = 0
chk = [mp.nstr(qstar(mu)**2 - omega(qstar(mu), mu)**2, 3) for mu in (-1, 0, 1)]
out['z_at_qstar(mu=-1,0,1)'] = chk

# 60/90 degree shell shift: fixed q = k (old shell) 
def z_fixed(mu):
    return k*k - omega(k, mu)**2
w = 1/l**2
for deg, mu in ((60, m('0.5')), (90, m(0))):
    out[f'shift_widths_old_shell_{deg}deg'] = mp.nstr(abs(z_fixed(mu))/w, 5)
# q* itself at mu: the boundary shift q*-k in widths of z: z ~ 2k(q-k)
for deg, mu in ((60, m('0.5')), (90, m(0))):
    out[f'boundary_shift_qstar_minus_k_over_k_{deg}deg'] = mp.nstr((qstar(mu)-k)/k, 5)
print(json.dumps(out, indent=1))
json.dump(out, open('/workspace/uft-work/runs/phy165/results.json', 'w'), indent=1)
