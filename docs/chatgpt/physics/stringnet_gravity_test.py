#!/usr/bin/env python3
"""Stage 4B (2026-12-04, PHY-71): "drop the fluid" -- the compact U(1) / string-net Coulomb vacuum alone.  Does it
contain gravity?
  rank2   : exact lattice linear spectra of Maxwell (control) and the four symmetric-tensor U(1) theories catalogued by
            Pretko 1606.08857 (vector, traceless-vector, traceless-scalar, scalar charge): count gapless modes, gauge
            zero modes, helicities (k || z), dispersion exponent.  N = 16 and 24 k-grids.
  biref   : real-time compact U(1) (classical, Wilson plaquette energy) with a uniform background B0 or an electric
            background E0 of EQUAL energy density: do both slow light equally (universal coupling to energy)?
  medium  : static self-energies of an electric charge and a magnetic monopole in an inhomogeneous medium
            (eps(x), kappa(x)), vs the local photon index n = sqrt(eps/kappa).  Which profiles act 'universally'?
  monoindex: the only self-sourced index change: kappa_eff = kappa <cos B> around a relaxed compact monopole.
Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED.  Checkpoints /tmp/em4.
"""
import numpy as np, json, os, argparse, itertools
OUT = os.environ.get("EM4_OUT", "/tmp/em4"); TP = 2 * np.pi
EPS = np.zeros((3, 3, 3))
for i, j, k in itertools.permutations(range(3)):
    EPS[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])


def save(name, obj):
    os.makedirs(OUT, exist_ok=True); p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f: json.dump(obj, f, default=float)
    os.replace(p + ".tmp", p)


# ------------------------------------------------------------------ rank-2 spectra
def sym_basis(traceless):
    B = []
    for i in range(3):
        for j in range(i, 3):
            M = np.zeros((3, 3)); M[i, j] = M[j, i] = 1.0; B.append(M / np.linalg.norm(M))
    if traceless:
        B = [M - np.trace(M) / 3 * np.eye(3) for M in B]
        # orthonormalize (Gram-Schmidt), keep 5
        out = []
        for M in B:
            for Q in out: M = M - np.sum(M * Q) * Q
            if np.linalg.norm(M) > 1e-9: out.append(M / np.linalg.norm(M))
        B = out
    return B


def theory(name, K):
    """returns (basis list of A-'matrices', function B(A)->vector, list of gauge A's)"""
    k2 = K @ K
    if name == "maxwell":
        basis = [np.eye(3)[i] for i in range(3)]
        Bf = lambda A: np.cross(K, A)
        gauge = [K.copy()]
    elif name in ("vector", "scalar"):
        basis = sym_basis(False)
    else:
        basis = sym_basis(True)
    if name == "scalar":            # D: dd_ij E_ij = rho; A -> A + K_i K_j lam; B_ij = eps_iab K_a A_bj (9 comps)
        Bf = lambda A: np.einsum("iab,a,bj->ij", EPS, K, A).ravel()
        gauge = [np.outer(K, K)]
    elif name == "tl_scalar":       # C: traceless; gauge (KK - d K^2/3) lam; B = sym(eps K A)
        def Bf(A):
            b = np.einsum("iab,a,bj->ij", EPS, K, A); return ((b + b.T) / 2).ravel()
        gauge = [np.outer(K, K) - np.eye(3) * k2 / 3]
    elif name == "vector":          # A: d_i E_ij = rho_j; A -> A + K_i l_j + K_j l_i; B = eps eps K K A (symmetric)
        Bf = lambda A: np.einsum("iab,jcd,a,c,bd->ij", EPS, EPS, K, K, A).ravel()
        gauge = [np.outer(K, l) + np.outer(l, K) for l in np.eye(3)]
    elif name == "tl_vector":       # B: traceless; gauge K_i l_j + K_j l_i - 2/3 d (K.l); B = symtraceless(eps K G)
        def Bf(A):
            G = np.einsum("iab,jcd,a,c,bd->ij", EPS, EPS, K, K, A)
            b = np.einsum("iab,a,bj->ij", EPS, K, G); b = (b + b.T) / 2
            return (b - np.trace(b) / 3 * np.eye(3)).ravel()
        gauge = [np.outer(K, l) + np.outer(l, K) - 2 / 3 * np.eye(3) * (K @ l) for l in np.eye(3)]
    return basis, Bf, gauge


def coords(A, basis):
    return np.array([np.sum(A * b) for b in basis])


def spectrum(name, kvec):
    K = 2 * np.sin(np.asarray(kvec, float) / 2)
    basis, Bf, gauge = theory(name, K)
    C = np.stack([Bf(b) for b in basis], 1)
    G = np.stack([coords(g, basis) for g in gauge], 1)
    null = float(np.abs(C @ G).max()) if np.abs(G).max() > 0 else 0.0
    M = C.T @ C
    w2, U = np.linalg.eigh(M)
    rankG = np.linalg.matrix_rank(G, tol=1e-10)
    return w2, U, rankG, null, basis


def rot_generator(basis):
    L = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0]], float)
    if basis[0].ndim == 1:
        return np.stack([coords(L @ b, basis) for b in basis], 1)
    return np.stack([coords(L @ b - b @ L, basis) for b in basis], 1)


def stage_rank2(N):
    res = {"N": N, "theories": {}}
    for name in ("maxwell", "scalar", "tl_scalar", "vector", "tl_vector"):
        out = {}
        # mode count on the whole BZ grid (generic k): physical gapless = dim - rank(gauge); extra zeros flagged
        counts = set(); extra0 = 0; maxnull = 0.0
        ks = TP * np.arange(N) / N
        for kx, ky, kz in itertools.product(ks[::3], ks[::2], ks[::3]):
            if kx == ky == kz == 0: continue
            w2, U, rG, null, basis = spectrum(name, (kx, ky, kz))
            nz = int(np.sum(w2 < 1e-10 * max(1, w2.max())))
            counts.add(len(w2) - rG); extra0 = max(extra0, nz - rG); maxnull = max(maxnull, null)
        out["dim"] = len(basis); out["n_physical"] = sorted(counts); out["max_extra_zero_modes"] = extra0; out["gauge_null_max"] = maxnull
        # dispersion along x and (1,1,1)
        for lab, d in (("x", np.array([1.0, 0, 0])), ("111", np.ones(3) / np.sqrt(3))):
            rows = []
            for m in (1, 2, 3):
                k = TP * m / N; w2, U, rG, null, basis = spectrum(name, k * d)
                rows.append([k, np.sqrt(np.clip(np.sort(w2)[rG:], 0, None)).tolist()])
            k1, w1 = rows[0][0], np.array(rows[0][1]); k2_, w2_ = rows[1][0], np.array(rows[1][1])
            expo = (np.log(w2_) - np.log(w1)) / (np.log(2 * np.sin(k2_ / 2)) - np.log(2 * np.sin(k1 / 2)))
            out["disp_" + lab] = {"rows": rows, "exponent": expo.tolist()}
        # helicities for k || z (smallest k)
        k = TP / N; w2, U, rG, null, basis = spectrum(name, (0, 0, k))
        Lg = rot_generator(basis); J2 = -(Lg @ Lg)
        phys = U[:, rG:]; w = np.sqrt(np.clip(w2[rG:], 0, None))
        # group degenerate physical modes and get h^2 eigenvalues of J2 within each group
        hel = []; i = 0
        while i < len(w):
            j = i
            while j + 1 < len(w) and abs(w[j + 1] - w[i]) < 1e-9 * max(1, w[i]): j += 1
            S = phys[:, i:j + 1]; h2 = np.linalg.eigvalsh(S.T @ J2 @ S)
            hel.append({"omega": float(w[i]), "h": [float(np.sqrt(max(x, 0))) for x in h2]}); i = j + 1
        out["helicity_kz"] = hel
        res["theories"][name] = out
    save(f"rank2_N{N}.json", res)


# ------------------------------------------------------------------ background-field test (real time, compact U(1))
def S(a, i, n=1): return np.roll(a, -n, axis=i)


def plaq(A, i, j): return A[i] + S(A[j], i) - S(A[i], j) - A[j]


def force(A, kap=1.0):
    F = [np.zeros_like(A[0]) for _ in range(3)]
    for i in range(3):
        for j in range(3):
            if i == j: continue
            sB = kap * np.sin(plaq(A, i, j)); F[i] -= sB - S(sB, j, -1)
    return F


def transverse_noise(N, rng, amp):
    k1 = TP * np.fft.fftfreq(N); K = np.meshgrid(k1, k1, k1, indexing="ij"); b = [1 - np.exp(-1j * k) for k in K]
    Ek = [np.fft.fftn(rng.standard_normal((N, N, N))) for _ in range(3)]
    dn = sum(np.abs(x) ** 2 for x in b); dn[0, 0, 0] = 1; div = sum(bi * e for bi, e in zip(b, Ek))
    Ek = [e - np.conj(bi) * div / dn for bi, e in zip(b, Ek)]
    E = [np.real(np.fft.ifftn(e)) for e in Ek]; sc = amp / np.sqrt(np.mean(sum(e ** 2 for e in E)))
    return [e * sc for e in E]


def stage_biref(N, mflux, T=300.0, dt=0.05, seed=2):
    B0 = TP * mflux / N ** 2
    x = np.arange(N)[:, None, None] * np.ones((N, N, N)); y = np.arange(N)[None, :, None] * np.ones((N, N, N))
    res = {"N": N, "B0": B0, "E0": float(np.sqrt(2 * (1 - np.cos(B0)))), "u_B": float(1 - np.cos(B0)), "runs": {}}
    for lab in ("vacuum", "Bbg", "Ebg"):
        rng = np.random.default_rng(seed)
        A = [np.zeros((N, N, N)) for _ in range(3)]
        if lab == "Bbg":
            A[1] = B0 * x; A[0][-1] = -B0 * N * y[-1]          # Landau gauge + seam: every xy plaquette = B0 mod 2 pi
        Abg = [a.copy() for a in A]
        E = transverse_noise(N, rng, 1e-3)
        if lab == "Ebg": E[0] = E[0] + res["E0"]
        dev = float(np.abs((plaq(A, 0, 1) + np.pi) % TP - np.pi - (B0 if lab == "Bbg" else 0)).max())
        nst = int(T / dt); recy, recz = [], []; F = force(A)
        for it in range(nst):
            dA = [a - b for a, b in zip(A, Abg)]
            fy = np.fft.fft(dA[1].mean(axis=(1, 2))); fz = np.fft.fft(dA[2].mean(axis=(1, 2)))
            recy.append(fy[1:5]); recz.append(fz[1:5])
            E = [e + 0.5 * dt * f for e, f in zip(E, F)]; A = [a + dt * e for a, e in zip(A, E)]
            F = force(A); E = [e + 0.5 * dt * f for e, f in zip(E, F)]
        w = TP * np.fft.fftfreq(nst, d=dt); win = np.hanning(nst)[:, None]; pos = w > 0
        out = {"plaq_dev": dev}
        for nm, rec in (("Ay", np.array(recy)), ("Az", np.array(recz))):
            rec = rec - (rec.mean(0) if lab != "Ebg" else 0)
            if lab == "Ebg":   # remove linear drift of the zero... (k != 0 modes do not drift); keep mean removal
                rec = rec - rec.mean(0)
            sp = np.abs(np.fft.fft(rec * win, axis=0)) ** 2
            pk = []
            for m in range(4):
                s_ = sp[:, m]; idx = np.where(pos)[0]; j = idx[np.argmax(s_[idx])]
                a_, b_, c_ = np.log(s_[j - 1:j + 2] + 1e-300); den = a_ - 2 * b_ + c_
                pk.append(float(w[j] + (0.5 * (a_ - c_) / den if den else 0) * (w[1] - w[0])))
            out[nm] = pk
        res["runs"][lab] = out
        save(f"biref_N{N}.json", res)
    res["pred"] = {"Ay_Bbg_factor": float(np.sqrt(np.cos(B0))), "k": [TP * m / N for m in range(1, 5)]}
    res["done"] = True
    save(f"biref_N{N}.json", res)


# ------------------------------------------------------------------ inhomogeneous medium: charge vs monopole energies
def solve_var_poisson(coef_links, rho, iters=4000, tol=1e-10):
    """-div(c grad phi) = rho on a periodic lattice (c on +i links), CG; returns phi (zero mean)."""
    def Aop(p):
        out = np.zeros_like(p)
        for i in range(3):
            flux = coef_links[i] * (S(p, i) - p)          # c * forward gradient
            out -= flux - S(flux, i, -1)
        return out
    b = rho - rho.mean(); x = np.zeros_like(b); r = b - Aop(x); p = r.copy(); rs = np.sum(r * r)
    for it in range(iters):
        Ap = Aop(p); al = rs / np.sum(p * Ap); x += al * p; r -= al * Ap; rn = np.sum(r * r)
        if np.sqrt(rn) < tol * np.sqrt(np.sum(b * b)): break
        p = r + rn / rs * p; rs = rn
    return x - x.mean()


def stage_medium(N, amp=0.3):
    c = N // 2; xs = np.arange(N); X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    w = N / 6.0
    prof = np.exp(-((X - c) ** 2 + (Y - c) ** 2 + (Z - c) ** 2) / (2 * w * w))
    def links(f): return [0.5 * (f + S(f, i)) for i in range(3)]
    def selfE(coef, pos):
        rho = np.zeros((N, N, N)); rho[pos] = 1.0; phi = solve_var_poisson(links(coef), rho)
        return 0.5 * float(np.sum(rho * phi))
    far = (0, 0, 0); cen = (c, c, c)
    cases = {"kappa_dip": (np.ones_like(prof), 1 - amp * prof),
             "eps_bump": (1 + amp * prof, np.ones_like(prof)),
             "impedance_matched(eps=1/kappa)": (1 + amp * prof, 1 / (1 + amp * prof)),
             "c_fixed(eps=kappa)": (1 + amp * prof, 1 + amp * prof)}
    res = {"N": N, "amp": amp, "width": w, "cases": {}}
    for lab, (eps, kap) in cases.items():
        # charge: energy 1/2 int E^2/eps with div E = rho -> E = -eps grad phi, -div(eps grad phi) = rho
        Ec, Ef = selfE(eps, cen), selfE(eps, far)
        # monopole: energy 1/2 int kappa B^2 with div B = rho_m -> -div(grad psi / kappa) = rho_m
        Mc, Mf = selfE(1 / kap, cen), selfE(1 / kap, far)
        n_c = float(np.sqrt(eps[cen] / kap[cen])); n_f = float(np.sqrt(eps[far] / kap[far]))
        res["cases"][lab] = {"charge_shift": Ec / Ef - 1, "monopole_shift": Mc / Mf - 1, "index_shift": n_c / n_f - 1,
                             "E_charge_far": Ef, "E_mono_far": Mf}
        save(f"medium_N{N}.json", res)
    res["done"] = True; save(f"medium_N{N}.json", res)


def stage_monoindex(N):
    import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from combined_medium_test import monopole_pair_A, relax_compact, monopole_count
    c = N // 2; d = N // 2
    A, c1 = monopole_pair_A(N, (c - d // 2, c, c), d)
    A, _, E = relax_compact(A, np.ones((N, N, N)), iters=2000)
    M = monopole_count(A); pos = [tuple(p) for p in np.argwhere(M > 0)]
    m0 = np.array(pos[0], float) + 0.5                      # cube centre
    m1 = np.array([tuple(p) for p in np.argwhere(M < 0)][0], float) + 0.5
    rows = []
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        Bp = (plaq(A, i, j) + np.pi) % TP - np.pi
        # plaquette centre
        off = np.zeros(3); off[i] = 0.5; off[j] = 0.5
        xs = np.arange(N); X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
        P = np.stack([X + off[0], Y + off[1], Z + off[2]], -1) - m0
        P = (P + N / 2) % N - N / 2
        r = np.linalg.norm(P, axis=-1)
        P2 = (np.stack([X + off[0], Y + off[1], Z + off[2]], -1) - m1 + N / 2) % N - N / 2; r2 = np.linalg.norm(P2, axis=-1)
        keep = (r2 > 2 * r).ravel()                          # stay on the near side of monopole 1 (partner >= 2 r away)
        rows.append(np.stack([r.ravel(), (np.cos(Bp) - 1).ravel(), np.abs(Bp).ravel()], 1)[keep])
    R = np.concatenate(rows)
    out = {"N": N, "E_pair": E, "n_mono": int(np.abs(M).sum()), "bins": []}
    for lo in (1.0, 1.5, 2.25, 3.4, 5.0):
        hi = lo * 1.5; sel = (R[:, 0] >= lo) & (R[:, 0] < hi)
        if sel.sum() == 0: continue
        out["bins"].append({"r_mid": float(np.mean(R[sel, 0])), "dkappa_over_kappa_mean": float(np.mean(R[sel, 1])),
                            "Bmax": float(np.max(R[sel, 2])), "count": int(sel.sum())})
    b = [x for x in out["bins"] if x["r_mid"] > 1.4 and x["count"] > 10]
    if len(b) >= 2:
        out["power_fit"] = float(np.polyfit(np.log([x["r_mid"] for x in b]), np.log([-x["dkappa_over_kappa_mean"] for x in b]), 1)[0])
    # continuum estimate: |B| = 2 pi / (4 pi r^2) = 1/(2 r^2) -> dkappa/kappa = cos B - 1 ~ -1/(8 r^4); plaquettes of
    # all 3 orientations averaged -> one third of |B|^2 per orientation on average (DERIVED, isotropic average)
    for x in out["bins"]: x["continuum_est"] = -1 / (8 * x["r_mid"] ** 4) / 3
    save(f"monoindex_N{N}.json", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage"); ap.add_argument("--N", type=int, default=16)
    ap.add_argument("--m", type=int, default=20)
    a = ap.parse_args()
    if a.stage == "rank2": stage_rank2(a.N)
    elif a.stage == "biref": stage_biref(a.N, a.m)
    elif a.stage == "medium": stage_medium(a.N)
    elif a.stage == "monoindex": stage_monoindex(a.N)
