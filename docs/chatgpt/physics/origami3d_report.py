"""Summarise PHY-127. Usage: python origami3d_report.py results.json poscontrol.json out.png"""
import sys, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, __file__.rsplit('/', 1)[0]); import spectral_dim_pipeline as sd
R = json.load(open(sys.argv[1])); PC = json.load(open(sys.argv[2]))
f = lambda x: 'n/a' if x is None else f'{x:.2f}'
sel = lambda m, t=None: [r for r in R if r['mode'] == m and (t is None or r['target'] == t)]
print('| set | graph-runs | mean N | mean degree | small mean (range) | large mean (range) | seed range small / large | d_H | passes |'); print('|---|---|---|---|---|---|---|---|---|')
for m in ('fold', 'nullA', 'nullB', 'faceonly'):
    for t in (10000, 20000):
        rs = sel(m, t)
        if not rs: continue
        sm = [r['small'][0] for r in rs if r['small']]; smr = [r['small'][1] for r in rs if r['small']]
        lg = [r['large'][0] for r in rs if r['large']]; lgr = [r['large'][1] for r in rs if r['large']]; dh = [r['dH'] for r in rs if r['dH'] is not None]
        print(f"| {m} target {t} | {len(rs)} | {np.mean([r['N'] for r in rs]):.0f} | {np.mean([r['deg_mean'] for r in rs]):.1f} | {f(np.mean(sm))} ({f(np.mean(smr))}) | "
              f"{f(np.mean(lg)) if lg else 'no window'} ({f(np.mean(lgr)) if lg else '-'}){'' if len(lg)==len(rs) else f' [{len(rs)-len(lg)} no window]'} | {f(np.ptp(sm))} / {f(np.ptp(lg)) if len(lg)>1 else '-'} | {f(np.mean(dh)) if dh else 'n/a'} ({len(dh)}/{len(rs)} defined) | {sum(r['verdict']['pass_'] for r in rs)}/{len(rs)} |")
print('per-seed fold:', [(r['target'], r['seed'], r['N'], r['small'] and round(r['small'][0], 2), r['large'] and (round(r['large'][0], 2), round(r['large'][1], 2)), r['Lwin'], r['tsat'], r['dH'] and round(r['dH'], 2)) for r in sorted(sel('fold'), key=lambda r: (r['target'], r['seed']))])
print('info:', [(r['target'], r['seed'], {k: r['info'][k] for k in ('N', 'folds', 'dropped', 'reached', 'face_edges', 'incidences', 'contact_edges', 'nullB_C2_spread')}, r['info']['checks']) for r in sorted(sel('fold'), key=lambda r: (r['target'], r['seed']))])
z4 = []
for L in (10, 13, 16):
    r = sd.analyse(sd.torus4(L), 0, transitive=True); z4.append((L, r)); print('Z4', L, 'small', r['small'], 'large', r['large'], 'dH', r['dH'])
for p in PC: print('PC R', p['R'], 'degA', p['degA'], 'small', p['small'], 'large', p['large'], 'pass', p['pass_'])
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.8))
def plot(a, cl, c, lab=None, ls='-', al=0.8):
    ts = sorted(int(t) for t in cl if cl[t] is not None); a.plot(ts, [cl[str(t)] if str(t) in cl else cl[t] for t in ts], ls, color=c, alpha=al, lw=1.2, label=lab)
seen = set()
for m, c, nm in (('fold', 'C0', 'folded 3D block'), ('nullA', 'C1', 'null A: random layer order'), ('nullB', 'C3', 'null B: random placement'), ('faceonly', 'C2', 'face adjacency only')):
    for r in sel(m): plot(ax[0], r['curve_lazy'], c, nm if nm not in seen else None); seen.add(nm)
for L, r in z4:
    if L == 16: plot(ax[0], r['curve_lazy'], 'k', 'Z4 torus L=16', '--', 1)
ax[0].set_xscale('log'); ax[0].set_xlim(1.8, 80); ax[0].set_title('3D block graphs, lazy walk'); ax[0].legend(fontsize=7)
for p, c in zip(PC, ('C0', 'C1', 'C2', 'C3')): plot(ax[1], p['curve'], c, f"PC R={p['R']}", al=1)
ax[1].set_xscale('log'); ax[1].set_xlim(1.8, 1000); ax[1].set_title('positive control (exact), lazy walk, frozen readout'); ax[1].legend(fontsize=7)
for a in ax:
    a.axhspan(3.7, 4.3, color='g', alpha=0.1); a.axhspan(1.6, 2.2, color='g', alpha=0.1); a.set_ylim(0, 8); a.set_xlabel('t'); a.set_ylabel('d_s(t)')
plt.suptitle('PHY-127 PRELIMINARY: spectral dimension of a flat-folded 3D block, nulls, Z4, positive control (green = PASS windows)'); plt.tight_layout(); plt.savefig(sys.argv[3], dpi=130)
