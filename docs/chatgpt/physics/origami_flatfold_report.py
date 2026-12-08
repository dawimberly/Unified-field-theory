"""Summarise PHY-126 results.json and make the plot. Usage: python origami_flatfold_report.py results.json out.png"""
import sys, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open(sys.argv[1]))
def sel(mode, tgt=None): return [r for r in R if r['mode'] == mode and (tgt is None or r['target'] == tgt)]
f = lambda x: 'n/a' if x is None else f'{x:.2f}'
print('| set | graph-runs | N (mean) | mean degree | small mean (range) | large mean (range) | seed range small / large | d_H | passes |')
print('|---|---|---|---|---|---|---|---|---|')
for mode in ('fold', 'nullA', 'nullB', 'crease'):
    for tgt in (10000, 30000):
        rs = sel(mode, tgt)
        if not rs: continue
        sm = [r['small'][0] for r in rs if r['small']]; smr = [r['small'][1] for r in rs if r['small']]
        lg = [r['large'][0] for r in rs if r['large']]; lgr = [r['large'][1] for r in rs if r['large']]
        dh = [r['dH'] for r in rs if r['dH'] is not None]
        nl = sum(1 for r in rs if r['large'] is None)
        print(f"| {mode} target {tgt} | {len(rs)} | {np.mean([r['N'] for r in rs]):.0f} | {np.mean([r['deg_mean'] for r in rs]):.1f} | {f(np.mean(sm))} ({f(np.mean(smr))}) | "
              f"{f(np.mean(lg)) if lg else 'no window'} ({f(np.mean(lgr)) if lg else '-'}){'' if nl == 0 else f' [{nl} runs no valid window]'} | {f(np.ptp(sm))} / {f(np.ptp(lg)) if lg else '-'} | {f(np.mean(dh)) if dh else 'n/a'} | {sum(r['verdict']['pass_'] for r in rs)}/{len(rs)} |")
for r in sel('z4'): print('z4 L', r['target'], 'small', r['small'], 'large', r['large'], 'dH', r['dH'])
rules = [(r['info']['rules'], r['info']['rules_shuffledMV']) for r in sel('fold')]
print('rules (interior, kawasaki, maekawa) per fold run:', [(a['interior'], a['kawasaki'], a['maekawa']) for a, b in rules])
print('shuffled-MV maekawa:', [(b['maekawa']) for a, b in rules])
print('Large windows fold:', [(r['target'], r['Lwin'], r['tsat']) for r in sel('fold')])
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
def plot(a, r, c, lab=None, ls='-', al=0.8):
    cl = r['curve_lazy']; ts = sorted(int(t) for t in cl if cl[t] is not None); a.plot(ts, [cl[str(t)] for t in ts], ls, color=c, alpha=al, lw=1.2, label=lab)
for a in ax:
    seen = set()
    for mode, c, name in (('fold', 'C0', 'folded sheet (flat-fold rules)'), ('nullA', 'C1', 'null A: random layer order'), ('nullB', 'C3', 'null B: random placement'), ('crease', 'C2', 'crease pattern only (planar)')):
        for r in sel(mode):
            plot(a, r, c, name if name not in seen else None); seen.add(name)
    for r in sel('z4'):
        if r['target'] == 16: plot(a, r, 'k', 'Z4 torus L=16', '--', 1)
    a.axhspan(3.7, 4.3, color='g', alpha=0.1); a.axhspan(1.6, 2.2, color='g', alpha=0.1); a.set_ylabel('d_s(t), lazy walk'); a.set_xlabel('t'); a.set_ylim(0, 6)
ax[0].set_xlim(1, 12); ax[0].set_title('small t (green bands = PASS windows)'); ax[1].set_xscale('log'); ax[1].set_xlim(1, 60); ax[1].set_title('t up to 60 (log)'); ax[1].legend(fontsize=7)
plt.suptitle('PHY-126 PRELIMINARY: spectral dimension of flat-folded sheets vs controls'); plt.tight_layout(); plt.savefig(sys.argv[2], dpi=130)
