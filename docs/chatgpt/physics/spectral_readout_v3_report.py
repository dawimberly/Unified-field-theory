"""Summarise PHY-128. Usage: python spectral_readout_v3_report.py gate.json res3d.json res2d.json out.png"""
import sys, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
G = json.load(open(sys.argv[1])); R3 = json.load(open(sys.argv[2])); R2 = json.load(open(sys.argv[3]))
f = lambda x: 'n/a' if x is None else f'{x:.2f}'
def table(R, title, modes):
    print(title); print('| set | graph-runs | mean N | mean degree | small mean (range) | large mean (range) | seed range small / large | passes |'); print('|---|---|---|---|---|---|---|---|')
    for m in modes:
        for t in sorted(set(r['target'] for r in R)):
            rs = [r for r in R if r['mode'] == m and r['target'] == t]
            if not rs: continue
            sm = [r['small'][0] for r in rs if r['small']]; smr = [r['small'][1] for r in rs if r['small']]
            lg = [r['large'][0] for r in rs if r['large']]; lgr = [r['large'][1] for r in rs if r['large']]
            print(f"| {m} {t} | {len(rs)} | {np.mean([r['N'] for r in rs]):.0f} | {np.mean([r['deg_mean'] for r in rs]):.1f} | {f(np.mean(sm)) if sm else 'no window'} ({f(np.mean(smr)) if sm else '-'}) | "
                  f"{f(np.mean(lg)) if lg else 'no valid window'} ({f(np.mean(lgr)) if lg else '-'}){'' if len(lg)==len(rs) else f' [{len(rs)-len(lg)}/{len(rs)} no valid L]'} | {f(np.ptp(sm)) if len(sm)>1 else '-'} / {f(np.ptp(lg)) if len(lg)>1 else '-'} | {sum(r['verdict']['pass_'] for r in rs)}/{len(rs)} |")
table(R3, '3D', ('fold', 'nullA', 'nullB', 'faceonly')); table(R2, '2D', ('fold', 'nullA', 'nullB', 'crease'))
for nm, R in (('3D', R3), ('2D', R2)):
    print(nm, 'per-seed fold:', [(r['target'], r['seed'], r['N'], r['tsat'], r['Lwin'], r['small'] and (round(r['small'][0], 2), round(r['small'][1], 2)), r['large'] and (round(r['large'][0], 2), round(r['large'][1], 2)), r['dH'] and round(r['dH'], 2)) for r in sorted([x for x in R if x['mode'] == 'fold'], key=lambda r: (r['target'], r['seed']))])
    print(nm, 'nulls tsat/window:', [(r['mode'], r['target'], r['seed'], r['tsat'], r['Lwin'], r['small'] and round(r['small'][0], 2)) for r in R if r['mode'] in ('nullA', 'nullB')][:12])
    print(nm, 'fold curves (seed 0):', {r['target']: {t: v for t, v in r['curve_lazy'].items() if int(t) in (2, 4, 6, 8, 10, 12, 16, 20, 30, 40, 60, 100, 200)} for r in R if r['mode'] == 'fold' and r['seed'] == 0})
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
def plot(a, cl, c, lab=None, ls='-', al=0.85):
    ts = sorted(int(t) for t in cl if cl[t] is not None); a.plot(ts, [cl[str(t)] if str(t) in cl else cl[t] for t in ts], ls, color=c, alpha=al, lw=1.2, label=lab)
plot(ax[0], G['control']['curve'], 'C0', 'engineered control R=8 (exact)', al=1)
for z in G['z4']: plot(ax[0], z['curve'], 'k', f"Z4 L={z['L']}" if z['L'] == 16 else None, '--', 0.8)
ax[0].axvspan(6, 12, color='orange', alpha=0.15); ax[0].axvspan(236, 750, color='purple', alpha=0.1); ax[0].set_xscale('log'); ax[0].set_title('GATE (frozen v3 readout)\norange = small window, purple = control large window')
for a, R, title, modes in ((ax[1], R3, '3D blocks (regenerated PHY-127)', (('fold', 'C0', 'folded 3D block'), ('faceonly', 'C2', 'face adjacency only'), ('nullA', 'C1', 'null A'), ('nullB', 'C3', 'null B'))),
                           (ax[2], R2, '2D sheets (regenerated PHY-126)', (('fold', 'C0', 'folded sheet'), ('crease', 'C2', 'crease only'), ('nullA', 'C1', 'null A'), ('nullB', 'C3', 'null B')))):
    seen = set()
    for m, c, nm in modes:
        for r in R:
            if r['mode'] == m and r['curve_lazy']: plot(a, r['curve_lazy'], c, nm if nm not in seen else None); seen.add(nm)
    a.axvspan(6, 12, color='orange', alpha=0.15); a.set_xscale('log'); a.set_xlim(2, 100); a.set_title(title); a.legend(fontsize=7)
for a in ax:
    a.axhspan(3.7, 4.3, color='g', alpha=0.1); a.axhspan(1.6, 2.2, color='g', alpha=0.1); a.set_ylim(0, 8); a.set_xlabel('even t'); a.set_ylabel('d_s(t), non-lazy walk')
plt.suptitle('PHY-128 PRELIMINARY: readout v3 (non-lazy, even t): gate, 3D blocks, 2D sheets (green = PASS bands)'); plt.tight_layout(); plt.savefig(sys.argv[4], dpi=130)
