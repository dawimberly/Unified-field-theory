"""Summarise PHY-129. Usage: python causal_fold_report.py gate.json res3d.json res2d.json out.png"""
import sys, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
G = json.load(open(sys.argv[1])); R3 = json.load(open(sys.argv[2])); R2 = json.load(open(sys.argv[3]))
f = lambda x: 'n/a' if x is None else f'{x:.2f}'
MODES = ('causal', 'null1_acausal', 'null2_randlabel', 'creaseonly')
for nm, R in (('3D', R3), ('2D', R2)):
    print(nm); print('| set | graph-runs | mean N | mean degree | contacts kept | small mean (range) | large mean (range) | seed range small / large | passes |'); print('|---|---|---|---|---|---|---|---|---|')
    for m in MODES:
        for t in sorted(set(r['target'] for r in R)):
            rs = [r for r in R if r['mode'] == m and r['target'] == t]
            if not rs: continue
            sm = [r['small'][0] for r in rs if r['small']]; smr = [r['small'][1] for r in rs if r['small']]
            lg = [r['large'][0] for r in rs if r['large']]; lgr = [r['large'][1] for r in rs if r['large']]
            key = {'causal': 'contacts_causal', 'null1_acausal': 'contacts_all', 'null2_randlabel': 'contacts_null2', 'creaseonly': None}[m]
            kept = '-' if key is None else f"{np.mean([r['info'][key] / r['info']['contacts_all'] for r in rs]):.2f}"
            print(f"| {m} {t} | {len(rs)} | {np.mean([r['N'] for r in rs]):.0f} | {np.mean([r['deg_mean'] for r in rs]):.2f} | {kept} | {f(np.mean(sm)) if sm else 'none'} ({f(np.mean(smr)) if sm else '-'}) | "
                  f"{f(np.mean(lg)) if lg else 'no valid L'} ({f(np.mean(lgr)) if lg else '-'}){'' if len(lg) == len(rs) else f' [{len(rs)-len(lg)}/{len(rs)} no valid L]'} | {f(np.ptp(sm)) if len(sm) > 1 else '-'} / {f(np.ptp(lg)) if len(lg) > 1 else '-'} | {sum(r['verdict']['pass_'] for r in rs)}/{len(rs)} |")
    print(nm, 'per-seed causal:', [(r['target'], r['seed'], r['N'], r['tsat'], r['Lwin'], r['small'] and (round(r['small'][0], 2), round(r['small'][1], 2)), r['large'] and (round(r['large'][0], 2), round(r['large'][1], 2)), r['info']['gen']) for r in sorted([x for x in R if x['mode'] == 'causal'], key=lambda r: (r['target'], r['seed']))])
    print(nm, 'curves seed 0 largest size:', {r['mode']: {t: v for t, v in r['curve_lazy'].items() if int(t) in (2, 4, 6, 8, 10, 12, 16, 20, 30, 40, 60, 100)} for r in R if r['seed'] == 0 and r['target'] == max(x['target'] for x in R)})
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.6))
def plot(a, cl, c, lab=None, ls='-', al=0.85):
    ts = sorted(int(t) for t in cl if cl[t] is not None); a.plot(ts, [cl[str(t)] for t in ts], ls, color=c, alpha=al, lw=1.2, label=lab)
for a, R, title in ((ax[0], R3, '3D block: causal vs nulls'), (ax[1], R2, '2D sheet (secondary): causal vs nulls')):
    seen = set()
    for m, c, nm in (('causal', 'C0', 'causal (|dg|<=1 contacts)'), ('null1_acausal', 'C1', 'null 1: acausal (= PHY-128 baseline)'), ('null2_randlabel', 'C3', 'null 2: random generation labels'), ('creaseonly', 'C2', 'crease/face adjacency only')):
        for r in R:
            if r['mode'] == m: plot(a, r['curve_lazy'], c, nm if nm not in seen else None); seen.add(nm)
    for z in G['z4']:
        if z['L'] == 16: plot(a, {str(k): v for k, v in z['curve'].items()}, 'k', 'Z4 L=16', '--', 1)
    a.axvspan(6, 12, color='orange', alpha=0.15); a.axhspan(3.7, 4.3, color='g', alpha=0.1); a.axhspan(1.6, 2.2, color='g', alpha=0.1)
    a.set_xscale('log'); a.set_xlim(2, 150); a.set_ylim(0, 6); a.set_xlabel('even t'); a.set_ylabel('d_s(t), v3 non-lazy'); a.set_title(title); a.legend(fontsize=7)
plt.suptitle('PHY-129 PRELIMINARY: causal folds (contacts only within one generation step), v3 ruler (gate passed)'); plt.tight_layout(); plt.savefig(sys.argv[4], dpi=130)
