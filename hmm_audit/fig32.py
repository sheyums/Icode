# PRESPEC 32 figure (POST HOC, descriptive): anatomy of the first 4 h of recovery.
import json, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 8, 'axes.linewidth': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in'})
D = json.load(open('depr31/s32_recovery.json')); CD, CC = '#c0392b', '#2a78d6'; E = D['E2']
fig = plt.figure(figsize=(7.2, 5.6), constrained_layout=True); gs = fig.add_gridspec(2, 3)

# (a, b) hourly course, E2
hrs = [h + 24 * d for d, h in E['hours']]; x = np.arange(len(hrs)) + 0.5
for k, (key, lab, sc) in enumerate((('sleep', 'sleep (min per hour)', 1), ('P_SW', 'P(sleep → active wake) per min (%)', 100))):
    ax = fig.add_subplot(gs[0, k])
    for r, col, nm in (('depr', CD, 'deprived'), ('ctrl', CC, 'control')):
        ax.plot(x, [sc * v[key] for v in E['hourly'][r]['rec']], 'o-', color=col, lw=1.1, ms=2.5, label=nm + ', recovery')
        ax.plot(x, [sc * v[key] for v in E['hourly'][r]['base']], '--', color=col, lw=0.8, label=nm + ', own baseline')
    ax.axvspan(0, 4, color='0.92', lw=0, zorder=0); ax.axvspan(0, 4, ymin=0.97, color='0.2', lw=0)
    ax.set_xticks(np.arange(0, len(hrs) + 1, 2)); ax.set_xticklabels([f'{(20 + i) % 24}' for i in range(0, len(hrs) + 1, 2)])
    ax.set_xlabel('ZT (h); grey = dark, first 4 h of recovery'); ax.set_ylabel(lab)
    if k == 0: ax.legend(frameon=False, fontsize=6, loc='lower right')
    ax.set_title('E2: hour by hour after deprivation', fontsize=8, loc='left')

# (c) transition-matrix change, E2 pooled: log2(P_rec / P_base) for the six off-diagonal transitions
ax = fig.add_subplot(gs[0, 2]); lab = ['Q→W', 'Q→S', 'W→Q', 'W→S', 'S→Q', 'S→W']; ij = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
ci = np.asarray(E['logratio_P_ci'])          # [2.5/97.5, group, i, j], natural log
for g, (r, col, off) in enumerate((('depr', CD, -0.15), ('ctrl', CC, 0.15))):
    Pb, Pr = np.asarray(E[r]['base']['P']), np.asarray(E[r]['rec']['P'])
    v = [np.log2(Pr[i, j] / Pb[i, j]) for i, j in ij]; lo = [ci[0, g, i, j] / np.log(2) for i, j in ij]; hi = [ci[1, g, i, j] / np.log(2) for i, j in ij]
    yy = np.arange(6) + off
    ax.errorbar(v, yy, xerr=[np.array(v) - lo, np.array(hi) - v], fmt='o', color=col, ms=3, lw=0.8, capsize=0)
ax.axvline(0, color='0.6', lw=0.5); ax.set_yticks(range(6)); ax.set_yticklabels(lab); ax.invert_yaxis()
ax.set_xlabel(r'$\log_2$(recovery / baseline), pooled, 95% fly bootstrap'); ax.set_title('E2: which transitions move (ZT20–24)', fontsize=8, loc='left')

# (d) sleep-bout and Q-run survival, deprived
ax = fig.add_subplot(gs[1, 0])
for key, ls, nm in (('sleep_bouts', '-', 'sleep bouts'), ('Q_runs', ':', 'quiet-wake runs')):
    for r, col in (('depr', CD), ('ctrl', CC)):
        for cond, a in (('base', 0.45), ('rec', 1.0)):
            v = np.sort(E['bouts'][r][cond][key]); s = 1 - np.arange(len(v)) / len(v)
            ax.step(v, s, where='post', color=col, alpha=a, lw=1.0, ls=ls)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(5e-3, 1.05)
ax.set_xlabel('duration (min)'); ax.set_ylabel('fraction lasting longer')
ax.text(0.03, 0.04, 'solid: sleep bouts; dotted: quiet-wake runs\nfaint: baseline; red deprived, blue control', transform=ax.transAxes, fontsize=6)
ax.set_title('E2: durations (ZT20–24)', fontsize=8, loc='left')

# (e, f) pooled chain J, affinity A; E2 and E1
for k, (key, lab) in enumerate((('J', 'cycle flux J (cycles/h)'), ('A', 'cycle affinity A (nats per turn)'))):
    ax = fig.add_subplot(gs[1, 1 + k])
    for e, x0, nm in (('E2', 0, 'E2: ZT20–24'), ('E1', 5, 'E1: ZT0–4')):
        ci = np.asarray(D[e]['ci'][key])
        for c, (r, cond, col, a) in enumerate((('depr', 'base', CD, 0.45), ('depr', 'rec', CD, 1), ('ctrl', 'base', CC, 0.45), ('ctrl', 'rec', CC, 1))):
            v = D[e][r][cond][key]; xx = x0 + c + (c >= 2) * 0.4
            ax.bar(xx, v, 0.8, color=col, alpha=a); ax.plot([xx, xx], ci[:, c], color='k', lw=0.8)
        ax.text(x0 + 1.7, 1.02, nm, transform=ax.get_xaxis_transform(), ha='center', fontsize=7)
    ax.axhline(0, color='0.6', lw=0.5); ax.set_xticks([0, 1, 2.4, 3.4, 5, 6, 7.4, 8.4]); ax.set_xticklabels(['B', 'R', 'B', 'R'] * 2)
    ax.set_ylabel(lab); ax.set_xlabel('B baseline, R recovery; red deprived, blue control')
for a in fig.axes:
    for s in ('top', 'right'): a.spines[s].set_visible(False)
for a, l in zip(fig.axes, 'abcdef'): a.text(-0.14, 1.05, l, transform=a.transAxes, fontsize=10, fontweight='bold')
for ext in ('png', 'pdf'): fig.savefig(f'figures/fig32_recovery.{ext}', dpi=300, bbox_inches='tight')
print('saved')
