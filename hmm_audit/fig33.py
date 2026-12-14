# PRESPEC 33 figure (POST HOC): recovery in branching ratios, PRE / REC / POST, E2.
import json, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 8, 'axes.linewidth': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in'})
D = json.load(open('depr31/s33_branching.json')); E = D['E2']; CD, CC = '#c0392b', '#2a78d6'
COND = (('pre', '--', 0.45, 'before (E1 baseline)'), ('rec', '-', 1.0, 'recovery night'), ('post', ':', 0.75, 'later nights'))
fig = plt.figure(figsize=(7.2, 5.6), constrained_layout=True); gs = fig.add_gridspec(2, 3)
x = np.arange(16) + 0.5
for k, (key, lab) in enumerate((('bS', r'$\beta_S$: share of sleep exits to active wake'), ('bW', r'$\beta_W$: share of active-wake exits to sleep'))):
    ax = fig.add_subplot(gs[0, k])
    for r, col in (('depr', CD), ('ctrl', CC)):
        for cond, ls, a, nm in COND:
            v = [h[key] for h in E[r]['hourly'][cond]]
            ax.plot(x, v, ls=ls, color=col, alpha=a, lw=1.1 if cond == 'rec' else 0.9, marker='o' if cond == 'rec' else None, ms=2.3,
                    label=f"{'deprived' if r == 'depr' else 'control'}, {nm}" if k == 0 else None)
    ax.axvspan(0, 4, color='0.92', lw=0, zorder=0)
    ax.set_xticks(np.arange(0, 17, 2)); ax.set_xticklabels([f'{(20 + i) % 24}' for i in range(0, 17, 2)])
    ax.set_xlabel('ZT (h); grey = first 4 h of recovery (dark)'); ax.set_ylabel(lab); ax.set_ylim(0, 1)
    ax.set_title('E2, hour by hour', fontsize=8, loc='left')
    if k == 0: ax.legend(frameon=False, fontsize=5.5, loc='lower right', ncol=1)

ax = fig.add_subplot(gs[0, 2])
labs = [r'$\beta_Q$ (Q→S)', r'$\beta_W$ (W→S)', r'$\beta_S$ (S→W)']
for g, (r, col, off) in enumerate((('depr', CD, -0.22), ('ctrl', CC, 0.22))):
    for i, key in enumerate(('bQ', 'bW', 'bS')):
        for c, (cond, ls, a, nm) in enumerate(COND):
            yy = i + off + (c - 1) * 0.09; v = E[r]['pooled'][cond][key]; ci = E[r]['ci'][cond][key]
            ax.plot(ci, [yy, yy], color=col, alpha=a, lw=1.0); ax.plot(v, yy, 'o' if cond == 'rec' else ('s' if cond == 'pre' else 'D'),
                                                                        color=col, alpha=a, ms=2.8, mfc=col if cond == 'rec' else 'white')
ax.set_yticks(range(3)); ax.set_yticklabels(labs); ax.invert_yaxis(); ax.set_xlim(0, 1)
ax.set_xlabel('branching ratio, ZT20–24 (pooled, 95% fly bootstrap)')
ax.text(0.98, 0.98, 'squares: before\ndots: recovery\ndiamonds: later nights', transform=ax.transAxes, ha='right', va='top', fontsize=6)
ax.set_title('E2: where exits go (ZT20–24)', fontsize=8, loc='left')

ax = fig.add_subplot(gs[1, 0:2])
comp = (('lQ', r'logit $\beta_Q$', '#8e7cc3'), ('lS', r'logit $\beta_S$', '#e69138'), ('lW', r'$-$logit $\beta_W$', '#6aa84f'))
xs = []
for g, r in enumerate(('depr', 'ctrl')):
    for c, (cond, ls, a, nm) in enumerate(COND):
        xx = g * 4 + c; xs.append(xx); pos = neg = 0
        for key, nm2, col in comp:
            v = E[r]['pooled'][cond][key]
            if v >= 0: ax.bar(xx, v, 0.7, bottom=pos, color=col, label=nm2 if xx == 0 else None); pos += v
            else: ax.bar(xx, v, 0.7, bottom=neg, color=col, label=nm2 if xx == 0 else None); neg += v
        A = E[r]['pooled'][cond]['A']; ci = E[r]['ci'][cond]['A']
        ax.plot([xx, xx], ci, color='k', lw=0.9); ax.plot(xx, A, 'o', color='k', ms=4, mfc='white')
ax.axhline(0, color='0.5', lw=0.5); ax.set_xticks(xs); ax.set_xticklabels(['before', 'recovery', 'later'] * 2)
ax.text(1, 0.97, 'deprived', transform=ax.get_xaxis_transform(), ha='center', va='top', color=CD)
ax.text(5, 0.97, 'control', transform=ax.get_xaxis_transform(), ha='center', va='top', color=CC)
ax.set_ylabel('nats per turn'); ax.legend(frameon=False, fontsize=6.5, loc='lower center'); ax.set_ylim(-2.0, 3.4)
ax.set_title(r'Affinity $A$ = logit $\beta_Q$ + logit $\beta_S$ $-$ logit $\beta_W$ ; open circles $A$ with 95% interval; E2, ZT20–24', fontsize=8, loc='left')

ax = fig.add_subplot(gs[1, 2]); HA = json.load(open('depr31/s33_hourly_AJ.json'))
for r, col, off in (('depr', CD, -0.12), ('ctrl', CC, 0.12)):
    xx = np.arange(4) + 0.5 + off; rows = HA[r]
    ax.plot(xx, [q['J_pre'] for q in rows], ls='--', color=col, alpha=0.5, lw=0.9)
    ax.plot(xx, [q['J_post'] for q in rows], ls=':', color=col, alpha=0.8, lw=0.9)
    v = [q['J_rec'] for q in rows]; ci = np.array([q['J_rec_ci'] for q in rows])
    ax.errorbar(xx, v, yerr=[np.array(v) - ci[:, 0], ci[:, 1] - np.array(v)], fmt='o-', color=col, ms=3, lw=1.1, capsize=0)
ax.axhline(0, color='0.5', lw=0.5); ax.set_xticks(np.arange(5)); ax.set_xticklabels(['20', '21', '22', '23', '24'])
ax.set_xlabel('ZT (h); dashed before, dotted later nights'); ax.set_ylabel('cycle flux J (cycles/h)')
ax.set_title('E2: flux hour by hour (95% interval)', fontsize=8, loc='left')
for a in fig.axes:
    for s in ('top', 'right'): a.spines[s].set_visible(False)
for a, l in zip(fig.axes, 'abcde'): a.text(-0.12, 1.05, l, transform=a.transAxes, fontsize=10, fontweight='bold')
for ext in ('png', 'pdf'): fig.savefig(f'figures/fig33_branching.{ext}', dpi=300, bbox_inches='tight')
print('saved')
