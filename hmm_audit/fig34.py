# PRESPEC 34 figure (POST HOC): branches of A and state depths, 2-h bins, E2 deprived flies.
import json, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 8, 'axes.linewidth': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in'})
D = json.load(open('depr31/s34_bins.json')); B = D['bin']; NB = D['bins']
CONDS = ('pre', 'rec', 'post'); CL = {'pre': 'before', 'rec': 'recovery', 'post': 'later'}
COMP = (('lQ', r'logit $\beta_Q$  (quiet wake → sleep)', '#8e7cc3'), ('lS', r'logit $\beta_S$  (sleep → active wake)', '#e69138'),
        ('lW', r'$-$logit $\beta_W$  (active wake → quiet wake)', '#6aa84f'))
fig = plt.figure(figsize=(7.2, 6.0), constrained_layout=True); gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1])

def bin_axes(ax):
    for k in range(3):
        ax.text(k * 4 + 1, 1.0, NB[k], transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=7.5)
    ax.axvspan(7.5, 11.5, color='#fff4d6', lw=0, zorder=0)
    ax.set_xticks([k * 4 + c for k in range(3) for c in range(3)]); ax.set_xticklabels(['bef', 'rec', 'lat'] * 3)

# (a) stacked branches with A
ax = fig.add_subplot(gs[0, 0])
for k in range(3):
    for c, cond in enumerate(CONDS):
        x = k * 4 + c; pos = neg = 0; a = 1.0 if cond == 'rec' else 0.55
        for key, lab, col in COMP:
            v = B[k][cond][key]
            if v >= 0: ax.bar(x, v, 0.75, bottom=pos, color=col, alpha=a, label=lab if (k, c) == (0, 1) else None); pos += v
            else: ax.bar(x, v, 0.75, bottom=neg, color=col, alpha=a, label=lab if (k, c) == (0, 1) else None); neg += v
        ci = B[k][cond + '_ci']['A']; ax.plot([x, x], ci, color='k', lw=0.9); ax.plot(x, B[k][cond]['A'], 'o', color='k', mfc='white', ms=4.5, zorder=5)
ax.axhline(0, color='0.4', lw=0.5); bin_axes(ax); ax.set_ylabel('nats per turn'); ax.set_ylim(-3.2, 4.6)
ax.legend(frameon=False, fontsize=6.3, loc='upper left', ncol=1)
ax.set_title(r'a  Branches of $A$ (bars) and $A$ itself (circles, 95% interval)', fontsize=8, loc='left', pad=12)

# (b) change during recovery, per branch and A
ax = fig.add_subplot(gs[0, 1])
items = [(key, col) for key, _, col in COMP] + [('A', 'k')]
for k in range(3):
    for j, (key, col) in enumerate(items):
        x = k * 5 + j
        for ref, off, a, mk in (('post', 0.0, 1.0, 'o'), ('pre', 0.28, 0.45, 's')):
            v = B[k]['rec-' + ref][key]; ci = B[k]['rec-' + ref + '_ci'][key]
            ax.plot([x + off] * 2, ci, color=col, alpha=a, lw=1.0); ax.plot(x + off, v, mk, color=col, alpha=a, ms=3.5,
                                                                             mfc=col if key != 'A' else 'white')
    ax.text(k * 5 + 1.6, 1.0, NB[k], transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=7.5)
ax.axvspan(9.5, 14, color='#fff4d6', lw=0, zorder=0); ax.axhline(0, color='0.4', lw=0.5)
ax.set_xticks([k * 5 + j + 0.14 for k in range(3) for j in range(4)])
ax.set_xticklabels([r'$\beta_Q$', r'$\beta_S$', r'$\beta_W$', r'$A$'] * 3)
ax.set_ylabel('recovery − reference (nats)'); ax.set_xlim(-0.6, 14)
ax.text(0.99, 0.03, 'dots: vs later nights; faint squares: vs before', transform=ax.transAxes, ha='right', fontsize=6)
ax.set_title('b  Which branch moves, and when', fontsize=8, loc='left', pad=12)

# (c) energy-level diagram
ax = fig.add_subplot(gs[1, 0])
for k in range(3):
    for c, cond in enumerate(CONDS):
        x = k * 4 + c; a = 1.0 if cond == 'rec' else 0.55
        lev = {'Q': 0.0, 'S': B[k][cond]['ES'], 'W': B[k][cond]['EW']}
        for st, col in (('Q', '#8e7cc3'), ('S', '#1f3b73'), ('W', '#c0392b')):
            ax.plot([x - 0.32, x + 0.32], [lev[st]] * 2, color=col, lw=2.2, alpha=a, solid_capstyle='butt')
            if st != 'Q':
                ci = B[k][cond + '_ci']['E' + st]; ax.plot([x, x], ci, color=col, lw=0.7, alpha=a)
ax.axvspan(7.5, 11.5, color='#fff4d6', lw=0, zorder=0); bin_axes(ax)
for st, col, y in (('active wake W', '#c0392b', -0.05), ('quiet wake Q = 0', '#8e7cc3', 0.08), ('sleep S', '#1f3b73', -2.45)):
    pass
ax.text(0.01, 0.97, 'red: active wake W   purple: quiet wake Q (reference, 0)   navy: sleep S', transform=ax.transAxes, fontsize=6.3, va='top')
ax.set_ylabel(r'state depth $E_i - E_Q = -\ln(n_i/n_Q)$'); ax.set_ylim(-2.7, 0.55)
ax.set_title('c  Depths of S, Q, W (lower = more occupied)', fontsize=8, loc='left', pad=12)

# (d) J
ax = fig.add_subplot(gs[1, 1])
for k in range(3):
    for c, cond in enumerate(CONDS):
        x = k * 4 + c; v = B[k][cond]['J']; ci = B[k][cond + '_ci']['J']
        ax.bar(x, v, 0.75, color='#c0392b', alpha=1.0 if cond == 'rec' else 0.45); ax.plot([x, x], ci, color='k', lw=0.8)
ax.axhline(0, color='0.4', lw=0.5); bin_axes(ax); ax.set_ylabel('cycle flux J (cycles/h)')
ax.set_title('d  Net flux', fontsize=8, loc='left', pad=12)
for a in fig.axes:
    for s in ('top', 'right'): a.spines[s].set_visible(False)
fig.text(0.5, -0.02, f"E2 deprived flies (n = {D['n']}), pooled over flies, 95% fly-bootstrap intervals. Shaded: ZT0–2 is light; the first two bins are dark. "
         "before = same flies, E1 baseline; later = later nights of the same recording.", ha='center', fontsize=6.5)
for ext in ('png', 'pdf'): fig.savefig(f'figures/fig34_branches.{ext}', dpi=300, bbox_inches='tight')
print('saved')
