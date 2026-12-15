# PRESPEC 34 addendum B figure (POST HOC): J, A, EPR over ZT20-24 at 4-h, 2-h, 1-h windows; E2 deprived flies.
import json, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 8, 'axes.linewidth': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in'})
D = json.load(open('depr31/s34_scales.json')); SC = ('4 h', '2 h', '1 h'); CR, CB = '#c0392b', '0.45'
Q = (('J', 'cycle flux $J$ (cycles/h)', (-0.25, 0.95)), ('A', 'affinity $A$ (nats per turn)', (-1.7, 2.6)),
     ('EPR', 'entropy production $\\sigma = JA$ (nats/h)', (-0.05, 1.6)))
fig = plt.figure(figsize=(7.4, 5.4), constrained_layout=True)
gs = fig.add_gridspec(3, 4, width_ratios=[1, 1, 1, 0.8])
for r, sc in enumerate(SC):
    W = D['scales'][sc]['windows']
    for c, (q, lab, yl) in enumerate(Q):
        ax = fig.add_subplot(gs[r, c])
        for e in W:
            x = [e['lo'], e['hi']]
            for cond, col, lw in (('base', CB, 1.0), ('rec', CR, 1.6)):
                lo, hi = e[f'{q}_{cond}_ci']
                ax.fill_between(x, [lo] * 2, [hi] * 2, color=col, alpha=0.18 if cond == 'rec' else 0.14, lw=0)
                ax.plot(x, [e[f'{q}_{cond}']] * 2, color=col, lw=lw, solid_capstyle='butt')
            dlo, dhi = e[f'{q}_diff_ci']
            if dlo > 0 or dhi < 0: ax.text(np.mean(x), yl[1] * 0.93, '*', ha='center', va='top', fontsize=11, color=CR)
        for b in W[1:]: ax.axvline(b['lo'], color='0.85', lw=0.5, zorder=0)
        ax.axhline(0, color='0.6', lw=0.5); ax.set_xlim(20, 24); ax.set_ylim(*yl); ax.set_xticks([20, 21, 22, 23, 24])
        if r == 0: ax.set_title(lab, fontsize=8)
        if c == 0: ax.set_ylabel(f'{sc} windows', fontsize=9)
        if r == 2: ax.set_xlabel('ZT (h)')
        if (r, c) == (0, 0):
            ax.plot([], [], color=CR, lw=1.6, label='recovery'); ax.plot([], [], color=CB, lw=1.0, label='baseline (before + later nights)')
            ax.legend(frameon=False, fontsize=6, loc='lower left')
ax = fig.add_subplot(gs[:, 3]); xs = np.arange(3)
for cond, col, off, lab in (('base', CB, -0.08, 'baseline'), ('rec', CR, 0.08, 'recovery')):
    v = [D['scales'][sc]['tavg_EPR'][cond] for sc in SC]; ci = np.array([D['scales'][sc]['tavg_EPR'][cond + '_ci'] for sc in SC])
    ax.errorbar(xs + off, v, yerr=[np.array(v) - ci[:, 0], ci[:, 1] - np.array(v)], fmt='o-', color=col, ms=4, lw=1.2, capsize=0, label=lab)
ax.set_xticks(xs); ax.set_xticklabels(['4 h', '2 h', '1 h']); ax.set_xlim(-0.4, 2.4); ax.set_ylim(0, 1.0)
ax.set_xlabel('window length'); ax.set_ylabel('time-averaged $\\sigma$ over ZT20–24 (nats/h)')
ax.legend(frameon=False, fontsize=6.5, loc='upper left')
ax.set_title('Finer windows reveal\nhidden dissipation', fontsize=8)
for a in fig.axes:
    for s in ('top', 'right'): a.spines[s].set_visible(False)
fig.text(0.5, -0.03, f"E2 deprived flies (n = {D['n']}), the 4 h of recovery before lights-on (ZT20:02–24). Lines: values of the pooled chain; bands: 95% fly-bootstrap "
         "intervals; * recovery − baseline interval excludes 0. Baseline: the same clock minutes before deprivation and on later nights, pooled.", ha='center', fontsize=6.3, wrap=True)
for ext in ('png', 'pdf'): fig.savefig(f'figures/fig35_scales.{ext}', dpi=300, bbox_inches='tight')
print('saved')
