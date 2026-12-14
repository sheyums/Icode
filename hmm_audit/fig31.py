# PRESPEC 31 figure. (a) hourly sleep around deprivation, E1 and E2, deprived vs control, with each group's own
# E1 baseline at the same ZT (dashed); (b) gate: Delta sleep in R0 per fly; (c) E2 R0 (descriptive): Delta J and
# Delta P(S->W); (d) E1 dose: sleep lost during the 9 h vs Delta sleep in R0.
# Usage: python3 -I fig31.py <data root>
import sys, os, glob, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import sqw31 as M
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 8, 'axes.linewidth': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in'})
ROOT = sys.argv[1]; DAY = 86400; CD, CC = '#c0392b', '#2a78d6'
fl = [json.load(open(f)) for f in sorted(glob.glob('depr31/flies/*.json'))]
O = json.load(open('depr31/s31_depr.json'))

def hourly(rec):                      # sleep minutes per ZT hour, NaN where not fully recorded
    nh = rec.ndays * 24; s = rec.sl[:nh * 3600].reshape(nh, 3600).sum(1) / 60.0
    v = rec.valid[:nh * 3600].reshape(nh, 3600).all(1); s[~v] = np.nan
    return np.r_[s, np.full(max(0, 144 - nh), np.nan)]

H = {('E1', r): [] for r in ('depr', 'ctrl')}; H.update({('E2', r): [] for r in ('depr', 'ctrl')}); B = {k: [] for k in H}
for f in fl:
    if not f['E1']: continue
    c, i = f['cohort'], f['id']
    p1 = [p for p in glob.glob(os.path.join(ROOT, M.E1_FOLD[c], '*')) if M.ident(p) == i][0]
    x1 = np.loadtxt(p1).astype(int); r1 = M.Rec(x1, 0, f['refs']); h1 = hourly(r1)
    base = np.nanmean(np.vstack([h1[0:24], h1[24:48]]), 0)            # days 0-1 (clean in both cohorts)
    H[('E1', f['E1']['role'])].append(h1[:120]); B[('E1', f['E1']['role'])].append(base)
    if f['E2']:
        p2 = [p for p in glob.glob(os.path.join(ROOT, M.FOLD[('E2', f['E2']['role'])], '*')) if M.ident(p) == i][0]
        r2 = M.Rec(np.loadtxt(p2).astype(int), M.E2_START, f['refs']); h2 = hourly(r2)
        H[('E2', f['E2']['role'])].append(h2[:72]); B[('E2', f['E2']['role'])].append(base)

fig = plt.figure(figsize=(7.0, 5.0), constrained_layout=True)
gs = fig.add_gridspec(2, 3)
for k, (exp, t0, t1, dep, title) in enumerate((('E1', 60, 120, (63, 72), 'E1: 9 h intermittent (ZT15–24, night 3)'),
                                               ('E2', 18, 72, (17, 20.03), 'E2: ~3.5 h continuous (ends ZT20:02)'))):
    ax = fig.add_subplot(gs[0, k * 3 // 2: k * 3 // 2 + (2 if k == 0 else 1)]) if False else fig.add_subplot(gs[0, 0:2] if k == 0 else gs[0, 2])
    for role, col, lab in (('depr', CD, 'deprived'), ('ctrl', CC, 'control')):
        A = np.vstack(H[(exp, role)]); t = np.arange(A.shape[1]) + 0.5
        m = np.nanmean(A, 0); se = np.nanstd(A, 0) / np.sqrt(np.sum(np.isfinite(A), 0))
        sel = (t >= t0) & (t <= t1)
        ax.plot(t[sel], m[sel], color=col, lw=1.2, label=lab); ax.fill_between(t[sel], (m - se)[sel], (m + se)[sel], color=col, alpha=0.18, lw=0)
        bm = np.nanmean(np.vstack(B[(exp, role)]), 0); bt = np.tile(bm, 6)[:A.shape[1]]
        ax.plot(t[sel], bt[sel], color=col, lw=0.8, ls='--')
    ax.axvspan(*dep, color='#f4c7b8', alpha=0.6, lw=0)
    for d in range(0, 6):
        ax.axvspan(d * 24 + 12, d * 24 + 24, color='0.92', lw=0, zorder=0)
    ax.set_xlim(t0, t1); ax.set_ylim(0, 62); ax.set_ylabel('sleep (min per hour)')
    ax.set_xticks(np.arange(t0, t1 + 1, 6)); ax.set_xticklabels([f'{int(v % 24)}' for v in np.arange(t0, t1 + 1, 6)])
    ax.set_xlabel('ZT (h); grey = dark, dashed = same flies at baseline'); ax.set_title(title, fontsize=8, loc='left')
    if k == 0: ax.legend(frameon=False, fontsize=7, loc='lower left')

def strip(ax, vals, pos, col):
    v = np.asarray([u for u in vals if np.isfinite(u)]); j = (np.random.default_rng(1).random(len(v)) - 0.5) * 0.35
    ax.plot(pos + j, v, 'o', ms=2.6, mfc=col, mec='white', mew=0.3, alpha=0.85)
    ax.plot([pos - 0.25, pos + 0.25], [np.median(v)] * 2, color='k', lw=1.2)

ax = fig.add_subplot(gs[1, 0])
for k, exp in enumerate(('E1', 'E2')):
    for j, (role, col) in enumerate((('depr', CD), ('ctrl', CC))):
        strip(ax, M.delta(fl, exp, role, 'R0', 'sleep'), k * 2.4 + j, col)
    g = O[exp]['gate'][0]; ax.text(k * 2.4 + 0.5, 165, f"{g['diff']:+.0f} min, p {g['p']:.2g}", ha='center', fontsize=6.5)
ax.axhline(0, color='0.6', lw=0.5); ax.set_xticks([0, 1, 2.4, 3.4]); ax.set_xticklabels(['dep', 'ctl', 'dep', 'ctl'])
ax.text(0.5, -0.2, 'E1: ZT0–6', transform=ax.get_xaxis_transform(), ha='center', fontsize=7)
ax.text(2.9, -0.2, 'E2: ZT20–24', transform=ax.get_xaxis_transform(), ha='center', fontsize=7)
ax.set_ylabel('Δ sleep, first hours of recovery (min)'); ax.set_ylim(-150, 180)
ax.set_title('Rebound against parallel controls', fontsize=8, loc='left')

ax = fig.add_subplot(gs[1, 1])
for k, (key, lab, sc) in enumerate((('J', 'Δ J (cycles/h)', 1), ('P_SW', 'Δ P(S→W) ×10', 10))):
    for j, (role, col) in enumerate((('depr', CD), ('ctrl', CC))):
        strip(ax, sc * M.delta(fl, 'E2', role, 'R0', key), k * 2.4 + j, col)
    r = [r for r in O['E2']['descriptive_R0'] if r['key'] == key][0]
    ax.text(k * 2.4 + 0.5, 1.55, f"p {r['p']:.1g}", ha='center', fontsize=6.5)
ax.axhline(0, color='0.6', lw=0.5); ax.set_xticks([0, 1, 2.4, 3.4]); ax.set_xticklabels(['dep', 'ctl', 'dep', 'ctl'])
ax.text(0.5, -0.2, 'cycle flux J', transform=ax.get_xaxis_transform(), ha='center', fontsize=7)
ax.text(2.9, -0.2, 'P(sleep → active)', transform=ax.get_xaxis_transform(), ha='center', fontsize=7)
ax.set_ylim(-1.8, 1.8); ax.set_ylabel('Δ against own baseline')
ax.set_title('E2, ZT20–24 (descriptive)', fontsize=8, loc='left')

ax = fig.add_subplot(gs[1, 2])
dep = [f for f in fl if f['E1'] and f['E1']['role'] == 'depr']
lost = np.array([(f['E1']['comp']['base']['sleep'] - f['E1']['comp']['dep']['sleep']) if f['E1']['comp']['dep'] else np.nan for f in dep])
dl = M.delta(dep, 'E1', 'depr', 'R0', 'sleep')
ax.plot(lost, dl, 'o', ms=3, mfc=CD, mec='white', mew=0.3); ax.axhline(0, color='0.6', lw=0.5)
d = O['E1']['dose']['R0_sleep']; ax.set_title(f"E1 dose: ρ {d['rho']:+.2f}, p {d['p']:.2f}", fontsize=8, loc='left')
ax.set_xlabel('sleep lost during the 9 h (min)'); ax.set_ylabel('Δ sleep ZT0–6 (min)')
for a in fig.axes:
    for s in ('top', 'right'): a.spines[s].set_visible(False)
for a, l in zip(fig.axes, 'abcde'): a.text(-0.1, 1.05, l, transform=a.transAxes, fontsize=10, fontweight='bold')
for ext in ('png', 'pdf'): fig.savefig(f'figures/fig31_depr.{ext}', dpi=300, bbox_inches='tight')
print('saved')
