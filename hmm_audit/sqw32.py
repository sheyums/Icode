# PRESPEC 32 (POST HOC): the first 4 h of recovery against the same ZT at baseline.
# Usage: python3 -I sqw32.py <data root>
import sys, os, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import sqw31 as M
import planB_20x as P20
from scipy.stats import mannwhitneyu, wilcoxon
ROOT = sys.argv[1]; Q, W, S = 0, 1, 2; SYM = 'QWS'
fl = [json.load(open(f)) for f in sorted(glob.glob('depr31/flies/*.json'))]
E2S = M.E2_END_MIN

def masks(n, wins):
    m = np.zeros(n, bool)
    for d, lo, hi in wins: m[d * 1440 + lo: d * 1440 + hi] = True
    return m

WIN = {'E2': dict(rec=[(0, E2S, 1440)], base=[(0, E2S, 1440), (1, E2S, 1440)]),
       'E1': dict(rec=[(3, 0, 240)], base=[(0, 0, 240), (1, 0, 240), (2, 0, 240)])}
HOURS = {'E2': [(0, h) for h in range(20, 24)] + [(1, h) for h in range(0, 12)], 'E1': [(3, h) for h in range(0, 12)]}

def runs_starting(y, msk, sym):
    out = []
    for m in np.flatnonzero(msk & (y == sym)):
        if m > 0 and y[m - 1] == sym: continue
        k = m
        while k < len(y) and y[k] == sym: k += 1
        out.append(k - m)
    return out

def fly_measures(rec, wins):
    wins = [w for w in wins if rec.ok(w)]
    if not wins: return None
    msk = masks(len(rec.y), wins); y = rec.y
    occ = [int(np.sum(msk & (y == s))) for s in (Q, W, S)]
    C = P20.pair_counts_all(y, msk); cyc = P20.readouts(y, msk)
    secs = [(d * 86400 + lo * 60, d * 86400 + hi * 60) for d, lo, hi in wins]
    inwin = lambda t: any(a <= t < b for a, b in secs)
    sb = [n / 60 for s, n in rec.bouts if inwin(s)]
    wb = [(b2[0] - (b1[0] + b1[1])) / 60 for b1, b2 in zip(rec.bouts[:-1], rec.bouts[1:]) if inwin(b1[0] + b1[1])]
    return dict(occ=occ, C=C.tolist(), J=cyc['J'], EPR=cyc['EPR'], c=cyc['c'], sleep_bouts=sb, wake_bouts=wb,
                Q_runs=runs_starting(y, msk, Q), W_runs=runs_starting(y, msk, W), minutes=int(msk.sum()))

def hourly(rec, hours):
    out = []
    for d, h in hours:
        lo = max(h * 60, E2S) if (d == 0 and h == 20 and rec.start > 0) else h * 60
        w = (d, lo, h * 60 + 60)
        if not rec.ok(w): out.append(None); continue
        msk = masks(len(rec.y), [w]); C = P20.pair_counts_all(rec.y, msk)
        out.append(dict(sleep=float(rec.sl[d * 86400 + lo * 60: d * 86400 + (h + 1) * 3600].sum() / 60), C=C.tolist()))
    return out

def hourly_base(r1, hours):          # same ZT hours on E1 days 0-1
    out = []
    for _, h in hours:
        vals = [hourly(r1, [(d, h)])[0] for d in (0, 1)]; vals = [v for v in vals if v]
        if not vals: out.append(None); continue
        out.append(dict(sleep=float(np.mean([v['sleep'] for v in vals])), C=np.sum([v['C'] for v in vals], 0).tolist()))
    return out

data = {e: {r: [] for r in ('depr', 'ctrl')} for e in ('E1', 'E2')}
for f in fl:
    if not f['E1']: continue
    c, i = f['cohort'], f['id']
    p1 = [p for p in glob.glob(os.path.join(ROOT, M.E1_FOLD[c], '*')) if M.ident(p) == i][0]
    r1 = M.Rec(np.loadtxt(p1).astype(int), 0, f['refs'])
    data['E1'][f['E1']['role']].append(dict(id=(c, i), rec=fly_measures(r1, WIN['E1']['rec']), base=fly_measures(r1, WIN['E1']['base']),
                                            hrec=hourly(r1, HOURS['E1']), hbase=hourly_base(r1, HOURS['E1'])))
    if f['E2']:
        p2 = [p for p in glob.glob(os.path.join(ROOT, M.FOLD[('E2', f['E2']['role'])], '*')) if M.ident(p) == i][0]
        r2 = M.Rec(np.loadtxt(p2).astype(int), M.E2_START, f['refs'])
        data['E2'][f['E2']['role']].append(dict(id=(c, i), rec=fly_measures(r2, WIN['E2']['rec']), base=fly_measures(r1, WIN['E2']['base']),
                                                hrec=hourly(r2, HOURS['E2']), hbase=hourly_base(r1, HOURS['E2'])))

def chain(C, occ):
    C = np.asarray(C, float); P = C / C.sum(1, keepdims=True)
    w, v = np.linalg.eig(P.T); pi = np.real(v[:, np.argmin(abs(w - 1))]); pi = pi / pi.sum()
    F = pi[:, None] * P; J = (F[S, W] - F[W, S]) * 60
    E = sum((F[i, j] - F[j, i]) * np.log(F[i, j] / F[j, i]) for i in range(3) for j in range(i + 1, 3) if F[i, j] > 0 and F[j, i] > 0) * 60
    A = np.log(P[W, Q] * P[Q, S] * P[S, W] / (P[W, S] * P[S, Q] * P[Q, W]))
    o = np.asarray(occ, float) / np.sum(occ)
    return dict(P=P.tolist(), pi=pi.tolist(), J=float(J), EPR=float(E), A=float(A), esc=(1 - np.diag(P)).tolist(),
                occ=o.tolist(), ES_EQ=float(-np.log(o[S] / o[Q])), EW_EQ=float(-np.log(o[W] / o[Q])))

def pooled(rows, cond, idx=None):
    rows = [r for r in rows if r[cond]] if idx is None else [rows[k] for k in idx]
    return chain(np.sum([r[cond]['C'] for r in rows], 0), np.sum([r[cond]['occ'] for r in rows], 0))

rng = np.random.default_rng(2026); OUT = {}
SC = ('J', 'EPR', 'A', 'ES_EQ', 'EW_EQ')
for e in ('E2', 'E1'):
    O = {}; G = {r: [x for x in data[e][r] if x['rec'] and x['base']] for r in ('depr', 'ctrl')}
    for r in ('depr', 'ctrl'):
        O[r] = {cond: pooled(G[r], cond) for cond in ('base', 'rec')}
    boots = {k: [] for k in SC}; bP = []
    for _ in range(2000):
        ch = {}
        for r in ('depr', 'ctrl'):
            idx = rng.integers(len(G[r]), size=len(G[r])); ch[r] = {cond: pooled(G[r], cond, idx) for cond in ('base', 'rec')}
        for k in SC:
            boots[k].append([ch[r][cond][k] for r in ('depr', 'ctrl') for cond in ('base', 'rec')])
        bP.append([np.log(np.asarray(ch[r]['rec']['P']) / np.asarray(ch[r]['base']['P'])) for r in ('depr', 'ctrl')])
    O['ci'] = {k: np.percentile(np.asarray(v), [2.5, 97.5], axis=0).tolist() for k, v in boots.items()}   # cols: dB dR cB cR
    O['did_ci'] = {k: np.percentile([(b[1] - b[0]) - (b[3] - b[2]) for b in v], [2.5, 97.5]).tolist() for k, v in boots.items()}
    bP = np.asarray(bP); O['logratio_P_ci'] = np.percentile(bP, [2.5, 97.5], axis=0).tolist()
    # per-fly Deltas
    def pf(row, cond, key):
        m = row[cond]
        if key in ('J', 'EPR', 'c'): return m[key]
        if key.startswith('occ'): return m['occ']['QWS'.index(key[-1])] / m['minutes']
        if key.startswith('P_'):
            Cm = np.asarray(m['C']); i, j = 'QWS'.index(key[2]), 'QWS'.index(key[3]); return Cm[i, j] / Cm[i].sum() if Cm[i].sum() else np.nan
        v = m[key]; return float(np.mean(v)) if v else np.nan
    keys = ['J', 'EPR', 'c', 'occS', 'occQ', 'occW', 'P_SW', 'P_SQ', 'P_QS', 'P_QW', 'P_WS', 'P_WQ', 'sleep_bouts', 'wake_bouts', 'Q_runs', 'W_runs']
    rows = []
    for k in keys:
        dd = {r: np.array([pf(x, 'rec', k) - pf(x, 'base', k) for x in G[r]], float) for r in G}
        a, b = (np.round(dd[r][np.isfinite(dd[r])], 10) for r in ('depr', 'ctrl'))
        p = mannwhitneyu(a, b).pvalue
        med = {r: {cond: float(np.nanmedian([pf(x, cond, k) for x in G[r]])) for cond in ('base', 'rec')} for r in G}
        rows.append(dict(key=k, med=med, dD=float(np.median(a)), dC=float(np.median(b)), pD=float(wilcoxon(a).pvalue) if np.any(a) else 1.0,
                         pC=float(wilcoxon(b).pvalue) if np.any(b) else 1.0, p=float(p), cliff=float(2 * mannwhitneyu(a, b).statistic / (len(a) * len(b)) - 1)))
    for rr, h in zip(rows, M.holm([r['p'] for r in rows])): rr['holm_orientation'] = float(h)
    O['perfly'] = rows; O['n'] = {r: len(G[r]) for r in G}
    O['bouts'] = {r: {cond: {k: sum((x[cond][k] for x in G[r]), []) for k in ('sleep_bouts', 'wake_bouts', 'Q_runs', 'W_runs')} for cond in ('base', 'rec')} for r in G}
    def hcourse(r, which):
        out = []
        for h in range(len(HOURS[e])):
            v = [x[which][h] for x in G[r] if x[which][h]]
            if not v: out.append(None); continue
            Cm = np.sum([u['C'] for u in v], 0); Pm = Cm / Cm.sum(1, keepdims=True)
            out.append(dict(sleep=float(np.mean([u['sleep'] for u in v])), P_SW=float(Pm[S, W]), P_WS=float(Pm[W, S]), P_SQ=float(Pm[S, Q]), P_QS=float(Pm[Q, S])))
        return out
    O['hourly'] = {r: {'rec': hcourse(r, 'hrec'), 'base': hcourse(r, 'hbase')} for r in G}; O['hours'] = HOURS[e]
    OUT[e] = O
json.dump(OUT, open('depr31/s32_recovery.json', 'w'), default=float)
for e in ('E2', 'E1'):
    O = OUT[e]; print('=====', e, O['n'])
    for r in ('depr', 'ctrl'):
        for cond in ('base', 'rec'):
            ch = O[r][cond]; print(f"  {r} {cond}: J {ch['J']:.3f} EPR {ch['EPR']:.3f} A {ch['A']:.2f} occ QWS {np.round(ch['occ'], 3)} ES-EQ {ch['ES_EQ']:.2f} EW-EQ {ch['EW_EQ']:.2f} esc QWS {np.round(ch['esc'], 4)}")
    print('  pooled CI cols dB dR cB cR:', {k: np.round(v, 3).tolist() for k, v in O['ci'].items()})
    print('  DiD CI:', {k: np.round(v, 3).tolist() for k, v in O['did_ci'].items()})
    for r in ('depr', 'ctrl'):
        print('  P', r, 'base', np.round(O[r]['base']['P'], 4).tolist(), 'rec', np.round(O[r]['rec']['P'], 4).tolist())
    for rr in O['perfly']:
        print(f"  {rr['key']:12s} dep {rr['med']['depr']['base']:.4g}->{rr['med']['depr']['rec']:.4g} (pD {rr['pD']:.2g}) ctl {rr['med']['ctrl']['base']:.4g}->{rr['med']['ctrl']['rec']:.4g} (pC {rr['pC']:.2g}) | cliff {rr['cliff']:+.2f} p {rr['p']:.2g} holm {rr['holm_orientation']:.2g}")
