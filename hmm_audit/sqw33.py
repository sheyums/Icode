# PRESPEC 33 (POST HOC): recovery in branching ratios; PRE (E1 baseline) and POST (later days, same recording).
# Usage: python3 -I sqw33.py <data root>
import sys, os, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import sqw31 as M
import planB_20x as P20
from scipy.stats import mannwhitneyu, wilcoxon
ROOT = sys.argv[1]; Q, W, S = 0, 1, 2; E2S = M.E2_END_MIN; CONDS = ('pre', 'rec', 'post')
fl = [json.load(open(f)) for f in sorted(glob.glob('depr31/flies/*.json'))]

def counts(rec, wins):
    wins = [w for w in wins if rec.ok(w)]
    if not wins: return None
    m = np.zeros(len(rec.y), bool)
    for d, lo, hi in wins: m[d * 1440 + lo: d * 1440 + hi] = True
    return P20.pair_counts_all(rec.y, m)

WIN = {'E2': dict(pre=('r1', [(0, E2S, 1440), (1, E2S, 1440)]), rec=('r2', [(0, E2S, 1440)]), post=('r2', [(1, E2S, 1440), (2, E2S, 1440)])),
       'E1': dict(pre=('r1', [(d, 0, 240) for d in (0, 1, 2)]), rec=('r1', [(3, 0, 240)]), post=('r1', [(4, 0, 240), (5, 0, 240)]))}
HRS = [(0, h) for h in range(20, 24)] + [(1, h) for h in range(12)]
def hour_win(cond, d, h):
    lo = max(h * 60, E2S) if (d == 0 and h == 20) else h * 60
    if cond == 'rec': return 'r2', [(d, lo, h * 60 + 60)]
    if cond == 'pre': return 'r1', [(0, lo, h * 60 + 60), (1, lo, h * 60 + 60)] if d == 0 else [(0, h * 60, h * 60 + 60), (1, h * 60, h * 60 + 60)]
    return 'r2', [(1, lo, h * 60 + 60), (2, lo, h * 60 + 60)] if d == 0 else [(2, h * 60, h * 60 + 60)]

def branch(C):
    C = np.asarray(C, float)
    b = lambda a, c: C[a, c[0]] / (C[a, c[0]] + C[a, c[1]]) if (C[a, c[0]] + C[a, c[1]]) > 0 else np.nan
    bQ, bW, bS = b(Q, (S, W)), b(W, (S, Q)), b(S, (W, Q))
    lg = lambda p: np.log(p / (1 - p)) if 0 < p < 1 else np.nan
    if np.any(C.sum(1) == 0):
        return dict(bQ=bQ, bW=bW, bS=bS, A=lg(bQ) + lg(bS) - lg(bW), lQ=lg(bQ), lS=lg(bS), lW=-lg(bW) if np.isfinite(lg(bW)) else np.nan,
                    J=np.nan, dQ=np.nan, dW=np.nan, dS=np.nan)
    P = C / C.sum(1, keepdims=True); dwell = 1 / np.maximum(1 - np.diag(P), 1e-12)
    w, v = np.linalg.eig(P.T); pi = np.real(v[:, np.argmin(abs(w - 1))]); pi /= pi.sum(); F = pi[:, None] * P
    return dict(bQ=bQ, bW=bW, bS=bS, A=lg(bQ) + lg(bS) - lg(bW), lQ=lg(bQ), lS=lg(bS), lW=-lg(bW),
                J=(F[S, W] - F[W, S]) * 60, dQ=dwell[Q], dW=dwell[W], dS=dwell[S])
KEYS = ('bQ', 'bW', 'bS', 'A', 'lQ', 'lS', 'lW', 'J', 'dQ', 'dW', 'dS')

G = {e: {r: [] for r in ('depr', 'ctrl')} for e in ('E1', 'E2')}
for f in fl:
    if not f['E1']: continue
    c, i = f['cohort'], f['id']
    p1 = [p for p in glob.glob(os.path.join(ROOT, M.E1_FOLD[c], '*')) if M.ident(p) == i][0]
    R = {'r1': M.Rec(np.loadtxt(p1).astype(int), 0, f['refs'])}
    G['E1'][f['E1']['role']].append({cond: counts(R[WIN['E1'][cond][0]], WIN['E1'][cond][1]) for cond in CONDS})
    if f['E2']:
        p2 = [p for p in glob.glob(os.path.join(ROOT, M.FOLD[('E2', f['E2']['role'])], '*')) if M.ident(p) == i][0]
        R['r2'] = M.Rec(np.loadtxt(p2).astype(int), M.E2_START, f['refs'])
        row = {cond: counts(R[WIN['E2'][cond][0]], WIN['E2'][cond][1]) for cond in CONDS}
        row['hour'] = {cond: [counts(R[hour_win(cond, d, h)[0]], hour_win(cond, d, h)[1]) for d, h in HRS] for cond in CONDS}
        G['E2'][f['E2']['role']].append(row)

rng = np.random.default_rng(2026); OUT = {}
for e in ('E2', 'E1'):
    O = {}
    for r in ('depr', 'ctrl'):
        rows = [x for x in G[e][r] if all(x[c] is not None for c in CONDS)]; n = len(rows)
        pooled = lambda idx, cond: branch(np.sum([rows[k][cond] for k in idx], 0))
        pt = {cond: pooled(range(n), cond) for cond in CONDS}
        bs = []
        for _ in range(2000):
            idx = rng.integers(n, size=n); bs.append({cond: pooled(idx, cond) for cond in CONDS})
        ci = {cond: {k: np.nanpercentile([b[cond][k] for b in bs], [2.5, 97.5]).tolist() for k in KEYS} for cond in CONDS}
        dci = {f'rec-{ref}': {k: np.nanpercentile([b['rec'][k] - b[ref][k] for b in bs], [2.5, 97.5]).tolist() for k in KEYS} for ref in ('pre', 'post')}
        pf = {cond: [branch(x[cond]) for x in rows] for cond in CONDS}
        tests = {}
        for k in ('bQ', 'bW', 'bS', 'A', 'dQ', 'dW', 'dS'):
            for ref in ('pre', 'post'):
                d = np.array([a[k] - b[k] for a, b in zip(pf['rec'], pf[ref])], float); d = np.round(d[np.isfinite(d)], 10)
                tests[f'{k}_rec-{ref}'] = dict(n=len(d), med=float(np.median(d)), p=float(wilcoxon(d).pvalue) if np.any(d) else 1.0)
        O[r] = dict(n=n, pooled=pt, ci=ci, diff_ci=dci, perfly_med={cond: {k: float(np.nanmedian([p[k] for p in pf[cond]])) for k in KEYS} for cond in CONDS},
                    tests=tests, _pf=pf)
        if e == 'E2':
            O[r]['hourly'] = {cond: [branch(np.sum([x['hour'][cond][h] for x in rows if x['hour'][cond][h] is not None], 0)) for h in range(len(HRS))] for cond in CONDS}
    # deprived vs control change (per fly)
    did = {}
    for k in ('bQ', 'bW', 'bS', 'A'):
        for ref in ('pre', 'post'):
            a = [x[k] - y[k] for x, y in zip(O['depr']['_pf']['rec'], O['depr']['_pf'][ref])]; b = [x[k] - y[k] for x, y in zip(O['ctrl']['_pf']['rec'], O['ctrl']['_pf'][ref])]
            a, b = (np.round(np.array(v)[np.isfinite(v)], 10) for v in (a, b))
            did[f'{k}_rec-{ref}'] = dict(medD=float(np.median(a)), medC=float(np.median(b)), p=float(mannwhitneyu(a, b).pvalue))
    O['did'] = did
    for r in ('depr', 'ctrl'): del O[r]['_pf']
    bt = [(r, kk) for r in ('depr', 'ctrl') for kk in O[r]['tests'] if kk[:2] in ('bQ', 'bW', 'bS')]
    for (r, kk), h in zip(bt, M.holm([O[r]['tests'][kk]['p'] for r, kk in bt])): O[r]['tests'][kk]['holm_orientation'] = float(h)
    OUT[e] = O
OUT['hours'] = HRS
json.dump(OUT, open('depr31/s33_branching.json', 'w'), default=float)
for e in ('E2', 'E1'):
    print('=====', e)
    for r in ('depr', 'ctrl'):
        O = OUT[e][r]; print(' ', r, 'n', O['n'])
        for k in ('bQ', 'bW', 'bS', 'A', 'J', 'dQ', 'dW', 'dS'):
            s = '  '.join(f"{c} {O['pooled'][c][k]:.3f} [{O['ci'][c][k][0]:.3f},{O['ci'][c][k][1]:.3f}]" for c in CONDS)
            dd = '  '.join(f"rec-{ref} [{O['diff_ci']['rec-'+ref][k][0]:+.3f},{O['diff_ci']['rec-'+ref][k][1]:+.3f}]" for ref in ('pre', 'post'))
            print(f'    {k:3s} {s} | {dd}')
        for kk, t in O['tests'].items():
            if kk[:2] in ('bQ', 'bW', 'bS', 'A_'): print(f"    perfly {kk:12s} med {t['med']:+.3f} p {t['p']:.2g}" + (f" holm {t['holm_orientation']:.2g}" if 'holm_orientation' in t else ''))
    for kk, t in OUT[e]['did'].items(): print(f"  DiD {kk:12s} dep {t['medD']:+.3f} ctl {t['medC']:+.3f} p {t['p']:.2g}")
