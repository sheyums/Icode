# PRESPEC 34 addendum B: J, A, EPR at 4-h, 2-h and 1-h windows; baseline = PRE + POST counts; E2 deprived flies.
import sys, os, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import sqw31 as M
import planB_20x as P20
ROOT = sys.argv[1]; Q, W, S = 0, 1, 2; E2S = M.E2_END_MIN
SCALES = {'4 h': [(E2S, 1440)], '2 h': [(E2S, 1320), (1320, 1440)], '1 h': [(E2S, 1260), (1260, 1320), (1320, 1380), (1380, 1440)]}
def counts(rec, ws):
    ws = [w for w in ws if rec.ok(w)]
    if not ws: return np.zeros((3, 3))
    m = np.zeros(len(rec.y), bool)
    for d, lo, hi in ws: m[d * 1440 + lo: d * 1440 + hi] = True
    return P20.pair_counts_all(rec.y, m)
rows = []
for f in sorted(glob.glob('depr31/flies/*.json')):
    f = json.load(open(f))
    if not (f['E1'] and f['E2'] and f['E2']['role'] == 'depr'): continue
    c, i = f['cohort'], f['id']
    p1 = [p for p in glob.glob(os.path.join(ROOT, M.E1_FOLD[c], '*')) if M.ident(p) == i][0]
    p2 = [p for p in glob.glob(os.path.join(ROOT, M.FOLD[('E2', 'depr')], '*')) if M.ident(p) == i][0]
    r1 = M.Rec(np.loadtxt(p1).astype(int), 0, f['refs']); r2 = M.Rec(np.loadtxt(p2).astype(int), M.E2_START, f['refs'])
    row = {}
    for sc, ws in SCALES.items():
        for k, (lo, hi) in enumerate(ws):
            row[(sc, k, 'rec')] = counts(r2, [(0, lo, hi)])
            row[(sc, k, 'base')] = counts(r1, [(0, lo, hi), (1, lo, hi)]) + counts(r2, [(1, lo, hi), (2, lo, hi)])
    rows.append(row)
def chain(C):
    P = C / C.sum(1, keepdims=True)
    w, v = np.linalg.eig(P.T); pi = np.real(v[:, np.argmin(abs(w - 1))]); pi /= pi.sum(); F = pi[:, None] * P
    J = (F[S, W] - F[W, S]) * 60; A = np.log(P[W, Q] * P[Q, S] * P[S, W] / (P[W, S] * P[S, Q] * P[Q, W]))
    return dict(J=J, A=A, EPR=J * A)
def stats(idx):
    o = {}
    for sc, ws in SCALES.items():
        for k in range(len(ws)):
            for cond in ('base', 'rec'): o[(sc, k, cond)] = chain(np.sum([rows[j][(sc, k, cond)] for j in idx], 0))
        L = np.array([hi - lo for lo, hi in ws], float); L /= L.sum()
        for cond in ('base', 'rec'): o[(sc, 'tavg', cond)] = float(np.sum(L * [o[(sc, k, cond)]['EPR'] for k in range(len(ws))]))
    return o
n = len(rows); rng = np.random.default_rng(2030); pt = stats(range(n)); bs = [stats(rng.integers(n, size=n)) for _ in range(1000)]
out = {'n': n, 'scales': {}}
for sc, ws in SCALES.items():
    L = []
    for k, (lo, hi) in enumerate(ws):
        e = {'lo': lo / 60, 'hi': hi / 60}
        for cond in ('base', 'rec'):
            for q in ('J', 'A', 'EPR'):
                e[f'{q}_{cond}'] = float(pt[(sc, k, cond)][q]); e[f'{q}_{cond}_ci'] = np.percentile([b[(sc, k, cond)][q] for b in bs], [2.5, 97.5]).tolist()
        for q in ('J', 'A', 'EPR'):
            e[f'{q}_diff_ci'] = np.percentile([b[(sc, k, 'rec')][q] - b[(sc, k, 'base')][q] for b in bs], [2.5, 97.5]).tolist()
        L.append(e)
    tav = {cond: pt[(sc, 'tavg', cond)] for cond in ('base', 'rec')}
    tav.update({cond + '_ci': np.percentile([b[(sc, 'tavg', cond)] for b in bs], [2.5, 97.5]).tolist() for cond in ('base', 'rec')})
    tav['diff_ci'] = np.percentile([b[(sc, 'tavg', 'rec')] - b[(sc, 'tavg', 'base')] for b in bs], [2.5, 97.5]).tolist()
    out['scales'][sc] = dict(windows=L, tavg_EPR=tav)
json.dump(out, open('depr31/s34_scales.json', 'w'), default=float)
print('flies', n)
for sc, o in out['scales'].items():
    for e in o['windows']:
        print(f"{sc} ZT{e['lo']:.2f}-{e['hi']:.0f}: " + '  '.join(f"{q} base {e[q+'_base']:+.2f} rec {e[q+'_rec']:+.2f} diff {np.round(e[q+'_diff_ci'],2).tolist()}" for q in ('J', 'A', 'EPR')))
    t = o['tavg_EPR']; print(f"   {sc} time-avg EPR base {t['base']:.3f} {np.round(t['base_ci'],2).tolist()} rec {t['rec']:.3f} {np.round(t['rec_ci'],2).tolist()} diff {np.round(t['diff_ci'],2).tolist()}")
