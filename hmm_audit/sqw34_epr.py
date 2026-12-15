# PRESPEC 34 addendum: EPR in 4-h, 2-h and 1-h windows, E2 deprived flies, PRE / REC / POST.
import sys, os, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import sqw31 as M
import planB_20x as P20
ROOT = sys.argv[1]; Q, W, S = 0, 1, 2; E2S = M.E2_END_MIN
WINS = {'4h ZT20-24': (0, E2S, 1440), '2h ZT20-22': (0, E2S, 1320), '2h ZT22-24': (0, 1320, 1440), '2h ZT0-2': (1, 0, 120),
        '1h ZT20-21': (0, E2S, 1260), '1h ZT21-22': (0, 1260, 1320), '1h ZT22-23': (0, 1320, 1380), '1h ZT23-24': (0, 1380, 1440)}
def wins(w, cond):
    d, lo, hi = w
    if cond == 'rec': return 'r2', [(d, lo, hi)]
    if cond == 'pre': return 'r1', [(0, lo, hi), (1, lo, hi)]
    return 'r2', ([(1, lo, hi), (2, lo, hi)] if d == 0 else [(2, lo, hi)])
def counts(rec, ws):
    ws = [w for w in ws if rec.ok(w)]
    if not ws: return None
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
    R = {'r1': M.Rec(np.loadtxt(p1).astype(int), 0, f['refs']), 'r2': M.Rec(np.loadtxt(p2).astype(int), M.E2_START, f['refs'])}
    rows.append({(k, cond): counts(R[wins(w, cond)[0]], wins(w, cond)[1]) for k, w in WINS.items() for cond in ('pre', 'rec', 'post')})
def chain(C):
    C = np.asarray(C, float); P = C / C.sum(1, keepdims=True)
    w, v = np.linalg.eig(P.T); pi = np.real(v[:, np.argmin(abs(w - 1))]); pi /= pi.sum(); F = pi[:, None] * P
    J = (F[S, W] - F[W, S]) * 60; A = np.log(P[W, Q] * P[Q, S] * P[S, W] / (P[W, S] * P[S, Q] * P[Q, W]))
    E = sum((F[i, j] - F[j, i]) * np.log(F[i, j] / F[j, i]) for i in range(3) for j in range(i + 1, 3)) * 60
    return dict(J=J, A=A, EPR=E)
def pooled(idx, key): return chain(np.sum([rows[j][key] for j in idx if rows[j][key] is not None], 0))
n = len(rows); rng = np.random.default_rng(2029); HOURS = [k for k in WINS if k.startswith('1h')]; wts = np.array([58, 60, 60, 60]) / 238
def stats(idx):
    o = {(k, c): pooled(idx, (k, c)) for k in WINS for c in ('pre', 'rec', 'post')}
    for c in ('pre', 'rec', 'post'): o[('tavg', c)] = {'EPR': float(np.sum(wts * [o[(h, c)]['EPR'] for h in HOURS]))}
    return o
pt = stats(range(n)); bs = [stats(rng.integers(n, size=n)) for _ in range(1000)]
out = {}
for k in list(WINS) + ['tavg']:
    for c in ('pre', 'rec', 'post'):
        r = dict(pt[(k, c)]); r['EPR_ci'] = np.percentile([b[(k, c)]['EPR'] for b in bs], [2.5, 97.5]).tolist()
        out[f'{k}|{c}'] = r
    for ref in ('pre', 'post'):
        out[f'{k}|rec-{ref}_EPR_ci'] = np.percentile([b[(k, 'rec')]['EPR'] - b[(k, ref)]['EPR'] for b in bs], [2.5, 97.5]).tolist()
json.dump(out, open('depr31/s34_epr.json', 'w'), default=float)
print('flies', n)
for k in list(WINS) + ['tavg']:
    line = '  '.join(f"{c} EPR {out[f'{k}|{c}']['EPR']:.3f} [{out[f'{k}|{c}']['EPR_ci'][0]:.2f},{out[f'{k}|{c}']['EPR_ci'][1]:.2f}]" +
                     (f" (J {out[f'{k}|{c}']['J']:+.2f} A {out[f'{k}|{c}']['A']:+.2f} J*A {out[f'{k}|{c}']['J']*out[f'{k}|{c}']['A']:.3f})" if k != 'tavg' else '') for c in ('pre', 'rec', 'post'))
    print(f"{k:11s} {line} | rec-pre {np.round(out[f'{k}|rec-pre_EPR_ci'],2).tolist()} rec-post {np.round(out[f'{k}|rec-post_EPR_ci'],2).tolist()}")
