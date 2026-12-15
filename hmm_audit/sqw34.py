# PRESPEC 34 (POST HOC): branches of A and state depths, 2-h bins over 6 h of recovery, E2 deprived flies.
# Usage: python3 -I sqw34.py <data root>
import sys, os, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import sqw31 as M
import planB_20x as P20
ROOT = sys.argv[1]; Q, W, S = 0, 1, 2; E2S = M.E2_END_MIN
BINS = [('ZT20–22', 0, E2S, 1320), ('ZT22–24', 0, 1320, 1440), ('ZT0–2', 1, 0, 120)]
def wins(b, cond):
    _, d, lo, hi = b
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
    rows.append({(k, cond): counts(R[wins(b, cond)[0]], wins(b, cond)[1]) for k, b in enumerate(BINS) for cond in ('pre', 'rec', 'post')})

lg = lambda p: np.log(p / (1 - p))
def summ(C):
    C = np.asarray(C, float)
    bQ = C[Q, S] / (C[Q, S] + C[Q, W]); bW = C[W, S] / (C[W, S] + C[W, Q]); bS = C[S, W] / (C[S, W] + C[S, Q])
    n = C.sum(1); P = C / n[:, None]
    w, v = np.linalg.eig(P.T); pi = np.real(v[:, np.argmin(abs(w - 1))]); pi /= pi.sum(); F = pi[:, None] * P
    return dict(lQ=lg(bQ), lS=lg(bS), lW=-lg(bW), A=lg(bQ) + lg(bS) - lg(bW), bQ=bQ, bW=bW, bS=bS,
                ES=-np.log(n[S] / n[Q]), EW=-np.log(n[W] / n[Q]), J=(F[S, W] - F[W, S]) * 60)
KEYS = ('lQ', 'lS', 'lW', 'A', 'bQ', 'bW', 'bS', 'ES', 'EW', 'J')
def pooled(idx, key):
    cs = [rows[j][key] for j in idx if rows[j][key] is not None]; return summ(np.sum(cs, 0))
n = len(rows); rng = np.random.default_rng(2028); out = {'n': n, 'bins': [b[0] for b in BINS], 'bin': []}
boots = []
for _ in range(2000):
    idx = rng.integers(n, size=n); boots.append({(k, c): pooled(idx, (k, c)) for k in range(3) for c in ('pre', 'rec', 'post')})
for k in range(3):
    o = {}
    for c in ('pre', 'rec', 'post'):
        pt = pooled(range(n), (k, c)); o[c] = pt
        o[c + '_ci'] = {q: np.nanpercentile([b[(k, c)][q] for b in boots], [2.5, 97.5]).tolist() for q in KEYS}
    for ref in ('pre', 'post'):
        o['rec-' + ref] = {q: o['rec'][q] - o[ref][q] for q in KEYS}
        o['rec-' + ref + '_ci'] = {q: np.nanpercentile([b[(k, 'rec')][q] - b[(k, ref)][q] for b in boots], [2.5, 97.5]).tolist() for q in KEYS}
    out['bin'].append(o)
json.dump(out, open('depr31/s34_bins.json', 'w'), default=float)
print('flies', n)
for k, o in enumerate(out['bin']):
    print('==', out['bins'][k])
    for q in ('lQ', 'lS', 'lW', 'A', 'ES', 'EW', 'J'):
        print(f"  {q:2s} pre {o['pre'][q]:+.2f} rec {o['rec'][q]:+.2f} post {o['post'][q]:+.2f} | rec-pre {o['rec-pre'][q]:+.2f} {np.round(o['rec-pre_ci'][q], 2).tolist()} rec-post {o['rec-post'][q]:+.2f} {np.round(o['rec-post_ci'][q], 2).tolist()}")
