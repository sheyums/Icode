# PRESPEC 33 addendum: hourly A and J with fly-bootstrap intervals (E2, ZT20-24).
import sys, os, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
sys.argv = [sys.argv[0], sys.argv[1]]
src = open('sqw33.py').read().split("rng = np.random.default_rng(2026)")[0]   # reuse loading and branch()
exec(src)
rng = np.random.default_rng(2027); out = {}
for r in ('depr', 'ctrl'):
    rows = [x for x in G['E2'][r] if all(x[c] is not None for c in CONDS)]; n = len(rows); out[r] = []
    for h in range(4):
        def pooled(idx, cond):
            cs = [rows[k]['hour'][cond][h] for k in idx if rows[k]['hour'][cond][h] is not None]
            return branch(np.sum(cs, 0))
        pt = {c: pooled(range(n), c) for c in CONDS}
        bs = [{c: pooled(idx, c) for c in CONDS} for idx in (rng.integers(n, size=n) for _ in range(1000))]
        row = {'hour': 20 + h}
        for k in ('A', 'J'):
            for c in CONDS:
                row[f'{k}_{c}'] = pt[c][k]; row[f'{k}_{c}_ci'] = np.nanpercentile([b[c][k] for b in bs], [2.5, 97.5]).tolist()
            row[f'{k}_rec-post_ci'] = np.nanpercentile([b['rec'][k] - b['post'][k] for b in bs], [2.5, 97.5]).tolist()
            row[f'{k}_rec-pre_ci'] = np.nanpercentile([b['rec'][k] - b['pre'][k] for b in bs], [2.5, 97.5]).tolist()
        out[r].append(row)
json.dump(out, open('depr31/s33_hourly_AJ.json', 'w'), default=float)
for r in out:
    for row in out[r]:
        print(r, 'ZT', row['hour'], ' '.join(f"{k} pre {row[k+'_pre']:+.2f} rec {row[k+'_rec']:+.2f} {np.round(row[k+'_rec_ci'],2).tolist()} post {row[k+'_post']:+.2f} | rec-post {np.round(row[k+'_rec-post_ci'],2).tolist()} rec-pre {np.round(row[k+'_rec-pre_ci'],2).tolist()}" for k in ('A', 'J')))
