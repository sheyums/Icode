# PRESPEC 31 (+ Amendments A, B): controlled deprivation, two experiments, deprived vs undisturbed controls.
# Stage 1 (per fly, resumable): python3 -I sqw31.py flies <data root>
# Stage 2 (statistics):          python3 -I sqw31.py stats
import sys, os, glob, re, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sqw_ref as R
import planB_20x as P20
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon
DAY = 86400; HALF = 43200; Q, W, S = 0, 1, 2
OUT = os.path.join(HERE, 'depr31'); FLY = os.path.join(OUT, 'flies'); os.makedirs(FLY, exist_ok=True)
T = json.load(open(os.path.join(OUT, 'timing.json')))
E2_START = int(round(T['E2']['start_ZT_h'] * 3600))                       # ZT seconds of E2's first sample
E2_END_MIN = int(round(T['E2']['end_of_deprivation_ZT_h'] * 60))          # ZT minute recovery starts (day 0)
FOLD = {('E1', 'depr'): 'group1 depr', ('E1', 'ctrl'): 'group2 control',
        ('E2', 'depr'): 'group2 depr', ('E2', 'ctrl'): 'group1 control'}
COHORT = {('E1', 'depr'): 1, ('E1', 'ctrl'): 2, ('E2', 'depr'): 2, ('E2', 'ctrl'): 1}
E1_FOLD = {1: 'group1 depr', 2: 'group2 control'}

# ---- windows: list of (day, lo_min, hi_min) on the ZT-aligned day grid --------------------------------------
WIN = {'E1': dict(R0=[(3, 0, 360)], L1=[(3, 0, 360)], RD1=[(3, 0, 1440)], RD2=[(4, 0, 1440)]),
       'E2': dict(R0=[(0, E2_END_MIN, 1440)], L1=[(1, 0, 360)], RD1=[(1, 0, 1440)], RD2=[(2, 0, 1440)])}
def base_win(w):                                   # Amendment B: windows overlapping ZT15-24 -> days 0-1
    lo, hi = w[0][1], w[0][2]
    days = (0, 1) if hi > 900 else (0, 1, 2)
    return [(d, lo, hi) for d in days]

def ident(f):
    return int(re.search(r'(depr|normal)(\d+)\.txt', os.path.basename(f)).group(2))

def death_cut(x):
    z = np.r_[0, (x == 0).astype(int), 0]; ch = np.flatnonzero(np.diff(z))
    for s, e in zip(ch[0::2], ch[1::2]):
        if e - s >= 43200: return max(0, s - DAY), s
    return len(x), None

class Rec:
    """A record on the ZT clock: start = ZT second of its first sample (day 0)."""
    def __init__(self, x, start, refs):
        cut, dead = death_cut(x); x = x[:cut]; self.dead_at = dead; self.n = len(x); self.start = start
        nd = int(np.ceil((start + len(x)) / DAY)); L = nd * DAY; self.ndays = nd
        self.valid = np.zeros(L, bool); self.valid[start:start + len(x)] = True
        self.sl = np.zeros(L, bool); self.bouts = [(s + start, n) for s, n in R.sleep_bouts(x, True)]
        for s, n in self.bouts: self.sl[s:s + n] = True
        xa = np.zeros(L); xa[start:start + len(x)] = x
        nm = L // 60; self.act = (xa > 0).reshape(nm, 60).mean(1)
        vmin = self.valid.reshape(nm, 60).all(1); ssec = self.sl.reshape(nm, 60).sum(1)
        y = np.full(nm, W); y[ssec >= 30] = S
        for m in np.flatnonzero(ssec < 30):
            r = refs['light'] if (m % 1440) < 720 else refs['dark']
            if np.isnan(r): y[m] = -1
            elif self.act[m] < 0.5 * r: y[m] = Q
        y[~vmin] = -1; self.y = y; self.vmin = vmin

    def ok(self, w):           # a window counts only if it is fully recorded
        d, lo, hi = w; return d < self.ndays and self.vmin[d * 1440 + lo: d * 1440 + hi].all()

    def readouts(self, wins):
        wins = [w for w in wins if self.ok(w)]
        if not wins: return None
        secs = [(d * DAY + lo * 60, d * DAY + hi * 60) for d, lo, hi in wins]
        msk = np.zeros(len(self.y), bool)
        for d, lo, hi in wins: msk[d * 1440 + lo: d * 1440 + hi] = True
        def amount(bouts): return float(np.mean([sum(max(0, min(s + n, b) - max(s, a)) for s, n in bouts) / 60 for a, b in secs]))
        L25 = [b for b in self.bouts if b[1] >= 1500]; L30 = [b for b in self.bouts if b[1] >= 1800]
        start_in = lambda b: any(a <= b[0] < c for a, c in secs)
        st = [b for b in self.bouts if start_in(b)]; lst = [b for b in L25 if start_in(b)]
        pooled = lambda bouts: sum(sum(max(0, min(s + n, b) - max(s, a)) for s, n in bouts) for a, b in secs)
        def exit_w(b):
            m = (b[0] + b[1]) // 60
            while m < len(self.y) and (self.y[m] == S or self.y[m] < 0): m += 1
            return None if m >= len(self.y) else int(self.y[m] == W)
        def entry_q(b):
            m = b[0] // 60 - 1
            while m >= 0 and (self.y[m] == S or self.y[m] < 0): m -= 1
            return None if m < 0 else int(self.y[m] == Q)
        ex = [v for v in map(exit_w, lst) if v is not None]; en = [v for v in map(entry_q, lst) if v is not None]
        cyc = P20.readouts(self.y, msk); C = P20.pair_counts_all(self.y, msk)
        tp = {}
        for i, a in ((Q, 'Q'), (W, 'W'), (S, 'S')):
            for j, b in ((Q, 'Q'), (W, 'W'), (S, 'S')):
                if i != j: tp[f'{a}{b}'] = float(C[i, j] / C[i].sum()) if C[i].sum() > 0 else np.nan
        wk = msk & ((self.y == Q) | (self.y == W))
        allp = pooled(self.bouts)
        return dict(nwin=len(wins), sleep=float(np.mean([self.sl[a:b].sum() / 60 for a, b in secs])),
                    L25=amount(L25), L30=amount(L30), share=float(pooled(L25) / allp) if allp > 0 else np.nan,
                    dur=float(np.mean([n for _, n in st]) / 60) if st else np.nan, nbouts=len(st) / len(wins),
                    exitW=float(np.mean(ex)) if ex else np.nan, entryQ=float(np.mean(en)) if en else np.nan,
                    c=cyc['c'], J=cyc['J'], EPR=cyc['EPR'], kind=cyc['kind'],
                    wakeact=float(np.median(self.act[wk])) if wk.any() else np.nan, **{'P_' + k: v for k, v in tp.items()})

def refs_from_E1(x):
    seg = x[:2 * DAY + 15 * 3600]; ev = R.wake_bout_events(seg, R.sleep_bouts(seg, True))
    return {'light': R.wake_reference(ev, 0), 'dark': R.wake_reference(ev, 1)}

def fly_job(args):
    root, cohort, fid = args
    out = os.path.join(FLY, f'c{cohort}_{fid:02d}.json')
    if os.path.exists(out): return out
    f1 = glob.glob(os.path.join(root, E1_FOLD[cohort], '*'))
    f1 = [f for f in f1 if ident(f) == fid]
    res = dict(cohort=cohort, id=fid, E1=None, E2=None)
    if not f1:
        json.dump(res, open(out, 'w')); return out
    x1 = np.loadtxt(f1[0]).astype(int); refs = refs_from_E1(x1[:death_cut(x1)[0]])
    r1 = Rec(x1, 0, refs); res['refs'] = refs; res['E1_dead_at'] = r1.dead_at
    role1 = 'depr' if cohort == 1 else 'ctrl'
    def block(rec_r, rec_b, exp):
        d = {}
        for name, w in WIN[exp].items():
            d[name] = dict(rec=rec_r.readouts(w), base=rec_b.readouts(base_win(w)))
        return d
    res['E1'] = dict(role=role1, win=block(r1, r1, 'E1'),
                     perday={str(k): r1.readouts([(k, 0, 1440)]) for k in range(r1.ndays)},
                     comp=dict(dep=r1.readouts([(2, 900, 1440)]), base=r1.readouts([(0, 900, 1440), (1, 900, 1440)])))
    role2 = 'ctrl' if cohort == 1 else 'depr'
    f2 = [f for f in glob.glob(os.path.join(root, FOLD[('E2', role2)], '*')) if ident(f) == fid]
    if f2:
        x2 = np.loadtxt(f2[0]).astype(int); r2 = Rec(x2, E2_START, refs); res['E2_dead_at'] = r2.dead_at
        sl_comp = r2.sl[E2_START: E2_END_MIN * 60].sum() / 60
        res['E2'] = dict(role=role2, win=block(r2, r1, 'E2'),
                         perday={str(k): r2.readouts([(k, 0, 1440)]) for k in range(r2.ndays)},
                         comp=dict(sleep_during_recorded_dep=float(sl_comp), minutes=E2_END_MIN - E2_START // 60))
    json.dump(res, open(out, 'w'), default=float)
    return out

# ---------------------------------------------------------------- statistics
def holm(ps):
    ps = np.asarray(ps, float); o = np.argsort(ps); a = np.empty(len(ps)); run = 0
    for j, i in enumerate(o): run = max(run, min(1, (len(ps) - j) * ps[i])); a[i] = run
    return a

def compare(dD, dC, rng):
    a = np.round(np.asarray([v for v in dD if np.isfinite(v)]), 10); b = np.round(np.asarray([v for v in dC if np.isfinite(v)]), 10)
    if len(a) < 3 or len(b) < 3: return dict(nD=len(a), nC=len(b), p=np.nan)
    U = mannwhitneyu(a, b, alternative='two-sided'); cliff = 2 * U.statistic / (len(a) * len(b)) - 1
    bs = [np.median(a[rng.integers(len(a), size=len(a))]) - np.median(b[rng.integers(len(b), size=len(b))]) for _ in range(2000)]
    wD = wilcoxon(a).pvalue if np.any(a != 0) else 1.0; wC = wilcoxon(b).pvalue if np.any(b != 0) else 1.0
    return dict(nD=len(a), nC=len(b), medD=float(np.median(a)), medC=float(np.median(b)),
                diff=float(np.median(a) - np.median(b)), ci=[float(v) for v in np.percentile(bs, [2.5, 97.5])],
                cliff=float(cliff), p=float(U.pvalue), p_withinD=float(wD), p_withinC=float(wC))

def delta(fl, exp, role, win, key):
    out = []
    for f in fl:
        e = f.get(exp)
        if not e or e['role'] != role: continue
        r, b = e['win'][win]['rec'], e['win'][win]['base']
        out.append(np.nan if (r is None or b is None or r[key] is None or b[key] is None) else r[key] - b[key])
    return np.array(out, float)

FAMILIES = {
    'gate': [('R0', 'sleep')],
    'H': [('RD1', 'L25'), ('RD1', 'dur'), ('L1', 'sleep')],
    'C': [('L1', 'c'), ('L1', 'J'), ('L1', 'EPR')],
    'P': [('L1', 'P_QS'), ('L1', 'wakeact')],
    'secondary': [('RD2', 'L25'), ('RD1', 'L30'), ('RD1', 'share'), ('RD1', 'exitW'), ('RD1', 'entryQ'),
                  ('L1', 'P_WS'), ('L1', 'P_WQ'), ('L1', 'P_QW'), ('L1', 'P_SQ'), ('L1', 'P_SW')],
    'descriptive_R0': [('R0', k) for k in ('c', 'J', 'EPR', 'P_QS', 'P_QW', 'P_WQ', 'P_WS', 'P_SQ', 'P_SW', 'wakeact', 'L25')]}
PRED = {('L1', 'P_QS'): +1, ('L1', 'wakeact'): -1}

def stats():
    fl = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(FLY, '*.json')))]
    rng = np.random.default_rng(2026); out = {}
    for exp in ('E1', 'E2'):
        O = {}
        for fam, items in FAMILIES.items():
            rows = []
            for win, key in items:
                r = compare(delta(fl, exp, 'depr', win, key), delta(fl, exp, 'ctrl', win, key), rng); r.update(win=win, key=key); rows.append(r)
            if fam not in ('descriptive_R0', 'gate'):
                hp = holm([r['p'] if np.isfinite(r['p']) else 1.0 for r in rows])
                for r, h in zip(rows, hp): r['holm'] = float(h)
            if fam == 'P':
                for r in rows: r['confirmed'] = bool(r['holm'] < 0.05 and np.sign(r['diff']) == PRED[(r['win'], r['key'])])
            if fam == 'gate':
                r = rows[0]; r['pass'] = bool(r['p'] < 0.05 and r['diff'] > 0)
            O[fam] = rows
        # counts of flies and "no cycle" kinds in L1
        O['n'] = {role: sum(1 for f in fl if f.get(exp) and f[exp]['role'] == role) for role in ('depr', 'ctrl')}
        O['dead'] = [(f['cohort'], f['id']) for f in fl if f.get(exp) and f.get(exp + '_dead_at') is not None]
        O['kinds_L1'] = {role: [f[exp]['win']['L1']['rec']['kind'] for f in fl if f.get(exp) and f[exp]['role'] == role and f[exp]['win']['L1']['rec']] for role in ('depr', 'ctrl')}
        # per-day medians (descriptive)
        O['perday'] = {role: {k: {d: float(np.nanmedian([f[exp]['perday'][d][k] for f in fl if f.get(exp) and f[exp]['role'] == role and f[exp]['perday'].get(d)])) for d in sorted({d for f in fl if f.get(exp) for d in f[exp]['perday']}, key=int)
                                  if any(f.get(exp) and f[exp]['role'] == role and f[exp]['perday'].get(d) for f in fl)} for k in ('sleep', 'L25', 'nbouts', 'dur')} for role in ('depr', 'ctrl')}
        out[exp] = O
    # compliance and dose-response (E1)
    dep = [f for f in fl if f.get('E1') and f['E1']['role'] == 'depr']; ctl = [f for f in fl if f.get('E1') and f['E1']['role'] == 'ctrl']
    def slept(f): c = f['E1']['comp']; return (c['dep']['sleep'] if c['dep'] else np.nan, c['base']['sleep'] if c['base'] else np.nan)
    sd = np.array([slept(f) for f in dep]); sc = np.array([slept(f) for f in ctl])
    lost = sd[:, 1] - sd[:, 0]
    out['E1']['compliance'] = dict(dep_sleep_during=float(np.nanmedian(sd[:, 0])), dep_sleep_base=float(np.nanmedian(sd[:, 1])),
                                   ctrl_sleep_same_night=float(np.nanmedian(sc[:, 0])), ctrl_sleep_base=float(np.nanmedian(sc[:, 1])),
                                   lost_median=float(np.nanmedian(lost)), lost_range=[float(np.nanmin(lost)), float(np.nanmax(lost))])
    dose = {}
    for win, key in (('R0', 'sleep'), ('RD1', 'L25'), ('L1', 'J'), ('L1', 'c')):
        dl = delta(dep, 'E1', 'depr', win, key); g = np.isfinite(dl) & np.isfinite(lost)
        rho, p = spearmanr(np.round(lost[g], 10), np.round(dl[g], 10)); dose[f'{win}_{key}'] = dict(n=int(g.sum()), rho=float(rho), p=float(p))
    out['E1']['dose'] = dose
    d2 = [f for f in fl if f.get('E2') and f['E2']['role'] == 'depr']; c2 = [f for f in fl if f.get('E2') and f['E2']['role'] == 'ctrl']
    out['E2']['compliance'] = dict(minutes=d2[0]['E2']['comp']['minutes'],
                                   dep_sleep_during=float(np.median([f['E2']['comp']['sleep_during_recorded_dep'] for f in d2])),
                                   ctrl_sleep_during=float(np.median([f['E2']['comp']['sleep_during_recorded_dep'] for f in c2])))
    # carry-over (descriptive): cohort 1 as E2 control vs cohort 2 as E1 control
    co = []
    for win, key in (('L1', 'sleep'), ('RD1', 'L25'), ('L1', 'c'), ('L1', 'J'), ('L1', 'EPR'), ('L1', 'P_QS'), ('L1', 'wakeact')):
        r = compare(delta(fl, 'E2', 'ctrl', win, key), delta(fl, 'E1', 'ctrl', win, key), rng); r.update(win=win, key=key); co.append(r)
    out['carryover_c1E2ctrl_vs_c2E1ctrl'] = co
    json.dump(out, open(os.path.join(OUT, 's31_depr.json'), 'w'), indent=1, default=float)
    return out

if __name__ == '__main__':
    if sys.argv[1] == 'flies':
        root = sys.argv[2]; jobs = set()
        for (exp, role), fold in FOLD.items():
            for f in glob.glob(os.path.join(root, fold, '*')): jobs.add((root, COHORT[(exp, role)], ident(f)))
        from multiprocessing import Pool
        with Pool(4) as pool:
            for i, o in enumerate(pool.imap_unordered(fly_job, sorted(jobs))): pass
        print('flies done', len(jobs))
    else:
        o = stats(); print(json.dumps({e: {k: o[e][k] for k in ('n', 'dead')} for e in ('E1', 'E2')}))
