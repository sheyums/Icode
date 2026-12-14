# PRESPEC 31 Stage T: lights from CONTROL flies' activity; E2 start ZT and end of deprivation.
# Usage: python3 -I sqw31_timing.py <data root with the four folders>
import sys, os, glob, json, numpy as np
ROOT = sys.argv[1]; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'depr31'); os.makedirs(OUT, exist_ok=True)
DAY = 86400

def act_minutes(folder):
    fl = sorted(glob.glob(os.path.join(ROOT, folder, '*')))
    X = [np.loadtxt(f) for f in fl]; n = min(len(x) for x in X) // 60
    return np.mean([(x[:n * 60] > 0).reshape(n, 60).mean(1) for x in X], 0), len(fl)

def rise(a, k=10):
    r = np.full(len(a), np.nan)
    for m in range(k, len(a) - k): r[m] = a[m:m + k].mean() - a[m - k:m].mean()
    return r

def locate(a, expected_min, half=90):
    r = rise(a); out = []
    for e in expected_min:
        lo, hi = max(10, e - half), min(len(a) - 10, e + half + 1)
        if hi - lo < half: continue
        out.append(int(lo + np.nanargmax(r[lo:hi]) - e))
    return out

res = {}
# E1: controls = "group2 control", start expected ZT0
a1, n1 = act_minutes('group2 control'); L = len(a1)
exp1 = [m for m in range(720, L, 720)]            # every lights-off (ZT12) and lights-on (ZT0) after the start
off1 = locate(a1, exp1); res['E1'] = dict(n_controls=n1, offsets_min=off1, median=float(np.median(off1)),
                                          pass_10min=bool(all(abs(o) <= 10 for o in off1)))
# E2: controls = "group1 control", start expected ZT18 -> first lights-on at +360 min
a2, n2 = act_minutes('group1 control'); L2 = len(a2)
exp2 = [m for m in range(360, L2, 720)]
off2 = locate(a2, exp2); d = float(np.median(off2))
start_zt_min = (1440 - (360 + d)) % 1440
res['E2'] = dict(n_controls=n2, offsets_min=off2, median=d, start_ZT_h=start_zt_min / 60)
# E2 end of deprivation: deprived = "group2 depr"
ad, nd = act_minutes('group2 depr'); n = min(len(ad), len(a2))
hit = [m for m in range(min(180, n)) if ad[m] > 3 * a2[m]]
end_min = (max(hit) + 1) if hit else None
res['E2'].update(n_deprived=nd, end_of_deprivation_min_after_start=end_min,
                 end_of_deprivation_ZT_h=None if end_min is None else (start_zt_min + end_min) / 60,
                 minutes_above_3x=len(hit))
json.dump(res, open(os.path.join(OUT, 'timing.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
