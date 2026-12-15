# Results ledger (append-only). Code commit: fd9dcc9. PRESPEC commit: 37d2684. Date 2026-10-19.

## A (planned) emission degeneracy, L1 = sum|B1-B2|
- CS 594 windows/25 flies: L1<1e-6 0.678; <0.05 0.690; <0.2 0.690. Median B = [0 1; 0 1; 1 0].
- fumin 1466 windows/53 flies: L1<1e-6 0.993; <0.05 0.993; <0.2 0.993.
- Unplanned look at the rest: H1 emits like H3 (inactive) instead: CS 163/191 rounded, 31 exact; fumin 9/10 rounded, 8 exact.

## B (planned) identified set of Xn_pred / Yn_pred, exactly H1==H2 windows (inner bounds, grid)
- CS n=403: Xn undetermined 0.993, Yn 0.998; median interval Xn [-0.996,+0.993], Yn [-1,+1].
- fumin n=1456: Xn undetermined 1.000, Yn 1.000; median interval Xn [-0.997,+0.997], Yn [-1,+1].
- Spot checks: logL equal to 1e-6 under P and extreme P' (6/6 windows).
- Unplanned: fixed uniform pi0, extreme P' vs P logL difference in [-0.031, +0.683] nats (CS), 0.000 (fumin).
- Unplanned B13 (exact H1==H3 windows): CS n=31 Xn/Yn undetermined 1.000/1.000; fumin n=8 1.000/0.875.

## C (planned) Viterbi vs FFBS mean, within-window, raw R (no smoothing), M=200, 0 FFBS failures
- CS: Viterbi N32 1957 N312 1096 N23 1333 N213 1755 (Xn -0.282, Yn +0.137); FFBS 1623.0 1438.5 1102.6 1994.5 (Xn -0.060, Yn +0.288).
- fumin: Viterbi 5239 155 854 3433 (Xn -0.943, Yn +0.602); FFBS 4085.5 1312.4 399.7 3892.4 (Xn -0.514, Yn +0.814).
- Per-window Viterbi-FFBS N312: CS mean -0.58 median 0; fumin mean -0.79 median -0.64.

## 2026-10-19 — PRESPEC 2 (468b1bb); code committed with this entry
### A/B sss, per0
    
    === sss: 593 accepted windows, 57 flies
      A: L1 < 1e-06: 0.988  (586)
      A: L1 < 0.05: 0.988  (586)
      A: L1 < 0.2: 0.988  (586)
      A: median B rows: [[0.0, 1.0], [0.0, 1.0], [1.0, 0.0]]
      B: exactly-degenerate windows analysed: 586
      B: fitted Xn_pred  median -0.470;  identified interval median [-0.997, +0.997]
      B: fitted Yn_pred  median +1.000;  identified interval median [-1.000, +1.000]
      B: Xn undefined in all models: 0.000; Yn: 0.000
      B: Xn direction UNDETERMINED (interval contains 0): 1.000
      B: Yn direction UNDETERMINED (interval contains 0): 1.000
      B: Xn interval width median 1.995; Yn 2.000
      spot fly1 win2: logL P -26.896860 | P' -26.896860 | Xn_pred -0.470 -> +0.997
      spot fly2 win1: logL P -43.094730 | P' -43.094730 | Xn_pred -0.471 -> +0.997
      spot fly3 win1: logL P -8.952032 | P' -8.952032 | Xn_pred -0.406 -> +0.996
    
    === per0: 544 accepted windows, 25 flies
      A: L1 < 1e-06: 0.570  (310)
      A: L1 < 0.05: 0.599  (326)
      A: L1 < 0.2: 0.601  (327)
      A: median B rows: [[0.0, 1.0], [0.0, 1.0], [1.0, 0.0]]
      B: exactly-degenerate windows analysed: 310
      B: fitted Xn_pred  median +0.035;  identified interval median [-0.997, +0.994]
      B: fitted Yn_pred  median +0.985;  identified interval median [-1.000, +1.000]
      B: Xn undefined in all models: 0.000; Yn: 0.000
      B: Xn direction UNDETERMINED (interval contains 0): 1.000
      B: Yn direction UNDETERMINED (interval contains 0): 0.997
      B: Xn interval width median 1.989; Yn 2.000
      spot fly3 win1: logL P -125.517071 | P' -125.517071 | Xn_pred -1.000 -> +0.833
      spot fly6 win1: logL P -105.063022 | P' -105.063022 | Xn_pred -1.000 -> +1.000
      spot fly7 win1: logL P -119.261848 | P' -119.261848 | Xn_pred -0.263 -> +0.949
### C sss, per0 (0 FFBS failures)
    sss: Viterbi N32 1559 N312 64 N23 191 N213 971 Xn -0.921 Yn +0.671 | FFBS 1204.6 422.2 94.3 1071.5 Xn -0.481 Yn +0.838
    per0: Viterbi N32 1865 N312 1668 N23 2198 N213 1525 Xn -0.056 Yn -0.181 | FFBS 1676.2 1864.9 1896.3 1834.8 Xn +0.053 Yn -0.016
### D all genotypes
    
    CS     H1==H2: 403 windows
       Xn           invariant 0.000  sign determined 0.000  median width 1.99  undefined 3  | window-mean identified set [-0.992, +0.985]
       Yn           invariant 0.000  sign determined 0.002  median width 2.00  undefined 0  | window-mean identified set [-0.997, +0.990]
       Delta=Xn-Yn  invariant 0.000  sign determined 0.000  median width 3.77  undefined 3  | window-mean identified set [-1.882, +1.832]
       Sigma=Xn+Yn  invariant 0.058  sign determined 0.000  median width 3.95  undefined 3  | window-mean identified set [-1.732, +1.715]
       spot fly1 win1: fit: Xn -0.04 Yn +1.00 D -1.04 logL -113.6194 | maxD: Xn +0.96 Yn -0.90 D +1.86 logL -113.6194 | minD: Xn -0.97 Yn +0.90 D -1.87 logL -113.6194
       spot fly2 win1: fit: Xn -0.87 Yn +1.00 D -1.87 logL -50.1711 | maxD: Xn +0.98 Yn -1.00 D +1.98 logL -50.1711 | minD: Xn -0.97 Yn +1.00 D -1.97 logL -50.1711
       spot fly3 win1: fit: Xn -1.00 Yn +1.00 D -2.00 logL -95.2240 | maxD: Xn +1.00 Yn -1.00 D +2.00 logL -95.2240 | minD: Xn -1.00 Yn +1.00 D -2.00 logL -95.2240
    
    CS     H1==H3: 31 windows
       Xn           invariant 0.000  sign determined 0.000  median width 2.00  undefined 0  | window-mean identified set [-0.999, +0.999]
       Yn           invariant 0.000  sign determined 0.000  median width 1.99  undefined 0  | window-mean identified set [-0.995, +0.995]
       Delta=Xn-Yn  invariant 0.000  sign determined 0.000  median width 3.91  undefined 0  | window-mean identified set [-1.953, +1.953]
       Sigma=Xn+Yn  invariant 0.097  sign determined 0.000  median width 3.20  undefined 0  | window-mean identified set [-1.299, +1.286]
    
    fumin  H1==H2: 1456 windows
       Xn           invariant 0.000  sign determined 0.000  median width 1.99  undefined 0  | window-mean identified set [-0.997, +0.996]
       Yn           invariant 0.000  sign determined 0.000  median width 2.00  undefined 0  | window-mean identified set [-1.000, +1.000]
       Delta=Xn-Yn  invariant 0.000  sign determined 0.000  median width 3.78  undefined 0  | window-mean identified set [-1.886, +1.885]
       Sigma=Xn+Yn  invariant 0.021  sign determined 0.000  median width 2.72  undefined 0  | window-mean identified set [-1.332, +1.316]
       spot fly1 win5: fit: Xn -0.55 Yn +1.00 D -1.55 logL -40.8258 | maxD: Xn +0.99 Yn -0.93 D +1.92 logL -40.8258 | minD: Xn -0.99 Yn +0.96 D -1.95 logL -40.8258
       spot fly2 win12: fit: Xn -0.52 Yn +nan D +nan logL -9.0906 | maxD: Xn +0.88 Yn +nan D +nan logL -9.0906 | minD: Xn -0.88 Yn +nan D +nan logL -9.0906
       spot fly3 win2: fit: Xn -0.42 Yn +1.00 D -1.42 logL -26.5060 | maxD: Xn +0.83 Yn -1.00 D +1.83 logL -26.5060 | minD: Xn -0.87 Yn +1.00 D -1.87 logL -26.5060
    
    fumin  H1==H3: 8 windows
       Xn           invariant 0.000  sign determined 0.000  median width 2.00  undefined 0  | window-mean identified set [-1.000, +1.000]
       Yn           invariant 0.000  sign determined 0.000  median width 1.99  undefined 1  | window-mean identified set [-0.997, +0.997]
       Delta=Xn-Yn  invariant 0.000  sign determined 0.000  median width 3.94  undefined 1  | window-mean identified set [-1.973, +1.976]
       Sigma=Xn+Yn  invariant 0.286  sign determined 0.000  median width 1.63  undefined 1  | window-mean identified set [-0.703, +0.667]
    
    sss    H1==H2: 586 windows
       Xn           invariant 0.000  sign determined 0.000  median width 1.99  undefined 0  | window-mean identified set [-0.997, +0.997]
       Yn           invariant 0.000  sign determined 0.000  median width 2.00  undefined 0  | window-mean identified set [-1.000, +1.000]
       Delta=Xn-Yn  invariant 0.000  sign determined 0.000  median width 3.77  undefined 0  | window-mean identified set [-1.890, +1.889]
       Sigma=Xn+Yn  invariant 0.036  sign determined 0.000  median width 2.84  undefined 0  | window-mean identified set [-1.376, +1.363]
       spot fly1 win2: fit: Xn -0.42 Yn +1.00 D -1.42 logL -26.8969 | maxD: Xn +0.88 Yn -1.00 D +1.88 logL -26.8969 | minD: Xn -0.89 Yn +1.00 D -1.89 logL -26.8969
       spot fly2 win1: fit: Xn -0.49 Yn +1.00 D -1.49 logL -43.0947 | maxD: Xn +0.93 Yn -0.97 D +1.89 logL -43.0947 | minD: Xn -0.94 Yn +0.94 D -1.88 logL -43.0947
       spot fly3 win1: fit: Xn -0.43 Yn +nan D +nan logL -8.9520 | maxD: Xn +0.84 Yn +nan D +nan logL -8.9520 | minD: Xn -0.85 Yn +nan D +nan logL -8.9520
    
    sss    H1==H3: 7 windows
       Xn           invariant 0.000  sign determined 0.000  median width 2.00  undefined 0  | window-mean identified set [-1.000, +1.000]
       Yn           invariant 0.000  sign determined 0.000  median width 2.00  undefined 1  | window-mean identified set [-0.998, +0.998]
       Delta=Xn-Yn  invariant 0.000  sign determined 0.000  median width 3.95  undefined 1  | window-mean identified set [-1.957, +1.958]
       Sigma=Xn+Yn  invariant 0.000  sign determined 0.000  median width 2.37  undefined 1  | window-mean identified set [-1.229, +1.194]
    
    per0   H1==H2: 310 windows
       Xn           invariant 0.000  sign determined 0.000  median width 1.99  undefined 0  | window-mean identified set [-0.993, +0.986]
       Yn           invariant 0.000  sign determined 0.003  median width 2.00  undefined 0  | window-mean identified set [-0.993, +0.978]
       Delta=Xn-Yn  invariant 0.000  sign determined 0.000  median width 3.80  undefined 0  | window-mean identified set [-1.900, +1.845]
       Sigma=Xn+Yn  invariant 0.110  sign determined 0.013  median width 3.93  undefined 0  | window-mean identified set [-1.651, +1.616]
       spot fly1 win2: fit: Xn +0.07 Yn -0.80 D +0.87 logL -68.5570 | maxD: Xn +0.99 Yn -0.98 D +1.97 logL -68.5570 | minD: Xn -0.99 Yn +0.98 D -1.97 logL -68.5570
       spot fly2 win2: fit: Xn +0.44 Yn +0.57 D -0.13 logL -79.0173 | maxD: Xn +0.95 Yn -0.99 D +1.94 logL -79.0173 | minD: Xn -0.97 Yn +0.99 D -1.96 logL -79.0173
       spot fly3 win1: fit: Xn -1.00 Yn +1.00 D -2.00 logL -125.5171 | maxD: Xn +1.00 Yn -1.00 D +2.00 logL -125.5171 | minD: Xn -1.00 Yn +1.00 D -2.00 logL -125.5171
    
    per0   H1==H3: 75 windows
       Xn           invariant 0.000  sign determined 0.000  median width 2.00  undefined 0  | window-mean identified set [-0.999, +0.997]
       Yn           invariant 0.000  sign determined 0.000  median width 2.00  undefined 0  | window-mean identified set [-0.996, +0.995]
       Delta=Xn-Yn  invariant 0.000  sign determined 0.000  median width 3.99  undefined 0  | window-mean identified set [-1.976, +1.974]
       Sigma=Xn+Yn  invariant 0.467  sign determined 0.000  median width 0.08  undefined 0  | window-mean identified set [-0.647, +0.641]

## 2026-10-19 — PRESPEC 3 (7e19368), analysis E: ABANDONED before any result
The script crashed on a shape bug before printing any E result (log showed only a
re-run of D, identical to the D entry above). The user then clarified that the
comparison of interest is N312 vs N32 and N213 vs N23 (= Xn, Yn, already in B/D),
not N312 vs N213. E was not re-run. No E result exists.

## 2026-10-19 — PRESPEC 4 (9c8c1ac): per-fly scatter (plot_scatter.py, committed with this entry)
    CS     flies  25 | FFBS Xn median +0.02 Yn +0.68 | Viterbi Xn -0.29 Yn +0.63 | median range Xn [-0.99,+0.98] Yn [-1.00,+1.00]
    per0   flies  25 | FFBS Xn median -0.03 Yn +0.40 | Viterbi Xn -0.11 Yn +0.27 | median range Xn [-1.00,+0.99] Yn [-0.99,+0.99]
    fumin  flies  53 | FFBS Xn median -0.52 Yn +0.87 | Viterbi Xn -1.00 Yn +0.68 | median range Xn [-1.00,+1.00] Yn [-1.00,+1.00]
    sss    flies  54 | FFBS Xn median -0.50 Yn +0.95 | Viterbi Xn -1.00 Yn +0.87 | median range Xn [-1.00,+1.00] Yn [-1.00,+1.00]
    sss: 3 of 57 flies dropped (no exact H1==H2 window with defined Xn and Yn), 575 of 586 windows plotted.
    CORRECTION to the line above: the 3 sss flies (5, 6, 51; 11 windows) have qualifying windows but zero posterior wake->sleep routes (N23+N213 = 0), so Yn is undefined.

## 2026-10-19 — descriptive (unplanned, no PRESPEC): runs per accepted window in raw R, and model index counts in C
    CS     runs (bouts) per window: median 11, IQR 8-14, min 2; frames median 14212 | selected m: {2: 2, 3: 730, 4: 6}
    per0   runs (bouts) per window: median 15, IQR 11-18, min 2; frames median 14352 | selected m: {3: 628, 4: 2}
    fumin  runs (bouts) per window: median 6, IQR 4-10, min 2; frames median 13669 | selected m: {2: 298, 3: 1466, 4: 5}
    sss    runs (bouts) per window: median 4, IQR 2-8, min 1; frames median 12379 | selected m: {2: 241, 3: 828, 4: 3, 5: 1}

## 2026-10-19 — PRESPEC 5 (eb4076b), pooled.py (committed 0822229) — PRIMARY, whole record
    CS: flies 25, sleep bouts 3410, wake bouts 3413
    per0: flies 25, sleep bouts 3986, wake bouts 3988
    fumin: flies 53, sleep bouts 5263, wake bouts 5269
    sss: flies 55, sleep bouts 1486, wake bouts 1522
    
    === P1: phases per bout class (discrete, left-truncated hyperexponential) ===
    
    CS sleep n=3410  CV-selected K=3  (AICc-best K=3, BIC-best K=3)
       K=1 logL   -27430.96  CV logL   -27443.12  AICc    54863.9  BIC    54870.1 | q [1.0] means(s) [1446.0] min branch 3410.0
       K=2 logL   -27275.16  CV logL   -27288.15  AICc    54556.3  BIC    54574.7 | q [0.19, 0.81] means(s) [437.0, 1682.0] min branch 647.3
       K=3 logL   -27250.32  CV logL   -27263.13  AICc    54510.7  BIC    54541.3 | q [0.137, 0.752, 0.111] means(s) [398.0, 1390.0, 3117.0] min branch 378.1
       K=4 logL   -27250.31  CV logL   -27265.16  AICc    54514.7  BIC    54557.6 | q [0.0, 0.137, 0.752, 0.111] means(s) [337.0, 398.0, 1390.0, 3117.0] min branch 0.6
    
    CS wake  n=3413  CV-selected K=4  (AICc-best K=3, BIC-best K=3)
       K=1 logL   -26952.86  CV logL   -26976.26  AICc    53907.7  BIC    53913.9 | q [1.0] means(s) [991.0] min branch 3413.0
       K=2 logL   -26631.83  CV logL   -26651.07  AICc    53269.7  BIC    53288.1 | q [0.789, 0.211] means(s) [549.0, 2639.0] min branch 721.6
       K=3 logL   -26476.20  CV logL   -26496.37  AICc    52962.4  BIC    52993.1 | q [0.048, 0.771, 0.181] means(s) [5.0, 620.0, 2837.0] min branch 164.1
       K=4 logL   -26474.30  CV logL   -26495.53  AICc    52962.6  BIC    53005.5 | q [0.042, 0.018, 0.765, 0.175] means(s) [5.0, 36.0, 636.0, 2878.0] min branch 61.5
    
    per0 sleep n=3986  CV-selected K=2  (AICc-best K=3, BIC-best K=3)
       K=1 logL   -31656.63  CV logL   -31663.53  AICc    63315.3  BIC    63321.6 | q [1.0] means(s) [1334.0] min branch 3986.0
       K=2 logL   -31618.22  CV logL   -31632.13  AICc    63242.5  BIC    63261.3 | q [0.056, 0.944] means(s) [360.0, 1392.0] min branch 223.8
       K=3 logL   -31609.84  CV logL   -31641.13  AICc    63229.7  BIC    63261.1 | q [0.05, 0.93, 0.021] means(s) [354.0, 1340.0, 3436.0] min branch 82.7
       K=4 logL   -31609.84  CV logL   -31637.40  AICc    63233.7  BIC    63277.7 | q [0.0, 0.05, 0.93, 0.021] means(s) [302.0, 354.0, 1340.0, 3436.0] min branch 0.0
    
    per0 wake  n=3988  CV-selected K=2  (AICc-best K=2, BIC-best K=2)
       K=1 logL   -29561.77  CV logL   -29573.52  AICc    59125.5  BIC    59131.8 | q [1.0] means(s) [611.0] min branch 3988.0
       K=2 logL   -29317.73  CV logL   -29336.90  AICc    58641.5  BIC    58660.3 | q [0.079, 0.921] means(s) [10.0, 663.0] min branch 316.3
       K=3 logL   -29317.40  CV logL   -29342.38  AICc    58644.8  BIC    58676.3 | q [0.079, 0.919, 0.002] means(s) [10.0, 659.0, 2434.0] min branch 7.0
       K=4 logL   -29317.34  CV logL   -29342.10  AICc    58648.7  BIC    58692.7 | q [0.047, 0.033, 0.918, 0.002] means(s) [8.0, 13.0, 660.0, 2454.0] min branch 6.8
    
    fumin sleep n=5263  CV-selected K=4  (AICc-best K=3, BIC-best K=2)
       K=1 logL   -33479.44  CV logL   -33502.47  AICc    66960.9  BIC    66967.4 | q [1.0] means(s) [512.0] min branch 5263.0
       K=2 logL   -33431.02  CV logL   -33454.41  AICc    66868.0  BIC    66887.7 | q [0.727, 0.273] means(s) [459.0, 653.0] min branch 1438.4
       K=3 logL   -33428.33  CV logL   -33454.54  AICc    66866.7  BIC    66899.5 | q [0.02, 0.788, 0.192] means(s) [319.0, 475.0, 687.0] min branch 106.6
       K=4 logL   -33428.33  CV logL   -33454.20  AICc    66870.7  BIC    66916.6 | q [0.021, 0.784, 0.098, 0.097] means(s) [320.0, 475.0, 661.0, 708.0] min branch 111.3
    
    fumin wake  n=5269  CV-selected K=3  (AICc-best K=3, BIC-best K=3)
       K=1 logL   -46998.30  CV logL   -47001.21  AICc    93998.6  BIC    94005.2 | q [1.0] means(s) [2753.0] min branch 5269.0
       K=2 logL   -46760.80  CV logL   -46764.82  AICc    93527.6  BIC    93547.3 | q [0.676, 0.324] means(s) [1514.0, 5335.0] min branch 1707.7
       K=3 logL   -46749.07  CV logL   -46756.02  AICc    93508.1  BIC    93541.0 | q [0.006, 0.675, 0.319] means(s) [7.0, 1544.0, 5366.0] min branch 32.3
       K=4 logL   -46748.89  CV logL   -46756.33  AICc    93511.8  BIC    93557.8 | q [0.0, 0.006, 0.675, 0.319] means(s) [2.0, 8.0, 1544.0, 5366.0] min branch 2.0
    
    sss sleep n=1486  CV-selected K=2  (AICc-best K=2, BIC-best K=2)
       K=1 logL    -9641.30  CV logL    -9660.92  AICc    19284.6  BIC    19289.9 | q [1.0] means(s) [541.0] min branch 1486.0
       K=2 logL    -9559.98  CV logL    -9574.58  AICc    19126.0  BIC    19141.9 | q [0.681, 0.319] means(s) [429.0, 780.0] min branch 474.7
       K=3 logL    -9558.90  CV logL    -9574.94  AICc    19127.8  BIC    19154.3 | q [0.307, 0.488, 0.205] means(s) [388.0, 503.0, 861.0] min branch 305.1
       K=4 logL    -9558.90  CV logL    -9574.59  AICc    19131.9  BIC    19168.9 | q [0.0, 0.307, 0.488, 0.205] means(s) [302.0, 388.0, 503.0, 861.0] min branch 0.0
    
    sss wake  n=1522  CV-selected K=4  (AICc-best K=3, BIC-best K=3)
       K=1 logL   -13933.37  CV logL   -13942.94  AICc    27868.7  BIC    27874.1 | q [1.0] means(s) [3481.0] min branch 1522.0
       K=2 logL   -13766.10  CV logL   -13776.80  AICc    27538.2  BIC    27554.2 | q [0.418, 0.582] means(s) [756.0, 5441.0] min branch 636.6
       K=3 logL   -13735.35  CV logL   -13748.90  AICc    27480.7  BIC    27507.3 | q [0.037, 0.422, 0.541] means(s) [17.0, 968.0, 5677.0] min branch 56.3
       K=4 logL   -13734.10  CV logL   -13748.02  AICc    27482.3  BIC    27519.5 | q [0.022, 0.027, 0.419, 0.532] means(s) [11.0, 63.0, 1030.0, 5730.0] min branch 33.7
    
    === P2: consecutive-bout coupling (within-window centred ranks) ===
    CS     pairs SW 3255 WS 3276 | rho_SW +0.034 CI [-0.007  0.072] perm p 0.0550 | rho_WS -0.020 CI [-0.06   0.022] perm p 0.3150 | A +0.054 CI [-0.008  0.116]
    per0   pairs SW 3934 WS 3945 | rho_SW +0.086 CI [0.039 0.132] perm p 0.0000 | rho_WS +0.094 CI [0.044 0.139] perm p 0.0000 | A -0.008 CI [-0.068  0.057]
    fumin  pairs SW 4276 WS 4228 | rho_SW +0.026 CI [-0.012  0.064] perm p 0.1255 | rho_WS +0.013 CI [-0.013  0.038] perm p 0.4620 | A +0.013 CI [-0.036  0.065]
    sss    pairs SW 1035 WS 990 | rho_SW +0.004 CI [-0.055  0.067] perm p 0.9150 | rho_WS -0.025 CI [-0.093  0.04 ] perm p 0.4765 | A +0.029 CI [-0.061  0.124]
    
    Genotype differences in A (bootstrap CI of difference):
       A[CS] - A[per0]: +0.061 CI [-0.025  0.148]
       A[CS] - A[fumin]: +0.038 CI [-0.04   0.118]
       A[CS] - A[sss]: +0.024 CI [-0.09   0.136]
       A[per0] - A[fumin]: -0.021 CI [-0.096  0.056]
       A[per0] - A[sss]: -0.039 CI [-0.151  0.076]
       A[fumin] - A[sss]: -0.017 CI [-0.123  0.089]

## 2026-10-19 — PRESPEC 5b run 1 CRASHED (seed bug: negative fold code as RNG seed). Only output: crossing fractions (kept in pooled_LD_crash1.log). Fix: seed offset +20 in an LD-only job function; rerun.

## 2026-10-19 — PRESPEC 5b (fab217d) light/dark, pooled_LD.py run 2 (seed fix c965ffe) — SECONDARY
    === crossing fraction (bouts whose span crosses ZT0/ZT12) ===
      CS     light sleep n= 2058 crossing 0.023
      CS     light wake  n= 2051 crossing 0.025
      CS     dark  sleep n= 1352 crossing 0.016
      CS     dark  wake  n= 1362 crossing 0.039
      per0   light sleep n= 2019 crossing 0.031
      per0   light wake  n= 2019 crossing 0.014
      per0   dark  sleep n= 1967 crossing 0.023
      per0   dark  wake  n= 1969 crossing 0.010
      fumin  light sleep n= 3180 crossing 0.010
      fumin  light wake  n= 3162 crossing 0.046
      fumin  dark  sleep n= 2083 crossing 0.014
      fumin  dark  wake  n= 2107 crossing 0.080
      sss    light sleep n=  711 crossing 0.008
      sss    light wake  n=  736 crossing 0.095
      sss    dark  sleep n=  775 crossing 0.012
      sss    dark  wake  n=  786 crossing 0.062
    
    === P1 by phase ===
    CS     light sleep n= 2058 CV K=3 (AICc 3, BIC 3) | CV logL by K [np.float64(-15814.1), np.float64(-15749.4), np.float64(-15748.1), np.float64(-15749.6)] | q [0.163, 0.829, 0.008] means [405.0, 1190.0, 4772.0] min branch 16.8
    CS     light wake  n= 2051 CV K=4 (AICc 3, BIC 3) | CV logL by K [np.float64(-16088.2), np.float64(-15869.0), np.float64(-15789.5), np.float64(-15789.0)] | q [0.04, 0.021, 0.74, 0.199] means [5.0, 64.0, 558.0, 2597.0] min branch 43.1
    CS     dark  sleep n= 1352 CV K=4 (AICc 2, BIC 2) | CV logL by K [np.float64(-11400.9), np.float64(-11367.0), np.float64(-11366.8), np.float64(-11366.8)] | q [0.0, 0.074, 0.817, 0.109] means [301.0, 363.0, 1942.0, 3397.0] min branch 0.0
    CS     dark  wake  n= 1362 CV K=3 (AICc 3, BIC 3) | CV logL by K [np.float64(-10879.9), np.float64(-10795.4), np.float64(-10698.9), np.float64(-10700.0)] | q [0.056, 0.79, 0.154] means [6.0, 737.0, 3230.0] min branch 76.7
    per0   light sleep n= 2019 CV K=2 (AICc 3, BIC 2) | CV logL by K [np.float64(-16024.4), np.float64(-16008.3), np.float64(-16011.3), np.float64(-16008.7)] | q [0.052, 0.948] means [352.0, 1380.0] min branch 105.4
    per0   light wake  n= 2019 CV K=2 (AICc 2, BIC 2) | CV logL by K [np.float64(-14984.5), np.float64(-14878.2), np.float64(-14879.9), np.float64(-14879.9)] | q [0.079, 0.921] means [11.0, 666.0] min branch 159.1
    per0   dark  sleep n= 1967 CV K=3 (AICc 3, BIC 2) | CV logL by K [np.float64(-15640.1), np.float64(-15639.5), np.float64(-15632.6), np.float64(-15632.7)] | q [0.051, 0.882, 0.067] means [361.0, 1310.0, 2513.0] min branch 100.8
    per0   dark  wake  n= 1969 CV K=2 (AICc 2, BIC 2) | CV logL by K [np.float64(-14589.4), np.float64(-14460.8), np.float64(-14463.2), np.float64(-14464.0)] | q [0.081, 0.919] means [9.0, 660.0] min branch 159.3
    fumin  light sleep n= 3180 CV K=2 (AICc 2, BIC 2) | CV logL by K [np.float64(-20268.1), np.float64(-20253.3), np.float64(-20254.2), np.float64(-20254.2)] | q [0.797, 0.203] means [477.0, 662.0] min branch 646.6
    fumin  light wake  n= 3162 CV K=3 (AICc 3, BIC 2) | CV logL by K [np.float64(-27832.2), np.float64(-27733.9), np.float64(-27729.4), np.float64(-27729.6)] | q [0.005, 0.799, 0.196] means [7.0, 1713.0, 5512.0] min branch 16.3
    fumin  dark  sleep n= 2083 CV K=4 (AICc 2, BIC 2) | CV logL by K [np.float64(-13241.5), np.float64(-13205.7), np.float64(-13204.6), np.float64(-13204.3)] | q [0.016, 0.346, 0.586, 0.052] means [313.0, 408.0, 542.0, 871.0] min branch 33.1
    fumin  dark  wake  n= 2107 CV K=3 (AICc 3, BIC 2) | CV logL by K [np.float64(-19123.8), np.float64(-18997.5), np.float64(-18995.3), np.float64(-18995.7)] | q [0.008, 0.534, 0.458] means [8.0, 1302.0, 5488.0] min branch 16.0
    sss    light sleep n=  711 CV K=3 (AICc 3, BIC 2) | CV logL by K [np.float64(-4609.4), np.float64(-4575.0), np.float64(-4572.0), np.float64(-4572.7)] | q [0.166, 0.663, 0.171] means [348.0, 496.0, 874.0] min branch 118.3
    sss    light wake  n=  736 CV K=3 (AICc 3, BIC 3) | CV logL by K [np.float64(-6853.5), np.float64(-6785.3), np.float64(-6774.8), np.float64(-6775.5)] | q [0.044, 0.337, 0.62] means [34.0, 1006.0, 5941.0] min branch 32.0
    sss    dark  sleep n=  775 CV K=2 (AICc 2, BIC 2) | CV logL by K [np.float64(-5053.0), np.float64(-5005.9), np.float64(-5006.2), np.float64(-5006.2)] | q [0.702, 0.298] means [432.0, 814.0] min branch 230.9
    sss    dark  wake  n=  786 CV K=3 (AICc 3, BIC 3) | CV logL by K [np.float64(-7075.4), np.float64(-6986.2), np.float64(-6967.4), np.float64(-6969.1)] | q [0.039, 0.501, 0.46] means [13.0, 987.0, 5384.0] min branch 30.5
    
    === P2 by phase ===
    CS     light pairs SW 2013 WS 2007 | rho_SW -0.021 CI [-0.065  0.02 ] p 0.3605 | rho_WS -0.032 CI [-0.077  0.013] p 0.1790 | A +0.010 CI [-0.051  0.074]
    CS     dark  pairs SW 1242 WS 1269 | rho_SW +0.126 CI [0.05  0.189] p 0.0000 | rho_WS -0.001 CI [-0.065  0.071] p 0.9705 | A +0.127 CI [0.024 0.231]
    CS     A[light]-A[dark] -0.115 CI [-0.227 -0.007]
    per0   light pairs SW 2005 WS 2006 | rho_SW +0.101 CI [0.047 0.155] p 0.0000 | rho_WS +0.091 CI [0.03 0.15] p 0.0000 | A +0.010 CI [-0.066  0.09 ]
    per0   dark  pairs SW 1929 WS 1939 | rho_SW +0.070 CI [0.02  0.125] p 0.0025 | rho_WS +0.097 CI [0.041 0.151] p 0.0005 | A -0.026 CI [-0.09  0.04]
    per0   A[light]-A[dark] +0.038 CI [-0.034  0.117]
    fumin  light pairs SW 2630 WS 2617 | rho_SW +0.028 CI [-0.011  0.07 ] p 0.1830 | rho_WS +0.007 CI [-0.027  0.04 ] p 0.7580 | A +0.022 CI [-0.034  0.079]
    fumin  dark  pairs SW 1646 WS 1611 | rho_SW +0.023 CI [-0.041  0.084] p 0.3920 | rho_WS +0.023 CI [-0.017  0.067] p 0.3995 | A +0.000 CI [-0.083  0.082]
    fumin  A[light]-A[dark] +0.023 CI [-0.074  0.117]
    sss    light pairs SW 446 WS 431 | rho_SW -0.044 CI [-0.126  0.037] p 0.3855 | rho_WS -0.037 CI [-0.157  0.08 ] p 0.4815 | A -0.007 CI [-0.159  0.147]
    sss    dark  pairs SW 589 WS 559 | rho_SW +0.041 CI [-0.046  0.136] p 0.3555 | rho_WS -0.016 CI [-0.1    0.061] p 0.7140 | A +0.057 CI [-0.06   0.189]
    sss    A[light]-A[dark] -0.065 CI [-0.27   0.128]
    Multiplicity note (written with the result): 8 genotype x phase A intervals + 4 light-dark differences were computed; one A interval (CS dark) and one difference (CS) exclude 0.

## 2026-10-19 — PRESPEC 6 (eb14beb), hetero.py
    
    === SLEEP ===
    CS     windows 539 (dropped 55), bouts 3320 | T1 pooled dL(K2-K1): obs   132.250  null mean   175.076 [95%: 133.203, 218.493]  p 0.9800  share explained by heterogeneity 1.32
    CS     windows 539 (dropped 55), bouts 3320 | T2 within-window overdisp: obs    -0.048  null mean    -0.133 [95%: -0.179, -0.083]  p 0.0020
    per0   windows 531 (dropped 13), bouts 3962 | T1 pooled dL(K2-K1): obs    34.301  null mean   120.604 [95%: 86.750, 158.987]  p 0.9980  share explained by heterogeneity 3.52
    per0   windows 531 (dropped 13), bouts 3962 | T2 within-window overdisp: obs    -0.227  null mean    -0.114 [95%: -0.156, -0.071]  p 1.0000
    fumin  windows 818 (dropped 521), bouts 4485 | T1 pooled dL(K2-K1): obs    28.745  null mean   154.889 [95%: 113.774, 202.104]  p 0.9960  share explained by heterogeneity 5.39
    fumin  windows 818 (dropped 521), bouts 4485 | T2 within-window overdisp: obs    -0.218  null mean    -0.145 [95%: -0.187, -0.101]  p 1.0000
    sss    windows 224 (dropped 266), bouts 1107 | T1 pooled dL(K2-K1): obs    43.769  null mean    62.172 [95%: 35.125, 93.197]  p 0.9022  share explained by heterogeneity 1.42
    sss    windows 224 (dropped 266), bouts 1107 | T2 within-window overdisp: obs    -0.071  null mean    -0.157 [95%: -0.232, -0.081]  p 0.0140
    
    === WAKE ===
    CS     windows 536 (dropped 58), bouts 3313 | T1 pooled dL(K2-K1): obs   316.167  null mean   174.506 [95%: 131.745, 222.675]  p 0.0020  share explained by heterogeneity 0.55
    CS     windows 536 (dropped 58), bouts 3313 | T2 within-window overdisp: obs     0.318  null mean    -0.132 [95%: -0.177, -0.084]  p 0.0020
    per0   windows 530 (dropped 14), bouts 3962 | T1 pooled dL(K2-K1): obs   240.456  null mean    30.714 [95%: 16.531, 49.731]  p 0.0020  share explained by heterogeneity 0.13
    per0   windows 530 (dropped 14), bouts 3962 | T2 within-window overdisp: obs     0.014  null mean    -0.115 [95%: -0.159, -0.068]  p 0.0020
    fumin  windows 819 (dropped 534), bouts 4482 | T1 pooled dL(K2-K1): obs    86.652  null mean   204.641 [95%: 163.915, 251.309]  p 1.0000  share explained by heterogeneity 2.36
    fumin  windows 819 (dropped 534), bouts 4482 | T2 within-window overdisp: obs    -0.195  null mean    -0.145 [95%: -0.182, -0.101]  p 0.9960
    sss    windows 231 (dropped 271), bouts 1144 | T1 pooled dL(K2-K1): obs    99.672  null mean    60.964 [95%: 37.224, 83.503]  p 0.0060  share explained by heterogeneity 0.61
    sss    windows 231 (dropped 271), bouts 1144 | T2 within-window overdisp: obs     0.333  null mean    -0.156 [95%: -0.225, -0.087]  p 0.0020
    Note (written with the result): T2 one-sided as specified; per0 and fumin SLEEP T2 fall BELOW the null 95% range (under-dispersed) — the other tail, not a pre-specified test.

## 2026-10-19 — PRESPEC 7 (+amendment d4841af), within_fly.py
    blocks analysed: {'CS': 94, 'per0': 113, 'fumin': 104, 'sss': 4} excluded (<20 bouts, >0): {'CS': 56, 'per0': 37, 'fumin': 199, 'sss': 258}
    CS     blocks  94 | N1: 23/94 = 0.24 (binom p 1.8e-10) | N2 (PRIMARY): 10/94 = 0.11 (binom p 0.019) | sig-N2 blocks: median q_short 0.21, means 326 s / 1191 s
    per0   blocks 113 | N1: 8/113 = 0.07 (binom p 0.2) | N2 (PRIMARY): 3/113 = 0.03 (binom p 0.93) | sig-N2 blocks: median q_short 0.10, means 303 s / 1029 s
    fumin  blocks 104 | N1: 12/104 = 0.12 (binom p 0.0059) | N2 (PRIMARY): 1/104 = 0.01 (binom p 1) | sig-N2 blocks: median q_short 0.07, means 301 s / 463 s
    sss    blocks   4 | N1: 2/4 = 0.50 (binom p 0.014) | N2 (PRIMARY): 1/4 = 0.25 (binom p 0.19) | sig-N2 blocks: median q_short 0.12, means 308 s / 771 s
    
    By ZT bin (all genotypes' blocks, descriptive): fraction p<0.05 under N2
      ZT  0- 4: 2/66
      ZT  4- 8: 4/62
      ZT  8-12: 3/58
      ZT 12-16: 2/53
      ZT 16-20: 4/41
      ZT 20-24: 0/35

## 2026-10-19 — PRESPEC 8 (approved, d932e9e), irrev.py — RESULTS UNDER QUESTION, see 8b
    CS     whole pairs SW 3082 WS 3147 windows 594 | PASS(all 3 bin sets) True | null pass rate 0.0020
        3x3: D 0.0085 null 0.0012 D* 0.0073 CI [+0.0058,+0.0125] p 0.0005 | D*/h 0.0117
        4x4: D 0.0117 null 0.0027 D* 0.0090 CI [+0.0076,+0.0181] p 0.0005 | D*/h 0.0144
        5x5: D 0.0139 null 0.0048 D* 0.0092 CI [+0.0092,+0.0212] p 0.0005 | D*/h 0.0147
    CS     light pairs SW 1923 WS 1889 windows 366 | PASS(all 3 bin sets) True | null pass rate 0.0025
        3x3: D 0.0128 null 0.0021 D* 0.0107 CI [+0.0071,+0.0219] p 0.0010 | D*/h 0.0196
        4x4: D 0.0169 null 0.0044 D* 0.0125 CI [+0.0097,+0.0263] p 0.0005 | D*/h 0.0228
        5x5: D 0.0205 null 0.0080 D* 0.0125 CI [+0.0126,+0.0328] p 0.0005 | D*/h 0.0229
    CS     dark  pairs SW 1159 WS 1258 windows 338 | PASS(all 3 bin sets) False | null pass rate 0.0010
        3x3: D 0.0071 null 0.0033 D* 0.0038 CI [+0.0020,+0.0152] p 0.0585 | D*/h 0.0051
        4x4: D 0.0139 null 0.0076 D* 0.0063 CI [+0.0047,+0.0283] p 0.0510 | D*/h 0.0085
        5x5: D 0.0178 null 0.0128 D* 0.0050 CI [+0.0058,+0.0373] p 0.1224 | D*/h 0.0067
    per0   whole pairs SW 3612 WS 3818 windows 544 | PASS(all 3 bin sets) False | null pass rate 0.0015
        3x3: D 0.0028 null 0.0011 D* 0.0017 CI [+0.0010,+0.0063] p 0.0250 | D*/h 0.0033
        4x4: D 0.0037 null 0.0023 D* 0.0014 CI [+0.0012,+0.0082] p 0.0990 | D*/h 0.0028
        5x5: D 0.0070 null 0.0042 D* 0.0028 CI [+0.0027,+0.0140] p 0.0405 | D*/h 0.0055
    per0   light pairs SW 1822 WS 1943 windows 318 | PASS(all 3 bin sets) False | null pass rate 0.0040
        3x3: D 0.0042 null 0.0021 D* 0.0021 CI [+0.0009,+0.0092] p 0.0760 | D*/h 0.0042
        4x4: D 0.0088 null 0.0047 D* 0.0041 CI [+0.0038,+0.0161] p 0.0440 | D*/h 0.0081
        5x5: D 0.0134 null 0.0084 D* 0.0050 CI [+0.0042,+0.0266] p 0.0550 | D*/h 0.0099
    per0   dark  pairs SW 1790 WS 1875 windows 302 | PASS(all 3 bin sets) False | null pass rate 0.0030
        3x3: D 0.0020 null 0.0022 D* 0.0000 CI [-0.0009,+0.0074] p 0.4618 | D*/h 0.0000
        4x4: D 0.0038 null 0.0047 D* 0.0000 CI [-0.0016,+0.0116] p 0.6227 | D*/h 0.0000
        5x5: D 0.0139 null 0.0085 D* 0.0054 CI [+0.0028,+0.0298] p 0.0445 | D*/h 0.0104
    fumin  whole pairs SW 4827 WS 4284 windows 1271 | PASS(all 3 bin sets) True | null pass rate 0.0020
        3x3: D 0.0192 null 0.0009 D* 0.0184 CI [+0.0145,+0.0245] p 0.0005 | D*/h 0.0210
        4x4: D 0.0244 null 0.0019 D* 0.0225 CI [+0.0181,+0.0320] p 0.0005 | D*/h 0.0258
        5x5: D 0.0325 null 0.0034 D* 0.0291 CI [+0.0250,+0.0407] p 0.0005 | D*/h 0.0333
    fumin  light pairs SW 2922 WS 2628 windows 822 | PASS(all 3 bin sets) True | null pass rate 0.0035
        3x3: D 0.0158 null 0.0015 D* 0.0143 CI [+0.0113,+0.0215] p 0.0005 | D*/h 0.0177
        4x4: D 0.0218 null 0.0031 D* 0.0187 CI [+0.0159,+0.0285] p 0.0005 | D*/h 0.0231
        5x5: D 0.0265 null 0.0056 D* 0.0208 CI [+0.0192,+0.0361] p 0.0005 | D*/h 0.0257
    fumin  dark  pairs SW 1905 WS 1656 windows 641 | PASS(all 3 bin sets) True | null pass rate 0.0035
        3x3: D 0.0263 null 0.0023 D* 0.0240 CI [+0.0159,+0.0395] p 0.0005 | D*/h 0.0246
        4x4: D 0.0355 null 0.0050 D* 0.0304 CI [+0.0221,+0.0540] p 0.0005 | D*/h 0.0312
        5x5: D 0.0468 null 0.0091 D* 0.0378 CI [+0.0307,+0.0685] p 0.0005 | D*/h 0.0387
    sss    whole pairs SW 1326 WS 1140 windows 450 | PASS(all 3 bin sets) True | null pass rate 0.0045
        3x3: D 0.0617 null 0.0036 D* 0.0581 CI [+0.0469,+0.0798] p 0.0005 | D*/h 0.0551
        4x4: D 0.0846 null 0.0077 D* 0.0770 CI [+0.0627,+0.1135] p 0.0005 | D*/h 0.0730
        5x5: D 0.1261 null 0.0135 D* 0.1126 CI [+0.0967,+0.1706] p 0.0005 | D*/h 0.1068
    sss    light pairs SW 627 WS 533 windows 266 | PASS(all 3 bin sets) True | null pass rate 0.0020
        3x3: D 0.0700 null 0.0082 D* 0.0617 CI [+0.0452,+0.1034] p 0.0005 | D*/h 0.0508
        4x4: D 0.1134 null 0.0163 D* 0.0970 CI [+0.0797,+0.1670] p 0.0005 | D*/h 0.0799
        5x5: D 0.1838 null 0.0294 D* 0.1544 CI [+0.1301,+0.2851] p 0.0005 | D*/h 0.1272
    sss    dark  pairs SW 699 WS 607 windows 245 | PASS(all 3 bin sets) True | null pass rate 0.0035
        3x3: D 0.0554 null 0.0068 D* 0.0486 CI [+0.0322,+0.0898] p 0.0005 | D*/h 0.0533
        4x4: D 0.0629 null 0.0146 D* 0.0483 CI [+0.0367,+0.1145] p 0.0005 | D*/h 0.0530
        5x5: D 0.0987 null 0.0250 D* 0.0737 CI [+0.0580,+0.1766] p 0.0005 | D*/h 0.0808
    8b check 1-2 (post hoc): last bout of each window is length-biased (e.g. CS wake mean log-dur first 6.07 / interior 5.73 / last 7.85). Window cut rule is time-asymmetric -> PRESPEC 8 D* may be an artifact. Edge-free rerun launched.

## 2026-10-19 — 8b check 3 (POST HOC), irrev.py edgefree
    CS     whole pairs SW 2554 WS 2497 windows 568 | PASS(all 3 bin sets) False | null pass rate 0.0020
        3x3: D 0.0020 null 0.0015 D* 0.0004 CI [-0.0001,+0.0051] p 0.2589 | D*/h 0.0008
        4x4: D 0.0044 null 0.0034 D* 0.0010 CI [-0.0001,+0.0105] p 0.2259 | D*/h 0.0018
        5x5: D 0.0043 null 0.0061 D* 0.0000 CI [-0.0010,+0.0124] p 0.8161 | D*/h 0.0000
    CS     light pairs SW 1596 WS 1596 windows 343 | PASS(all 3 bin sets) False | null pass rate 0.0020
        3x3: D 0.0034 null 0.0025 D* 0.0009 CI [-0.0003,+0.0085] p 0.2319 | D*/h 0.0019
        4x4: D 0.0071 null 0.0055 D* 0.0016 CI [+0.0009,+0.0158] p 0.2309 | D*/h 0.0034
        5x5: D 0.0064 null 0.0098 D* 0.0000 CI [-0.0013,+0.0180] p 0.8656 | D*/h 0.0000
    CS     dark  pairs SW 958 WS 901 windows 299 | PASS(all 3 bin sets) False | null pass rate 0.0040
        3x3: D 0.0019 null 0.0047 D* 0.0000 CI [-0.0033,+0.0105] p 0.8656 | D*/h 0.0000
        4x4: D 0.0064 null 0.0105 D* 0.0000 CI [-0.0041,+0.0247] p 0.8351 | D*/h 0.0000
        5x5: D 0.0142 null 0.0180 D* 0.0000 CI [-0.0024,+0.0427] p 0.7066 | D*/h 0.0000
    per0   whole pairs SW 3274 WS 3069 windows 541 | PASS(all 3 bin sets) False | null pass rate 0.0030
        3x3: D 0.0015 null 0.0013 D* 0.0003 CI [-0.0005,+0.0054] p 0.2974 | D*/h 0.0005
        4x4: D 0.0020 null 0.0027 D* 0.0000 CI [-0.0009,+0.0056] p 0.6897 | D*/h 0.0000
        5x5: D 0.0052 null 0.0050 D* 0.0002 CI [-0.0001,+0.0132] p 0.3993 | D*/h 0.0004
    per0   light pairs SW 1666 WS 1540 windows 292 | PASS(all 3 bin sets) False | null pass rate 0.0020
        3x3: D 0.0021 null 0.0025 D* 0.0000 CI [-0.0015,+0.0083] p 0.4938 | D*/h 0.0000
        4x4: D 0.0082 null 0.0055 D* 0.0027 CI [+0.0010,+0.0168] p 0.1394 | D*/h 0.0055
        5x5: D 0.0105 null 0.0098 D* 0.0007 CI [-0.0002,+0.0268] p 0.3848 | D*/h 0.0014
    per0   dark  pairs SW 1608 WS 1529 windows 283 | PASS(all 3 bin sets) False | null pass rate 0.0015
        3x3: D 0.0016 null 0.0027 D* 0.0000 CI [-0.0015,+0.0078] p 0.6962 | D*/h 0.0000
        4x4: D 0.0042 null 0.0056 D* 0.0000 CI [-0.0026,+0.0124] p 0.6692 | D*/h 0.0000
        5x5: D 0.0131 null 0.0102 D* 0.0029 CI [+0.0020,+0.0277] p 0.1909 | D*/h 0.0057
    fumin  whole pairs SW 3126 WS 3583 windows 1016 | PASS(all 3 bin sets) True | null pass rate 0.0020
        3x3: D 0.0050 null 0.0012 D* 0.0038 CI [+0.0031,+0.0076] p 0.0005 | D*/h 0.0069
        4x4: D 0.0063 null 0.0028 D* 0.0035 CI [+0.0028,+0.0115] p 0.0075 | D*/h 0.0064
        5x5: D 0.0102 null 0.0049 D* 0.0053 CI [+0.0044,+0.0168] p 0.0050 | D*/h 0.0096
    fumin  light pairs SW 1957 WS 2210 windows 671 | PASS(all 3 bin sets) False | null pass rate 0.0035
        3x3: D 0.0051 null 0.0020 D* 0.0030 CI [+0.0020,+0.0089] p 0.0280 | D*/h 0.0055
        4x4: D 0.0070 null 0.0044 D* 0.0026 CI [+0.0015,+0.0132] p 0.1039 | D*/h 0.0047
        5x5: D 0.0105 null 0.0079 D* 0.0026 CI [+0.0022,+0.0181] p 0.1419 | D*/h 0.0048
    fumin  dark  pairs SW 1169 WS 1373 windows 467 | PASS(all 3 bin sets) True | null pass rate 0.0010
        3x3: D 0.0070 null 0.0033 D* 0.0037 CI [+0.0017,+0.0160] p 0.0420 | D*/h 0.0068
        4x4: D 0.0144 null 0.0075 D* 0.0069 CI [+0.0039,+0.0295] p 0.0310 | D*/h 0.0126
        5x5: D 0.0250 null 0.0131 D* 0.0119 CI [+0.0104,+0.0464] p 0.0110 | D*/h 0.0218
    sss    whole pairs SW 748 WS 892 windows 299 | PASS(all 3 bin sets) False | null pass rate 0.0020
        3x3: D 0.0102 null 0.0059 D* 0.0043 CI [-0.0011,+0.0256] p 0.1124 | D*/h 0.0080
        4x4: D 0.0159 null 0.0124 D* 0.0035 CI [-0.0001,+0.0420] p 0.2224 | D*/h 0.0066
        5x5: D 0.0434 null 0.0210 D* 0.0224 CI [+0.0180,+0.0783] p 0.0070 | D*/h 0.0419
    sss    light pairs SW 331 WS 399 windows 156 | PASS(all 3 bin sets) False | null pass rate 0.0015
        3x3: D 0.0105 null 0.0141 D* 0.0000 CI [-0.0070,+0.0445] p 0.6032 | D*/h 0.0000
        4x4: D 0.0256 null 0.0279 D* 0.0000 CI [-0.0072,+0.0750] p 0.5142 | D*/h 0.0000
        5x5: D 0.0616 null 0.0454 D* 0.0162 CI [+0.0104,+0.1156] p 0.1449 | D*/h 0.0292
    sss    dark  pairs SW 417 WS 493 windows 174 | PASS(all 3 bin sets) False | null pass rate 0.0040
        3x3: D 0.0161 null 0.0099 D* 0.0062 CI [-0.0013,+0.0392] p 0.1324 | D*/h 0.0119
        4x4: D 0.0206 null 0.0221 D* 0.0000 CI [-0.0045,+0.0579] p 0.4943 | D*/h 0.0000
        5x5: D 0.0606 null 0.0361 D* 0.0245 CI [+0.0205,+0.1104] p 0.0510 | D*/h 0.0470
    Note: bootstrap CIs exclude 0 in several blocks with reversal-null p > 0.2 (e.g. CS light 4x4); the plug-in bootstrap is biased upward, so the reversal-null p, not the CI, is the test.

## 2026-10-20 AUTO-APPENDED raw output — PRESPEC 9 (acc2ffd), within_fly9.py (interpretation to follow)
    A 4h blocks: {'CS': 82, 'per0': 101, 'fumin': 99, 'sss': 3}
    B 12h blocks: {'CS': 50, 'per0': 50, 'fumin': 84, 'sss': 24}
    
    === A: 4 h blocks (primary null N2) ===
    CS     blocks  82 | FISHER (N2) p 0.00544 | N1: 23/82 (binom p 8.8e-12) | N2: 10/82 (binom p 0.0078) | sig: q_short 0.20, means 316/1220 s
    per0   blocks 101 | FISHER (N2) p 0.772 | N1: 8/101 (binom p 0.13) | N2: 4/101 (binom p 0.75) | sig: q_short 0.10, means 303/997 s
    fumin  blocks  99 | FISHER (N2) p 1 | N1: 11/99 (binom p 0.011) | N2: 0/99 (binom p 1)
    sss    blocks   3 | FISHER (N2) p 0.0272 | N1: 2/3 (binom p 0.0073) | N2: 0/3 (binom p 1)
    
    === B: 12 h blocks (primary null N3) ===
    CS     blocks  50 | FISHER (N3) p 0.0127 | N1: 23/50 (binom p 3.4e-17) | N2: 22/50 (binom p 5.4e-16) | N3: 6/50 (binom p 0.038) | sig: q_short 0.14, means 326/1560 s
    per0   blocks  50 | FISHER (N3) p 0.783 | N1: 6/50 (binom p 0.038) | N2: 6/50 (binom p 0.038) | N3: 2/50 (binom p 0.72) | sig: q_short 0.15, means 361/1434 s
    fumin  blocks  84 | FISHER (N3) p 1 | N1: 9/84 (binom p 0.025) | N2: 3/84 (binom p 0.8) | N3: 0/84 (binom p 1)
    sss    blocks  24 | FISHER (N3) p 0.967 | N1: 6/24 (binom p 0.00096) | N2: 1/24 (binom p 0.71) | N3: 0/24 (binom p 1)

## 2026-10-20 — PRESPEC 10 (ab86161) C1 and C2 raw output (counts_analysis.py, run 1). C3 was INTERRUPTED by a container restart (~04:35 UTC) before writing any result; C3 is rerun with per-job checkpointing (counts_C3_resume.py), identical model code and seeds.
    === C1: movement fraction around transitions minus mid-wake reference ===
    CS     pre  light flies 25 median contrast -0.0210 (IQR -0.0512..-0.0020) Wilcoxon p 0.00119
    CS     pre  dark  flies 25 median contrast -0.0461 (IQR -0.0865..-0.0271) Wilcoxon p 3.19e-05
    CS     post light flies 25 median contrast -0.0419 (IQR -0.0640..-0.0199) Wilcoxon p 5.96e-07
    CS     post dark  flies 25 median contrast +0.0379 (IQR +0.0219..+0.0663) Wilcoxon p 0.0046
    fumin  pre  light flies 49 median contrast -0.0093 (IQR -0.0360..+0.0119) Wilcoxon p 0.00913
    fumin  pre  dark  flies 53 median contrast -0.0107 (IQR -0.0440..+0.0271) Wilcoxon p 0.192
    fumin  post light flies 48 median contrast +0.0270 (IQR +0.0105..+0.0414) Wilcoxon p 1.12e-07
    fumin  post dark  flies 51 median contrast +0.0090 (IQR -0.0428..+0.0414) Wilcoxon p 0.837
    
    === C2: inactivity runs, all lengths ===
    CS     light runs 194690 (>=300 s: 2371) | CV K=5 | CV logL [np.float64(-780249.9), np.float64(-564390.9), np.float64(-541718.3), np.float64(-539585.7), np.float64(-539315.0)]
           weights [0.5039, 0.2724, 0.1647, 0.0438, 0.0151] means(s) [1.7, 5.4, 20.3, 98.6, 701.6] | runs>=300 s assigned to components with mean<300 s: 0.181
    CS     dark  runs 137857 (>=300 s: 2005) | CV K=5 | CV logL [np.float64(-601814.2), np.float64(-383948.0), np.float64(-356027.8), np.float64(-353213.0), np.float64(-352973.7)]
           weights [0.4371, 0.2955, 0.1988, 0.0506, 0.018] means(s) [1.2, 3.7, 13.7, 63.8, 1190.9] | runs>=300 s assigned to components with mean<300 s: 0.039
    fumin  light runs 575151 (>=300 s: 1337) | CV K=5 | CV logL [np.float64(-1810223.0), np.float64(-1517313.8), np.float64(-1478320.8), np.float64(-1470078.2), np.float64(-1469677.8)]
           weights [0.3034, 0.4032, 0.2278, 0.0559, 0.0098] means(s) [1.1, 3.5, 13.1, 40.9, 209.0] | runs>=300 s assigned to components with mean<300 s: 1.000
    fumin  dark  runs 619283 (>=300 s: 991) | CV K=5 | CV logL [np.float64(-1856141.4), np.float64(-1596224.9), np.float64(-1544890.9), np.float64(-1538386.4), np.float64(-1538115.2)]
           weights [0.3203, 0.4441, 0.1931, 0.0359, 0.0067] means(s) [1.1, 4.2, 13.8, 45.0, 207.2] | runs>=300 s assigned to components with mean<300 s: 1.000
    
    === C3: 3-state count HMM per fly x phase ===

## 2026-10-20 — INTERPRETATION of PRESPEC 9 and of PRESPEC 10 C1/C2 (written after the raw entries above)
PRESPEC 9 (edge-free within-fly two-phase test):
- CS supported at both block sizes under the pre-set primary rule: 4 h Fisher p 0.0054 (N2; 10/82
  blocks, binom p 0.0078) and 12 h Fisher p 0.0127 (N3; 6/50, binom p 0.038). The PRESPEC 7 CS
  result therefore survives removal of the length-selected last bout of each window.
- per0 and fumin not supported at either block size. sss: 4 h Fisher p 0.027 rests on 3 blocks with
  none individually < 0.05 (uninformative); 12 h (24 blocks) Fisher p 0.97: not supported.
- Fisher used discrete bootstrap p-values (min 1/101): approximate, as stated in the plan.
- The short component in significant CS blocks has mean 316-326 s (q 0.14-0.20), i.e. ~20 s above the
  300 s threshold. Working (untested) reading, from C2: it is the tail of a rest-like inactivity
  component crossing the threshold, not a distinct sleep state.
PRESPEC 10 C1 (movement fraction vs mid-wake, Wilcoxon across flies; 8 tests, no correction pre-set):
- CS: lower before sleep onset in light (p 0.0012) and dark (p 3.2e-5); after waking lower in light
  (p 6e-7) and HIGHER in dark (p 0.0046). fumin: lower before onset in light only (p 0.009); higher
  after waking in light (p 1.1e-7); dark n.s. Six of 8 pass Bonferroni 0.05/8.
- Model-free evidence of a quieter approach to sleep in CS; it does not distinguish a discrete
  transitional state from gradual slowing.
PRESPEC 10 C2 (inactivity runs of all lengths):
- CV chose K = 5, the plan's upper limit, in all four genotype x phase groups, with CV still rising:
  K is limited by the plan, so component structure beyond 5 is untested.
- Fraction of >= 300 s runs assigned to components with mean < 300 s: CS light 0.181, CS dark 0.039,
  fumin light 1.000, fumin dark 1.000 (fumin's longest component mean ~208 s). Within K <= 5, fumin's
  count-defined "sleep" bouts are all the tail of rest-like components. Pooled across flies, so the
  heterogeneity caveat of PRESPEC 6 applies.

## 2026-10-20 AUTO-APPENDED raw output — PRESPEC 10 C3 (counts_C3_resume.py), interpretation to follow
    remaining jobs 148
    CS     light flies 25 | H1 degenerate (min L1<0.05) 0.92 | median L1(H1,H2) 0.860 L1(H1,H3) 0.023 | route-unidentified (restart range>0.2) 0.12 | median restarts within 0.5 nats 1
            median Xn +0.874 Yn +0.343 | median Xn_range 0.000 Yn_range 0.000
            held-out log-lik per s, median over flies: K2 -0.25218 K3 -0.24681 K4 -0.18881; flies where K3>K2 0.52, K4>K3 1.00
    CS     dark  flies 25 | H1 degenerate (min L1<0.05) 0.56 | median L1(H1,H2) 1.210 L1(H1,H3) 0.034 | route-unidentified (restart range>0.2) 0.16 | median restarts within 0.5 nats 1
            median Xn +1.000 Yn +0.999 | median Xn_range 0.000 Yn_range 0.000
            held-out log-lik per s, median over flies: K2 -0.19796 K3 -0.19793 K4 -0.13797; flies where K3>K2 0.68, K4>K3 1.00
    fumin  light flies 53 | H1 degenerate (min L1<0.05) 0.23 | median L1(H1,H2) 0.951 L1(H1,H3) 0.796 | route-unidentified (restart range>0.2) 0.06 | median restarts within 0.5 nats 2
            median Xn -0.196 Yn +0.221 | median Xn_range 0.000 Yn_range 0.001
            held-out log-lik per s, median over flies: K2 -0.64430 K3 -0.52367 K4 -0.50509; flies where K3>K2 0.70, K4>K3 0.98
    fumin  dark  flies 53 | H1 degenerate (min L1<0.05) 0.15 | median L1(H1,H2) 0.761 L1(H1,H3) 1.018 | route-unidentified (restart range>0.2) 0.06 | median restarts within 0.5 nats 2
            median Xn -0.065 Yn -0.807 | median Xn_range 0.001 Yn_range 0.000
            held-out log-lik per s, median over flies: K2 -0.69992 K3 -0.61872 K4 -0.57633; flies where K3>K2 0.77, K4>K3 0.98

## 2026-10-20 — INTERPRETATION of PRESPEC 10 C3 (3-state count HMM), written after the AUTO raw entry
Median emission rows (P of count 0,1,2,>=3) and median mean dwell, computed from C3_results.jsonl:
  CS light : H1 [.987 .008 .002 .001] 19 s | H2 [.552 .363 .062 .007] 14 s | H3 [.999 .001 0 0] 530 s
  CS dark  : H1 [.982 .017 0 0] 16 s       | H2 [.388 .527 .085 .007] 12 s | H3 [.999 0 0 0] 1138 s
  fumin L  : H1 [.600 .358 .008 .004] 8 s  | H2 [.158 .595 .203 .014] 6 s  | H3 [.998 .001 0 0] 24 s
  fumin D  : H1 [.489 .448 .038 .004] 6 s  | H2 [.122 .574 .231 .020] 5 s  | H3 [.998 .001 0 .001] 17 s
- CS: H1 is a near-silent BRIEF-PAUSE state (P0 ~0.98, ~16-19 s dwell), nearly emission-degenerate
  with H3 (median L1 0.02-0.03; "degenerate" < 0.05 in 92% light / 56% dark flies). Distinguished
  from H3 mainly by dwell, so the H1/H3 equivalence ridge is near-flat; CS Xn (+0.87 light, +1.00
  dark) and Yn are NOT considered identified.
- fumin: H1 has its own emission signature (median L1 to H2 0.76-0.95, to H3 0.80-1.02; degenerate in
  15-23% of flies), a LOW-ACTIVITY state. But all three states dwell for seconds (H3 17-24 s): at
  K = 3 the model describes second-scale movement texture, not sleep/wake; fumin's H3 is not sleep.
- Restart-spread check (pre-set criterion: range > 0.2 = route-unidentified) had little power: the
  median number of restarts within 0.5 nats of the best was 1-2 (CS 5/25 and 10/25 flies, fumin
  37/53 and 38/53 with >= 2). A range of 0 from one restart is not evidence of identification.
  The pre-set "route-unidentified" fractions (0.06-0.16) are therefore NOT reported as support.
- Held-out last day: K=4 beats K=3 in 98-100% of flies in every group; K=3 beats K=2 in only 52-77%.
  Three states are not enough for these data, and the third state is spent on fast movement structure.
- Bottom line for H1: counts DO separate a third emission state in fumin, and in CS give a brief-pause
  state; neither is the sleep<->wake regulator of the scored HMM. A model with separate fast
  (movement) and slow (behavioural) timescales is needed before routing can be asked again.

## 2026-10-20 — PRESPEC 11 stage 1 (flatK.py), results
    K_g: {"CS_0": 6, "CS_1": 4, "CS_2": 4, "CS_3": 4, "CS_4": 4, "CS_5": 4, "fumin_0": 4, "fumin_1": 4, "fumin_2": 4, "fumin_3": 6, "fumin_4": 4, "fumin_5": 4}
    errors: 0
    CS
      ZT  0- 4: K* counts {4: 4, 5: 1, 6: 5} | median held-out gain per hour (nats) K3-2   77.6 K4-3  125.1 K5-4   -3.3 K6-5    1.9 | flies K3 within 1 nat/h of best: 0/10
      ZT  4- 8: K* counts {4: 8, 5: 1, 6: 1} | median held-out gain per hour (nats) K3-2   -0.0 K4-3  149.6 K5-4   -4.1 K6-5   -0.7 | flies K3 within 1 nat/h of best: 0/10
      ZT  8-12: K* counts {4: 6, 5: 1, 6: 3} | median held-out gain per hour (nats) K3-2    0.2 K4-3  148.0 K5-4   -4.7 K6-5    5.3 | flies K3 within 1 nat/h of best: 0/10
      ZT 12-16: K* counts {4: 8, 5: 2} | median held-out gain per hour (nats) K3-2   -0.2 K4-3  301.0 K5-4   -3.4 K6-5   -0.1 | flies K3 within 1 nat/h of best: 0/10
      ZT 16-20: K* counts {2: 1, 4: 9} | median held-out gain per hour (nats) K3-2    nan K4-3    nan K5-4    nan K6-5    nan | flies K3 within 1 nat/h of best: 0/10
      ZT 20-24: K* counts {4: 6, 5: 3, 6: 1} | median held-out gain per hour (nats) K3-2   -0.1 K4-3  254.7 K5-4   -1.6 K6-5   -4.5 | flies K3 within 1 nat/h of best: 0/10
    fumin
      ZT  0- 4: K* counts {4: 5, 5: 1, 6: 4} | median held-out gain per hour (nats) K3-2  434.8 K4-3   34.2 K5-4   -6.3 K6-5    1.0 | flies K3 within 1 nat/h of best: 0/10
      ZT  4- 8: K* counts {4: 6, 5: 3, 6: 1} | median held-out gain per hour (nats) K3-2  428.0 K4-3   45.5 K5-4   -6.5 K6-5   -3.1 | flies K3 within 1 nat/h of best: 0/10
      ZT  8-12: K* counts {4: 4, 5: 3, 6: 3} | median held-out gain per hour (nats) K3-2  569.8 K4-3   38.2 K5-4    nan K6-5    2.8 | flies K3 within 1 nat/h of best: 0/10
      ZT 12-16: K* counts {4: 4, 5: 1, 6: 5} | median held-out gain per hour (nats) K3-2  419.6 K4-3   48.6 K5-4   -5.8 K6-5    5.3 | flies K3 within 1 nat/h of best: 0/10
      ZT 16-20: K* counts {4: 4, 5: 2, 6: 4} | median held-out gain per hour (nats) K3-2  449.0 K4-3   58.6 K5-4   -2.2 K6-5    6.0 | flies K3 within 1 nat/h of best: 0/10
      ZT 20-24: K* counts {4: 5, 6: 5} | median held-out gain per hour (nats) K3-2  559.2 K4-3   45.7 K5-4   -1.1 K6-5    2.6 | flies K3 within 1 nat/h of best: 0/10
    Note: 2 fly-bins had a held-out fold scored -inf (CS fly 23 bin 4 day 1, all K; fumin fly 7 bin 2 day 3, K=4,5): the held-out day contains a symbol the trained model gives probability 0. The plan did not anticipate this. K_g is identical whether those folds are kept (as run) or dropped for every K (checked post hoc). NaN entries in the gain table come from these two fly-bins.

## 2026-10-21 — PRESPEC 11 stages 2-4 results (flatK_stage2.jsonl; summary script inline, output below)
    records 468 with fit errors 0
    
    ===== CS =====
    ZT  0- 4 K=6 flies 25 | m(60s) {0: 2, 1: 23} | m(30s) {0: 2, 1: 23} | m(300s) {0: 22, 1: 3} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [169.6, 6.4, 2.8]
            m=1 (23 flies): macro movement fraction [0.005, 0.221] occupancy [0.565, 0.435] dwell(s) [388.0, 336.0]
    ZT  4- 8 K=4 flies 25 | m(60s) {0: 1, 1: 24} | m(30s) {1: 25} | m(300s) {0: 23, 1: 2} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [153.2, 7.6, 0.4]
            m=1 (24 flies): macro movement fraction [0.001, 0.14] occupancy [0.775, 0.225] dwell(s) [839.0, 206.0]
    ZT  8-12 K=4 flies 25 | m(60s) {1: 25} | m(30s) {1: 25} | m(300s) {0: 23, 1: 2} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [128.8, 6.0, 1.5]
            m=1 (25 flies): macro movement fraction [0.004, 0.173] occupancy [0.646, 0.354] dwell(s) [397.0, 201.0]
    ZT 12-16 K=4 flies 25 | m(60s) {1: 25} | m(30s) {1: 24, 2: 1} | m(300s) {0: 18, 1: 7} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [260.9, 7.3, 3.7]
            m=1 (25 flies): macro movement fraction [0.004, 0.293] occupancy [0.673, 0.327] dwell(s) [736.0, 395.0]
    ZT 16-20 K=4 flies 25 | m(60s) {1: 25} | m(30s) {1: 25} | m(300s) {0: 13, 1: 12} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [299.4, 7.3, 1.1]
            m=1 (25 flies): macro movement fraction [0.001, 0.256] occupancy [0.793, 0.207] dwell(s) [1620.0, 406.0]
    ZT 20-24 K=4 flies 25 | m(60s) {1: 25} | m(30s) {1: 25} | m(300s) {0: 10, 1: 15} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [335.3, 7.4, 1.0]
            m=1 (25 flies): macro movement fraction [0.001, 0.25] occupancy [0.831, 0.169] dwell(s) [1992.0, 473.0]
    
    ===== fumin =====
    ZT  0- 4 K=4 flies 53 | m(60s) {0: 26, 1: 27} | m(30s) {0: 14, 1: 39} | m(300s) {0: 48, 1: 5} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [61.2, 3.7, 2.3]
            m=1 (27 flies): macro movement fraction [0.019, 0.407] occupancy [0.374, 0.626] dwell(s) [188.0, 338.0]
    ZT  4- 8 K=4 flies 53 | m(60s) {0: 30, 1: 23} | m(30s) {0: 20, 1: 33} | m(300s) {0: 49, 1: 4} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [50.5, 3.7, 2.2]
            m=1 (23 flies): macro movement fraction [0.024, 0.367] occupancy [0.411, 0.589] dwell(s) [170.0, 350.0]
    ZT  8-12 K=4 flies 53 | m(60s) {0: 27, 1: 26} | m(30s) {0: 14, 1: 39} | m(300s) {0: 50, 1: 3} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [58.9, 3.8, 2.4]
            m=1 (26 flies): macro movement fraction [0.014, 0.321] occupancy [0.395, 0.605] dwell(s) [181.0, 313.0]
    ZT 12-16 K=6 flies 53 | m(60s) {0: 27, 1: 23, 2: 3} | m(30s) {0: 16, 1: 33, 2: 3, 3: 1} | m(300s) {0: 47, 1: 6} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [59.8, 4.2, 3.0]
            m=1 (23 flies): macro movement fraction [0.026, 0.377] occupancy [0.5, 0.5] dwell(s) [166.0, 192.0]
            m=2 (3 flies): macro movement fraction [0.004, 0.35, 0.493] occupancy [0.283, 0.38, 0.334] dwell(s) [113.0, 1.0, 1.0]
            routing via T (m=2, 3 flies): S->W median 0.048 [IQR 0.024-0.524] | W->S median 0.349 [IQR 0.252-0.675] | flies with >=2 near restarts: 3, median range 0.000
    ZT 16-20 K=4 flies 53 | m(60s) {0: 38, 1: 15} | m(30s) {0: 24, 1: 29} | m(300s) {0: 49, 1: 4} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [38.8, 3.6, 2.6]
            m=1 (15 flies): macro movement fraction [0.016, 0.436] occupancy [0.424, 0.576] dwell(s) [175.0, 286.0]
    ZT 20-24 K=4 flies 53 | m(60s) {0: 36, 1: 17} | m(30s) {0: 25, 1: 28} | m(300s) {0: 51, 1: 2} | median restarts within 0.5 nats 1
            median top-3 implied timescales (s): [34.6, 3.6, 2.4]
            m=1 (17 flies): macro movement fraction [0.024, 0.445] occupancy [0.337, 0.663] dwell(s) [119.0, 289.0]
    INTERPRETATION (written with the results):
    - PRIMARY (pre-set): m = 2 (three metastable sets) is the most common value in NO genotype x bin.
      CS: m = 1 in 23-25 of 25 flies in every bin -> two slow groups only: a near-silent group
      (movement fraction 0.1-0.5%, dwell ~6.5-33 min, longest at night) and an active group (14-29%,
      dwell ~3.5-8 min). Slowest implied timescale 2.1-5.6 min; the next is ~6-7 s (fast texture).
      This matches the stage 1 jump at K = 4: roughly 2 slow groups x 2 fast states.
    - fumin: m = 1 in only 15-27 of 53 flies per bin, m = 0 in the rest (slowest timescale 35-61 s,
      at the 60 s threshold). Even the sleep/wake split is marginal at 60 s; groups dwell ~2-6 min.
      m = 2 in 3/53 flies in ZT 12-16 only; there T and W groups dwell ~1 s, i.e. not metastable, so
      the routing-through-T values for those 3 flies are not interpretable.
    - Sensitivity: at 30 s the CS picture is unchanged (m = 1); at 300 s CS has m = 0 by day and
      m = 1 in about half the flies at night.
    - Optimizer reliability: median number of restarts within 0.5 nats of the best = 1 in every
      group. Most restarts end in different local optima, so per-fly details (state rows, P) are
      fragile. The count of slow modes was not checked across restarts; this should be done before
      relying on per-fly values.
    - For H1: in these count data, no third long-lived (>= 60 s) group appears between the sleep-like
      and wake-like groups. A transitional process, if present, lives on the fast timescale (seconds)
      or as a change in fast-state occupancy within the groups (cf. the pre-sleep quieting of C1).

## 2026-10-21 — status: PRESPEC 12 (6343b8d) committed; NOT run. hhmm.py not yet written (the write+synthetic test was interrupted by the user before execution). No PRESPEC 12 result exists.
    CORRECTION: hhmm.py WAS written (64 lines, 00:36 UTC) before the interruption; its synthetic recovery test was not run (no output exists), and the model code is untested.

## 2026-10-21 — PRESPEC 12 synthetic validation (b3b43df): FAIL (criterion 1)
    == P3 (157s) truth mf [0.008, 0.181, 0.45] dwell [900.0, 120.0, 300.0] Xn_c +0.333 Yn_c +0.077
       fitted Nc=3: mf [0.008, 0.173, 0.467] dwell [931.0, 117.0, 266.0] Xn_c +0.471 Yn_c +0.424 | restart logLs [-16393.9, -16332.7, -16331.4, -16330.9, -16322.9, -16262.5]
       monotone EM: True | held-out gain Nc3-Nc2: +7.6 nats/h
       criterion 1 False | 2 True | 3 True | 5 True
    == P2 (148s) truth mf [0.008, 0.45] dwell [900.0, 300.0]
       fitted Nc=3: mf [0.009, 0.424, 0.665] dwell [972.0, 242.0, 27.0] Xn_c -0.241 Yn_c +1.000 | restart logLs [-16553.8, -16550.6, -16256.6, -16251.3, -16250.7, -16246.4]
       monotone EM: True | held-out gain Nc3-Nc2: -1.6 nats/h
       criterion 4 (negative control) True | 5 True
    SYNTHETIC VALIDATION FAIL
    Per plan, the data analysis is NOT run.

## 2026-10-21 — PRESPEC 12 addendum 2, replicate validation (12 datasets from P3): FAIL
    Xn_c error      mean -0.120  SD 0.732  95% CI of mean [-0.534, +0.294]  values [-0.46, -0.22, 0.31, 0.35, 0.67, -1.33, -1.18, 0.67, -0.63, 0.67, 0.43, -0.7]
    Yn_c error      mean -0.057  SD 0.574  95% CI of mean [-0.382, +0.267]  values [0.03, -0.34, 0.49, 0.09, -0.47, -0.92, -1.08, 0.92, 0.39, 0.23, 0.07, -0.1]
    dwell ratio S   mean +0.931  SD 0.357  95% CI of mean [+0.730, +1.133]  values [1.1, 0.91, 0.9, 0.9, 1.39, 0.3, 0.31, 0.8, 1.45, 0.93, 0.95, 1.24]
    dwell ratio T   mean +0.920  SD 0.446  95% CI of mean [+0.667, +1.172]  values [1.08, 1.06, 1.46, 1.03, 0.94, 0.04, 0.05, 0.82, 1.08, 0.91, 1.19, 1.37]
    dwell ratio W   mean +1.139  SD 0.369  95% CI of mean [+0.930, +1.348]  values [1.39, 0.82, 0.72, 0.94, 1.16, 1.01, 2.07, 1.33, 0.91, 1.0, 0.9, 1.4]
    REPLICATE VALIDATION FAIL
    INTERPRETATION: bias is small (mean error Xn_c -0.12, Yn_c -0.06; both CIs contain 0) but the spread
    is huge (SD 0.73 and 0.57 on a -1..+1 scale), even though the fitted model has exactly the true
    structure. Two replicates (seeds 106, 107) also landed in wrong optima (T dwell 0.04-0.05x truth).
    With 4 days x 4 h of one fly, coarse routing is NOT estimable per fly-bin. Data analysis not run.
    Options: pool flies within genotype x bin (shared coarse parameters), better initialisation and
    more restarts, then repeat this replicate validation at the pooled data size before any data run.

## 2026-10-21 — UNPLANNED, DESCRIPTIVE aging/drift check (aging_check.py), requested by user
    (a) held-out log-lik per second at K_g, within-fly-bin centred, by held-out day (median over fly-bins)
      CS     n=59 fly-bins | by day [-18.1, -35.8, 21.3, 22.7] nats/h | slope per day median +12.3 nats/h, Wilcoxon p 0.219
      fumin  n=59 fly-bins | by day [-23.2, -31.2, 49.6] nats/h | slope per day median +56.1 nats/h, Wilcoxon p 0.0543
    
    (b) raw daily behaviour, median over flies by day | within-fly slope per day (median) and Wilcoxon p
      CS     movement fraction      by day [0.066, 0.072, 0.064, 0.065] | slope -0.002/day, Wilcoxon p 0.107 (n=25)
      CS     sleep (min/day)        by day [869.183, 803.433, 771.133, 799.5] | slope -21.413/day, Wilcoxon p 0.00807 (n=25)
      CS     sleep bouts/day        by day [42.0, 43.0, 47.0, 48.0] | slope +2.100/day, Wilcoxon p 0.00807 (n=25)
      CS     mean sleep bout (min)  by day [22.4, 19.524, 18.942, 16.334] | slope -0.970/day, Wilcoxon p 0.000103 (n=25)
      CS     movement fraction      days 2+ only: slope -0.004/day, Wilcoxon p 0.00226
      CS     sleep (min/day)        days 2+ only: slope -11.917/day, Wilcoxon p 0.474
      fumin  movement fraction      by day [0.237, 0.287, 0.274] | slope +0.009/day, Wilcoxon p 0.0636 (n=53)
      fumin  sleep (min/day)        by day [155.25, 86.517, 73.6] | slope -30.767/day, Wilcoxon p 2.77e-06 (n=53)
      fumin  sleep bouts/day        by day [18.0, 11.0, 10.0] | slope -3.000/day, Wilcoxon p 1.59e-05 (n=53)
      fumin  mean sleep bout (min)  by day [8.819, 7.622, 7.242] | slope -0.604/day, Wilcoxon p 0.000133 (n=53)
      fumin  movement fraction      days 2+ only: slope -0.011/day, Wilcoxon p 0.237
      fumin  sleep (min/day)        days 2+ only: slope -5.800/day, Wilcoxon p 0.315
    Reading: clear drift within the recordings. CS: sleep bouts shorten and multiply day by day (mean bout 22.4 -> 16.3 min); fumin: large day-1 -> day-2 drop in sleep, then flat. Held-out HMM scores show no significant trend (they also move with behavioural entropy, so they are a weak diagnostic).

## 2026-10-21 — hhmm_day.py informal unit test (8 flies x 4 days, not a gate)
    815s monotone True iters 178
    true kappa_S [0.67, 0.88, 1.14, 1.49] fitted kappa (S,T,W): [[0.71, 0.75, 1.23, 1.52], [1.12, 0.89, 1.04, 0.96], [1.19, 0.92, 0.99, 0.93]]
    Xn_c fitted +0.194 (truth +0.333) Yn_c +0.077 (truth +0.077)
    
    [exited with code 0]

## 2026-10-21 — PRESPEC 13 Part V results (validate13.py)
    remaining 10
    done V1 201
    done V2 301
    done V2 302
    done V1 202
    done V1 203
    done V1 204
    done V1 205
    done V1 206
    done V3 401
    done V3 402
    V1 dXn: mean +0.010 SD 0.058 values [-0.002, -0.031, 0.093, -0.009, -0.059, 0.065]
    V1 dYn: mean +0.019 SD 0.064 values [-0.057, 0.036, 0.081, 0.056, 0.065, -0.064]
    V1 mean dwell ratio S,T,W [0.974, 1.02, 1.025]
    V2 median held-out gain per fly (nats/h): [8.26, 9.33]
    V1 seed 201: dLL(fit - truth) +13.4 nats -> fit >= truth (error is statistical)
    V1 seed 202: dLL(fit - truth) +1.5 nats -> fit >= truth (error is statistical)
    V1 seed 203: dLL(fit - truth) +14.4 nats -> fit >= truth (error is statistical)
    V1 seed 204: dLL(fit - truth) +21.8 nats -> fit >= truth (error is statistical)
    V1 seed 205: dLL(fit - truth) +3.2 nats -> fit >= truth (error is statistical)
    V1 seed 206: dLL(fit - truth) +25.9 nats -> fit >= truth (error is statistical)
    V3 seed 401: dLL(fit - truth) -11137.4 nats -> OPTIMIZER FAILURE
    V3 seed 402: dLL(fit - truth) -14083.5 nats -> OPTIMIZER FAILURE
    V3 seed 401: dXn -0.045 dYn +0.173 dwell ratio [0.92, 2.16, 0.98]
    V3 seed 402: dXn -0.774 dYn -0.523 dwell ratio [0.66, 4.54, 1.46]
    V1 True V2 False => VALIDATION FAIL
    INTERPRETATION:
    - V1 PASS: pooling 25 flies x 4 days gives routing error SD 0.06 (vs 0.6-0.7 per fly-bin), bias ~0;
      every fit's logL >= the truth's, so remaining error is statistical, not the optimizer.
    - V2 FAIL: with fly-to-fly heterogeneity and NO transitional state, Nc=3 beats Nc=2 on held-out days
      (+8.3, +9.3 nats/h per fly). Pooling heterogeneous flies CREATES a false transitional state.
      Per the plan, Part D is not run.
    - Correction to the addendum read-out: for V3 the 'truth' is each fly's own model, which a pooled model
      cannot reach; the large negative dLL there is misspecification, NOT optimizer failure. The dLL rule
      is only meaningful for V1. V3 routing errors: seed 401 small, seed 402 large (dXn -0.77).

## 2026-10-21 — PRESPEC 13 amendment 2 gates V5/V6 (validate13_day.py)
    remaining 5
    done V5 502
    Model is not converging.  Current: -89902.54658053443 is not greater than -89902.52316935764. Delta is -0.02341117679316085
    done V6 601
    done V5 501
    done V6 602
    done V5 503
    V5 dXn: mean -0.001 SD 0.020 values [-0.016, 0.021, -0.01]
    V5 dYn: mean -0.010 SD 0.072 values [-0.074, 0.067, -0.025]
    V5 mean fitted/true kappa_S by day [1.063, 0.929, 1.056, 0.96]
    V6 median held-out gain per fly: [4.75, 23.69]
    V5 True V6 False => DAY-MODEL VALIDATION FAIL
    INTERPRETATION: V5 PASS — with a day trend, routing recovered with SD 0.02 (Xn_c) and 0.07 (Yn_c), bias ~0,
    day factors within 7%. V6 FAIL — heterogeneous flies + day trend, no T: held-out gain +4.75 (pass) and
    +23.7 nats/h per fly (fail). Same conclusion as V2: fly heterogeneity can create a false transitional state.
    One subset fit's logL decreased by 0.023 nats in one EM step: the numerical day-factor M-step is not exact,
    so the day model is a generalized EM with tiny non-monotone steps; noted, not consequential here.
    Part D is not run.

## 2026-10-21 — PRESPEC 14 partial-pooling unit test (informal, 8 heterogeneous flies x 4 days)
    898s for 3 fits | iters 300 | largest logL decrease 0.0000 nats
    true kappa_S [0.67, 0.88, 1.14, 1.49] | fitted kappa (S,T,W) [[0.92, 0.83, 0.96, 1.37], [1.07, 0.96, 0.91, 1.08], [1.01, 0.93, 0.99, 1.07]]
    Xn_c -0.624 (truth +0.333) | Yn_c -0.777 (truth +0.077) | mf [0.107, 0.499, 0.505]
    restart final logLs [-266955.5, -267131.4, -266873.7]
    
    INTERPRETATION: the model as built does NOT work. Routing is wrong in sign and size (Xn_c -0.62 vs
    +0.33; Yn_c -0.78 vs +0.08); T and W coarse states end with near-identical movement (0.499 vs 0.505),
    so the S/T/W labels are ambiguous; fits hit the 300-iteration cap; restarts differ by up to 257 nats.
    Likely cause: with FREE per-fly emissions, the movement signature that distinguishes T from W is no
    longer shared, so the coarse states lose their identity (a new degeneracy). Free per-fly texture is too
    much freedom; per-fly deviations need to be constrained (shrunk toward a shared value), i.e. design B.

## 2026-10-21 — PRESPEC 15 step 1 (epr_min.py)
    CS     H1==H2 windows  403 | EPR_min <= 1e-3 nats/h: 0.752 | median EPR_min 6.76e-29 | median fitted EPR 18.1 nats/h (fitted infinite in 2) | J range contains 0: 0.814 | median Xn,Yn at min-EPR +0.02,+0.20
    CS     H1==H3 windows   31 | EPR_min <= 1e-3 nats/h: 0.355 | median EPR_min 7.85e-01 | median fitted EPR 26.8 nats/h (fitted infinite in 0) | J range contains 0: 0.871 | median Xn,Yn at min-EPR +0.02,-0.38
    per0   H1==H2 windows  310 | EPR_min <= 1e-3 nats/h: 0.768 | median EPR_min 3.52e-29 | median fitted EPR 1.46 nats/h (fitted infinite in 1) | J range contains 0: 0.713 | median Xn,Yn at min-EPR +0.06,+0.28
    per0   H1==H3 windows   75 | EPR_min <= 1e-3 nats/h: 0.200 | median EPR_min 1.46e+01 | median fitted EPR 151 nats/h (fitted infinite in 2) | J range contains 0: 0.413 | median Xn,Yn at min-EPR +0.99,-0.99
    fumin  H1==H2 windows 1456 | EPR_min <= 1e-3 nats/h: 0.089 | median EPR_min 8.32e-01 | median fitted EPR 116 nats/h (fitted infinite in 309) | J range contains 0: 0.975 | median Xn,Yn at min-EPR +0.16,-0.03
    fumin  H1==H3 windows    8 | EPR_min <= 1e-3 nats/h: 0.125 | median EPR_min 9.24e+00 | median fitted EPR 33.3 nats/h (fitted infinite in 1) | J range contains 0: 0.750 | median Xn,Yn at min-EPR +0.71,-0.66
    sss    H1==H2 windows  586 | EPR_min <= 1e-3 nats/h: 0.087 | median EPR_min 5.48e-01 | median fitted EPR 118 nats/h (fitted infinite in 193) | J range contains 0: 0.956 | median Xn,Yn at min-EPR -0.25,+0.28
    sss    H1==H3 windows    7 | EPR_min <= 1e-3 nats/h: 0.143 | median EPR_min 2.10e+00 | median fitted EPR 2.61 nats/h (fitted infinite in 0) | J range contains 0: 1.000 | median Xn,Yn at min-EPR +0.44,-0.51
    POST HOC robustness (epr_min_check.py, written after the results): wider search unchanged:
    fumin: 40 windows | old median EPR_min 0.478 -> wide search 0.478 nats/h | now <= 1e-3: 0 | wide/old ratio median 1.000
    sss: 40 windows | old median EPR_min 0.692 -> wide search 0.692 nats/h | now <= 1e-3: 0 | wide/old ratio median 1.000
    INTERPRETATION: within a 3-state description, CS and per0 data are compatible with zero dissipation in
    ~75% of exactly-degenerate windows; fumin and sss data REQUIRE dissipation in ~91% (median minimum
    0.55-0.83 nats/h, ~150-200x below the fitted pipeline values). Cycle-flux sign undetermined in 71-98%.
    My prediction (minimum = 0 everywhere) was wrong for fumin/sss; H3's small 'active' emission breaks
    exact lumping. The bound is conditional on the 3-state model class.

## 2026-10-21 — PRESPEC 15 E2/E3 (e23.py)
    
    ===== CS (25 flies) =====
    E2 light flies 25 bouts 466 | mean D (exit - approach) -0.0094  perm p 0.0675
          exit profile min2-10     [0.116, 0.107, 0.114, 0.125, 0.123, 0.126, 0.132, 0.134, 0.139]
          approach profile min2-10 [0.106, 0.117, 0.132, 0.14, 0.146, 0.142, 0.141, 0.135, 0.142]
    E2 dark  flies 25 bouts 309 | mean D (exit - approach) +0.0621  perm p 0.0005
          exit profile min2-10     [0.227, 0.233, 0.257, 0.248, 0.246, 0.228, 0.242, 0.251, 0.23]
          approach profile min2-10 [0.122, 0.144, 0.171, 0.188, 0.186, 0.198, 0.2, 0.202, 0.193]
    E3 light segments 300 triples 389069 | D 0.00488 null mean 0.00006 D* 0.00482 nats/triple | p 0.0010
    E3 dark  segments 300 triples 275430 | D 0.01195 null mean 0.00013 D* 0.01182 nats/triple | p 0.0010
    
    ===== fumin (53 flies) =====
    E2 light flies 48 bouts 758 | mean D (exit - approach) +0.0153  perm p 0.0010
          exit profile min2-10     [0.27, 0.253, 0.234, 0.22, 0.201, 0.197, 0.192, 0.189, 0.188]
          approach profile min2-10 [0.187, 0.204, 0.2, 0.206, 0.208, 0.212, 0.196, 0.2, 0.193]
    E2 dark  flies 51 bouts 596 | mean D (exit - approach) +0.0072  perm p 0.1109
          exit profile min2-10     [0.315, 0.274, 0.26, 0.258, 0.233, 0.226, 0.236, 0.216, 0.212]
          approach profile min2-10 [0.221, 0.243, 0.248, 0.244, 0.245, 0.246, 0.245, 0.236, 0.237]
    E3 light segments 477 triples 1149754 | D 0.00418 null mean 0.00005 D* 0.00413 nats/triple | p 0.0010
    E3 dark  segments 477 triples 1238132 | D 0.00292 null mean 0.00005 D* 0.00288 nats/triple | p 0.0010
    INTERPRETATION: non-equilibrium is MEASURED in the count data, without any model.
    - E2: waking and falling asleep are not mirror images. CS dark (p 0.0005): after waking activity is high at once
      (~0.23-0.26) while the approach to sleep ramps down (0.20 -> 0.12 in the last minutes). fumin light (p 0.001):
      a burst after waking that decays (0.27 -> 0.19) vs a flat approach with a dip before onset. CS light p 0.068,
      fumin dark p 0.11 (not significant).
    - E3: run-level time-irreversibility detected in all four genotype x phase groups (p <= 0.001, the smallest
      attainable with 1000 replicates); D* 0.003-0.012 nats per run-triple. Caveat: the segment-reversal null is
      exact only for stationary segments; a slow within-segment trend contributes little to local triple asymmetry.

## 2026-10-22 — PRESPEC 16 E2/E3 on per0LD, per0DD, sss (e23.py)
    
    ===== per0LD (27 flies) =====
    E2 light flies 27 bouts 383 | mean D (exit - approach) +0.0111  perm p 0.1099
          exit profile min2-10     [0.177, 0.178, 0.169, 0.184, 0.18, 0.185, 0.188, 0.194, 0.201]
          approach profile min2-10 [0.15, 0.158, 0.177, 0.181, 0.171, 0.179, 0.185, 0.179, 0.175]
    E2 dark  flies 26 bouts 365 | mean D (exit - approach) +0.0174  perm p 0.0005
          exit profile min2-10     [0.146, 0.144, 0.139, 0.134, 0.132, 0.128, 0.137, 0.141, 0.138]
          approach profile min2-10 [0.102, 0.105, 0.117, 0.13, 0.132, 0.127, 0.125, 0.12, 0.125]
    E3 light segments 324 triples 388037 | D 0.00195 null mean 0.00008 D* 0.00188 nats/triple | p 0.0010
    E3 dark  segments 324 triples 281680 | D 0.00071 null mean 0.00005 D* 0.00066 nats/triple | p 0.0010
    
    ===== per0DD (25 flies) =====
    E2 light flies 25 bouts 279 | mean D (exit - approach) +0.0265  perm p 0.0005
          exit profile min2-10     [0.147, 0.167, 0.156, 0.161, 0.166, 0.184, 0.177, 0.164, 0.179]
          approach profile min2-10 [0.104, 0.121, 0.127, 0.131, 0.142, 0.145, 0.161, 0.158, 0.175]
    E2 dark  flies 24 bouts 275 | mean D (exit - approach) +0.0249  perm p 0.0015
          exit profile min2-10     [0.142, 0.151, 0.157, 0.15, 0.156, 0.168, 0.164, 0.173, 0.175]
          approach profile min2-10 [0.101, 0.117, 0.111, 0.138, 0.157, 0.136, 0.148, 0.153, 0.15]
    E2 whole flies 25 bouts 555 | mean D (exit - approach) +0.0255  perm p 0.0005
          exit profile min2-10     [0.142, 0.157, 0.156, 0.154, 0.16, 0.173, 0.169, 0.166, 0.174]
          approach profile min2-10 [0.101, 0.119, 0.119, 0.134, 0.148, 0.138, 0.151, 0.15, 0.16]
    E3 light segments 273 triples 243696 | D 0.00324 null mean 0.00008 D* 0.00315 nats/triple | p 0.0010
    E3 dark  segments 273 triples 232791 | D 0.00246 null mean 0.00008 D* 0.00237 nats/triple | p 0.0010
    E3 whole segments 546 triples 476487 | D 0.00284 null mean 0.00004 D* 0.00279 nats/triple | p 0.0010
    
    ===== sss (57 flies) =====
    E2 light flies 46 bouts 485 | mean D (exit - approach) -0.0009  perm p 0.8401
          exit profile min2-10     [0.126, 0.139, 0.15, 0.142, 0.146, 0.162, 0.166, 0.16, 0.158]
          approach profile min2-10 [0.143, 0.145, 0.146, 0.148, 0.159, 0.152, 0.152, 0.157, 0.151]
    E2 dark  flies 51 bouts 502 | mean D (exit - approach) -0.0026  perm p 0.5202
          exit profile min2-10     [0.131, 0.146, 0.129, 0.146, 0.153, 0.149, 0.153, 0.155, 0.14]
          approach profile min2-10 [0.148, 0.153, 0.143, 0.155, 0.14, 0.139, 0.148, 0.149, 0.15]
    E3 light segments 513 triples 1683332 | D 0.00402 null mean 0.00003 D* 0.00399 nats/triple | p 0.0010
    E3 dark  segments 513 triples 1640589 | D 0.00071 null mean 0.00001 D* 0.00070 nats/triple | p 0.0010
    INTERPRETATION: E2 asymmetry (falling asleep != waking reversed) in per0LD dark (p 0.0005) and per0DD
    whole record (p 0.0005; both clock halves also p <= 0.0015); not per0LD light (0.11); ABSENT in sss (light
    0.84, dark 0.52). Across all groups, 9 primary E2 tests (per0DD counted once): the four significant ones
    (CS dark, fumin light, per0LD dark, per0DD whole) all pass Bonferroni 0.05/9. The asymmetry persists in
    arrhythmic flies in constant darkness, so it is not produced by light or circadian timing. E3: run-sequence
    irreversibility in every group and block (p <= 0.001), D* 0.0007-0.012 nats per run-triple.

## 2026-10-22 — PRESPEC 17 (taper.py) results
    CS      light flies 25 | D median -0.0044 IQR [-0.0347,+0.0145] D>0 0.48 sign p 1 | fly perm p<.05 0.04 | depth median +0.0359 rel +0.25 Wilcoxon p 6.56e-06
             fit n=25: tau_in 100.00 min [0.46, 100.0] A_in -0.64 | tau_out 100.00 [0.68, 100.0] A_out -0.54 | dtau CI [-99.47, 99.29] dA CI [-1.35, 2.56]
    CS      dark  flies 25 | D median +0.0560 IQR [+0.0330,+0.0960] D>0 0.92 sign p 1.94e-05 | fly perm p<.05 0.44 | depth median +0.0589 rel +0.41 Wilcoxon p 1.97e-06
             fit n=25: tau_in 35.54 min [0.69, 100.0] A_in -1.41 | tau_out 38.91 [15.97, 100.0] A_out -2.90 | dtau CI [-97.88, 84.03] dA CI [0.68, 2.59]
    fumin   light flies 48 | D median +0.0153 IQR [-0.0030,+0.0332] D>0 0.73 sign p 0.00209 | fly perm p<.05 0.10 | depth median +0.0052 rel +0.03 Wilcoxon p 0.0958
             fit n=52: tau_in 100.00 min [59.07, 100.0] A_in -0.67 | tau_out 13.98 [8.67, 23.89] A_out -1.17 | dtau CI [42.45, 91.3] dA CI [0.23, 0.86]
    fumin   dark  flies 51 | D median +0.0040 IQR [-0.0124,+0.0279] D>0 0.53 sign p 0.78 | fly perm p<.05 0.12 | depth median +0.0290 rel +0.11 Wilcoxon p 9.28e-05
             fit n=53: tau_in 69.40 min [21.22, 100.0] A_in -0.42 | tau_out 15.82 [3.05, 31.95] A_out -0.63 | dtau CI [-5.76, 96.9] dA CI [0.01, 0.57]
    per0LD  light flies 27 | D median +0.0068 IQR [-0.0087,+0.0388] D>0 0.63 sign p 0.248 | fly perm p<.05 0.19 | depth median +0.0200 rel +0.11 Wilcoxon p 0.00594
             fit n=24: tau_in 100.00 min [0.38, 100.0] A_in -0.18 | tau_out 100.00 [0.74, 100.0] A_out -0.26 | dtau CI [-99.08, 99.0] dA CI [-4.67, 1.13]
    per0LD  dark  flies 26 | D median +0.0148 IQR [+0.0067,+0.0388] D>0 0.85 sign p 0.000534 | fly perm p<.05 0.12 | depth median +0.0230 rel +0.16 Wilcoxon p 8.16e-05
             fit n=22: tau_in 88.69 min [14.35, 100.0] A_in -1.38 | tau_out 70.55 [17.54, 100.0] A_out -1.81 | dtau CI [-76.06, 81.75] dA CI [-0.18, 1.78]
    per0DD  whole flies 25 | D median +0.0258 IQR [+0.0100,+0.0403] D>0 0.84 sign p 0.000911 | fly perm p<.05 0.40 | depth median +0.0423 rel +0.27 Wilcoxon p 6.56e-06
             fit n=17: tau_in 100.00 min [3.61, 100.0] A_in -1.31 | tau_out 100.00 [18.66, 100.0] A_out -1.15 | dtau CI [-66.38, 68.23] dA CI [-1.16, 0.49]
    sss     light flies 46 | D median -0.0053 IQR [-0.0188,+0.0101] D>0 0.43 sign p 0.461 | fly perm p<.05 0.04 | depth median +0.0227 rel +0.15 Wilcoxon p 1.58e-05
             fit n=53: tau_in 0.23 min [0.21, 100.0] A_in +5.00 | tau_out 0.73 [0.25, 100.0] A_out +0.58 | dtau CI [-99.72, 99.73] dA CI [-5.18, 5.18]
    sss     dark  flies 51 | D median -0.0037 IQR [-0.0183,+0.0176] D>0 0.41 sign p 0.262 | fly perm p<.05 0.04 | depth median +0.0180 rel +0.13 Wilcoxon p 0.00507
             fit n=55: tau_in 100.00 min [100.0, 100.0] A_in -0.51 | tau_out 53.03 [17.57, 100.0] A_out -0.58 | dtau CI [-0.0, 82.43] dA CI [-0.08, 0.26]
    INTERPRETATION:
    A (per-fly D): consistent across flies where E2 was significant: D > 0 in 92% of CS-dark flies (sign p 2e-5),
      85% per0LD-dark (5e-4), 84% per0DD (9e-4), 73% fumin-light (0.002); individually significant in 44%, 12%,
      40%, 10% of flies. No consistent sign in CS light, fumin dark, per0LD light, sss light/dark.
    B (depth): activity in minutes 2-3 before sleep onset is BELOW the mid-wake level in every group (relative
      depth 0.03-0.41; Wilcoxon p <= 0.006 except fumin light 0.096). sss DOES taper before sleep; its E2 null
      means the start of its wake bouts is equally quiet (symmetric), not that it lacks a taper. This corrects
      the wording 'absent in sleepless flies' used on the review page (22 Oct, section 8).
    C INVALID: per-bout normalisation by the bout's own mid-wake level divides by near-zero values in quiet
      bouts (normalised approach means 1.2-3.1 with SEM up to 1.3); fits hit their bounds. The flaw is in the
      plan, not the code. tau_in/tau_out are not reported.

## 2026-10-22 — figures (figs.py): fig1 per-fly D, fig2 E2 profiles (2-10 min), fig3 symmetry plane (exit depth = DESCRIPTIVE post hoc mirror of the pre-registered approach depth), fig4 average relaxation 2-20 min for bouts >= 40 min (DESCRIPTIVE replacement for the invalid PRESPEC 17 C fits, at the user's suggestion; no time constants fitted).
    fig4 flies (bouts >= 40 min): [('CS', 'dark', 25), ('per0DD', 'whole', 17), ('per0LD', 'dark', 22), ('fumin', 'light', 52), ('sss', 'dark', 55)]
    CS      light n=25 depth_in +4.98% depth_out +4.98% (mean over flies)
    CS      dark  n=25 depth_in +7.25% depth_out -2.47% (mean over flies)
    fumin   light n=48 depth_in +1.35% depth_out -5.27% (mean over flies)
    fumin   dark  n=51 depth_in +3.61% depth_out -2.65% (mean over flies)
    per0LD  light n=27 depth_in +3.58% depth_out +1.26% (mean over flies)
    per0LD  dark  n=26 depth_in +3.32% depth_out -0.81% (mean over flies)
    per0DD  whole n=25 depth_in +5.06% depth_out +1.17% (mean over flies)
    sss     light n=46 depth_in +3.54% depth_out +4.75% (mean over flies)
    sss     dark  n=51 depth_in +1.55% depth_out +2.76% (mean over flies)

## 2026-10-22 — PRESPEC 18 (9770d02 + bridging amendment) results
    Option (a) run (bridge-then-threshold) DISCARDED after the user specified option (b); output kept in v18_optionA.log.
    Option (b) run (v18.py, v18b.log):
    V0 CS      light flies 25 bouts  466 | median D -0.44 pp, D>0 0.48, sign p 1, perm p 0.0675 | x +2.79 y +3.72
    V0 CS      dark  flies 25 bouts  309 | median D +5.60 pp, D>0 0.92, sign p 1.9e-05, perm p 0.0005 | x +2.75 y -3.46
    V0 fumin   light flies 48 bouts  758 | median D +1.53 pp, D>0 0.73, sign p 0.0021, perm p 0.0005 | x +0.82 y -0.71
    V0 fumin   dark  flies 51 bouts  596 | median D +0.40 pp, D>0 0.53, sign p 0.78, perm p 0.1294 | x +2.74 y +2.02
    V0 per0LD  light flies 27 bouts  383 | median D +0.68 pp, D>0 0.63, sign p 0.25, perm p 0.1224 | x +1.69 y +0.59
    V0 per0LD  dark  flies 26 bouts  365 | median D +1.48 pp, D>0 0.85, sign p 0.00053, perm p 0.0005 | x +1.66 y -0.08
    V0 per0DD  whole flies 25 bouts  555 | median D +2.58 pp, D>0 0.84, sign p 0.00091, perm p 0.0005 | x +2.52 y -0.03
    V0 sss     light flies 46 bouts  485 | median D -0.53 pp, D>0 0.43, sign p 0.46, perm p 0.8241 | x +2.91 y +3.00
    V0 sss     dark  flies 51 bouts  502 | median D -0.37 pp, D>0 0.41, sign p 0.26, perm p 0.5207 | x +1.87 y +2.13
    V1b CS      light flies 25 bouts  466 | median D -0.44 pp, D>0 0.48, sign p 1, perm p 0.0640 | x +2.79 y +3.72
    V1b CS      dark  flies 25 bouts  309 | median D +5.60 pp, D>0 0.92, sign p 1.9e-05, perm p 0.0005 | x +2.75 y -3.46
    V1b fumin   light flies 48 bouts  758 | median D +1.53 pp, D>0 0.73, sign p 0.0021, perm p 0.0005 | x +0.82 y -0.71
    V1b fumin   dark  flies 51 bouts  596 | median D +0.40 pp, D>0 0.53, sign p 0.78, perm p 0.1234 | x +2.74 y +2.02
    V1b per0LD  light flies 27 bouts  383 | median D +0.68 pp, D>0 0.63, sign p 0.25, perm p 0.1304 | x +1.69 y +0.59
    V1b per0LD  dark  flies 26 bouts  365 | median D +1.48 pp, D>0 0.85, sign p 0.00053, perm p 0.0005 | x +1.66 y -0.08
    V1b per0DD  whole flies 25 bouts  555 | median D +2.58 pp, D>0 0.84, sign p 0.00091, perm p 0.0005 | x +2.52 y -0.03
    V1b sss     light flies 46 bouts  485 | median D -0.53 pp, D>0 0.43, sign p 0.46, perm p 0.8361 | x +2.91 y +3.00
    V1b sss     dark  flies 51 bouts  502 | median D -0.37 pp, D>0 0.41, sign p 0.26, perm p 0.5402 | x +1.87 y +2.13
    V2b CS      light flies 25 bouts  466 | median D -1.19 pp, D>0 0.36, sign p 0.23, perm p 0.2519 | x +3.76 y +4.58
    V2b CS      dark  flies 25 bouts  309 | median D +8.30 pp, D>0 0.92, sign p 1.9e-05, perm p 0.0005 | x +4.95 y -3.57
    V2b fumin   light flies 48 bouts  758 | median D +4.25 pp, D>0 0.83, sign p 3.3e-06, perm p 0.0005 | x +0.96 y -3.54
    V2b fumin   dark  flies 51 bouts  596 | median D +3.84 pp, D>0 0.78, sign p 5.7e-05, perm p 0.0005 | x +2.90 y -0.87
    V2b per0LD  light flies 27 bouts  383 | median D +1.19 pp, D>0 0.67, sign p 0.12, perm p 0.3083 | x +2.33 y +1.30
    V2b per0LD  dark  flies 26 bouts  365 | median D +1.91 pp, D>0 0.81, sign p 0.0025, perm p 0.0005 | x +2.34 y -0.38
    V2b per0DD  whole flies 25 bouts  555 | median D +3.37 pp, D>0 0.76, sign p 0.015, perm p 0.0005 | x +4.24 y +0.86
    V2b sss     light flies 46 bouts  485 | median D -0.92 pp, D>0 0.37, sign p 0.1, perm p 0.2174 | x +3.40 y +4.06
    V2b sss     dark  flies 51 bouts  502 | median D -0.89 pp, D>0 0.37, sign p 0.092, perm p 0.0265 | x +1.64 y +2.81
    INTERPRETATION: V1b reproduces V0 exactly (same bouts, D, x, y; permutation p differs only by resampling),
    as predicted: bridging (b) cannot move the edges of wake bouts >= 20 min. V2b (post hoc +-5 min window,
    DESCRIPTIVE): asymmetry stronger near the transition (median Delta_5: CS dark +8.3, fumin light +4.3,
    fumin dark +3.8 [ns at 2-10 min], per0LD dark +1.9, per0DD +3.4); sleepless slightly negative (-0.9;
    perm p 0.027 dark). Figures fig1-3_pm5_bridged generated; V0 figures retained.
    User confirmation (2026-10-22): a 1 s movement between a sleep bout and a shorter pause (e.g. 301 + 1 + 100 s) is NOT bridged. Bridging rule (b) as implemented is the lab convention; no rerun needed.

## 2026-10-23 — PRESPEC 19 (571f90b) signed cycle current (cycle.py; JSON-save bug fixed and rerun, same seed and output)
    
    ===== theta = 0.5  (PRIMARY) =====
    CS      light flies 25 | c mean -0.019 [-0.080,+0.049] median -0.066 c>0 0.40 sign p 0.42 Wilcoxon p 0.46 | J -0.007/h [-0.047,+0.035] | onsets Q:A 264:534 wakings Q:A 296:550
    CS      dark  flies 25 | c mean +0.111 [+0.069,+0.157] median +0.111 c>0 0.80 sign p 0.0041 Wilcoxon p 6.4e-05 | J +0.062/h [+0.033,+0.091] | onsets Q:A 248:530 wakings Q:A 150:580
    fumin   light flies 49 | c mean +0.048 [+0.017,+0.078] median +0.050 c>0 0.55 sign p 0.088 Wilcoxon p 0.0024 | J +0.043/h [+0.024,+0.062] | onsets Q:A 168:825 wakings Q:A 104:911
    fumin   dark  flies 53 | c mean +0.059 [+0.011,+0.101] median +0.083 c>0 0.68 sign p 2.5e-05 Wilcoxon p 0.00071 | J +0.024/h [+0.012,+0.037] | onsets Q:A 112:711 wakings Q:A 53:745
    per0LD  light flies 27 | c mean +0.007 [-0.030,+0.047] median +0.016 c>0 0.56 sign p 0.56 Wilcoxon p 0.71 | J +0.007/h [-0.014,+0.027] | onsets Q:A 188:578 wakings Q:A 192:601
    per0LD  dark  flies 27 | c mean -0.015 [-0.047,+0.017] median -0.026 c>0 0.37 sign p 0.25 Wilcoxon p 0.3 | J -0.010/h [-0.029,+0.010] | onsets Q:A 225:618 wakings Q:A 225:591
    per0DD  whole flies 25 | c mean +0.105 [+0.051,+0.161] median +0.105 c>0 0.72 sign p 0.043 Wilcoxon p 0.0023 | J +0.066/h [+0.026,+0.105] | onsets Q:A 524:1033 wakings Q:A 379:1178
    sss     light flies 50 | c mean -0.093 [-0.154,-0.036] median -0.068 c>0 0.28 sign p 0.032 Wilcoxon p 0.0067 | J -0.013/h [-0.029,+0.001] | onsets Q:A 125:411 wakings Q:A 174:412
    sss     dark  flies 53 | c mean -0.029 [-0.097,+0.037] median +0.000 c>0 0.47 sign p 1 Wilcoxon p 0.57 | J -0.008/h [-0.029,+0.013] | onsets Q:A 170:531 wakings Q:A 161:491
      sleepless vs others (Mann-Whitney on c):
        light: sss vs CS: p 0.342
        light: sss vs fumin: p 0.00018
        light: sss vs per0LD: p 0.0245
        light: sss vs per0DD(whole): p 5.42e-05
        dark: sss vs CS: p 0.0252
        dark: sss vs fumin: p 0.0793
        dark: sss vs per0LD: p 0.768
        dark: sss vs per0DD(whole): p 0.0252
    
    ===== theta = 0.33 =====
    CS      light flies 25 | c mean -0.023 [-0.078,+0.035] median -0.042 c>0 0.40 sign p 0.42 Wilcoxon p 0.35 | J -0.008/h [-0.042,+0.026] | onsets Q:A 181:617 wakings Q:A 214:632
    CS      dark  flies 25 | c mean +0.077 [+0.038,+0.116] median +0.077 c>0 0.68 sign p 0.11 Wilcoxon p 0.0023 | J +0.033/h [+0.007,+0.057] | onsets Q:A 177:601 wakings Q:A 113:617
    fumin   light flies 49 | c mean +0.030 [+0.002,+0.059] median +0.000 c>0 0.49 sign p 0.099 Wilcoxon p 0.068 | J +0.026/h [+0.010,+0.042] | onsets Q:A 102:891 wakings Q:A 67:948
    fumin   dark  flies 53 | c mean +0.054 [+0.030,+0.081] median +0.000 c>0 0.49 sign p 0.00054 Wilcoxon p 0.00011 | J +0.012/h [+0.005,+0.021] | onsets Q:A 66:757 wakings Q:A 30:768
    per0LD  light flies 27 | c mean +0.019 [-0.011,+0.047] median +0.013 c>0 0.63 sign p 0.11 Wilcoxon p 0.15 | J +0.017/h [-0.002,+0.034] | onsets Q:A 128:638 wakings Q:A 120:673
    per0LD  dark  flies 27 | c mean -0.002 [-0.028,+0.024] median -0.003 c>0 0.44 sign p 0.7 Wilcoxon p 0.82 | J -0.005/h [-0.022,+0.014] | onsets Q:A 155:688 wakings Q:A 148:668
    per0DD  whole flies 25 | c mean +0.074 [+0.028,+0.120] median +0.066 c>0 0.72 sign p 0.023 Wilcoxon p 0.0072 | J +0.044/h [+0.016,+0.074] | onsets Q:A 385:1172 wakings Q:A 289:1268
    sss     light flies 50 | c mean -0.063 [-0.112,-0.014] median -0.014 c>0 0.30 sign p 0.15 Wilcoxon p 0.016 | J -0.010/h [-0.022,+0.001] | onsets Q:A 72:464 wakings Q:A 115:471
    sss     dark  flies 53 | c mean +0.014 [-0.044,+0.068] median +0.000 c>0 0.45 sign p 0.44 Wilcoxon p 0.67 | J -0.003/h [-0.020,+0.013] | onsets Q:A 114:587 wakings Q:A 96:556
      sleepless vs others (Mann-Whitney on c):
        light: sss vs CS: p 0.562
        light: sss vs fumin: p 0.00319
        light: sss vs per0LD: p 0.0107
        light: sss vs per0DD(whole): p 0.000399
        dark: sss vs CS: p 0.146
        dark: sss vs fumin: p 0.351
        dark: sss vs per0LD: p 0.373
        dark: sss vs per0DD(whole): p 0.129
    
    ===== theta = 0.75 =====
    CS      light flies 25 | c mean -0.022 [-0.071,+0.031] median -0.049 c>0 0.36 sign p 0.23 Wilcoxon p 0.22 | J -0.019/h [-0.048,+0.011] | onsets Q:A 378:420 wakings Q:A 425:421
    CS      dark  flies 25 | c mean +0.173 [+0.110,+0.239] median +0.188 c>0 0.84 sign p 0.00091 Wilcoxon p 3.8e-05 | J +0.107/h [+0.065,+0.154] | onsets Q:A 375:403 wakings Q:A 223:507
    fumin   light flies 49 | c mean +0.105 [+0.068,+0.143] median +0.117 c>0 0.78 sign p 6.2e-05 Wilcoxon p 1.4e-05 | J +0.077/h [+0.052,+0.102] | onsets Q:A 321:672 wakings Q:A 197:818
    fumin   dark  flies 53 | c mean +0.150 [+0.107,+0.191] median +0.167 c>0 0.79 sign p 1.2e-06 Wilcoxon p 7.3e-07 | J +0.062/h [+0.044,+0.081] | onsets Q:A 236:587 wakings Q:A 105:693
    per0LD  light flies 27 | c mean +0.031 [-0.019,+0.081] median +0.034 c>0 0.59 sign p 0.33 Wilcoxon p 0.28 | J +0.029/h [-0.002,+0.060] | onsets Q:A 296:470 wakings Q:A 272:521
    per0LD  dark  flies 27 | c mean +0.009 [-0.031,+0.053] median -0.018 c>0 0.41 sign p 0.44 Wilcoxon p 0.94 | J +0.016/h [-0.012,+0.049] | onsets Q:A 344:499 wakings Q:A 310:506
    per0DD  whole flies 25 | c mean +0.122 [+0.059,+0.182] median +0.119 c>0 0.72 sign p 0.023 Wilcoxon p 0.0025 | J +0.084/h [+0.036,+0.130] | onsets Q:A 731:826 wakings Q:A 546:1011
    sss     light flies 50 | c mean -0.076 [-0.150,-0.008] median -0.051 c>0 0.38 sign p 0.15 Wilcoxon p 0.088 | J -0.015/h [-0.030,+0.000] | onsets Q:A 217:319 wakings Q:A 269:317
    sss     dark  flies 53 | c mean -0.071 [-0.140,-0.002] median -0.067 c>0 0.36 sign p 0.092 Wilcoxon p 0.058 | J -0.017/h [-0.037,+0.004] | onsets Q:A 287:414 wakings Q:A 295:357
      sleepless vs others (Mann-Whitney on c):
        light: sss vs CS: p 0.468
        light: sss vs fumin: p 4.57e-05
        light: sss vs per0LD: p 0.0547
        light: sss vs per0DD(whole): p 0.000463
        dark: sss vs CS: p 3.75e-05
        dark: sss vs fumin: p 9.87e-07
        dark: sss vs per0LD: p 0.108
        dark: sss vs per0DD(whole): p 0.000715
    INTERPRETATION (descriptive; post hoc window): forward current (c > 0, 95% CI excludes 0) in wild type dark
    (+0.11), fumin light (+0.05) and dark (+0.06), per0 DD (+0.11); none in wild type light or per0 LD (either half).
    sleepless LIGHT reversed: c = -0.093 [-0.154, -0.036], negative at all three thresholds (CI excludes 0 at each);
    sleepless dark -0.03 (ns at theta 0.33/0.5; -0.07, CI just excludes 0, at 0.75). Net rates small: |J| <= 0.07
    cycles/h; sleepless J CIs include 0. Not independent of Fig. 3 (same window, thresholded). per0 LD dark:
    positive Delta (graded) but c ~ 0 (binary Q/A classification loses it).
    Figure: figures/fig5_cycle_current.{pdf,png}.

## PRESPEC 20 section 7 — synthetic validation of the S/Q/W per-window HMM (2026-10-23, code 00c130f)
- V1 (true 3-state, distinct H1 emissions, Xn -0.3, Yn +0.4; 50 windows x 240 min): **FAIL.**
  BIC chose K=2 in 96% of windows, K=3 in 4% (n_eff rule: 90% / 10%). H1 degenerate in 2% only.
  K=3 routing per window: Xn mean -0.24, median -0.42, SD 0.75; Yn mean +0.25, median +0.48, SD 0.75.
  Distinct emissions are not enough: one 4 h window (~50 symbol changes) cannot resolve routing or justify a third state.
- V2 (true 2-state, no H1): PASS. K=2 in 100%; K=3 routing uninformative in 100% (bootstrap SD ~0.78).
- Consequence, per the plan: the per-window design is not run on fly data. Design review before any fly fit.

## Design check after V1 failure — steps per fit (2026-10-23, code 72f15b9; synthetic only, V1 truth, 30 reps, 10 starts)
- n   240 (1 windows): K=3 chosen 0.17, K=2 0.83, K=4 0.00; Xn mean -0.087 SD 0.830; Yn mean +0.405 SD 0.596; degenerate 0.00
- n   960 (4 windows): K=3 chosen 0.70, K=2 0.30, K=4 0.00; Xn mean -0.212 SD 0.403; Yn mean +0.358 SD 0.384; degenerate 0.00
- n  2880 (12 windows): K=3 chosen 1.00, K=2 0.00, K=4 0.00; Xn mean -0.355 SD 0.177; Yn mean +0.414 SD 0.229; degenerate 0.00
- n  5760 (24 windows): K=3 chosen 1.00, K=2 0.00, K=4 0.00; Xn mean -0.300 SD 0.121; Yn mean +0.402 SD 0.165; degenerate 0.00
- SD falls roughly as 1/sqrt(n). Routing SD < 0.2 needs ~2880 steps (48 h of minutes). n=240 gave K=3 in 17% here vs 4% in V1 (different seeds/starts): sampling variation.

## PRESPEC 20b section 4 — synthetic validation, per fly x light/dark (2026-10-23, code f53efb8)
- truth light Xn -0.300 Yn +0.400; dark Xn +0.200 Yn -0.100
- V1b: best K (n=T) {2: 0.0, 3: 1.0, 4: 0.0}; (n_eff) {2: 0.0, 3: 1.0, 4: 0.0}; disagree 0.00; H1 degenerate 0.00; median changes 1149.0; max EM iters 1000
-    xl mean -0.272 SD 0.238; yl mean +0.409 SD 0.200; xd mean +0.186 SD 0.272; yd mean -0.105 SD 0.230
-    V1b PASS=True
- V2b: best K (n=T) {2: 1.0, 3: 0.0, 4: 0.0}; (n_eff) {2: 1.0, 3: 0.0, 4: 0.0}; disagree 0.00; H1 degenerate 0.25; median changes 1288.5; max EM iters 1000
-    xl mean -0.440 SD 0.718; yl mean -0.330 SD 0.714; xd mean -0.127 SD 0.786; yd mean -0.269 SD 0.754
- V3b: best K (n=T) {2: 1.0, 3: 0.0, 4: 0.0}; (n_eff) {2: 1.0, 3: 0.0, 4: 0.0}; disagree 0.00; H1 degenerate 0.50; median changes 1282.0; max EM iters 1000
-    xl mean -0.130 SD 0.781; yl mean -0.149 SD 0.902; xd mean -0.102 SD 0.818; yd mean +0.224 SD 0.808
-    V2b PASS=True
-    V3b PASS=True
- elapsed 2824 s
- All three PASS. Routing SD per phase 0.20-0.27 at 2880 min/phase, matching the steps-per-fit check. Note: the batched EM loop hit its 1000-iteration cap in some fits (the cap counts until the slowest of 20 starts converges); results kept as specified.

## PRESPEC 20b primary — S/Q/W HMM per fly x light/dark, theta 0.5 (2026-10-23, code ac79c9b, report bc7c342)
Narrowest block: one fly's light (ZT 0-12) or dark (ZT 12-24) minutes pooled over all its days; per0DD whole record. Group values: mean over flies, 95% fly-bootstrap interval.
```
CS: flies 25 | best K (n=T) 2:0.00 3:0.96 4:0.04 | (n_eff) 2:0.00 3:0.88 4:0.12 | rules disagree 0.08 | flagged 0.04 | H1 degenerate 0.00
  light (non-degenerate flies 25) Xn_pred +0.030 [-0.116,+0.175]  Yn_pred +0.041 [-0.078,+0.160]  c_pred +0.005 [-0.037,+0.045]
        ffbs Xn -0.029 [-0.168,+0.117]  Yn -0.025 [-0.140,+0.099]  c_model +0.002 [-0.043,+0.044]
        vit  Xn -0.037 [-0.157,+0.083]  Yn -0.037 [-0.130,+0.063]  c_model +0.000 [-0.037,+0.037]
        model-free c -0.019 [-0.079,+0.048]; Spearman(c_obs, c_model ffbs) +0.44 p 0.028 n 25
        energetics: infinite EPR in 0.00 of flies; finite median EPR 0.032 nats/h, J -0.0131 cycles/h, affinity -0.04
  dark  (non-degenerate flies 25) Xn_pred -0.302 [-0.404,-0.191]  Yn_pred +0.216 [+0.117,+0.316]  c_pred +0.259 [+0.195,+0.323]
        ffbs Xn -0.265 [-0.366,-0.149]  Yn +0.235 [+0.124,+0.342]  c_model +0.250 [+0.187,+0.312]
        vit  Xn -0.250 [-0.388,-0.118]  Yn +0.238 [+0.119,+0.340]  c_model +0.244 [+0.176,+0.312]
        model-free c +0.111 [+0.068,+0.155]; Spearman(c_obs, c_model ffbs) +0.32 p 0.12 n 25
        energetics: infinite EPR in 0.00 of flies; finite median EPR 0.281 nats/h, J -0.2250 cycles/h, affinity -1.14
fumin: flies 53 | best K (n=T) 2:0.06 3:0.85 4:0.09 | (n_eff) 2:0.02 3:0.72 4:0.26 | rules disagree 0.21 | flagged 0.13 | H1 degenerate 0.00
  light (non-degenerate flies 53) Xn_pred -0.370 [-0.516,-0.211]  Yn_pred -0.027 [-0.177,+0.123]  c_pred +0.172 [+0.100,+0.241]
        ffbs Xn -0.498 [-0.613,-0.364]  Yn -0.188 [-0.313,-0.076]  c_model +0.178 [+0.115,+0.242]
        vit  Xn -0.512 [-0.642,-0.369]  Yn -0.215 [-0.325,-0.105]  c_model +0.177 [+0.100,+0.251]
        model-free c +0.048 [+0.018,+0.079]; Spearman(c_obs, c_model ffbs) +0.19 p 0.23 n 44
        energetics: infinite EPR in 0.21 of flies; finite median EPR 0.160 nats/h, J -0.1288 cycles/h, affinity -1.03
  dark  (non-degenerate flies 53) Xn_pred -0.466 [-0.619,-0.303]  Yn_pred +0.052 [-0.102,+0.207]  c_pred +0.259 [+0.162,+0.348]
        ffbs Xn -0.561 [-0.690,-0.420]  Yn +0.068 [-0.088,+0.212]  c_model +0.335 [+0.256,+0.414]
        vit  Xn -0.569 [-0.697,-0.424]  Yn -0.010 [-0.153,+0.140]  c_model +0.310 [+0.231,+0.392]
        model-free c +0.059 [+0.013,+0.102]; Spearman(c_obs, c_model ffbs) +0.23 p 0.12 n 45
        energetics: infinite EPR in 0.38 of flies; finite median EPR 0.193 nats/h, J -0.1171 cycles/h, affinity -1.51
per0LD: flies 27 | best K (n=T) 2:0.15 3:0.78 4:0.07 | (n_eff) 2:0.04 3:0.89 4:0.07 | rules disagree 0.11 | flagged 0.11 | H1 degenerate 0.00
  light (non-degenerate flies 27) Xn_pred -0.424 [-0.549,-0.288]  Yn_pred -0.176 [-0.319,-0.025]  c_pred +0.124 [+0.068,+0.185]
        ffbs Xn -0.426 [-0.548,-0.305]  Yn -0.175 [-0.318,-0.021]  c_model +0.126 [+0.073,+0.181]
        vit  Xn -0.474 [-0.597,-0.353]  Yn -0.218 [-0.374,-0.048]  c_model +0.128 [+0.069,+0.195]
        model-free c +0.007 [-0.030,+0.044]; Spearman(c_obs, c_model ffbs) +0.08 p 0.69 n 27
        energetics: infinite EPR in 0.04 of flies; finite median EPR 0.015 nats/h, J -0.0413 cycles/h, affinity -0.28
  dark  (non-degenerate flies 27) Xn_pred -0.473 [-0.572,-0.363]  Yn_pred -0.185 [-0.287,-0.083]  c_pred +0.144 [+0.089,+0.203]
        ffbs Xn -0.475 [-0.567,-0.379]  Yn -0.186 [-0.283,-0.077]  c_model +0.144 [+0.090,+0.201]
        vit  Xn -0.526 [-0.632,-0.420]  Yn -0.264 [-0.377,-0.156]  c_model +0.131 [+0.070,+0.196]
        model-free c -0.015 [-0.046,+0.019]; Spearman(c_obs, c_model ffbs) +0.14 p 0.48 n 27
        energetics: infinite EPR in 0.04 of flies; finite median EPR 0.163 nats/h, J -0.1967 cycles/h, affinity -0.61
per0DD: flies 25 | best K (n=T) 2:0.08 3:0.76 4:0.16 | (n_eff) 2:0.04 3:0.56 4:0.40 | rules disagree 0.28 | flagged 0.20 | H1 degenerate 0.08
  whole (non-degenerate flies 23) Xn_pred -0.341 [-0.451,-0.223]  Yn_pred +0.082 [-0.012,+0.178]  c_pred +0.211 [+0.137,+0.285]
        ffbs Xn -0.310 [-0.414,-0.189]  Yn +0.104 [+0.012,+0.199]  c_model +0.207 [+0.138,+0.277]
        vit  Xn -0.321 [-0.445,-0.195]  Yn +0.131 [+0.029,+0.235]  c_model +0.226 [+0.141,+0.314]
        model-free c +0.107 [+0.051,+0.160]; Spearman(c_obs, c_model ffbs) +0.53 p 0.0092 n 23
        energetics: infinite EPR in 0.00 of flies; finite median EPR 0.208 nats/h, J -0.2337 cycles/h, affinity -0.95
sss: flies 57 | best K (n=T) 2:0.05 3:0.95 4:0.00 | (n_eff) 2:0.05 3:0.91 4:0.04 | rules disagree 0.04 | flagged 0.05 | H1 degenerate 0.05
  light (non-degenerate flies 54) Xn_pred +0.122 [-0.064,+0.301]  Yn_pred -0.145 [-0.347,+0.066]  c_pred -0.133 [-0.216,-0.054]
        ffbs Xn +0.071 [-0.136,+0.277]  Yn -0.240 [-0.434,-0.023]  c_model -0.185 [-0.271,-0.102]
        vit  Xn +0.085 [-0.124,+0.287]  Yn -0.206 [-0.415,+0.026]  c_model -0.179 [-0.287,-0.076]
        model-free c -0.093 [-0.156,-0.036]; Spearman(c_obs, c_model ffbs) +0.28 p 0.096 n 37
        energetics: infinite EPR in 0.46 of flies; finite median EPR 0.093 nats/h, J +0.0522 cycles/h, affinity +0.81
  dark  (non-degenerate flies 54) Xn_pred +0.005 [-0.179,+0.178]  Yn_pred -0.174 [-0.355,+0.018]  c_pred -0.089 [-0.172,-0.008]
        ffbs Xn -0.124 [-0.293,+0.055]  Yn -0.221 [-0.398,-0.060]  c_model -0.052 [-0.132,+0.027]
        vit  Xn -0.145 [-0.327,+0.040]  Yn -0.249 [-0.427,-0.065]  c_model -0.053 [-0.142,+0.033]
        model-free c -0.029 [-0.098,+0.039]; Spearman(c_obs, c_model ffbs) +0.33 p 0.032 n 43
        energetics: infinite EPR in 0.46 of flies; finite median EPR 0.064 nats/h, J +0.0180 cycles/h, affinity +0.21
```
- Pre-stated sign prediction (section 8 of PRESPEC 20): c_model has the model-free c's sign in all 5 blocks where that interval excludes 0 (CS dark, fumin light, fumin dark, per0DD, sss light). PASS 5/5. Magnitudes are 1.5-6x the model-free c; per-fly Spearman correlations are weak (+0.08 to +0.53).
- Disagreement: per0LD, model c_model +0.13/+0.14 with model-free c ~0 in both phases.
- Sign convention: J and affinity are computed for the cycle H1->H2->H3, i.e. Q->A->S, which is the REVERSE of the forward cycle A->Q->S. Negative J = forward circulation, consistent with positive c.
- Infinite EPR (a transition zero in one direction only) in 21-46% of fumin and sss flies: reported, not floored.
- Not yet run: bootstrap, day split, adequacy, theta 0.33/0.75.

## POST HOC (user question, 2026-10-23): why did the scored S/W HMM split per0 flies into two groups?
Scored .mat data, accepted windows (common.py). H1 called wake-like / sleep-like if its emission row is within
total variation 0.05 of H2's / H3's. Per fly: fraction of sleep-like windows vs mean (Yn_pred - Xn_pred).
- per0 (25 flies, 544 windows): H1 wake-like 0.60, sleep-like 0.32, distinct 0.08. Flies with Yn-Xn > 0: 0.52.
  Spearman(fraction sleep-like, Yn-Xn) = -0.94, p 2.5e-12. Sleep-like windows: median Yn-Xn -1.59 (43% > 0);
  wake-like windows: median 0.00 (56% > 0).
- CS: sleep-like 0.27, rho -0.83 (p 3e-7), but sleep-like windows stay mostly positive (median +0.45), 88% of flies > 0.
- fumin, sss: H1 wake-like in 99% of windows; 100% of flies > 0.
Reading: a fly's side of the diagonal is predicted almost entirely by how often its degenerate H1 copied the
SLEEP emission row. The sign comes from the gauge choice, not from identified routing. In the S/Q/W model (20b)
per0 shows no split (85-89% of flies c > 0). Descriptive.

## ADDED AFTER 20b RESULTS (user request): count-based J_cycle, theta 0.5 (2026-10-23, code 7eacf20)
Definition as compute_HMM_energetics.m GLOBAL: J_cycle = N32 - N23 on the run-compressed hidden sequence, per hour; here averaged over 200 FFBS whole-record paths (no window seams), counts attributed to the phase / 4 h window of the arrival minute (window counts sum to the global counts, asserted). Sign: + = forward A->Q->S->A. Model J = stationary flux of the phase's fitted matrix, same sign convention.
```
CS      light n 25 | model J +0.020 [-0.024,+0.067] | count J_cycle (FFBS) +0.030 [-0.016,+0.076] | (Viterbi) +0.027 cycles/h | Spearman(model, count) +0.99 | same sign 0.96 | count EPR (FFBS) median 0.035 /h, infinite 0.00
CS      dark  n 25 | model J +0.217 [+0.155,+0.284] | count J_cycle (FFBS) +0.205 [+0.143,+0.271] | (Viterbi) +0.203 cycles/h | Spearman(model, count) +0.99 | same sign 1.00 | count EPR (FFBS) median 0.291 /h, infinite 0.00
fumin   light n 53 | model J +0.131 [+0.084,+0.177] | count J_cycle (FFBS) +0.129 [+0.082,+0.180] | (Viterbi) +0.131 cycles/h | Spearman(model, count) +0.98 | same sign 0.87 | count EPR (FFBS) median 0.139 /h, infinite 0.17
fumin   dark  n 53 | model J +0.127 [+0.089,+0.166] | count J_cycle (FFBS) +0.136 [+0.100,+0.178] | (Viterbi) +0.128 cycles/h | Spearman(model, count) +0.99 | same sign 0.92 | count EPR (FFBS) median 0.177 /h, infinite 0.34
per0LD  light n 27 | model J +0.101 [+0.051,+0.156] | count J_cycle (FFBS) +0.109 [+0.058,+0.164] | (Viterbi) +0.109 cycles/h | Spearman(model, count) +0.93 | same sign 0.89 | count EPR (FFBS) median 0.019 /h, infinite 0.04
per0LD  dark  n 27 | model J +0.187 [+0.116,+0.256] | count J_cycle (FFBS) +0.181 [+0.111,+0.250] | (Viterbi) +0.160 cycles/h | Spearman(model, count) +1.00 | same sign 1.00 | count EPR (FFBS) median 0.162 /h, infinite 0.04
per0DD  whole n 23 | model J +0.247 [+0.154,+0.353] | count J_cycle (FFBS) +0.246 [+0.159,+0.343] | (Viterbi) +0.239 cycles/h | Spearman(model, count) +1.00 | same sign 1.00 | count EPR (FFBS) median 0.206 /h, infinite 0.00
sss     light n 54 | model J -0.056 [-0.083,-0.031] | count J_cycle (FFBS) -0.056 [-0.084,-0.031] | (Viterbi) -0.050 cycles/h | Spearman(model, count) +0.94 | same sign 0.70 | count EPR (FFBS) median 0.020 /h, infinite 0.28
sss     dark  n 54 | model J -0.016 [-0.041,+0.011] | count J_cycle (FFBS) -0.018 [-0.045,+0.007] | (Viterbi) -0.019 cycles/h | Spearman(model, count) +0.99 | same sign 0.87 | count EPR (FFBS) median 0.048 /h, infinite 0.35
CS      ZT0-4..20-24 count J (cycles/h), mean over flies [SD across flies]: -0.062 [0.12]  +0.058 [0.20]  +0.094 [0.21]  +0.178 [0.18]  +0.202 [0.21]  +0.236 [0.21]
        fraction of flies with J > 0 per window: 0.28  0.56  0.60  0.84  0.84  0.84
fumin   ZT0-4..20-24 count J (cycles/h), mean over flies [SD across flies]: +0.087 [0.22]  +0.143 [0.22]  +0.157 [0.27]  +0.245 [0.27]  +0.115 [0.19]  +0.049 [0.12]
        fraction of flies with J > 0 per window: 0.58  0.60  0.74  0.77  0.62  0.45
per0LD  ZT0-4..20-24 count J (cycles/h), mean over flies [SD across flies]: +0.137 [0.16]  +0.079 [0.19]  +0.111 [0.20]  +0.085 [0.19]  +0.236 [0.22]  +0.223 [0.25]
        fraction of flies with J > 0 per window: 0.93  0.67  0.70  0.59  0.85  0.85
per0DD  ZT0-4..20-24 count J (cycles/h), mean over flies [SD across flies]: +0.260 [0.26]  +0.243 [0.25]  +0.228 [0.29]  +0.253 [0.31]  +0.278 [0.31]  +0.211 [0.28]
        fraction of flies with J > 0 per window: 0.87  0.83  0.78  0.78  0.87  0.91
sss     ZT0-4..20-24 count J (cycles/h), mean over flies [SD across flies]: -0.052 [0.14]  -0.065 [0.12]  -0.050 [0.12]  -0.004 [0.12]  -0.005 [0.15]  -0.045 [0.16]
        fraction of flies with J > 0 per window: 0.22  0.11  0.15  0.31  0.37  0.26
```
- Count J and model J agree (Spearman +0.93 to +1.00 per block); differences are within fly-bootstrap intervals.
- Per-window values come from a model with ONE transition matrix per 12 h phase: their ZT variation reflects data-driven posterior paths and relaxation after light switches, not a fitted time-varying matrix. Descriptive only; the 6 h fits (20c) are the model-level test.

## Jensen check (user request), theta 0.5 (2026-10-23, code b060abb)
Nonlinear statistics (Xn, Yn, c, count EPR) computed per FFBS path then averaged, E[f(N)], beside the plug-in on posterior-mean counts, f(E[N]). Per-path means are reported only for flies with the statistic defined on >= 50% of paths, so fly sets can differ slightly between columns.
```
CS      light | c plug-in +0.002 vs per-path mean +0.002 (paths with c defined 1.00) | Xn -0.029 vs -0.028 | Yn -0.025 vs -0.025 | EPR plug-in median 0.035 vs per-path median 0.037 /h, per-path infinite 0.00
CS      dark  | c plug-in +0.250 vs per-path mean +0.250 (paths with c defined 1.00) | Xn -0.265 vs -0.265 | Yn +0.235 vs +0.235 | EPR plug-in median 0.291 vs per-path median 0.285 /h, per-path infinite 0.00
fumin   light | c plug-in +0.178 vs per-path mean +0.170 (paths with c defined 0.88) | Xn -0.498 vs -0.470 | Yn -0.188 vs -0.189 | EPR plug-in median 0.139 vs per-path median 0.140 /h, per-path infinite 0.23
fumin   dark  | c plug-in +0.335 vs per-path mean +0.335 (paths with c defined 0.85) | Xn -0.561 vs -0.562 | Yn +0.068 vs +0.068 | EPR plug-in median 0.177 vs per-path median 0.206 /h, per-path infinite 0.39
per0LD  light | c plug-in +0.126 vs per-path mean +0.126 (paths with c defined 1.00) | Xn -0.426 vs -0.426 | Yn -0.175 vs -0.174 | EPR plug-in median 0.019 vs per-path median 0.024 /h, per-path infinite 0.07
per0LD  dark  | c plug-in +0.144 vs per-path mean +0.144 (paths with c defined 1.00) | Xn -0.475 vs -0.475 | Yn -0.186 vs -0.186 | EPR plug-in median 0.162 vs per-path median 0.160 /h, per-path infinite 0.04
per0DD  whole | c plug-in +0.207 vs per-path mean +0.207 (paths with c defined 1.00) | Xn -0.310 vs -0.310 | Yn +0.104 vs +0.104 | EPR plug-in median 0.206 vs per-path median 0.212 /h, per-path infinite 0.00
sss     light | c plug-in -0.185 vs per-path mean -0.185 (paths with c defined 0.75) | Xn +0.071 vs +0.070 | Yn -0.240 vs -0.240 | EPR plug-in median 0.020 vs per-path median 0.025 /h, per-path infinite 0.31
sss     dark  | c plug-in -0.052 vs per-path mean -0.062 (paths with c defined 0.84) | Xn -0.124 vs -0.099 | Yn -0.221 vs -0.194 | EPR plug-in median 0.048 vs per-path median 0.038 /h, per-path infinite 0.39
```
- c, Xn, Yn: E[f] and f(E) agree to <= 0.01 except fumin light Xn (0.03), sss dark Xn/Yn (0.03). J_cycle is linear: identical by construction.
- Count EPR: on 23-39% of paths in fumin and sss some edge is traversed one way only, so the per-path EPR is infinite and its posterior MEAN is infinite for those flies; medians reported.

## Rule-of-3 EPR lower bound (user suggestion), theta 0.5 (2026-10-23, code 4403df1)
Zero count b in pair (a, b) -> b* = min(3, a): (a-b) ln(a/b) is minimised over b in [0, 3] there, so the result is a 95% LOWER BOUND per term, not an estimate. Per path, then averaged over the 200 FFBS paths.
```
CS      light | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.041 /h, mean 0.067 | paths needing substitution 0.00 | plug-in on mean counts, median 0.035 /h | flies 25
CS      dark  | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.301 /h, mean 0.380 | paths needing substitution 0.00 | plug-in on mean counts, median 0.291 /h | flies 25
fumin   light | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.108 /h, mean 0.257 | paths needing substitution 0.23 | plug-in on mean counts, median 0.085 /h | flies 53
fumin   dark  | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.143 /h, mean 0.272 | paths needing substitution 0.39 | plug-in on mean counts, median 0.146 /h | flies 53
per0LD  light | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.030 /h, mean 0.165 | paths needing substitution 0.07 | plug-in on mean counts, median 0.020 /h | flies 27
per0LD  dark  | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.177 /h, mean 0.279 | paths needing substitution 0.04 | plug-in on mean counts, median 0.159 /h | flies 27
per0DD  whole | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.208 /h, mean 0.415 | paths needing substitution 0.00 | plug-in on mean counts, median 0.206 /h | flies 23
sss     light | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.031 /h, mean 0.103 | paths needing substitution 0.31 | plug-in on mean counts, median 0.024 /h | flies 54
sss     dark  | EPR 95% lower bound (rule of 3), per-path posterior mean: median over flies 0.044 /h, mean 0.086 | paths needing substitution 0.39 | plug-in on mean counts, median 0.032 /h | flies 54
```
- Finite in every fly. Group means exceed medians (right-skewed across flies). The plug-in median here includes flies that were infinite before, so it is not comparable with the earlier finite-only plug-in medians.
- Cross-check (2026-10-23): the rule-of-3 bound equals a Python port of the user's epr_count_based.m ('bound') to 8.9e-16 over 1e5 random count matrices; min per-path bound over all real flies/phases/paths = 0.0 (EPR >= 0 now asserted in code).

## POST HOC (user observation, 2026-10-23): light vs dark within fly, theta 0.5, 20b fits
Paired per fly (non-degenerate), Wilcoxon signed-rank, dark vs light:
- EPR lower bound (rule of 3, per-path mean): CS dark > light in 68% of flies, p 0.00063 (medians 0.041 / 0.301);
  fumin 51%, p 0.85; per0LD 52%, p 0.27 (medians 0.030 / 0.177); sss 54%, p 0.70.
- count J_cycle: CS 80%, p 0.00025 (median paired diff +0.18/h); fumin 53%, p 0.72; per0LD 56%, p 0.12
  (+0.07/h); sss 61%, p 0.042 (+0.03/h).
Reading: per0LD's light/dark difference in GROUP MEDIANS is not a consistent within-fly difference; paired, per0LD
sits with fumin/sss, not with CS. Caveats: n = 27 (limited power); the Q threshold reference r_f is set per
phase, so the symbol coding itself differs between light and dark. Descriptive.

## PRESPEC 20b section 3 — parametric bootstrap, 5 flies per genotype, 30 replicates (2026-10-23, code b060abb)
```
CS      light: flies 5 | SD Xn median 0.118 [0.11-0.19] | SD Yn median 0.124 [0.08-0.22] | bias Xn +0.004 Yn -0.014 | flies with undefined values 0
CS      dark : flies 5 | SD Xn median 0.125 [0.10-0.22] | SD Yn median 0.156 [0.11-0.17] | bias Xn -0.004 Yn +0.027 | flies with undefined values 0
fumin   light: flies 5 | SD Xn median 0.174 [0.15-0.55] | SD Yn median 0.247 [0.17-0.38] | bias Xn -0.034 Yn +0.010 | flies with undefined values 1
fumin   dark : flies 5 | SD Xn median 0.525 [0.14-0.69] | SD Yn median 0.338 [0.14-0.70] | bias Xn +0.076 Yn +0.048 | flies with undefined values 0
per0LD  light: flies 5 | SD Xn median 0.171 [0.09-0.20] | SD Yn median 0.165 [0.11-0.24] | bias Xn -0.016 Yn +0.022 | flies with undefined values 0
per0LD  dark : flies 5 | SD Xn median 0.150 [0.11-0.28] | SD Yn median 0.210 [0.10-0.24] | bias Xn +0.014 Yn -0.016 | flies with undefined values 0
per0DD  whole: flies 5 | SD Xn median 0.136 [0.07-0.27] | SD Yn median 0.148 [0.09-0.17] | bias Xn -0.027 Yn +0.015 | flies with undefined values 0
sss     light: flies 5 | SD Xn median 0.369 [0.22-0.83] | SD Yn median 0.241 [0.21-0.37] | bias Xn +0.027 Yn -0.059 | flies with undefined values 0
sss     dark : flies 5 | SD Xn median 0.468 [0.19-0.74] | SD Yn median 0.411 [0.24-0.71] | bias Xn +0.018 Yn +0.039 | flies with undefined values 0
```
- Bias is small everywhere (|median| <= 0.08). Per-fly precision splits by genotype: CS, per0LD, per0DD SD 0.12-0.21; fumin dark and sss light/dark SD 0.34-0.53 (few sleep transitions). Group means over 53-57 flies remain usable (SE ~ SD/sqrt(n) ~ 0.05-0.07), but per-fly routing in fumin and sss is too noisy for per-fly claims (relevant to 20e flips).

## PRESPEC 20b section 5 — day split and within-phase adequacy (2026-10-23, code b060abb; summary sqw2_checks.py)
```
day split CS      light: flies 25 | c_pred first -0.010 second +0.011 | change +0.021 [-0.085,+0.131] | Spearman -0.07 (p 0.76) | sign flips 0.44
day split CS      dark : flies 25 | c_pred first +0.237 second +0.312 | change +0.075 [-0.043,+0.198] | Spearman +0.14 (p 0.51) | sign flips 0.16
day split fumin   light: flies 49 | c_pred first +0.146 second +0.185 | change +0.039 [-0.096,+0.172] | Spearman +0.05 (p 0.71) | sign flips 0.37
day split fumin   dark : flies 47 | c_pred first +0.253 second +0.267 | change +0.015 [-0.147,+0.167] | Spearman +0.01 (p 0.95) | sign flips 0.51
day split per0LD  light: flies 27 | c_pred first +0.122 second +0.171 | change +0.049 [-0.097,+0.185] | Spearman -0.09 (p 0.65) | sign flips 0.44
day split per0LD  dark : flies 27 | c_pred first +0.141 second +0.122 | change -0.019 [-0.134,+0.081] | Spearman +0.11 (p 0.58) | sign flips 0.33
day split per0DD  whole: flies 22 | c_pred first +0.232 second +0.208 | change -0.024 [-0.137,+0.089] | Spearman +0.25 (p 0.26) | sign flips 0.14
day split sss     light: flies 42 | c_pred first -0.111 second -0.073 | change +0.039 [-0.107,+0.192] | Spearman +0.12 (p 0.44) | sign flips 0.45
day split sss     dark : flies 46 | c_pred first -0.016 second -0.134 | change -0.117 [-0.284,+0.051] | Spearman -0.13 (p 0.39) | sign flips 0.70
within-phase adequacy: fraction of 4 h windows outside the fitted model's 95% predictive band, by ZT window (0-4..20-24); columns Q, W, S fraction, symbol changes; ~0.05 expected
  CS      ZT0-4: 0.07 0.31 0.08 0.09 | ZT4-8: 0.13 0.30 0.17 0.14 | ZT8-12: 0.14 0.08 0.07 0.11 | ZT12-16: 0.05 0.04 0.06 0.07 | ZT16-20: 0.01 0.01 0.01 0.01 | ZT20-24: 0.09 0.06 0.05 0.10
  fumin   ZT0-4: 0.47 0.58 0.19 0.44 | ZT4-8: 0.11 0.19 0.08 0.17 | ZT8-12: 0.16 0.14 0.05 0.15 | ZT12-16: 0.24 0.26 0.09 0.26 | ZT16-20: 0.19 0.23 0.02 0.26 | ZT20-24: 0.24 0.27 0.02 0.25
  per0LD  ZT0-4: 0.20 0.31 0.22 0.19 | ZT4-8: 0.09 0.11 0.07 0.14 | ZT8-12: 0.12 0.08 0.03 0.10 | ZT12-16: 0.15 0.09 0.08 0.18 | ZT16-20: 0.15 0.08 0.06 0.06 | ZT20-24: 0.12 0.07 0.08 0.10
  per0DD  ZT0-4: 0.02 0.00 0.00 0.00 | ZT4-8: 0.02 0.01 0.00 0.03 | ZT8-12: 0.02 0.00 0.00 0.01 | ZT12-16: 0.04 0.01 0.00 0.00 | ZT16-20: 0.02 0.01 0.00 0.00 | ZT20-24: 0.02 0.01 0.00 0.01
  sss     ZT0-4: 0.23 0.24 0.08 0.23 | ZT4-8: 0.25 0.27 0.09 0.28 | ZT8-12: 0.24 0.35 0.14 0.26 | ZT12-16: 0.26 0.30 0.12 0.24 | ZT16-20: 0.23 0.31 0.11 0.25 | ZT20-24: 0.28 0.27 0.09 0.18
```
- Day split: no group-level change in any block (all intervals include 0). Per-fly c in the two halves is uncorrelated (Spearman -0.13 to +0.25, all ns); sign-flip fractions 0.14-0.70 must be judged against the 20e no-change null.
- Adequacy: per0DD fits within band (<= 0.04). CS: W fraction outside band in 30-31% of ZT 0-8 windows (within-light-phase structure the 12 h model averages). per0LD: 20-31% at ZT 0-4 only (lights-on). fumin: 44-58% at ZT 0-4 and 15-26% elsewhere. sss: 23-35% at all ZT (not time-of-day specific: between-day / overdispersion). The 12 h homogeneous-phase assumption is violated most at lights-on and in fumin/sss generally.

## PRESPEC 20c step 1 — 6 h blocks, synthetic (2026-10-23, code fd88bf6)
```
V1c: best K {2: 0.0, 3: 1.0, 4: 0.0}; H1 degenerate 0.00
   Xn mean -0.268 -0.335 +0.187 +0.197 SD 0.237 0.223 0.281 0.323
   Yn mean +0.444 +0.469 -0.133 -0.014 SD 0.163 0.324 0.414 0.377
   V1c PASS=False
V2c: best K {2: 1.0, 3: 0.0, 4: 0.0}; H1 degenerate 0.35
   Xn mean -0.415 -0.088 -0.001 -0.035 SD 0.820 0.886 0.930 0.900
   Yn mean +0.198 +0.014 -0.310 -0.143 SD 0.816 0.826 0.756 0.871
   V2c PASS=True
elapsed 1783 s
```
- V1c FAIL on precision: K=3 chosen 100%, biases <= 0.09, but SD exceeds 0.3 in 3 of 8 quantities (Yn blocks 2-4: 0.32-0.41; Xn block 4: 0.32). As extrapolated: 6 h blocks are borderline on this truth. V2c PASS. Per the plan, steps 2-3 proceed; the usable verdict per genotype comes from step 2.

## PRESPEC 20c step 2 — realistic truths, 6 h blocks (2026-10-24, code fd88bf6)
```
CS fly 6: K=3 chosen 1.00; Xn SD 0.26 0.25 0.31 0.32; Yn SD 0.19 0.35 0.27 0.26; Xn bias +0.06 +0.08 +0.01 +0.09; Yn bias +0.09 +0.05 +0.02 +0.01
CS fly 8: K=3 chosen 1.00; Xn SD 0.17 0.22 0.30 0.32; Yn SD 0.23 0.24 0.28 0.37; Xn bias +0.02 +0.06 +0.05 +0.25; Yn bias +0.06 -0.00 +0.01 -0.00
CS fly 11: K=3 chosen 1.00; Xn SD 0.27 0.18 0.16 0.16; Yn SD 0.24 0.15 0.21 0.29; Xn bias +0.00 -0.03 -0.10 -0.08; Yn bias -0.04 -0.06 -0.01 -0.00
CS fly 14: K=3 chosen 1.00; Xn SD 0.21 0.24 0.29 0.18; Yn SD 0.17 0.20 0.27 0.27; Xn bias -0.06 +0.05 -0.04 +0.00; Yn bias -0.02 +0.03 +0.06 -0.03
CS fly 17: K=3 chosen 1.00; Xn SD 0.20 0.26 0.23 0.21; Yn SD 0.20 0.19 0.34 0.25; Xn bias -0.02 +0.12 -0.14 +0.02; Yn bias +0.01 +0.02 -0.01 +0.00
CS: median SD over flies (Xn blocks 1-4, Yn blocks 1-4) 0.21 0.24 0.29 0.21 0.20 0.20 0.27 0.27 -> USABLE=True
per0LD fly 6: K=3 chosen 0.90; Xn SD 0.48 0.28 0.23 0.17; Yn SD 0.27 0.37 0.32 0.23; Xn bias +0.12 +0.07 -0.00 +0.06; Yn bias +0.09 -0.01 -0.08 -0.09
per0LD fly 11: K=3 chosen 1.00; Xn SD 0.18 0.21 0.17 0.15; Yn SD 0.21 0.22 0.15 0.16; Xn bias -0.03 -0.01 -0.07 -0.01; Yn bias +0.05 +0.09 +0.03 -0.03
per0LD fly 14: K=3 chosen 1.00; Xn SD 0.21 0.21 0.17 0.16; Yn SD 0.19 0.21 0.19 0.21; Xn bias -0.06 -0.01 -0.02 -0.04; Yn bias +0.01 +0.04 +0.02 +0.01
per0LD fly 23: K=3 chosen 0.95; Xn SD 0.19 0.29 0.14 0.18; Yn SD 0.29 0.29 0.24 0.27; Xn bias -0.03 -0.02 +0.01 +0.01; Yn bias +0.03 +0.05 -0.00 +0.05
per0LD fly 24: K=3 chosen 1.00; Xn SD 0.23 0.21 0.26 0.15; Yn SD 0.27 0.22 0.21 0.16; Xn bias -0.03 +0.04 +0.04 +0.07; Yn bias +0.03 -0.05 -0.04 -0.03
per0LD: median SD over flies (Xn blocks 1-4, Yn blocks 1-4) 0.21 0.21 0.17 0.16 0.27 0.22 0.21 0.21 -> USABLE=True
fumin fly 10: K=3 chosen 0.45; Xn SD 0.38 0.28 0.84 0.91; Yn SD 0.53 0.73 0.86 0.47; Xn bias -0.18 -0.15 +0.11 +0.22; Yn bias -0.36 -0.50 -0.54 -0.12
fumin fly 33: K=3 chosen 1.00; Xn SD 0.46 0.40 0.48 0.44; Yn SD 0.49 0.49 0.40 0.76; Xn bias -0.03 +0.04 +0.03 +0.04; Yn bias -0.10 +0.09 +0.05 +0.23
fumin fly 40: K=3 chosen 1.00; Xn SD 0.36 0.37 0.25 0.16; Yn SD 0.38 0.34 0.58 0.66; Xn bias -0.02 -0.06 -0.09 -0.18; Yn bias -0.08 +0.05 +0.26 -0.15
fumin fly 44: K=3 chosen 0.50; Xn SD 0.88 0.66 0.85 0.78; Yn SD 0.21 0.69 0.33 0.64; Xn bias -0.12 -0.45 -0.20 -0.29; Yn bias +0.09 +0.44 -0.12 -0.30
fumin fly 45: K=3 chosen 1.00; Xn SD 0.25 0.26 0.51 0.56; Yn SD 0.24 0.20 0.65 0.69; Xn bias +0.16 +0.07 +0.02 +0.09; Yn bias +0.06 -0.01 -0.08 -0.11
fumin: median SD over flies (Xn blocks 1-4, Yn blocks 1-4) 0.38 0.37 0.51 0.56 0.38 0.49 0.58 0.66 -> USABLE=False

Cycle direction precision, realistic truths (20 replicates per fly, 5 flies per genotype), per 6 h block:
CS      c SD median 0.15 0.17 0.20 0.18 | correct sign mean 0.76 0.72 0.84 0.79 | c bias median +0.015 -0.015 +0.045 -0.014 | true |c| median 0.17 0.17 0.24 0.24
per0LD  c SD median 0.18 0.15 0.14 0.13 | correct sign mean 0.73 0.66 0.93 0.96 | c bias median +0.031 +0.024 -0.007 -0.011 | true |c| median 0.07 0.07 0.21 0.21
fumin   c SD median 0.31 0.34 0.43 0.47 | correct sign mean 0.66 0.63 0.68 0.57 | c bias median -0.033 +0.026 +0.044 +0.015 | true |c| median 0.25 0.25 0.38 0.38
```
- USABLE: CS (median SD 0.20-0.29), per0LD (0.16-0.27). NOT usable: fumin (0.37-0.66; K=3 chosen in only 45-50% of replicates for 2 of 5 flies; biases up to 0.5).

## PRESPEC 20c step 3 + PRESPEC 20e amendment B — 6 h blocks, fly fits and group tests (2026-10-24, code 64bb252)
Narrowest block: one fly's minutes in one 6 h ZT block pooled over its days (shared emissions, 4 matrices). Bias check (ii) of amendment B (no-change null) not yet run.
```
CS (USABLE): flies 25 | best K 2:0.00 3:1.00 4:0.00 | H1 degenerate 0.00
   flies used 24 (no-cycle excluded 1)
   ZT0-6    c_pred -0.021 [-0.079,+0.039] (c>0 in 0.42) | count J -0.041 [-0.100,+0.017] /h
   ZT6-12   c_pred +0.033 [-0.026,+0.089] (c>0 in 0.71) | count J +0.112 [+0.037,+0.192] /h
   ZT12-18  c_pred +0.274 [+0.182,+0.367] (c>0 in 0.92) | count J +0.204 [+0.131,+0.284] /h
   ZT18-24  c_pred +0.205 [+0.104,+0.302] (c>0 in 0.75) | count J +0.196 [+0.103,+0.287] /h
   one-sample Wilcoxon c vs 0 (Holm): ZT0-6 p 0.51 adj 0.51 | ZT6-12 p 0.18 adj 0.36 | ZT12-18 p 8.3e-06 adj 3.3e-05 | ZT18-24 p 0.00096 adj 0.0029
   Friedman chi2 17.80 p 0.00048 | adjacent within-fly Wilcoxon (Holm): ZT0-6->ZT6-12 d +0.041 p 0.21 adj 0.42 | ZT6-12->ZT12-18 d +0.254 p 0.00018 adj 0.0007 | ZT12-18->ZT18-24 d -0.014 p 0.26 adj 0.42 | ZT18-24->ZT0-6 d -0.294 p 0.0025 adj 0.0075
   'group direction changes across the day' (amendment B rule): False
per0LD (USABLE): flies 27 | best K 2:0.19 3:0.81 4:0.00 | H1 degenerate 0.00
   flies used 25 (no-cycle excluded 2)
   ZT0-6    c_pred +0.092 [+0.021,+0.163] (c>0 in 0.68) | count J +0.105 [+0.040,+0.178] /h
   ZT6-12   c_pred +0.072 [-0.019,+0.160] (c>0 in 0.60) | count J +0.091 [+0.012,+0.175] /h
   ZT12-18  c_pred +0.085 [+0.011,+0.156] (c>0 in 0.72) | count J +0.109 [+0.025,+0.191] /h
   ZT18-24  c_pred +0.204 [+0.126,+0.286] (c>0 in 0.84) | count J +0.279 [+0.162,+0.394] /h
   one-sample Wilcoxon c vs 0 (Holm): ZT0-6 p 0.016 adj 0.048 | ZT6-12 p 0.13 adj 0.13 | ZT12-18 p 0.017 adj 0.048 | ZT18-24 p 0.0001 adj 0.00041
   Friedman chi2 6.74 p 0.081 | adjacent within-fly Wilcoxon (Holm): ZT0-6->ZT6-12 d +0.033 p 0.92 adj 1 | ZT6-12->ZT12-18 d -0.026 p 0.96 adj 1 | ZT12-18->ZT18-24 d +0.082 p 0.055 adj 0.22 | ZT18-24->ZT0-6 d -0.113 p 0.055 adj 0.22
   'group direction changes across the day' (amendment B rule): False
fumin (NOT usable: descriptive): flies 53 | best K 2:0.11 3:0.89 4:0.00 | H1 degenerate 0.00
   flies used 19 (no-cycle excluded 34)
   ZT0-6    c_pred +0.172 [+0.067,+0.275] (c>0 in 0.63) | count J +0.146 [+0.034,+0.271] /h
   ZT6-12   c_pred +0.164 [+0.018,+0.281] (c>0 in 0.79) | count J +0.244 [+0.118,+0.378] /h
   ZT12-18  c_pred +0.289 [+0.150,+0.425] (c>0 in 0.84) | count J +0.207 [+0.113,+0.318] /h
   ZT18-24  c_pred +0.213 [+0.030,+0.404] (c>0 in 0.68) | count J +0.155 [+0.060,+0.262] /h
   one-sample Wilcoxon c vs 0 (Holm): ZT0-6 p 0.012 adj 0.025 | ZT6-12 p 0.0046 adj 0.014 | ZT12-18 p 0.0012 adj 0.0047 | ZT18-24 p 0.03 adj 0.03
   Friedman chi2 4.07 p 0.25 | adjacent within-fly Wilcoxon (Holm): ZT0-6->ZT6-12 d +0.001 p 0.71 adj 1 | ZT6-12->ZT12-18 d +0.035 p 0.24 adj 0.97 | ZT12-18->ZT18-24 d -0.017 p 0.95 adj 1 | ZT18-24->ZT0-6 d -0.149 p 0.86 adj 1
   'group direction changes across the day' (amendment B rule): False
```
- CS: circulation is ~0 in the light blocks and forward in both dark blocks; within-fly change across the day is significant (Friedman p 0.0005; ZT6-12 -> 12-18 +0.25, adj p 0.0007; ZT18-24 -> 0-6 -0.29, adj p 0.0075). No block has a significant NEGATIVE group direction, so the pre-stated rule for a direction REVERSAL is not met: the magnitude switches on and off, the direction does not reverse.
- per0LD: forward in ZT0-6, 12-18 and 18-24 (adj p <= 0.048), strongest at ZT18-24; no significant within-fly change (Friedman p 0.08).
- fumin (not usable; descriptive): 34 of 53 flies excluded as 'no cycle' in at least one block; remaining 19 forward in all blocks; no within-fly change.

## PRESPEC 20b theta sensitivity, K = 3 only (2026-10-24, code b060abb)
Full logs: sqw2_0.33.log, sqw2_0.75.log, sqw2_countJ_0.33.log, sqw2_countJ_0.75.log. c_model (FFBS) group means, theta 0.33 / 0.5 / 0.75:
- CS light -0.02 / +0.00 / +0.02 (ns all); CS dark +0.22 / +0.25 / +0.31
- fumin light +0.16 / +0.18 / +0.29; fumin dark +0.24 / +0.34 / +0.48
- per0LD light +0.11 / +0.13 / +0.12; per0LD dark +0.13 / +0.14 / +0.16
- per0DD +0.18 / +0.21 / +0.24
- sss light -0.11 / -0.19 / -0.22; sss dark -0.08 / -0.05 / -0.06 (interval excludes 0 only at 0.33)
- Count J_cycle (cycles/h) has the same sign pattern at all three theta; H1 non-degenerate in the same flies at all theta.
- Reading: every DIRECTION is unchanged across theta; magnitudes grow with theta (a higher threshold labels more wake as Q). The sss light reversal holds at all three. Model-free c is consistent in sign wherever its interval excludes 0 (CS dark, fumin, per0DD, sss light at all theta).

## PRESPEC 20d — reversible null and per-fly attenuation (2026-10-24, code a171bda; stage b rerun after fixing a bug I introduced in c_obs_min, which crashed it; no result had been produced)
```
rev light: true c +0.000 EPR 0.000/h | c_pred +0.024 [-0.037,+0.083] | c_ffbs +0.024 [-0.035,+0.084] | fitted EPR median 0.031 95th pct 0.255 /h (inf 0.00)
rev dark: true c +0.000 EPR 0.000/h | c_pred -0.015 [-0.085,+0.048] | c_ffbs -0.017 [-0.078,+0.045] | fitted EPR median 0.029 95th pct 0.327 /h (inf 0.00)
V1b light: true c +0.350 EPR 0.478/h | c_pred +0.387 [+0.351,+0.425] | c_ffbs +0.387 [+0.352,+0.421] | fitted EPR median 0.635 95th pct 1.198 /h (inf 0.00)
V1b dark: true c -0.150 EPR 0.081/h | c_pred -0.156 [-0.222,-0.096] | c_ffbs -0.155 [-0.220,-0.095] | fitted EPR median 0.083 95th pct 0.500 /h (inf 0.00)
(a) PASS=True
   fly EPR CS light: fraction above reversible-null 95th pct (0.255/h): 0.00 (n 25)
   fly EPR CS dark: fraction above reversible-null 95th pct (0.327/h): 0.40 (n 25)
   fly EPR fumin light: fraction above reversible-null 95th pct (0.255/h): 0.45 (n 53)
   fly EPR fumin dark: fraction above reversible-null 95th pct (0.327/h): 0.55 (n 53)
   fly EPR per0LD light: fraction above reversible-null 95th pct (0.255/h): 0.22 (n 27)
   fly EPR per0LD dark: fraction above reversible-null 95th pct (0.327/h): 0.26 (n 27)
   fly EPR per0DD whole: fraction above reversible-null 95th pct (0.255/h): 0.39 (n 23)
   fly EPR sss light: fraction above reversible-null 95th pct (0.255/h): 0.37 (n 54)
   fly EPR sss dark: fraction above reversible-null 95th pct (0.327/h): 0.43 (n 54)

              simulated records with opposite signs of c_true and c_obs_min: 0.19
CS      light: real c_obs_min +0.019; simulated group mean +0.007 [-0.014,+0.026] -> consistent; flies outside own 95% band 0.04; sim c_true +0.006 / sim c_obs +0.007 = 0.84; real c_model +0.002 / c_obs +0.019 = 0.10
              simulated records with opposite signs of c_true and c_obs_min: 0.06
CS      dark : real c_obs_min +0.152; simulated group mean +0.160 [+0.118,+0.202] -> consistent; flies outside own 95% band 0.00; sim c_true +0.258 / sim c_obs +0.160 = 1.61; real c_model +0.250 / c_obs +0.152 = 1.64
              simulated records with opposite signs of c_true and c_obs_min: 0.21
fumin   light: real c_obs_min +0.157; simulated group mean +0.120 [+0.063,+0.160] -> consistent; flies outside own 95% band 0.10; sim c_true +0.165 / sim c_obs +0.120 = 1.37; real c_model +0.178 / c_obs +0.157 = 1.13
              simulated records with opposite signs of c_true and c_obs_min: 0.14
fumin   dark : real c_obs_min +0.207; simulated group mean +0.193 [+0.111,+0.248] -> consistent; flies outside own 95% band 0.02; sim c_true +0.313 / sim c_obs +0.193 = 1.62; real c_model +0.335 / c_obs +0.207 = 1.61
              simulated records with opposite signs of c_true and c_obs_min: 0.18
per0LD  light: real c_obs_min +0.075; simulated group mean +0.058 [+0.042,+0.079] -> consistent; flies outside own 95% band 0.07; sim c_true +0.118 / sim c_obs +0.058 = 2.02; real c_model +0.126 / c_obs +0.075 = 1.68
              simulated records with opposite signs of c_true and c_obs_min: 0.10
per0LD  dark : real c_obs_min +0.082; simulated group mean +0.083 [+0.061,+0.105] -> consistent; flies outside own 95% band 0.04; sim c_true +0.145 / sim c_obs +0.083 = 1.74; real c_model +0.144 / c_obs +0.082 = 1.77
              simulated records with opposite signs of c_true and c_obs_min: 0.07
per0DD  whole: real c_obs_min +0.114; simulated group mean +0.125 [+0.103,+0.146] -> consistent; flies outside own 95% band 0.04; sim c_true +0.217 / sim c_obs +0.125 = 1.75; real c_model +0.207 / c_obs +0.114 = 1.82
              simulated records with opposite signs of c_true and c_obs_min: 0.24
sss     light: real c_obs_min -0.111; simulated group mean -0.082 [-0.153,-0.013] -> consistent; flies outside own 95% band 0.04; sim c_true -0.165 / sim c_obs -0.082 = 2.02; real c_model -0.185 / c_obs -0.111 = 1.67
              simulated records with opposite signs of c_true and c_obs_min: 0.26
sss     dark : real c_obs_min -0.068; simulated group mean -0.035 [-0.092,+0.011] -> consistent; flies outside own 95% band 0.09; sim c_true -0.059 / sim c_obs -0.035 = 1.67; real c_model -0.052 / c_obs -0.068 = 0.77
```
- (a) PASS: on a detailed-balance truth the fitted c is 0 within +-0.03 (c_pred and FFBS, both phases); the pipeline does not manufacture circulation. EPR noise floor at this record length: median 0.03, 95th percentile 0.26-0.33 nats/h; flies above it: CS dark 40%, fumin 45-55%, sss 37-43%, per0LD 22-26%, per0DD 39%, CS light 0%.
- (b) CONSISTENT in all 9 genotype x phase blocks: each fly's fitted model reproduces the real minute-level observable current (group means inside the simulated 95% range; 0-10% of flies outside their own band). Attenuation hidden/observable ~1.6-2.0 in simulation, matching the real ratio (1.6-1.8) wherever the current is not near 0. So the model's larger circulation is what coarse-graining of its own hidden dynamics predicts.
- per0LD: the minute-level observable current is +0.075 / +0.082 (light/dark) and the model reproduces it. The earlier per0LD disagreement was with the PRESPEC 19 +-5 min transit classification (c ~ 0), a different observable.
- Hidden and observable current have opposite signs in 6-26% of simulated single records (most in weak blocks: CS light, sss).

## PRESPEC 20e sections 1-2 — direction changes across days; light vs dark (2026-10-24, code 1d59b73)
```
Section 1: across days (first vs second half), hidden-level c_pred; no-change null 8 replicates per fly
  CS      light: flies 25 (excluded 0) | observed flips 11 (0.44) | expected under no change 10.6 (0.42) | one-sided p 0.507
  CS      dark : flies 24 (excluded 1) | observed flips 4 (0.17) | expected under no change 4.6 (0.19) | one-sided p 0.746
  fumin   light: flies 36 (excluded 17) | observed flips 11 (0.31) | expected under no change 7.3 (0.20) | one-sided p 0.0658
  fumin   dark : flies 30 (excluded 23) | observed flips 8 (0.27) | expected under no change 6.5 (0.22) | one-sided p 0.306
  per0LD  light: flies 27 (excluded 0) | observed flips 12 (0.44) | expected under no change 8.1 (0.30) | one-sided p 0.0508
  per0LD  dark : flies 27 (excluded 0) | observed flips 9 (0.33) | expected under no change 7.1 (0.26) | one-sided p 0.24
  per0DD  whole: flies 22 (excluded 0) | observed flips 3 (0.14) | expected under no change 3.6 (0.16) | one-sided p 0.784
  sss     light: flies 20 (excluded 34) | observed flips 6 (0.30) | expected under no change 5.6 (0.28) | one-sided p 0.517
  sss     dark : flies 22 (excluded 32) | observed flips 10 (0.45) | expected under no change 8.3 (0.38) | one-sided p 0.276
Section 2: light vs dark within fly (12 h fits), descriptive
  CS      flies 25 | opposite signs light vs dark 0.48 | expected from estimation noise if each fly's light and dark values were its true ones ~0.50 (rough: c SD 0.08/0.10, normal approx.) | Spearman light-dark -0.14 p 0.5
  fumin   flies 48 | opposite signs light vs dark 0.40 | expected from estimation noise if each fly's light and dark values were its true ones ~0.41 (rough: c SD 0.18/0.32, normal approx.) | Spearman light-dark -0.06 p 0.7
  per0LD  flies 27 | opposite signs light vs dark 0.22 | expected from estimation noise if each fly's light and dark values were its true ones ~0.41 (rough: c SD 0.12/0.13, normal approx.) | Spearman light-dark -0.32 p 0.11
  sss     flies 37 | opposite signs light vs dark 0.27 | expected from estimation noise if each fly's light and dark values were its true ones ~0.47 (rough: c SD 0.22/0.31, normal approx.) | Spearman light-dark +0.19 p 0.27
```
- Section 1: no block shows more sign flips between the first and second half of the recording than estimation noise predicts (smallest one-sided p: per0LD light 0.051, fumin light 0.066; 9 tests, none significant after Holm). Reading as pre-stated: at ~2 days per half, these data cannot distinguish a fly that changes direction across days from one that does not. fumin and sss lose 17-34 flies to 'no cycle' in a half.
- Section 2 (descriptive): the 'expected' column adds bootstrap noise around already-noisy estimates and so overstates the noise-only rate; read only as a rough reference. per0LD and sss have fewer light/dark sign disagreements (0.22, 0.27) than that reference (0.41, 0.47); CS and fumin match it.

## PRESPEC 20e section 3 + amendment B bias check — 6 h within-phase flips (2026-10-24, code 1d59b73)
```
Section 3: within phase, 6 h blocks (block pairs 1-2 = ZT0-6 vs 6-12, 3-4 = ZT12-18 vs 18-24)
  CS      blocks 1-2 (test): flies 24 | observed flips 9 (0.38) | expected 9.4 | one-sided p 0.661 | bias check: null-replicate Wilcoxon p<0.05 in 0.00 of 8
  CS      blocks 3-4 (test): flies 25 | observed flips 8 (0.32) | expected 5.1 | one-sided p 0.0712 | bias check: null-replicate Wilcoxon p<0.05 in 0.00 of 8
  per0LD  blocks 1-2 (test): flies 26 | observed flips 14 (0.54) | expected 9.7 | one-sided p 0.0342 | bias check: null-replicate Wilcoxon p<0.05 in 0.00 of 8
  per0LD  blocks 3-4 (test): flies 26 | observed flips 9 (0.35) | expected 8.6 | one-sided p 0.512 | bias check: null-replicate Wilcoxon p<0.05 in 0.12 of 8
  fumin   blocks 1-2 (descriptive): flies 35 | observed flips 12 (0.34) | expected 10.0 | one-sided p 0.246 | bias check: null-replicate Wilcoxon p<0.05 in 0.00 of 8
  fumin   blocks 3-4 (descriptive): flies 21 | observed flips 4 (0.19) | expected 3.7 | one-sided p 0.539 | bias check: null-replicate Wilcoxon p<0.05 in 0.12 of 8
```
- No excess of within-phase sign flips survives correction: per0LD ZT0-6 vs 6-12 has p 0.034 uncorrected (14 flips vs 9.7 expected), Holm over the 4 tests in usable genotypes gives 0.14; CS ZT12-18 vs 18-24 p 0.071.
- Bias check: on the no-change null replicates the within-phase Wilcoxon test was significant in 0/8 (CS, both phases), 0/8 and 1/8 (per0LD), consistent with no estimator-made block differences. Limitation: this null holds the matrix fixed WITHIN a phase, so it checks the within-phase comparisons only; the CS light-to-dark changes (ZT6-12 -> 12-18, ZT18-24 -> 0-6) rest on the realistic-truth bias (<= 0.05 in c) against effects of 0.25-0.29.

## POST HOC (user question, 2026-10-24): how the 'expected flips' were made, and a sensitivity
- Method (as PRESPEC 20e): per fly, 8 records simulated from its whole-record fitted model (no change by construction), split identically, refitted at K=3 (10 starts); p_f = fraction of the 8 replicates whose two halves (or blocks) differ in sign; expected = sum of p_f; p-value = upper tail of the Poisson-binomial(p_f) at the observed count.
- Weakness found: with 8 replicates, p_f = 0 in 56 of 233 fly-phases (true p_f could be up to ~0.3), and 4 of those flies did flip; a p_f of 0 makes the test anti-conservative. Sensitivity with p_f smoothed as (flips + 0.5)/(n + 1):
```
  CS      light: flies 25 (excluded 0) | observed flips 11 (0.44) | expected under no change 10.8 (0.43) | one-sided p 0.544
  CS      dark : flies 24 (excluded 1) | observed flips 4 (0.17) | expected under no change 5.4 (0.23) | one-sided p 0.855
  fumin   light: flies 36 (excluded 17) | observed flips 11 (0.31) | expected under no change 8.6 (0.24) | one-sided p 0.206
  fumin   dark : flies 30 (excluded 23) | observed flips 8 (0.27) | expected under no change 7.7 (0.26) | one-sided p 0.52
  per0LD  light: flies 27 (excluded 0) | observed flips 12 (0.44) | expected under no change 8.7 (0.32) | one-sided p 0.0998
  per0LD  dark : flies 27 (excluded 0) | observed flips 9 (0.33) | expected under no change 7.8 (0.29) | one-sided p 0.365
  per0DD  whole: flies 22 (excluded 0) | observed flips 3 (0.14) | expected under no change 4.4 (0.20) | one-sided p 0.886
  sss     light: flies 20 (excluded 34) | observed flips 6 (0.30) | expected under no change 6.2 (0.31) | one-sided p 0.636
  sss     dark : flies 22 (excluded 32) | observed flips 10 (0.45) | expected under no change 8.7 (0.39) | one-sided p 0.343
  CS      blocks 1-2 (test): flies 24 | observed flips 9 (0.38) | expected 9.7 | one-sided p 0.703 | bias check: null-replicate Wilcoxon p<0.05 in 0.00 of 8
  CS      blocks 3-4 (test): flies 25 | observed flips 8 (0.32) | expected 5.9 | one-sided p 0.189 | bias check: null-replicate Wilcoxon p<0.05 in 0.00 of 8
  per0LD  blocks 1-2 (test): flies 26 | observed flips 14 (0.54) | expected 10.1 | one-sided p 0.0585 | bias check: null-replicate Wilcoxon p<0.05 in 0.00 of 8
  per0LD  blocks 3-4 (test): flies 26 | observed flips 9 (0.35) | expected 9.1 | one-sided p 0.6 | bias check: null-replicate Wilcoxon p<0.05 in 0.12 of 8
  fumin   blocks 1-2 (descriptive): flies 35 | observed flips 12 (0.34) | expected 10.8 | one-sided p 0.378 | bias check: null-replicate Wilcoxon p<0.05 in 0.00 of 8
  fumin   blocks 3-4 (descriptive): flies 21 | observed flips 4 (0.19) | expected 4.6 | one-sided p 0.716 | bias check: null-replicate Wilcoxon p<0.05 in 0.12 of 8
```
- Smallest p becomes 0.059 (per0LD ZT0-6 vs 6-12) and 0.100 (per0LD light across days); conclusions unchanged (no excess flips anywhere). Other limitation: the null is simulated from each fly's FITTED parameters (parametric bootstrap), so it inherits their estimation error.

## POST HOC (user question, 2026-10-24): EPR vs J_cycle, genotype x phase medians
Narrowest block: one fly's 12 h phase (all days); medians over flies, 95% bootstrap CI of the median. J count-based (forward +), EPR = rule-of-3 lower bound per path, path-averaged. Code fig_epr_j.py; figure figures/fig6_epr_vs_j.*
```
CS      light n 25 | J median +0.020 [-0.018,+0.088] | EPR median 0.041 [0.024,0.078] | EPR/|J| 1.99
CS      dark  n 25 | J median +0.201 [+0.095,+0.264] | EPR median 0.301 [0.065,0.389] | EPR/|J| 1.50
fumin   light n 53 | J median +0.099 [+0.037,+0.155] | EPR median 0.108 [0.046,0.253] | EPR/|J| 1.09
fumin   dark  n 53 | J median +0.109 [+0.070,+0.147] | EPR median 0.143 [0.071,0.223] | EPR/|J| 1.31
per0LD  light n 27 | J median +0.047 [+0.029,+0.109] | EPR median 0.030 [0.021,0.126] | EPR/|J| 0.64
per0LD  dark  n 27 | J median +0.197 [+0.056,+0.257] | EPR median 0.177 [0.063,0.226] | EPR/|J| 0.90
per0DD  whole n 23 | J median +0.233 [+0.139,+0.298] | EPR median 0.208 [0.077,0.365] | EPR/|J| 0.89
sss     light n 54 | J median -0.007 [-0.045,+0.000] | EPR median 0.031 [0.015,0.048] | EPR/|J| 4.39
sss     dark  n 54 | J median -0.012 [-0.041,+0.000] | EPR median 0.044 [0.020,0.072] | EPR/|J| 3.51
```

## POST HOC (user question, 2026-10-24): EPR vs J, hidden vs observable
Observable = same counting on run-compressed S/Q/W minute symbols (Q<->H1, W<->H2, S<->H3); figure figures/fig6b_epr_vs_j_hidden_vs_obs.*; code fig_epr_j_obs.py. Medians over flies, 95% bootstrap CI.
```
block | hidden J, EPR | observable J, EPR | ratio hidden/observable (J, EPR)
CS      light | +0.020 0.041 | +0.062 [+0.000,+0.125] 0.038 [0.013,0.072] | J 0.33, EPR 1.06
CS      dark  | +0.201 0.301 | +0.167 [+0.104,+0.188] 0.116 [0.054,0.189] | J 1.21, EPR 2.58
fumin   light | +0.099 0.108 | +0.083 [+0.042,+0.167] 0.058 [0.045,0.189] | J 1.19, EPR 1.85
fumin   dark  | +0.109 0.143 | +0.083 [+0.042,+0.125] 0.093 [0.046,0.150] | J 1.31, EPR 1.54
per0LD  light | +0.047 0.030 | +0.062 [+0.000,+0.146] 0.012 [0.003,0.060] | J 0.75, EPR 2.57
per0LD  dark  | +0.197 0.177 | +0.167 [+0.083,+0.208] 0.073 [0.045,0.140] | J 1.18, EPR 2.43
per0DD  whole | +0.233 0.208 | +0.177 [+0.139,+0.271] 0.113 [0.081,0.213] | J 1.32, EPR 1.84
sss     light | -0.007 0.031 | +0.000 [-0.042,+0.000] 0.009 [0.001,0.035] | J nan, EPR 3.30
sss     dark  | -0.012 0.044 | +0.000 [-0.042,+0.000] 0.029 [0.012,0.036] | J nan, EPR 1.51
```
- Observable EPR is 1.5-3.3x below hidden (coarse-graining loses irreversibility, as expected); observable J is 1.2-1.3x below hidden in the driven blocks. Observable medians are discrete (integer counts / hours).

## PRESPEC 20f — hidden vs observable EPR, with calibration (2026-10-24, code 836b5eb)
```
CS      light (not driven: descriptive) flies 25 | median EPR_h 0.041 EPR_o 0.038 | D median +0.009 [+0.003,+0.022] Wilcoxon p 0.0081 | D<0 in 0.16 (sim 0.22) | r median 0.74 [0.53,0.93], simulated 0.70 [0.50,0.87] -> consistent | E_ffbs bias vs true path +0.19, vs model +1.54
CS      dark  (driven) flies 25 | median EPR_h 0.301 EPR_o 0.116 | D median +0.112 [+0.024,+0.241] Wilcoxon p 2.6e-06 | D<0 in 0.04 (sim 0.08) | r median 0.48 [0.32,0.61], simulated 0.59 [0.43,0.71] -> consistent | E_ffbs bias vs true path +0.07, vs model +0.16 | Holm p 1.8e-05 -> hidden dissipation REPORTED
fumin   light (driven) flies 53 | median EPR_h 0.108 EPR_o 0.058 | D median +0.045 [+0.022,+0.053] Wilcoxon p 8e-05 | D<0 in 0.19 (sim 0.27) | r median 0.51 [0.40,0.79], simulated 0.67 [0.60,0.80] -> INCONSISTENT | E_ffbs bias vs true path +0.08, vs model +0.26 | Holm p 0.00032 -> hidden dissipation REPORTED
fumin   dark  (driven) flies 53 | median EPR_h 0.143 EPR_o 0.093 | D median +0.015 [+0.007,+0.076] Wilcoxon p 5.3e-05 | D<0 in 0.23 (sim 0.30) | r median 0.62 [0.42,0.84], simulated 0.70 [0.56,0.85] -> consistent | E_ffbs bias vs true path +0.01, vs model +0.01 | Holm p 0.00027 -> hidden dissipation REPORTED
per0LD  light (driven) flies 27 | median EPR_h 0.030 EPR_o 0.012 | D median +0.018 [+0.011,+0.025] Wilcoxon p 0.001 | D<0 in 0.15 (sim 0.19) | r median 0.27 [0.13,0.80], simulated 0.56 [0.41,0.82] -> INCONSISTENT | E_ffbs bias vs true path +0.22, vs model +1.32 | Holm p 0.002 -> hidden dissipation REPORTED
per0LD  dark  (driven) flies 27 | median EPR_h 0.177 EPR_o 0.073 | D median +0.058 [+0.029,+0.095] Wilcoxon p 1.6e-05 | D<0 in 0.07 (sim 0.12) | r median 0.52 [0.26,0.71], simulated 0.48 [0.32,0.70] -> consistent | E_ffbs bias vs true path +0.14, vs model +0.25 | Holm p 9.6e-05 -> hidden dissipation REPORTED
per0DD  whole (driven) flies 23 | median EPR_h 0.208 EPR_o 0.113 | D median +0.055 [+0.025,+0.141] Wilcoxon p 0.00021 | D<0 in 0.13 (sim 0.05) | r median 0.63 [0.39,0.73], simulated 0.63 [0.49,0.77] -> consistent | E_ffbs bias vs true path +0.06, vs model +0.12 | Holm p 0.00064 -> hidden dissipation REPORTED
sss     light (driven) flies 54 | median EPR_h 0.031 EPR_o 0.009 | D median +0.007 [+0.000,+0.019] Wilcoxon p 0.0016 | D<0 in 0.28 (sim 0.34) | r median 0.56 [0.26,0.81], simulated 0.72 [0.53,0.97] -> consistent | E_ffbs bias vs true path +0.00, vs model +1.39 | Holm p 0.002 -> hidden dissipation REPORTED
sss     dark  (not driven: descriptive) flies 54 | median EPR_h 0.044 EPR_o 0.029 | D median +0.005 [+0.000,+0.024] Wilcoxon p 0.073 | D<0 in 0.35 (sim 0.36) | r median 0.79 [0.45,1.00], simulated 0.79 [0.60,0.97] -> consistent | E_ffbs bias vs true path +0.03, vs model +1.06
```
- By the pre-stated rule, hidden dissipation D > 0 is 'reported' in all 7 driven blocks (Holm p <= 0.002; |bias vs true path| <= 0.22).
- BUT the calibration against the fitted model's exact stationary EPR (E_model) shows the count-based estimator is strongly biased UPWARD where irreversibility is weak: +132% per0LD light, +139% sss light (+154% CS light, +106% sss dark, not driven). In strong blocks it is modest: CS dark +16%, per0DD +12%, fumin dark +1%, per0LD dark +25%, fumin light +26%. The pre-stated criterion used the realized-path reference, which hides this; in hindsight the model reference is the physically relevant one. Hidden-dissipation values for per0LD light and sss light are dominated by finite-count bias and should NOT be interpreted; CS dark, fumin dark, per0LD dark, per0DD are interpretable, fumin light marginal.
- Consequence for wording: the rule-of-3 count EPR is a lower bound only with respect to the zero-count substitution; with finite counts the Schnakenberg sum is biased upward when the true EPR is small, so it is NOT a lower bound on the true rate in weak blocks. Methods V7 text corrected.
- Ratio r = EPR_o/EPR_h: consistent with coarse-graining of the fitted dynamics in CS dark (0.48), fumin dark (0.62), per0LD dark (0.52), per0DD (0.63), sss light; inconsistent (real lower than simulated) in fumin light (0.51 vs 0.67) and per0LD light (0.27 vs 0.56).

## Correction to the 20f reading (2026-10-25, post hoc decomposition of sqw_out/f_epr.json)
The 20f 'relative bias vs model' (+100-150% in weak blocks) is a median of ratios with small denominators and mixes two effects. Split by fitted model:
- flies whose model has all transitions in both directions: count estimator - exact = +0.000 to +0.025 nats/h (median by block), a near-constant ADDITIVE offset; it dominates only where the true EPR is ~0.01-0.03 (CS light, per0LD light, sss dark);
- flies whose model has a one-way edge (exact EPR infinite or > 1 nat/h; fumin 21-36%, sss 24-35%, few elsewhere): the exact value is huge while the count estimator stays small (median 0.01-0.06), i.e. the count estimator UNDER-reports relative to the model there.
- Figures 6 and 6b updated: weak-circulation blocks faded, offset band shown; exact-model markers NOT shown because one-way-edge flies make the model median misleading for fumin and sss. Methods V7 item (vii) reworded accordingly.

## Figure 7 (user request, 2026-10-25): three-way Xn-Yn per fly, whole record (descriptive; values from existing outputs)
Code fig_xy3.py; figures/fig7_xn_yn_three_way.*
```
(a) observable, model-free | CS | n 25 | mean Xn -0.395 Yn -0.330 | mean c +0.032 | above diagonal 0.60
(b) S/Q/W HMM, posterior | CS | n 25 | mean Xn -0.146 Yn +0.094 | mean c +0.120 | above diagonal 0.88
(c) binary HMM, Viterbi (legacy) | CS | n 25 | mean Xn -0.279 Yn +0.169 | mean c +0.224 | above diagonal 0.88
(a) observable, model-free | per0LD | n 27 | mean Xn -0.489 Yn -0.454 | mean c +0.017 | above diagonal 0.59
(a) observable, model-free | per0DD | n 25 | mean Xn -0.526 Yn -0.316 | mean c +0.105 | above diagonal 0.72
(b) S/Q/W HMM, posterior | per0LD | n 27 | mean Xn -0.462 Yn -0.194 | mean c +0.134 | above diagonal 0.89
(b) S/Q/W HMM, posterior | per0DD | n 23 | mean Xn -0.310 Yn +0.104 | mean c +0.207 | above diagonal 0.87
(c) binary HMM, Viterbi (legacy) | per0 | n 25 | mean Xn -0.024 Yn -0.217 | mean c -0.096 | above diagonal 0.44
(a) observable, model-free | fumin | n 53 | mean Xn -0.785 Yn -0.699 | mean c +0.043 | above diagonal 0.70
(b) S/Q/W HMM, posterior | fumin | n 53 | mean Xn -0.461 Yn -0.033 | mean c +0.214 | above diagonal 0.91
(c) binary HMM, Viterbi (legacy) | fumin | n 53 | mean Xn -0.951 Yn +0.647 | mean c +0.799 | above diagonal 1.00
(a) observable, model-free | sss | n 54 | mean Xn -0.461 Yn -0.538 | mean c -0.039 | above diagonal 0.37
(b) S/Q/W HMM, posterior | sss | n 53 | mean Xn +0.005 Yn -0.210 | mean c -0.107 | above diagonal 0.32
(c) binary HMM, Viterbi (legacy) | sss | n 54 | mean Xn -0.920 Yn +0.729 | mean c +0.825 | above diagonal 1.00
```

## PRESPEC 20g — round-trip types per sleep bout (2026-10-25, code 4d8f1ff; matched hidden version sqw7b.py, amendment B, POST HOC)
Full output: sqw7.log (observed + pre-specified hidden, theta 0.33/0.5/0.75), sqw7b.log (matched hidden). Figure: figures/fig8_roundtrips.* (observed + matched hidden, theta 0.5).
```
  hidden(matched) CS      light n 25 (round trips/fly 19.5) | forward 0.20 [0.17,0.24] reverse 0.23 [0.19,0.27] direct 0.24 [0.17,0.32] quiet_both 0.33 [0.24,0.42] | most common: quiet_both | fwd-rev -0.029 p 0.38 Holm 0.45
      rates/h forward 0.079 reverse 0.098 direct 0.100 quiet_both 0.129 | P(Q entry) 0.53 P(Q exit) 0.56 | joint-product forward -0.000 (p 0.75)
  hidden(matched) CS      dark  n 25 (round trips/fly 19.4) | forward 0.38 [0.33,0.43] reverse 0.11 [0.08,0.15] direct 0.19 [0.15,0.23] quiet_both 0.31 [0.25,0.38] | most common: forward | fwd-rev +0.267 p 4.2e-07 Holm 3.3e-06
      rates/h forward 0.150 reverse 0.048 direct 0.074 quiet_both 0.131 | P(Q entry) 0.70 P(Q exit) 0.43 | joint-product forward -0.011 (p 0.3)
  hidden(matched) fumin   light n 46 (round trips/fly 13.0) | forward 0.30 [0.25,0.35] reverse 0.11 [0.09,0.14] direct 0.41 [0.35,0.47] quiet_both 0.18 [0.12,0.25] | most common: direct | fwd-rev +0.189 p 1.7e-05 Holm 0.00012
      rates/h forward 0.169 reverse 0.058 direct 0.237 quiet_both 0.076 | P(Q entry) 0.48 P(Q exit) 0.29 | joint-product forward -0.011 (p 0.33)
  hidden(matched) fumin   dark  n 46 (round trips/fly 9.1) | forward 0.38 [0.31,0.45] reverse 0.07 [0.05,0.10] direct 0.35 [0.27,0.43] quiet_both 0.21 [0.12,0.29] | most common: forward | fwd-rev +0.305 p 8.5e-08 Holm 7.6e-07
      rates/h forward 0.132 reverse 0.029 direct 0.170 quiet_both 0.050 | P(Q entry) 0.58 P(Q exit) 0.28 | joint-product forward +0.003 (p 0.6)
  hidden(matched) per0LD  light n 25 (round trips/fly 19.0) | forward 0.30 [0.26,0.34] reverse 0.15 [0.11,0.20] direct 0.30 [0.22,0.38] quiet_both 0.25 [0.18,0.33] | most common: direct | fwd-rev +0.144 p 0.00049 Holm 0.0024
      rates/h forward 0.120 reverse 0.065 direct 0.129 quiet_both 0.083 | P(Q entry) 0.55 P(Q exit) 0.40 | joint-product forward -0.002 (p 0.98)
  hidden(matched) per0LD  dark  n 26 (round trips/fly 17.1) | forward 0.30 [0.24,0.35] reverse 0.18 [0.14,0.22] direct 0.36 [0.31,0.43] quiet_both 0.16 [0.12,0.22] | most common: direct | fwd-rev +0.118 p 0.012 Holm 0.036
      rates/h forward 0.112 reverse 0.059 direct 0.123 quiet_both 0.063 | P(Q entry) 0.46 P(Q exit) 0.34 | joint-product forward -0.000 (p 0.9)
  hidden(matched) per0DD  whole n 23 (round trips/fly 32.9) | forward 0.35 [0.30,0.41] reverse 0.15 [0.11,0.19] direct 0.19 [0.15,0.25] quiet_both 0.30 [0.23,0.37] | most common: forward | fwd-rev +0.202 p 8.8e-05 Holm 0.00053
      rates/h forward 0.128 reverse 0.060 direct 0.074 quiet_both 0.124 | P(Q entry) 0.66 P(Q exit) 0.45 | joint-product forward +0.003 (p 0.82)
  hidden(matched) sss     light n 36 (round trips/fly 7.6) | forward 0.08 [0.05,0.10] reverse 0.22 [0.15,0.29] direct 0.37 [0.27,0.48] quiet_both 0.34 [0.22,0.45] | most common: direct | fwd-rev -0.142 p 0.0011 Holm 0.0046
      rates/h forward 0.026 reverse 0.077 direct 0.126 quiet_both 0.088 | P(Q entry) 0.41 P(Q exit) 0.55 | joint-product forward -0.012 (p 0.096)
  hidden(matched) sss     dark  n 39 (round trips/fly 8.0) | forward 0.14 [0.10,0.18] reverse 0.20 [0.14,0.26] direct 0.41 [0.32,0.51] quiet_both 0.25 [0.16,0.34] | most common: direct | fwd-rev -0.061 p 0.22 Holm 0.45
      rates/h forward 0.050 reverse 0.060 direct 0.149 quiet_both 0.074 | P(Q entry) 0.39 P(Q exit) 0.45 | joint-product forward -0.009 (p 0.097)
```
- Observed: direct A->S->A is the most common round trip in every genotype and phase (48-81% at theta 0.5; still the largest at 0.33 and 0.75, 33-88%). Forward > reverse: CS dark (0.24 vs 0.11, Holm 0.008), fumin light/dark, per0DD (Holm <= 0.018); sss light reverse > forward (0.19 vs 0.12, ns at bout level); per0LD ns.
- Hidden (matched): forward is the single most common round trip in CS dark (38%), fumin dark (38%), per0DD (35%); forward > reverse in CS dark, fumin, per0LD, per0DD (Holm <= 0.036); reverse > forward in sss light (Holm 0.005). Which type is most common depends on theta and on the hidden definition; forward-minus-reverse is robust.
- Independence: joint minus product of marginals is within +-0.04 everywhere and mostly ns; entry and exit routes of a bout are close to independent.

## PRESPEC 20h — dwell times, observed and hidden (2026-10-25, code 64dd6eb)
Library: sqw_ref.py section 10 (runs_censored, km_survival, life_table_hazard, geometric_survival, DWELL_EDGES). A run cut at a phase boundary is censored there; its remainder in the next phase is NOT counted as a new run (its start is unobserved). Figures 9, 9s, 10, 10s. Geometric overlay in Fig 10 weighted by each fly's decoded run count (first draft weighted flies equally, which mismatched the pooled KM; corrected before reporting).
```
obs CS      light S    runs  1777 (censored 0.00) | per-fly KM median 14 min | hazard bins outside model 95% band 0.90 of 10 | h per bin: 0.000 0.000 0.000 0.088 0.070 0.058 0.059 0.057 0.041 0.020 - - -
obs CS      light wake runs  1822 (censored 0.05) | per-fly KM median 10 min | hazard bins outside model 95% band 0.80 of 10 | h per bin: 0.081 0.086 0.083 0.073 0.068 0.053 0.042 0.024 0.020 0.020 - - -
obs CS      light Q    runs  5893 (censored 0.00) | per-fly KM median 2 min | hazard bins outside model 95% band 0.33 of 6 | h per bin: 0.475 0.398 0.418 0.349 0.391 0.300 - - - - - - -
obs CS      light W    runs  5888 (censored 0.01) | per-fly KM median 2 min | hazard bins outside model 95% band 1.00 of 8 | h per bin: 0.275 0.320 0.280 0.240 0.191 0.131 0.112 0.054 - - - - -
hid CS      light H1 runs per path summed over flies  4026.0 | model mean dwell 1/(1-P_ii): median over flies 3.1 min [IQR 2.6-3.5] | decoded KM median 2 min
hid CS      light H2 runs per path summed over flies  3763.1 | model mean dwell 1/(1-P_ii): median over flies 6.4 min [IQR 4.3-8.3] | decoded KM median 3 min
hid CS      light H3 runs per path summed over flies  1739.3 | model mean dwell 1/(1-P_ii): median over flies 20.4 min [IQR 16.3-23.7] | decoded KM median 14 min
obs CS      dark  S    runs  1354 (censored 0.03) | per-fly KM median 27 min | hazard bins outside model 95% band 0.45 of 11 | h per bin: 0.000 0.000 0.000 0.044 0.032 0.029 0.031 0.033 0.026 0.023 0.024 - -
obs CS      dark  wake runs  1321 (censored 0.05) | per-fly KM median 12 min | hazard bins outside model 95% band 0.78 of 9 | h per bin: 0.061 0.060 0.054 0.056 0.071 0.088 0.062 0.052 0.055 - - - -
obs CS      dark  Q    runs  3469 (censored 0.00) | per-fly KM median 1 min | hazard bins outside model 95% band 0.17 of 6 | h per bin: 0.498 0.420 0.369 0.368 0.341 0.256 - - - - - - -
obs CS      dark  W    runs  3333 (censored 0.01) | per-fly KM median 3 min | hazard bins outside model 95% band 0.62 of 8 | h per bin: 0.268 0.244 0.233 0.213 0.162 0.112 0.128 0.097 - - - - -
hid CS      dark  H1 runs per path summed over flies  2285.6 | model mean dwell 1/(1-P_ii): median over flies 3.2 min [IQR 2.8-3.6] | decoded KM median 2 min
hid CS      dark  H2 runs per path summed over flies  2053.8 | model mean dwell 1/(1-P_ii): median over flies 7.2 min [IQR 5.4-11.9] | decoded KM median 5 min
hid CS      dark  H3 runs per path summed over flies  1328.0 | model mean dwell 1/(1-P_ii): median over flies 35.9 min [IQR 30.0-49.0] | decoded KM median 27 min
obs fumin   light S    runs   956 (censored 0.02) | per-fly KM median 7 min | hazard bins outside model 95% band 1.00 of 7 | h per bin: 0.000 0.000 0.000 0.191 0.196 0.160 0.168 - - - - - -
obs fumin   light wake runs   976 (censored 0.08) | per-fly KM median 28 min | hazard bins outside model 95% band 0.69 of 13 | h per bin: 0.015 0.014 0.029 0.029 0.030 0.029 0.023 0.023 0.016 0.010 0.006 0.005 0.005
obs fumin   light Q    runs  7501 (censored 0.00) | per-fly KM median 1 min | hazard bins outside model 95% band 0.50 of 6 | h per bin: 0.538 0.438 0.434 0.374 0.346 0.301 - - - - - - -
obs fumin   light W    runs  7867 (censored 0.01) | per-fly KM median 3 min | hazard bins outside model 95% band 0.60 of 10 | h per bin: 0.234 0.216 0.205 0.205 0.161 0.095 0.052 0.044 0.032 0.026 - - -
hid fumin   light H1 runs per path summed over flies  4574.7 | model mean dwell 1/(1-P_ii): median over flies 3.6 min [IQR 2.4-9.2] | decoded KM median 2 min
hid fumin   light H2 runs per path summed over flies  4793.9 | model mean dwell 1/(1-P_ii): median over flies 9.1 min [IQR 5.6-26.9] | decoded KM median 5 min
hid fumin   light H3 runs per path summed over flies   978.4 | model mean dwell 1/(1-P_ii): median over flies 9.2 min [IQR 7.3-10.6] | decoded KM median 8 min
obs fumin   dark  S    runs   647 (censored 0.00) | per-fly KM median 7 min | hazard bins outside model 95% band 1.00 of 7 | h per bin: 0.000 0.000 0.000 0.200 0.210 0.226 0.167 - - - - - -
obs fumin   dark  wake runs   667 (censored 0.15) | per-fly KM median 33 min | hazard bins outside model 95% band 0.77 of 13 | h per bin: 0.009 0.011 0.014 0.021 0.024 0.028 0.024 0.012 0.008 0.004 0.003 0.002 0.001
obs fumin   dark  Q    runs  7171 (censored 0.00) | per-fly KM median 1 min | hazard bins outside model 95% band 0.40 of 5 | h per bin: 0.590 0.493 0.475 0.474 0.441 - - - - - - - -
obs fumin   dark  W    runs  7505 (censored 0.01) | per-fly KM median 4 min | hazard bins outside model 95% band 0.64 of 11 | h per bin: 0.179 0.176 0.177 0.172 0.134 0.089 0.048 0.039 0.027 0.014 0.008 - -
hid fumin   dark  H1 runs per path summed over flies  4448.6 | model mean dwell 1/(1-P_ii): median over flies 2.9 min [IQR 2.2-4.3] | decoded KM median 2 min
hid fumin   dark  H2 runs per path summed over flies  4671.6 | model mean dwell 1/(1-P_ii): median over flies 12.8 min [IQR 7.8-28.5] | decoded KM median 5 min
hid fumin   dark  H3 runs per path summed over flies   643.7 | model mean dwell 1/(1-P_ii): median over flies 8.2 min [IQR 6.8-9.0] | decoded KM median 7 min
obs per0LD  light S    runs  1601 (censored 0.03) | per-fly KM median 22 min | hazard bins outside model 95% band 0.64 of 11 | h per bin: 0.000 0.000 0.000 0.055 0.058 0.044 0.040 0.030 0.024 0.021 0.016 - -
obs per0LD  light wake runs  1616 (censored 0.03) | per-fly KM median 10 min | hazard bins outside model 95% band 0.58 of 12 | h per bin: 0.074 0.053 0.069 0.069 0.080 0.067 0.049 0.036 0.021 0.006 0.011 0.015 -
obs per0LD  light Q    runs  4256 (censored 0.00) | per-fly KM median 1 min | hazard bins outside model 95% band 0.50 of 6 | h per bin: 0.517 0.447 0.399 0.401 0.311 0.213 - - - - - - -
obs per0LD  light W    runs  4531 (censored 0.01) | per-fly KM median 2 min | hazard bins outside model 95% band 0.78 of 9 | h per bin: 0.317 0.273 0.229 0.191 0.141 0.104 0.063 0.045 0.037 - - - -
hid per0LD  light H1 runs per path summed over flies  2648.4 | model mean dwell 1/(1-P_ii): median over flies 4.0 min [IQR 2.7-5.6] | decoded KM median 2 min
hid per0LD  light H2 runs per path summed over flies  2712.8 | model mean dwell 1/(1-P_ii): median over flies 7.6 min [IQR 4.3-15.8] | decoded KM median 4 min
hid per0LD  light H3 runs per path summed over flies  1583.6 | model mean dwell 1/(1-P_ii): median over flies 31.3 min [IQR 18.3-40.5] | decoded KM median 18 min
obs per0LD  dark  S    runs  2011 (censored 0.04) | per-fly KM median 18 min | hazard bins outside model 95% band 0.64 of 11 | h per bin: 0.000 0.000 0.000 0.066 0.054 0.043 0.046 0.045 0.030 0.028 0.034 - -
obs per0LD  dark  wake runs  1998 (censored 0.02) | per-fly KM median 8 min | hazard bins outside model 95% band 0.56 of 9 | h per bin: 0.065 0.073 0.087 0.095 0.093 0.074 0.058 0.046 0.049 - - - -
obs per0LD  dark  Q    runs  4507 (censored 0.00) | per-fly KM median 2 min | hazard bins outside model 95% band 0.40 of 5 | h per bin: 0.485 0.395 0.420 0.395 0.414 - - - - - - - -
obs per0LD  dark  W    runs  5014 (censored 0.00) | per-fly KM median 2 min | hazard bins outside model 95% band 0.88 of 8 | h per bin: 0.366 0.337 0.309 0.281 0.199 0.140 0.083 0.085 - - - - -
hid per0LD  dark  H1 runs per path summed over flies  2959.6 | model mean dwell 1/(1-P_ii): median over flies 3.5 min [IQR 2.8-4.1] | decoded KM median 3 min
hid per0LD  dark  H2 runs per path summed over flies  3169.3 | model mean dwell 1/(1-P_ii): median over flies 5.0 min [IQR 3.5-7.3] | decoded KM median 3 min
hid per0LD  dark  H3 runs per path summed over flies  1992.6 | model mean dwell 1/(1-P_ii): median over flies 24.0 min [IQR 19.3-34.7] | decoded KM median 17 min
obs per0DD  whole S    runs  3227 (censored 0.00) | per-fly KM median 21 min | hazard bins outside model 95% band 0.82 of 11 | h per bin: 0.000 0.000 0.000 0.050 0.042 0.046 0.056 0.050 0.037 0.033 0.018 - -
obs per0DD  whole wake runs  3231 (censored 0.00) | per-fly KM median 9 min | hazard bins outside model 95% band 0.78 of 9 | h per bin: 0.076 0.063 0.075 0.080 0.090 0.094 0.090 0.091 0.060 - - - -
obs per0DD  whole Q    runs  6374 (censored 0.00) | per-fly KM median 2 min | hazard bins outside model 95% band 0.33 of 6 | h per bin: 0.452 0.381 0.392 0.376 0.330 0.282 - - - - - - -
obs per0DD  whole W    runs  6392 (censored 0.00) | per-fly KM median 2 min | hazard bins outside model 95% band 0.14 of 7 | h per bin: 0.334 0.296 0.260 0.239 0.235 0.182 0.196 - - - - - -
hid per0DD  whole H1 runs per path summed over flies  4327.3 | model mean dwell 1/(1-P_ii): median over flies 3.4 min [IQR 2.9-4.0] | decoded KM median 3 min
hid per0DD  whole H2 runs per path summed over flies  3819.2 | model mean dwell 1/(1-P_ii): median over flies 5.8 min [IQR 5.1-7.7] | decoded KM median 4 min
hid per0DD  whole H3 runs per path summed over flies  3182.5 | model mean dwell 1/(1-P_ii): median over flies 25.4 min [IQR 19.5-33.1] | decoded KM median 20 min
obs sss     light S    runs   443 (censored 0.01) | per-fly KM median 7 min | hazard bins outside model 95% band 0.86 of 7 | h per bin: 0.000 0.000 0.000 0.201 0.180 0.158 0.093 - - - - - -
obs sss     light wake runs   493 (censored 0.18) | per-fly KM median 76 min | hazard bins outside model 95% band 0.31 of 13 | h per bin: 0.026 0.015 0.018 0.015 0.016 0.019 0.013 0.008 0.007 0.006 0.004 0.002 0.002
obs sss     light Q    runs  6943 (censored 0.00) | per-fly KM median 1 min | hazard bins outside model 95% band 0.50 of 6 | h per bin: 0.614 0.490 0.444 0.353 0.277 0.207 - - - - - - -
obs sss     light W    runs  7100 (censored 0.01) | per-fly KM median 4 min | hazard bins outside model 95% band 0.82 of 11 | h per bin: 0.200 0.189 0.172 0.139 0.115 0.085 0.065 0.050 0.026 0.017 0.025 - -
hid sss     light H1 runs per path summed over flies  3480.9 | model mean dwell 1/(1-P_ii): median over flies 3.2 min [IQR 2.0-7.9] | decoded KM median 2 min
hid sss     light H2 runs per path summed over flies  3543.7 | model mean dwell 1/(1-P_ii): median over flies 19.0 min [IQR 10.7-54.6] | decoded KM median 7 min
hid sss     light H3 runs per path summed over flies   467.2 | model mean dwell 1/(1-P_ii): median over flies 8.8 min [IQR 7.3-10.2] | decoded KM median 8 min
obs sss     dark  S    runs   594 (censored 0.02) | per-fly KM median 7 min | hazard bins outside model 95% band 0.86 of 7 | h per bin: 0.000 0.000 0.000 0.235 0.213 0.123 0.088 - - - - - -
obs sss     dark  wake runs   591 (censored 0.14) | per-fly KM median 51 min | hazard bins outside model 95% band 0.62 of 13 | h per bin: 0.025 0.030 0.027 0.034 0.026 0.019 0.017 0.011 0.009 0.005 0.004 0.005 0.003
obs sss     dark  Q    runs  8617 (censored 0.00) | per-fly KM median 1 min | hazard bins outside model 95% band 0.67 of 6 | h per bin: 0.563 0.487 0.461 0.392 0.324 0.165 - - - - - - -
obs sss     dark  W    runs  8862 (censored 0.01) | per-fly KM median 4 min | hazard bins outside model 95% band 0.60 of 10 | h per bin: 0.217 0.213 0.190 0.175 0.138 0.117 0.080 0.049 0.027 0.021 - - -
hid sss     dark  H1 runs per path summed over flies  5172.8 | model mean dwell 1/(1-P_ii): median over flies 3.2 min [IQR 2.4-7.6] | decoded KM median 2 min
hid sss     dark  H2 runs per path summed over flies  5214.0 | model mean dwell 1/(1-P_ii): median over flies 10.1 min [IQR 6.6-18.1] | decoded KM median 5 min
hid sss     dark  H3 runs per path summed over flies   593.1 | model mean dwell 1/(1-P_ii): median over flies 7.8 min [IQR 6.9-10.1] | decoded KM median 7 min
```
- Observed: the fitted model captures the broad scale of every run type but misfits the shape: hazard bins outside the model's 95% band in 14-100% of bins (median ~0.6). Structural: S runs < 5 min are impossible in the data (sleep criterion) but predicted by the model; fumin and sss sleep runs end faster at long durations than predicted; long wake and active-wake runs are heavier-tailed than predicted in several blocks. Quiet-wake (Q) runs are fitted best.
- Hidden: mean dwell 1/(1-P_ii), fly medians: H1 2.9-4.0 min in every genotype and phase; H2 5-19 min; H3 20-36 min in CS/per0, 8-9 min in fumin/sss. Decoded dwell distributions match the run-weighted geometric curves (expected, circular).

- 2026-10-25: user will plot observed dwell times from data only in the paper (distribution modelling to be done in the user's MATLAB bout library). Added figures/fig9_dwell_observed_data.* (data only); fig9_dwell_observed.* (with model overlay) kept as a supplementary diagnostic.

## PRESPEC 20i — sensitivity: fly-phases without a Q/W reference excluded (2026-10-25, code 8b697b2)
15 fly-phases lack r_f (fumin 4, sss 11; 9 of them in non-degenerate flies: fumin light 4, sss light 4, sss dark 1). Their wake minutes were coded missing.
```
fumin light all                        | c_model +0.170 [+0.103,+0.232] (n 46) | J +0.129 [+0.085,+0.181] | EPR median 0.108 | round trips fwd-rev: observed +0.073 p 0.00015 (n 49), hidden +0.189 p 1.7e-05 (n 46)
fumin light excluding 4 fly-phases     | c_model +0.182 [+0.110,+0.245] (n 44) | J +0.139 [+0.090,+0.192] | EPR median 0.150 | round trips fwd-rev: observed +0.073 p 0.00015 (n 49), hidden +0.195 p 1.3e-05 (n 45)
fumin dark  all                        | c_model +0.335 [+0.258,+0.415] (n 45) | J +0.136 [+0.100,+0.174] | EPR median 0.143 | round trips fwd-rev: observed +0.078 p 0.00013 (n 50), hidden +0.305 p 8.8e-08 (n 46)
fumin dark  excluding 0 fly-phases     | c_model +0.335 [+0.251,+0.419] (n 45) | J +0.136 [+0.100,+0.179] | EPR median 0.143 | round trips fwd-rev: observed +0.078 p 0.00013 (n 50), hidden +0.305 p 8.8e-08 (n 46)
sss   light all                        | c_model -0.185 [-0.276,-0.103] (n 39) | J -0.056 [-0.083,-0.030] | EPR median 0.031 | round trips fwd-rev: observed -0.069 p 0.057 (n 46), hidden -0.142 p 0.0011 (n 36)
sss   light excluding 4 fly-phases     | c_model -0.193 [-0.286,-0.110] (n 37) | J -0.062 [-0.090,-0.035] | EPR median 0.031 | round trips fwd-rev: observed -0.069 p 0.057 (n 46), hidden -0.147 p 0.00096 (n 35)
sss   dark  all                        | c_model -0.062 [-0.141,+0.013] (n 45) | J -0.018 [-0.044,+0.008] | EPR median 0.044 | round trips fwd-rev: observed -0.052 p 0.2 (n 52), hidden -0.061 p 0.22 (n 39)
sss   dark  excluding 1 fly-phases     | c_model -0.069 [-0.150,+0.010] (n 44) | J -0.020 [-0.047,+0.007] | EPR median 0.044 | round trips fwd-rev: observed -0.052 p 0.2 (n 52), hidden -0.061 p 0.22 (n 39)
```
- All results HOLD: signs and significance unchanged (fumin forward; sss light reversed; sss dark ns). Observed round trips are identical by construction (they need r_f).
- Noted: coding those minutes as fully missing discards the fact that they are NOT sleep; the correct partial-observation likelihood would be P(Q|H)+P(W|H). Not applied (would need refits); reported to the user.

## PRESPEC 20j — per-fly EPR vs J (hidden), linear vs quadratic (2026-10-25, code b99b021); Fig 11
```
CS      both phases n  50 | M1 EPR = -0.158 + 2.46|J|  a CI [1.54,2.99] RSS 1.147 | M2 EPR = +0.035 + 4.48J^2  c CI [4.09,5.65] RSS 0.334 | better: quadratic (M2) (bootstrap share M1 better 0.01) | exponent n 1.76 [1.46,2.10] (n pts 31)
CS      light       n  25 | M1 EPR = +0.003 + 0.65|J|  a CI [0.48,0.81] RSS 0.020 | M2 EPR = +0.028 + 2.60J^2  c CI [1.96,3.65] RSS 0.023 | better: linear (M1) (bootstrap share M1 better 0.73) | exponent n 0.91 [0.32,1.46] (n pts 12)
CS      dark        n  25 | M1 EPR = -0.217 + 2.80|J|  a CI [1.81,3.35] RSS 0.604 | M2 EPR = +0.077 + 4.36J^2  c CI [3.90,5.59] RSS 0.219 | better: quadratic (M2) (bootstrap share M1 better 0.23) | exponent n 1.71 [1.33,2.12] (n pts 19)
fumin   both phases n  96 | M1 EPR = -0.084 + 2.23|J|  a CI [1.92,2.46] RSS 1.355 | M2 EPR = +0.115 + 3.63J^2  c CI [3.10,5.08] RSS 2.109 | better: linear (M1) (bootstrap share M1 better 0.96) | exponent n 1.40 [1.20,1.56] (n pts 66)
fumin   light       n  46 | M1 EPR = -0.088 + 2.11|J|  a CI [1.75,2.36] RSS 0.466 | M2 EPR = +0.107 + 3.29J^2  c CI [2.75,4.59] RSS 0.706 | better: linear (M1) (bootstrap share M1 better 0.77) | exponent n 1.39 [1.23,1.55] (n pts 32)
fumin   dark        n  50 | M1 EPR = -0.090 + 2.43|J|  a CI [2.01,2.73] RSS 0.772 | M2 EPR = +0.112 + 4.30J^2  c CI [3.66,7.26] RSS 1.178 | better: linear (M1) (bootstrap share M1 better 0.72) | exponent n 1.42 [1.09,1.74] (n pts 34)
per0LD  both phases n  54 | M1 EPR = -0.082 + 1.87|J|  a CI [1.43,2.18] RSS 0.900 | M2 EPR = +0.023 + 3.95J^2  c CI [3.49,4.25] RSS 0.350 | better: quadratic (M2) (bootstrap share M1 better 0.01) | exponent n 1.60 [1.36,1.82] (n pts 31)
per0LD  light       n  27 | M1 EPR = -0.048 + 1.81|J|  a CI [1.11,2.33] RSS 0.335 | M2 EPR = +0.033 + 4.03J^2  c CI [3.02,5.22] RSS 0.242 | better: quadratic (M2) (bootstrap share M1 better 0.37) | exponent n 1.47 [1.03,1.95] (n pts 11)
per0LD  dark        n  27 | M1 EPR = -0.139 + 2.01|J|  a CI [1.32,2.40] RSS 0.509 | M2 EPR = +0.009 + 3.96J^2  c CI [3.39,4.25] RSS 0.099 | better: quadratic (M2) (bootstrap share M1 better 0.00) | exponent n 1.73 [1.49,1.99] (n pts 20)
per0DD  both phases n  23 | M1 EPR = -0.316 + 2.73|J|  a CI [1.43,2.97] RSS 0.727 | M2 EPR = +0.090 + 2.84J^2  c CI [2.64,5.26] RSS 0.632 | better: quadratic (M2) (bootstrap share M1 better 0.30) | exponent n 1.84 [1.52,2.32] (n pts 18)
sss     both phases n  84 | M1 EPR = -0.046 + 1.83|J|  a CI [1.41,2.22] RSS 0.504 | M2 EPR = +0.026 + 6.44J^2  c CI [5.04,8.10] RSS 0.362 | better: quadratic (M2) (bootstrap share M1 better 0.12) | exponent n 1.51 [1.28,1.77] (n pts 39)
sss     light       n  37 | M1 EPR = -0.045 + 2.00|J|  a CI [1.35,2.54] RSS 0.314 | M2 EPR = +0.030 + 6.38J^2  c CI [4.44,8.31] RSS 0.235 | better: quadratic (M2) (bootstrap share M1 better 0.15) | exponent n 1.51 [1.18,2.00] (n pts 17)
sss     dark        n  47 | M1 EPR = -0.031 + 1.49|J|  a CI [1.13,1.74] RSS 0.139 | M2 EPR = +0.021 + 6.54J^2  c CI [5.51,8.88] RSS 0.127 | better: quadratic (M2) (bootstrap share M1 better 0.20) | exponent n 1.48 [1.11,1.90] (n pts 22)
slope a (M1, both phases) minus CS, bootstrap 95% CI:
  fumin   -0.22 [-0.88,+0.73]
  per0LD  -0.59 [-1.28,+0.41]
  per0DD  +0.27 [-0.96,+1.24]
  sss     -0.63 [-1.32,+0.40]
```
- Pooled phases: quadratic (EPR = b + cJ^2) fits better than linear for CS, per0LD, per0DD, sss (bootstrap share linear-better 0.01-0.30); linear better for fumin (0.96). Power-law exponents 1.4-1.8 (CIs 1.1-2.3), all excluding 1 except where few points. Linear fits need negative intercepts (-0.05 to -0.32 nats/h, unphysical); quadratic intercepts +0.02-0.04 (CS, per0LD, sss) match the estimator offset (20f); fumin +0.12, per0DD +0.09.
- c = 1/L: CS 4.5 [4.1,5.7], per0LD 4.0 [3.5,4.3], per0DD 2.8 [2.6,5.3], fumin 3.6 [3.1,5.1], sss 6.4 [5.0,8.1] (descriptive; the pre-stated genotype contrast was on a, all ns).
- Interpretation note: for each edge with one-way traffic N and net current J, ln((N+J/2)/(N-J/2)) ~ J/N, so count EPR ~ J^2 / N when J << N. A quadratic relation therefore means the net current is small compared with the back-and-forth traffic on each edge (near-linear response per edge), even though the summed cycle affinity is ~1 nat/cycle. This corrects my earlier remark that A ~ 1 places the data outside linear response: that holds for the whole cycle, not per edge. J and EPR share counts, so errors are correlated.

## POST HOC (user request, 2026-10-25): Onsager conductance L per genotype, EPR = J^2/L through the origin (user's Methods Eq. 25 scheme), per-fly hidden points of 20j. Code onsager_L.py; figures/fig12_onsager_L.*
```
both phases CS      n  50 | 1/L = 4.66 +- 0.14 | L = 0.215 +- 0.006 (95% CI 0.203-0.228; fly bootstrap 0.171-0.229) | R2(origin) 0.96 | L with offset subtracted 0.220
both phases per0LD  n  54 | 1/L = 4.08 +- 0.12 | L = 0.245 +- 0.007 (95% CI 0.231-0.261; fly bootstrap 0.226-0.271) | R2(origin) 0.95 | L with offset subtracted 0.252
both phases per0DD  n  23 | 1/L = 3.03 +- 0.17 | L = 0.330 +- 0.018 (95% CI 0.296-0.373; fly bootstrap 0.203-0.361) | R2(origin) 0.94 | L with offset subtracted 0.335
both phases fumin   n  96 | 1/L = 4.21 +- 0.19 | L = 0.237 +- 0.011 (95% CI 0.218-0.260; fly bootstrap 0.171-0.274) | R2(origin) 0.84 | L with offset subtracted 0.243
both phases sss     n  84 | 1/L = 6.92 +- 0.28 | L = 0.144 +- 0.006 (95% CI 0.134-0.157; fly bootstrap 0.119-0.178) | R2(origin) 0.88 | L with offset subtracted 0.153
   both phases: per0LD vs CS Wald z -3.11 p 0.0019 BH 0.0025
   both phases: per0DD vs CS Wald z -7.43 p 1.1e-13 BH 4.5e-13
   both phases: fumin vs CS Wald z -1.91 p 0.056 BH 0.056
   both phases: sss vs CS Wald z +7.31 p 2.7e-13 BH 5.4e-13
light       CS      n  25 | 1/L = 3.36 +- 0.32 | L = 0.297 +- 0.029 (95% CI 0.248-0.371; fly bootstrap 0.212-0.366) | R2(origin) 0.82 | L with offset subtracted 0.354
light       per0LD  n  27 | 1/L = 4.24 +- 0.27 | L = 0.236 +- 0.015 (95% CI 0.208-0.271; fly bootstrap 0.158-0.304) | R2(origin) 0.90 | L with offset subtracted 0.243
light       fumin   n  46 | 1/L = 3.77 +- 0.20 | L = 0.265 +- 0.014 (95% CI 0.239-0.298; fly bootstrap 0.192-0.319) | R2(origin) 0.88 | L with offset subtracted 0.272
light       sss     n  37 | 1/L = 6.82 +- 0.39 | L = 0.147 +- 0.008 (95% CI 0.131-0.166; fly bootstrap 0.115-0.195) | R2(origin) 0.89 | L with offset subtracted 0.153
   light: per0LD vs CS Wald z +2.08 p 0.038 BH 0.056
   light: fumin vs CS Wald z +1.06 p 0.29 BH 0.29
   light: sss vs CS Wald z +6.78 p 1.2e-11 BH 3.6e-11
dark        CS      n  25 | 1/L = 4.70 +- 0.19 | L = 0.213 +- 0.008 (95% CI 0.197-0.231; fly bootstrap 0.163-0.227) | R2(origin) 0.96 | L with offset subtracted 0.217
dark        per0LD  n  27 | 1/L = 4.01 +- 0.11 | L = 0.249 +- 0.007 (95% CI 0.236-0.264; fly bootstrap 0.234-0.277) | R2(origin) 0.98 | L with offset subtracted 0.257
dark        per0DD  n  23 | 1/L = 3.03 +- 0.17 | L = 0.330 +- 0.018 (95% CI 0.296-0.373; fly bootstrap 0.202-0.360) | R2(origin) 0.94 | L with offset subtracted 0.335
dark        fumin   n  50 | 1/L = 4.99 +- 0.32 | L = 0.200 +- 0.013 (95% CI 0.178-0.230; fly bootstrap 0.126-0.244) | R2(origin) 0.83 | L with offset subtracted 0.206
dark        sss     n  47 | 1/L = 7.24 +- 0.43 | L = 0.138 +- 0.008 (95% CI 0.123-0.157; fly bootstrap 0.108-0.163) | R2(origin) 0.86 | L with offset subtracted 0.151
   dark: per0LD vs CS Wald z -3.21 p 0.0013 BH 0.0018
   dark: per0DD vs CS Wald z -6.65 p 2.9e-11 BH 1.2e-10
   dark: fumin vs CS Wald z +0.77 p 0.44 BH 0.44
   dark: sss vs CS Wald z +5.37 p 8e-08 BH 1.6e-07
fly-bootstrap comparison with CS (pooled phases), L difference and 95% CI, two-sided bootstrap p:
   per0LD  dL +0.030 [+0.008,+0.077] p 0.011
   per0DD  dL +0.115 [-0.007,+0.167] p 0.0645
   fumin   dL +0.023 [-0.047,+0.076] p 0.447
   sss     dL -0.070 [-0.101,-0.020] p 0.008
   per0DD - per0LD dL [-0.044,+0.123] p 0.179
```
- OLS error bars and Wald tests treat a fly's light and dark points as independent; the fly bootstrap is the honest interval and gives wider, asymmetric CIs. By bootstrap (pooled phases): sss L lower than CS (p 0.008), per0LD higher (p 0.011), per0DD higher but ns (p 0.065; one fly with J ~ 0.95 dominates), fumin ns. Subtracting the 0.02 estimator offset raises L by 2-6%.

## PRESPEC 20k — route vs bout duration (2026-10-26, code 05f7bac; hidden null with 400 simulations after amendment A; first run with 40 kept as sqw10_nsim40.log)
```
R1_exit_vs_sleep         observed CS      light flies 25 | D +0.087 | null mean +0.001 | p 0.125 Holm 0.75
R1_exit_vs_sleep         observed CS      dark  flies 24 | D -0.293 | null mean +0.002 | p 0 Holm 0  *
R1_exit_vs_sleep         observed fumin   light flies 25 | D -0.002 | null mean -0.000 | p 0.994 Holm 1
R1_exit_vs_sleep         observed fumin   dark  flies 15 | D -0.061 | null mean +0.001 | p 0.349 Holm 1
R1_exit_vs_sleep         observed per0LD  light flies 26 | D -0.228 | null mean +0.000 | p 0.005 Holm 0.04  *
R1_exit_vs_sleep         observed per0LD  dark  flies 26 | D -0.121 | null mean +0.002 | p 0.091 Holm 0.637
R1_exit_vs_sleep         observed per0DD  whole flies 23 | D -0.028 | null mean -0.001 | p 0.589 Holm 1
R1_exit_vs_sleep         observed sss     light flies 32 | D +0.010 | null mean +0.000 | p 0.848 Holm 1
R1_exit_vs_sleep         observed sss     dark  flies 31 | D +0.008 | null mean +0.000 | p 0.873 Holm 1
R1_exit_vs_sleep         hidden   CS      light flies 24 | D +0.041 | null mean -0.031 | p 0.195 Holm 1
R1_exit_vs_sleep         hidden   CS      dark  flies 25 | D -0.275 | null mean +0.017 | p 0.00499 Holm 0.0449  *
R1_exit_vs_sleep         hidden   fumin   light flies 29 | D -0.053 | null mean -0.010 | p 0.559 Holm 1
R1_exit_vs_sleep         hidden   fumin   dark  flies 18 | D -0.144 | null mean -0.013 | p 0.354 Holm 1
R1_exit_vs_sleep         hidden   per0LD  light flies 27 | D -0.024 | null mean -0.008 | p 0.813 Holm 1
R1_exit_vs_sleep         hidden   per0LD  dark  flies 25 | D -0.039 | null mean +0.009 | p 0.409 Holm 1
R1_exit_vs_sleep         hidden   per0DD  whole flies 23 | D -0.027 | null mean -0.000 | p 0.579 Holm 1
R1_exit_vs_sleep         hidden   sss     light flies 18 | D +0.021 | null mean +0.000 | p 0.868 Holm 1
R1_exit_vs_sleep         hidden   sss     dark  flies 23 | D +0.004 | null mean +0.013 | p 0.883 Holm 1
R2_entry_vs_wake_before  observed CS      light flies 25 | D -0.263 | null mean +0.000 | p 0 Holm 0  *
R2_entry_vs_wake_before  observed CS      dark  flies 25 | D +0.072 | null mean +0.001 | p 0.234 Holm 0.702
R2_entry_vs_wake_before  observed fumin   light flies 30 | D -0.322 | null mean +0.004 | p 0.004 Holm 0.028  *
R2_entry_vs_wake_before  observed fumin   dark  flies 29 | D -0.146 | null mean +0.002 | p 0.294 Holm 0.702
R2_entry_vs_wake_before  observed per0LD  light flies 26 | D -0.180 | null mean +0.000 | p 0.002 Holm 0.016  *
R2_entry_vs_wake_before  observed per0LD  dark  flies 27 | D -0.077 | null mean +0.000 | p 0.127 Holm 0.508
R2_entry_vs_wake_before  observed per0DD  whole flies 23 | D -0.044 | null mean -0.001 | p 0.076 Holm 0.38
R2_entry_vs_wake_before  observed sss     light flies 29 | D -0.036 | null mean -0.001 | p 0.819 Holm 0.819
R2_entry_vs_wake_before  observed sss     dark  flies 28 | D -0.329 | null mean +0.005 | p 0.03 Holm 0.18
R2_entry_vs_wake_before  hidden   CS      light flies 25 | D -0.135 | null mean -0.028 | p 0.02 Holm 0.18
R2_entry_vs_wake_before  hidden   CS      dark  flies 25 | D +0.027 | null mean -0.017 | p 0.339 Holm 1
R2_entry_vs_wake_before  hidden   fumin   light flies 41 | D -0.051 | null mean -0.057 | p 0.903 Holm 1
R2_entry_vs_wake_before  hidden   fumin   dark  flies 29 | D +0.041 | null mean +0.004 | p 0.773 Holm 1
R2_entry_vs_wake_before  hidden   per0LD  light flies 26 | D -0.104 | null mean -0.042 | p 0.195 Holm 1
R2_entry_vs_wake_before  hidden   per0LD  dark  flies 26 | D -0.016 | null mean +0.007 | p 0.454 Holm 1
R2_entry_vs_wake_before  hidden   per0DD  whole flies 23 | D -0.018 | null mean -0.016 | p 0.903 Holm 1
R2_entry_vs_wake_before  hidden   sss     light flies 17 | D -0.416 | null mean -0.079 | p 0.0998 Holm 0.798
R2_entry_vs_wake_before  hidden   sss     dark  flies 22 | D +0.028 | null mean -0.048 | p 0.608 Holm 1
R3_entry_vs_sleep        observed CS      light flies 25 | D +0.048 | null mean -0.001 | p 0.39 Holm 1
R3_entry_vs_sleep        observed CS      dark  flies 25 | D -0.166 | null mean -0.001 | p 0.019 Holm 0.171
R3_entry_vs_sleep        observed fumin   light flies 30 | D -0.071 | null mean -0.000 | p 0.046 Holm 0.368
R3_entry_vs_sleep        observed fumin   dark  flies 29 | D -0.032 | null mean +0.001 | p 0.454 Holm 1
R3_entry_vs_sleep        observed per0LD  light flies 26 | D -0.122 | null mean -0.000 | p 0.098 Holm 0.637
R3_entry_vs_sleep        observed per0LD  dark  flies 27 | D -0.119 | null mean -0.002 | p 0.091 Holm 0.637
R3_entry_vs_sleep        observed per0DD  whole flies 23 | D -0.066 | null mean -0.000 | p 0.124 Holm 0.637
R3_entry_vs_sleep        observed sss     light flies 29 | D -0.022 | null mean -0.000 | p 0.693 Holm 1
R3_entry_vs_sleep        observed sss     dark  flies 28 | D +0.058 | null mean +0.001 | p 0.213 Holm 0.852
R3_entry_vs_sleep        hidden   CS      light flies 25 | D +0.111 | null mean -0.000 | p 0.0499 Holm 0.449
R3_entry_vs_sleep        hidden   CS      dark  flies 25 | D -0.080 | null mean -0.005 | p 0.334 Holm 1
R3_entry_vs_sleep        hidden   fumin   light flies 41 | D -0.065 | null mean -0.002 | p 0.224 Holm 1
R3_entry_vs_sleep        hidden   fumin   dark  flies 29 | D -0.048 | null mean -0.001 | p 0.569 Holm 1
R3_entry_vs_sleep        hidden   per0LD  light flies 26 | D -0.118 | null mean +0.002 | p 0.0499 Holm 0.449
R3_entry_vs_sleep        hidden   per0LD  dark  flies 26 | D -0.025 | null mean -0.000 | p 0.623 Holm 1
R3_entry_vs_sleep        hidden   per0DD  whole flies 23 | D -0.071 | null mean -0.000 | p 0.0898 Holm 0.628
R3_entry_vs_sleep        hidden   sss     light flies 17 | D -0.031 | null mean +0.011 | p 0.788 Holm 1
R3_entry_vs_sleep        hidden   sss     dark  flies 22 | D -0.089 | null mean -0.007 | p 0.419 Holm 1
```
- Significant (Holm < 0.05), all with D < 0 (quiet routes with SHORTER bouts):
  R1 exit vs sleep-bout length: observed CS dark (-0.29), per0LD light (-0.23); hidden CS dark (-0.28, beyond all 400 Markov simulations: the fitted Markov model cannot produce it).
  R2 entry vs prior wake length: observed CS light (-0.26), fumin light (-0.32), per0LD light (-0.18); none at the hidden level (largest: CS light -0.14, p 0.02 uncorrected).
  R3: none.
- Reading: CS at night wakes from long sleep bouts directly into active wake more often than from short bouts, beyond what the Markov model allows: exit routing has memory of sleep-bout length. R2 (observed) may partly reflect classification (short wake bouts are quieter overall); it is not confirmed at the hidden level.
- Exports: route_duration_observed_theta0.5.csv; route_duration_hidden_theta0.5.csv.gz (20 posterior paths per fly). Figures 13, 13b. Recipe: FIGURE_RECIPES section I.

## PRESPEC 20l — energy landscape (2026-10-29, code ); Figs 14, 15 (Viterbi, posterior), 13c
```
(1) state energies relative to H1 (nats), median [fly-bootstrap 95% CI]
  E2_minus_E1 CS      light n 25 median -0.57 [-0.65,-0.50]
  E2_minus_E1 CS      dark  n 25 median -0.69 [-1.00,-0.47]
  E2_minus_E1 per0LD  light n 27 median -0.46 [-0.83,-0.19]
  E2_minus_E1 per0LD  dark  n 27 median -0.35 [-0.70,-0.15]
  E2_minus_E1 per0DD  whole n 23 median -0.38 [-0.58,-0.26]
  E2_minus_E1 fumin   light n 46 median -0.92 [-0.97,-0.68]
  E2_minus_E1 fumin   dark  n 50 median -1.44 [-1.57,-1.27]
  E2_minus_E1 sss     light n 37 median -1.32 [-1.59,-1.18]
  E2_minus_E1 sss     dark  n 47 median -1.03 [-1.14,-0.88]
  E3_minus_E1 CS      light n 25 median -1.08 [-1.41,-0.71]
  E3_minus_E1 CS      dark  n 25 median -1.85 [-2.11,-1.71]
  E3_minus_E1 per0LD  light n 27 median -1.73 [-1.89,-1.29]
  E3_minus_E1 per0LD  dark  n 27 median -1.61 [-1.95,-1.29]
  E3_minus_E1 per0DD  whole n 23 median -1.85 [-1.95,-1.28]
  E3_minus_E1 fumin   light n 46 median +0.74 [+0.48,+1.22]
  E3_minus_E1 fumin   dark  n 50 median +1.07 [+0.87,+1.47]
  E3_minus_E1 sss     light n 37 median +1.13 [+0.85,+1.58]
  E3_minus_E1 sss     dark  n 47 median +1.38 [+0.95,+1.61]
(2) landscape prediction vs counted routing (viterbi): median(counted - predicted), Spearman
  viterbi $F_{S\to W}$ ( CS      light   n 25 median diff -0.021 Spearman +0.86
  viterbi $F_{S\to W}$ ( per0LD  light   n 27 median diff -0.044 Spearman +0.95
  viterbi $F_{S\to W}$ ( fumin   light   n 45 median diff -0.000 Spearman +0.81
  viterbi $F_{S\to W}$ ( sss     light   n 33 median diff -0.011 Spearman +0.97
  viterbi $F_{W\to S}$ ( CS      light   n 25 median diff -0.028 Spearman +0.84
  viterbi $F_{W\to S}$ ( per0LD  light   n 27 median diff -0.030 Spearman +0.92
  viterbi $F_{W\to S}$ ( fumin   light   n 45 median diff +0.000 Spearman +0.92
  viterbi $F_{W\to S}$ ( sss     light   n 34 median diff +0.000 Spearman +0.97
  viterbi $F_{S\to W}$ ( CS      dark/DD n 25 median diff +0.066 Spearman +0.87
  viterbi $F_{S\to W}$ ( per0LD  dark/DD n 27 median diff -0.006 Spearman +0.86
  viterbi $F_{S\to W}$ ( per0DD  dark/DD n 23 median diff +0.055 Spearman +0.76
  viterbi $F_{S\to W}$ ( fumin   dark/DD n 47 median diff +0.002 Spearman +0.90
  viterbi $F_{S\to W}$ ( sss     dark/DD n 43 median diff -0.034 Spearman +0.96
  viterbi $F_{W\to S}$ ( CS      dark/DD n 25 median diff +0.055 Spearman +0.95
  viterbi $F_{W\to S}$ ( per0LD  dark/DD n 27 median diff -0.050 Spearman +0.89
  viterbi $F_{W\to S}$ ( per0DD  dark/DD n 23 median diff +0.067 Spearman +0.91
  viterbi $F_{W\to S}$ ( fumin   dark/DD n 44 median diff -0.003 Spearman +0.93
  viterbi $F_{W\to S}$ ( sss     dark/DD n 43 median diff -0.002 Spearman +0.96
(2) landscape prediction vs counted routing (ffbs): median(counted - predicted), Spearman
  ffbs $F_{S\to W}$ ( CS      light   n 25 median diff -0.053 Spearman +0.96
  ffbs $F_{S\to W}$ ( per0LD  light   n 27 median diff +0.010 Spearman +0.99
  ffbs $F_{S\to W}$ ( fumin   light   n 45 median diff -0.019 Spearman +0.95
  ffbs $F_{S\to W}$ ( sss     light   n 33 median diff -0.000 Spearman +1.00
  ffbs $F_{W\to S}$ ( CS      light   n 25 median diff -0.048 Spearman +0.92
  ffbs $F_{W\to S}$ ( per0LD  light   n 27 median diff +0.009 Spearman +0.99
  ffbs $F_{W\to S}$ ( fumin   light   n 45 median diff -0.009 Spearman +0.99
  ffbs $F_{W\to S}$ ( sss     light   n 34 median diff +0.000 Spearman +0.99
  ffbs $F_{S\to W}$ ( CS      dark/DD n 25 median diff +0.034 Spearman +0.94
  ffbs $F_{S\to W}$ ( per0LD  dark/DD n 27 median diff +0.000 Spearman +0.97
  ffbs $F_{S\to W}$ ( per0DD  dark/DD n 23 median diff +0.044 Spearman +0.96
  ffbs $F_{S\to W}$ ( fumin   dark/DD n 47 median diff +0.012 Spearman +0.93
  ffbs $F_{S\to W}$ ( sss     dark/DD n 43 median diff -0.004 Spearman +0.99
  ffbs $F_{W\to S}$ ( CS      dark/DD n 25 median diff +0.016 Spearman +0.99
  ffbs $F_{W\to S}$ ( per0LD  dark/DD n 27 median diff +0.004 Spearman +0.99
  ffbs $F_{W\to S}$ ( per0DD  dark/DD n 23 median diff +0.028 Spearman +0.98
  ffbs $F_{W\to S}$ ( fumin   dark/DD n 45 median diff +0.003 Spearman +1.00
  ffbs $F_{W\to S}$ ( sss     dark/DD n 43 median diff -0.000 Spearman +0.99
```
- (1) CS and per0: wake H2 and sleep H3 lie below the regulator H1 (E2-E1 -0.35 to -0.69, E3-E1 -1.08 to -1.85 nats); CS sleep is 0.8 nats deeper at night than by day. fumin and sss: H2 further below H1 (-0.9 to -1.4) but H3 ABOVE H1 (+0.7 to +1.4). Qualitatively the user's binary-model finding (sleep/wake wells below the regulator in wt/per0, at or above it in fmn/sss), with smaller magnitudes.
- (2) Landscape prediction vs counted routing per fly: close agreement (Viterbi Spearman 0.76-0.97, |median diff| <= 0.07; posterior 0.92-1.00, <= 0.05). Consistency check, as stated in the plan; supplementary.
- (3) Fig 13c: the CS-dark exit curve falls from ~0.52 to ~0.30 across sleep-bout length, crossing the flat landscape line (0.35); fumin dark falls too (ns in 20k). Offsets between curves and lines elsewhere are consistent with the matched-definition difference stated in the plan.

## Presentation rule for Figs 13 / 13c (2026-10-29, user-approved after seeing the pooled curves)
Flies weighted equally per duration bin, bins with < 10 contributing flies omitted, bootstrap-over-flies intervals (route_bins.py). Effect: CS dark exit curve flattens visually (0.44, 0.44, 0.49, 0.33, 0.32) though its within-fly test stays significant; fumin dark (0.31, 0.19, 0.08) and sss dark (0.43, 0.50, 0.59) tails remain, each from >= 10 flies but with wide intervals, and their within-fly tests remain ns (D -0.14 p 0.35; +0.004 p 0.88). Per-fly proportions in sparse bins rest on 1-2 bouts per fly, so the binned curves stay descriptive; the within-fly D (Fig 13b) is the test.

## Fig 13d (2026-10-29, user request): per-fly D, flies as points, group mean, null range of the mean (fig_perfly_D.py; per-fly values fig13d.log)
- R1 CS dark: 79% of flies D < 0 (observed), 76% (hidden); per0LD light observed 65%. Spread is wide in fumin and sss, especially R2 (few bouts per fly).

## Fig 16 (2026-10-29, user request): R1 main-figure candidate (fig_R1_main.py). CS dark hidden P(quiet exit) by bin, fly-weighted: 0.44, 0.44, 0.49, 0.33, 0.32 vs flat landscape prediction 0.35; observed 0.24, 0.26, 0.23, 0.12, 0.13.

## PRESPEC 20m — 30-s vs 1-min steps, CS and fumin (2026-10-29, code 4844dd3); Fig 17
```
degenerate H1: 1 min 0 flies, 30 s 0 flies (of 78)
h1_dwell_min  CS    light n 25 | 1 min median +3.105 | 30 s median +2.116 | ratio of medians 0.68 | paired Wilcoxon p 1.2e-07 | Spearman +0.62
h1_dwell_min  CS    dark  n 25 | 1 min median +3.163 | 30 s median +2.312 | ratio of medians 0.73 | paired Wilcoxon p 6e-08 | Spearman +0.30
h1_dwell_min  fumin light n 46 | 1 min median +3.491 | 30 s median +1.942 | ratio of medians 0.56 | paired Wilcoxon p 4.2e-11 | Spearman +0.65
h1_dwell_min  fumin dark  n 46 | 1 min median +2.543 | 30 s median +1.805 | ratio of medians 0.71 | paired Wilcoxon p 1.1e-10 | Spearman +0.68
h1_one_step   CS    light n 25 | 1 min median +0.302 | 30 s median +0.225 | ratio of medians 0.75 | paired Wilcoxon p 0.00081 | Spearman +0.58
h1_one_step   CS    dark  n 25 | 1 min median +0.312 | 30 s median +0.213 | ratio of medians 0.68 | paired Wilcoxon p 0.00038 | Spearman +0.22
h1_one_step   fumin light n 46 | 1 min median +0.288 | 30 s median +0.265 | ratio of medians 0.92 | paired Wilcoxon p 0.071 | Spearman +0.61
h1_one_step   fumin dark  n 46 | 1 min median +0.362 | 30 s median +0.270 | ratio of medians 0.75 | paired Wilcoxon p 0.00013 | Spearman +0.68
J             CS    light n 25 | 1 min median +0.023 | 30 s median +0.005 | ratio of medians 0.20 | paired Wilcoxon p 0.63 | Spearman +0.73
J             CS    dark  n 25 | 1 min median +0.208 | 30 s median +0.189 | ratio of medians 0.91 | paired Wilcoxon p 0.25 | Spearman +0.86
J             fumin light n 46 | 1 min median +0.130 | 30 s median +0.158 | ratio of medians 1.22 | paired Wilcoxon p 0.036 | Spearman +0.73
J             fumin dark  n 46 | 1 min median +0.127 | 30 s median +0.128 | ratio of medians 1.01 | paired Wilcoxon p 0.44 | Spearman +0.74
EPR           CS    light n 25 | 1 min median +0.041 | 30 s median +0.034 | ratio of medians 0.85 | paired Wilcoxon p 0.89 | Spearman +0.33
EPR           CS    dark  n 25 | 1 min median +0.299 | 30 s median +0.221 | ratio of medians 0.74 | paired Wilcoxon p 0.41 | Spearman +0.86
EPR           fumin light n 46 | 1 min median +0.160 | 30 s median +0.195 | ratio of medians 1.22 | paired Wilcoxon p 0.14 | Spearman +0.65
EPR           fumin dark  n 46 | 1 min median +0.169 | 30 s median +0.153 | ratio of medians 0.90 | paired Wilcoxon p 0.92 | Spearman +0.62
c_ffbs        CS    light n 25 | 1 min median +0.009 | 30 s median -0.016 | ratio of medians -1.80 | paired Wilcoxon p 0.56 | Spearman +0.69 | same sign 0.76
c_ffbs        CS    dark  n 25 | 1 min median +0.266 | 30 s median +0.222 | ratio of medians 0.84 | paired Wilcoxon p 0.09 | Spearman +0.88 | same sign 0.92
c_ffbs        fumin light n 44 | 1 min median +0.203 | 30 s median +0.246 | ratio of medians 1.21 | paired Wilcoxon p 0.13 | Spearman +0.65 | same sign 0.86
c_ffbs        fumin dark  n 41 | 1 min median +0.307 | 30 s median +0.301 | ratio of medians 0.98 | paired Wilcoxon p 0.85 | Spearman +0.54 | same sign 0.90
R1_D          CS    light n 24 | 1 min median +0.043 | 30 s median +0.019 | ratio of medians 0.43 | paired Wilcoxon p 0.66 | Spearman +0.47 | same sign 0.75
R1_D          CS    dark  n 25 | 1 min median -0.299 | 30 s median -0.226 | ratio of medians 0.76 | paired Wilcoxon p 0.096 | Spearman +0.61 | same sign 0.88
R1_D          fumin light n 24 | 1 min median -0.132 | 30 s median -0.187 | ratio of medians 1.42 | paired Wilcoxon p 0.2 | Spearman +0.87 | same sign 0.83
R1_D          fumin dark  n 12 | 1 min median -0.120 | 30 s median -0.101 | ratio of medians 0.84 | paired Wilcoxon p 0.73 | Spearman +0.82 | same sign 0.75
CS dark R1 hidden D at 60 s: mean -0.277, flies < 0 0.76 (n 25); Wilcoxon vs 0 p 0.00071
CS dark R1 hidden D at 30 s: mean -0.186, flies < 0 0.80 (n 25); Wilcoxon vs 0 p 0.0061
```
- H1 is faster than the 1-min grid showed: mean dwell ~2 min at 30 s vs ~3 min at 1 min (ratio 0.56-0.73, p < 1e-7). It is resolved at 30 s (single-step runs 21-27%). Part may be Q/W flicker from the noisier 30-s activity fraction.
- J and EPR barely change: no significant change except fumin light J +22% (p 0.04); CS dark EPR -26% (ns). The 1-min grid did not hide substantial extra cycling or dissipation.
- Directions hold: per-fly c same sign in 76-92% (lowest in CS light, where c ~ 0); group medians within 0.05.
- CS-dark R1 memory holds: hidden D -0.19 at 30 s (80% of flies < 0, Wilcoxon p 0.006) vs -0.28 at 1 min.

## PRESPEC 20n — Markov chain on S/Q/W symbols vs 3-state HMM, CS and fumin (2026-10-30, code a4a3108, report 558352a)
Narrowest block: one fly's light or dark minutes pooled over its days (HMM emissions shared across phases). MC = HMM with B fixed to I (k 14 vs 20). Bootstrap flies drawn with default_rng(2026) (CS then fumin from one generator).
```
## 1. likelihood
CS     n 25 | dLL median 17.7 [1.8, 79.9] nats | per 1000 min 3.1 | dBIC(n=T) median -16.6 min -48.4, >10 in 0.20 | dBIC(n_eff) median -6.9, >10 in 0.28
fumin  n 53 | dLL median 8.7 [0.2, 100.1] nats | per 1000 min 3.0 | dBIC(n=T) median -30.4 min -47.3, >10 in 0.21 | dBIC(n_eff) median -21.8, >10 in 0.21
## 3. posterior predictive: fraction of fly-phases with the real value outside the central 95% of 20 simulations
CS     light | chg_h MC 0.00 HMM 0.00 | q_run MC 0.00 HMM 0.04 | w_run MC 0.04 HMM 0.20 | s_run MC 0.00 HMM 0.00 | q_1min MC 0.32 HMM 0.16 | w_1min MC 0.52 HMM 0.40 | c_obs MC 0.00 HMM 0.08
CS     dark  | chg_h MC 0.00 HMM 0.00 | q_run MC 0.00 HMM 0.20 | w_run MC 0.08 HMM 0.12 | s_run MC 0.00 HMM 0.00 | q_1min MC 0.40 HMM 0.28 | w_1min MC 0.36 HMM 0.32 | c_obs MC 0.00 HMM 0.04
   CS light q_1min: real median 0.480 | MC sim median 0.440 | HMM sim median 0.506
   CS light w_1min: real median 0.276 | MC sim median 0.264 | HMM sim median 0.312
   CS light chg_h: real median 10.875 | MC sim median 11.059 | HMM sim median 10.965
   CS dark q_1min: real median 0.509 | MC sim median 0.442 | HMM sim median 0.527
   CS dark w_1min: real median 0.207 | MC sim median 0.226 | HMM sim median 0.305
   CS dark chg_h: real median 6.833 | MC sim median 6.971 | HMM sim median 7.264
fumin  light | chg_h MC 0.00 HMM 0.04 | q_run MC 0.00 HMM 0.20 | w_run MC 0.04 HMM 0.08 | s_run MC 0.00 HMM 0.00 | q_1min MC 0.22 HMM 0.14 | w_1min MC 0.49 HMM 0.35 | c_obs MC 0.00 HMM 0.10
fumin  dark  | chg_h MC 0.00 HMM 0.06 | q_run MC 0.00 HMM 0.17 | w_run MC 0.04 HMM 0.06 | s_run MC 0.00 HMM 0.00 | q_1min MC 0.17 HMM 0.19 | w_1min MC 0.51 HMM 0.25 | c_obs MC 0.00 HMM 0.02
   fumin light q_1min: real median 0.529 | MC sim median 0.480 | HMM sim median 0.537
   fumin light w_1min: real median 0.235 | MC sim median 0.198 | HMM sim median 0.273
   fumin light chg_h: real median 13.208 | MC sim median 13.229 | HMM sim median 14.085
   fumin dark q_1min: real median 0.581 | MC sim median 0.546 | HMM sim median 0.618
   fumin dark w_1min: real median 0.177 | MC sim median 0.126 | HMM sim median 0.188
   fumin dark chg_h: real median 12.167 | MC sim median 12.160 | HMM sim median 12.571
## 4. thermodynamics, exact stationary, per fly (HMM non-degenerate flies)
CS     light J   n 25 | MC median +0.056 | HMM median +0.013 | ratio of medians 4.31 | paired Wilcoxon p 0.41 | same sign 0.80
CS     light EPR n 25 | MC median +0.035 | HMM median +0.032 | ratio of medians 1.08 | paired Wilcoxon p 0.75 | infinite MC 0.00 HMM 0.00
CS     dark  J   n 25 | MC median +0.167 | HMM median +0.225 | ratio of medians 0.74 | paired Wilcoxon p 0.0015 | same sign 1.00
CS     dark  EPR n 25 | MC median +0.115 | HMM median +0.281 | ratio of medians 0.41 | paired Wilcoxon p 2.2e-05 | infinite MC 0.00 HMM 0.00
fumin  light J   n 53 | MC median +0.084 | HMM median +0.100 | ratio of medians 0.84 | paired Wilcoxon p 0.026 | same sign 0.79
fumin  light EPR n 43 | MC median +0.163 | HMM median +0.122 | ratio of medians 1.34 | paired Wilcoxon p 0.00023 | infinite MC 0.06 HMM 0.17
fumin  dark  J   n 53 | MC median +0.083 | HMM median +0.104 | ratio of medians 0.80 | paired Wilcoxon p 0.004 | same sign 0.92
fumin  dark  EPR n 34 | MC median +0.127 | HMM median +0.193 | ratio of medians 0.66 | paired Wilcoxon p 0.00011 | infinite MC 0.19 HMM 0.34
## 2. bootstrap LRT (sign of J in the model per J/h convention: positive = forward)
  CS     fly  0 | reps 10 | LR_obs    159.8 | LR* median   0.98 max   4.54 | p 0.091
  CS     fly  1 | reps 10 | LR_obs     61.5 | LR* median   0.82 max   6.83 | p 0.091
  CS     fly  3 | reps 10 | LR_obs      5.6 | LR* median   2.54 max   6.26 | p 0.182
  CS     fly  7 | reps 10 | LR_obs      7.1 | LR* median   1.78 max   5.70 | p 0.091
  CS     fly  8 | reps 10 | LR_obs     26.5 | LR* median   1.52 max   6.13 | p 0.091
  CS     fly  9 | reps 10 | LR_obs     13.3 | LR* median   2.72 max   9.70 | p 0.091
  CS     fly 12 | reps 10 | LR_obs     12.3 | LR* median   3.58 max  11.68 | p 0.091
  CS     fly 13 | reps 10 | LR_obs      8.4 | LR* median   1.12 max   7.55 | p 0.091
  CS     fly 15 | reps 10 | LR_obs     43.4 | LR* median   2.29 max   7.76 | p 0.091
  CS     fly 24 | reps 10 | LR_obs      6.4 | LR* median   1.80 max   3.87 | p 0.091
  fumin  fly  6 | reps 10 | LR_obs      4.5 | LR* median   2.60 max   6.82 | p 0.455
  fumin  fly  7 | reps 10 | LR_obs     37.0 | LR* median   1.08 max   4.68 | p 0.091
  fumin  fly 13 | reps 10 | LR_obs    105.3 | LR* median   1.71 max   7.25 | p 0.091
  fumin  fly 30 | reps 10 | LR_obs      1.7 | LR* median   2.81 max  15.36 | p 0.636
  fumin  fly 31 | reps 10 | LR_obs     19.7 | LR* median   1.09 max  11.30 | p 0.091
  fumin  fly 34 | reps 10 | LR_obs     30.8 | LR* median   0.86 max   5.89 | p 0.091
  fumin  fly 39 | reps 10 | LR_obs      3.0 | LR* median   1.27 max   5.61 | p 0.182
  fumin  fly 44 | reps 10 | LR_obs     99.0 | LR* median   0.09 max   1.81 | p 0.091
  fumin  fly 47 | reps 10 | LR_obs     28.0 | LR* median   0.69 max   2.52 | p 0.091
  fumin  fly 48 | reps 10 | LR_obs     27.2 | LR* median   0.60 max   5.18 | p 0.091
  flies with LR_obs above all 10 replicates: 16 of 20; P(X >= 16) under Binomial(20, 1/11) = 7.4e-14
```
- Pre-specified reading: the hidden layer is REQUIRED only if dBIC > 10 in >= 90% of flies AND the bootstrap is clear. Bootstrap clear (LR_obs above all 10 replicates in 16/20 flies, p 7e-14 vs Binomial(20, 1/11)); BIC NOT met (dBIC > 10 in 20-21% of flies; median dBIC -17 CS, -30 fumin). Verdict by the rule: NOT required. The emission noise layer is real (detectable in most flies) but small: HMM gains a median 9-18 nats per fly, ~3 nats per 1000 min, less than its 6 extra parameters cost under BIC.
- Null LR* medians 0.1-3.6, far below chi-square(6) (median 5.3): the boundary (B = I) makes chi-square wrong in the conservative direction here.
- Predictive checks: the MC reproduces switching rate, Q/W/S run lengths and c_obs at least as well as the HMM (HMM worse on mean Q run, 17-20% of fly-phases outside). Neither reproduces the fraction of 1-min Q/W runs (17-52% outside for both); HMM somewhat better on q_1min in 3 of 4 blocks.
- Thermodynamics: MC J has the HMM's sign in 79-100% of flies; MC J is 16-26% lower where circulation is clear (CS dark, fumin; p 0.002-0.03). MC EPR lower in the dark (x0.41 CS, x0.66 fumin) but HIGHER in fumin light (x1.34); no consistent 'hidden > observable'. MC has fewer infinite-EPR flies (fumin 6-19% vs 17-34%).
- Consequence (to be decided by the user, not acted on): the observed S/Q/W chain is the parsimonious model; HMM results are a robustness check against Q/W misclassification.

## Correction to the 20n reading (2026-10-30, user question)
The entry above says "The emission noise layer is real (detectable in most flies)". Overstated. The bootstrap REJECTS the
first-order Markov chain (16/20 flies); it does not identify WHY the HMM gains. An HMM with B != I is a non-Markov observed
process, so its gain can come from (1) Q/W misclassification, (2) memory beyond one minute (cf. 1-min run misfit here, 20h
hazards, 20k), or (3) within-phase ZT drift of rates that the null's constant-per-12-h chain lacks (cf. 20c). None excluded.
4/20 flies did not reject. Corrected reading: "the MC is rejected; the HMM captures some of what it misses, source unidentified."

## PRESPEC 20o — memory (2nd-order chain) and drift (6-h rates) vs the HMM's gain, CS and fumin (2026-10-30, code a59b870, report 27db695)
Narrowest block: one fly's light/dark (or 6-h ZT) minutes pooled over its days. All likelihoods full-record, missing marginalised; MC2 checked against the closed-form count MLE (diff 1e-4 nats, first step).
```
## CS (n 25)
  dLL HMM_12  - MC1_12: median [IQR] +17.7 [+6.4, +30.1] nats | per 1000 min +3.07
  dLL MC2_12  - MC1_12: median [IQR] +36.1 [+27.7, +43.3] nats | per 1000 min +6.27
  dLL MC1_6   - MC1_12: median [IQR] +14.3 [+11.9, +26.7] nats | per 1000 min +2.49
  dLL HMM_6   - MC1_12: median [IQR] +31.6 [+27.9, +42.0] nats | per 1000 min +5.49
  dLL MC2_6   - MC1_12: median [IQR] +60.5 [+53.7, +73.3] nats | per 1000 min +10.50
  flies with HMM gain > 3 nats: 23 | R_mem median 2.00 IQR [1.45, 3.54], >= 1 in 0.96 | R_drift median 0.08 IQR [0.02, 0.23], >= 0.5 in 0.13
  HMM_6 - MC1_6 (gain left after drift): +15.4 [+2.9, +21.0] | MC2_12 - HMM_12: +17.6 [+12.5, +24.1] | MC2_6 - HMM_6: +26.0 [+20.9, +32.7]
  best by BIC: MC1_12 0.72, HMM_12 0.28, MC2_12 0.00, MC1_6 0.00, HMM_6 0.00, MC2_6 0.00
  best by AIC: MC1_12 0.00, HMM_12 0.36, MC2_12 0.08, MC1_6 0.28, HMM_6 0.28, MC2_6 0.00
  predictive: fraction of fly-phases outside the central 95% of 20 simulations
   light (MC1_12/HMM_12/MC2_12/MC1_6) | chg_h 0.00/0.00/0.00/0.00 | q_run 0.00/0.04/0.00/0.00 | w_run 0.04/0.20/0.08/0.04 | s_run 0.00/0.00/0.00/0.00 | q_1min 0.32/0.16/0.00/0.36 | w_1min 0.52/0.40/0.00/0.44 | c_obs 0.00/0.08/0.00/0.00
   dark  (MC1_12/HMM_12/MC2_12/MC1_6) | chg_h 0.00/0.00/0.00/0.00 | q_run 0.00/0.20/0.00/0.00 | w_run 0.08/0.12/0.00/0.00 | s_run 0.00/0.00/0.00/0.00 | q_1min 0.40/0.28/0.00/0.28 | w_1min 0.36/0.32/0.00/0.36 | c_obs 0.00/0.04/0.00/0.00
## fumin (n 53)
  dLL HMM_12  - MC1_12: median [IQR] +8.7 [+1.8, +21.8] nats | per 1000 min +3.01
  dLL MC2_12  - MC1_12: median [IQR] +18.7 [+14.9, +27.1] nats | per 1000 min +6.50
  dLL MC1_6   - MC1_12: median [IQR] +13.4 [+9.7, +21.2] nats | per 1000 min +4.66
  dLL HMM_6   - MC1_12: median [IQR] +26.6 [+14.5, +52.0] nats | per 1000 min +9.24
  dLL MC2_6   - MC1_12: median [IQR] +41.9 [+31.6, +52.3] nats | per 1000 min +14.54
  flies with HMM gain > 3 nats: 37 | R_mem median 1.25 IQR [0.72, 1.76], >= 1 in 0.57 | R_drift median -0.03 IQR [-0.49, 0.23], >= 0.5 in 0.11
  HMM_6 - MC1_6 (gain left after drift): +9.3 [+1.0, +29.0] | MC2_12 - HMM_12: +7.2 [-0.9, +13.7] | MC2_6 - HMM_6: +10.8 [+1.0, +19.9]
  best by BIC: MC1_12 0.77, HMM_12 0.21, MC2_12 0.00, MC1_6 0.00, HMM_6 0.02, MC2_6 0.00
  best by AIC: MC1_12 0.19, HMM_12 0.15, MC2_12 0.02, MC1_6 0.21, HMM_6 0.43, MC2_6 0.00
  predictive: fraction of fly-phases outside the central 95% of 20 simulations
   light (MC1_12/HMM_12/MC2_12/MC1_6) | chg_h 0.00/0.04/0.00/0.00 | q_run 0.00/0.20/0.00/0.00 | w_run 0.04/0.08/0.04/0.04 | s_run 0.00/0.00/0.00/0.00 | q_1min 0.22/0.14/0.00/0.20 | w_1min 0.49/0.35/0.00/0.49 | c_obs 0.00/0.10/0.00/0.00
   dark  (MC1_12/HMM_12/MC2_12/MC1_6) | chg_h 0.00/0.06/0.00/0.00 | q_run 0.00/0.17/0.00/0.00 | w_run 0.04/0.06/0.02/0.04 | s_run 0.00/0.00/0.00/0.00 | q_1min 0.17/0.19/0.00/0.17 | w_1min 0.51/0.25/0.00/0.45 | c_obs 0.00/0.02/0.00/0.00
```
- MEMORY (pre-specified: median R_mem >= 1 in both genotypes AND MC2 brings the 1-min run fractions inside the simulated 95%): MET. R_mem median 2.00 (CS), 1.25 (fumin): one extra minute of memory gains 1.25-2x what the hidden layer gains. MC2_12 puts 0% of fly-phases outside on q_1min and w_1min (MC1 17-52%, HMM 14-40%). Caveat: MC2 parametrizes the 1-min-run fraction almost directly (P(leave | entered one minute ago)), so passing that check is close to built in; it is a consistency check, not independent evidence.
- DRIFT (pre-specified: median R_drift >= 0.5): NOT MET. R_drift median 0.08 (CS), -0.03 (fumin): allowing 6-h rates leaves the HMM's gain intact. Drift is real but separate: MC1_6 gains 13-14 nats over MC1_12, and AIC picks a 6-h model (MC1_6 or HMM_6) in 56% (CS) and 64% (fumin) of flies.
- SECOND-ORDER STRUCTURE BEYOND A 3-STATE NOISY CHAIN (pre-specified: MC2 beats the HMM by AIC): NOT MET. MC2_12 exceeds HMM_12 by a median 17.6 (CS) / 7.2 (fumin) nats, less than its 24 extra parameters cost; AIC prefers MC2_12 in 8% / 2% of flies. So the data do not demand more than the HMM provides, but the HMM does not reproduce the 1-min run fractions and MC2 does.
- BIC (primary): MC1_12 best in 72% (CS) / 77% (fumin), HMM_12 in the rest; no richer model is ever BIC-best.
- Reading: the HMM's gain over MC1 is of the same kind as one-step memory (short-range dependence around single-minute switches), not 6-h drift. Whether that short-range dependence is misclassification or genuine short memory is NOT separable here (limitation stated in the PRESPEC). Not pre-specified, not run: a parsimonious MC1 + flicker model (one extra parameter per row for leaving a state entered one minute ago).

## PRESPEC 20p — block KL irreversibility vs matched first-order-chain nulls, all genotypes + CS DD (2026-10-30, PRESPEC 18afef7 + amendments A 9c130d1, B 726120e; code d0cdfca, report ced44cc)
Narrowest block: one fly's light or dark minutes pooled over its days (DD: whole record; amendment A: 12-h clock halves). Fly-phases without a Q/W reference excluded (amendment B). First run crashed on an assertion (sqw15_crash1.log) before any result; while smoke-testing the fix, observed values of three single fly-phases were printed (sss 34, sss 1, CS 0 light); no test result was seen before the full run.
```
d_n in nats/h, medians over flies. E = Delta3_obs - median Delta3 under the null. Delta3 = d3 - d2.
CS     light n 25 | d2 0.030 d3 0.108 d4 0.362 | Delta3 obs +0.071 | null A: E +0.005 Holm 0.57 p<.05 in 0.08 (binom 0.36) | null B: E +0.002 Holm 0.76 p<.05 in 0.08 (binom 0.36) | Delta4 E -0.060 (p 0.11) | Delta3_QW E -0.002 (p 0.96) | HMM pred +0.084 inside 0.84 | MC2 pred +0.153 inside 1.00 | d3/d2 3.37 | QUALIFIES False
CS     dark  n 25 | d2 0.118 d3 0.222 d4 0.442 | Delta3 obs +0.134 | null A: E +0.053 Holm 0.01 p<.05 in 0.04 (binom 0.72) | null B: E +0.061 Holm 0.0073 p<.05 in 0.08 (binom 0.36) | Delta4 E +0.031 (p 0.51) | Delta3_QW E +0.065 (p 0.00049) | HMM pred +0.096 inside 0.88 | MC2 pred +0.163 inside 1.00 | d3/d2 2.28 | QUALIFIES False
per0LD light n 27 | d2 0.011 d3 0.133 d4 0.376 | Delta3 obs +0.089 | null A: E +0.011 Holm 0.57 p<.05 in 0.11 (binom 0.15) | null B: E +0.008 Holm 0.76 p<.05 in 0.07 (binom 0.39) | Delta4 E +0.003 (p 0.82) | Delta3_QW E +0.011 (p 0.0096) | HMM pred +0.080 inside 0.93 | MC2 pred +0.133 inside 1.00 | d3/d2 6.84 | QUALIFIES False
per0LD dark  n 27 | d2 0.072 d3 0.177 d4 0.453 | Delta3 obs +0.036 | null A: E -0.032 Holm 0.57 p<.05 in 0.07 (binom 0.39) | null B: E -0.040 Holm 0.76 p<.05 in 0.07 (binom 0.39) | Delta4 E -0.006 (p 0.92) | Delta3_QW E +0.015 (p 0.14) | HMM pred +0.089 inside 0.81 | MC2 pred +0.100 inside 0.96 | d3/d2 2.39 | QUALIFIES False
fumin  light n 49 | d2 0.129 d3 0.246 d4 0.493 | Delta3 obs +0.080 | null A: E +0.010 Holm 0.57 p<.05 in 0.04 (binom 0.71) | null B: E +0.010 Holm 0.75 p<.05 in 0.04 (binom 0.71) | Delta4 E +0.072 (p 0.072) | Delta3_QW E +0.001 (p 0.003) | HMM pred +0.122 inside 0.90 | MC2 pred +0.160 inside 0.98 | d3/d2 1.97 | QUALIFIES False
fumin  dark  n 53 | d2 0.090 d3 0.254 d4 0.534 | Delta3 obs +0.097 | null A: E +0.040 Holm 0.00024 p<.05 in 0.13 (binom 0.016) | null B: E +0.045 Holm 0.00064 p<.05 in 0.11 (binom 0.048) | Delta4 E +0.080 (p 0.0014) | Delta3_QW E +0.002 (p 4.6e-05) | HMM pred +0.072 inside 0.91 | MC2 pred +0.137 inside 1.00 | d3/d2 2.19 | QUALIFIES True
sss    light n 50 | d2 0.032 d3 0.118 d4 0.329 | Delta3 obs +0.053 | null A: E +0.000 Holm 0.45 p<.05 in 0.02 (binom 0.92) | null B: E +0.001 Holm 0.3 p<.05 in 0.04 (binom 0.72) | Delta4 E +0.040 (p 0.028) | Delta3_QW E +0.000 (p 0.031) | HMM pred +0.068 inside 0.96 | MC2 pred +0.091 inside 1.00 | d3/d2 1.86 | QUALIFIES False
sss    dark  n 53 | d2 0.055 d3 0.139 d4 0.393 | Delta3 obs +0.067 | null A: E +0.017 Holm 0.093 p<.05 in 0.08 (binom 0.27) | null B: E +0.010 Holm 0.13 p<.05 in 0.06 (binom 0.5) | Delta4 E +0.007 (p 0.073) | Delta3_QW E +0.000 (p 0.056) | HMM pred +0.068 inside 0.92 | MC2 pred +0.105 inside 0.98 | d3/d2 2.49 | QUALIFIES False
per0DD whole n 25 | d2 0.109 d3 0.177 d4 0.329 | Delta3 obs +0.104 | null A: E +0.059 Holm 0.013 p<.05 in 0.20 (binom 0.0072) | null B: E +0.051 Holm 0.01 p<.05 in 0.20 (binom 0.0072) | Delta4 E -0.047 (p 0.075) | Delta3_QW E +0.068 (p 2.2e-05) | HMM pred +0.058 inside 0.80 | MC2 pred +0.113 inside 1.00 | d3/d2 2.31 | QUALIFIES True
CSDD   whole n 25 | d2 0.052 d3 0.177 d4 0.312 | Delta3 obs +0.085 | null A: E +0.044 Holm 0.012 p<.05 in 0.28 (binom 0.00017) | null B: E +0.043 Holm 0.026 p<.05 in 0.28 (binom 0.00017) | Delta4 E +0.007 (p 0.81) | Delta3_QW E +0.015 (p 2e-06) | HMM pred +0.049 inside 0.76 | MC2 pred +0.116 inside 0.96 | d3/d2 2.41 | QUALIFIES True
AMENDMENT A: DD genotypes in 12-h clock halves
per0DD ZT0-12  n 25 | d2 0.116 d3 0.253 d4 0.542 | Delta3 obs +0.139 | null A2: E +0.062 Holm 0.077 p<.05 in 0.12 (binom 0.13) | null B: E +0.052 Holm 0.069 p<.05 in 0.12 (binom 0.13) | QUALIFIES False
per0DD ZT12-24 n 25 | d2 0.087 d3 0.268 d4 0.570 | Delta3 obs +0.105 | null A2: E +0.032 Holm 0.1 p<.05 in 0.16 (binom 0.034) | null B: E +0.026 Holm 0.14 p<.05 in 0.16 (binom 0.034) | QUALIFIES False
CSDD   ZT0-12  n 25 | d2 0.083 d3 0.267 d4 0.443 | Delta3 obs +0.121 | null A2: E +0.045 Holm 0.064 p<.05 in 0.24 (binom 0.0012) | null B: E +0.039 Holm 0.069 p<.05 in 0.24 (binom 0.0012) | QUALIFIES False
CSDD   ZT12-24 n 25 | d2 0.064 d3 0.209 d4 0.396 | Delta3 obs +0.095 | null A2: E +0.021 Holm 0.1 p<.05 in 0.08 (binom 0.36) | null B: E +0.014 Holm 0.14 p<.05 in 0.08 (binom 0.36) | QUALIFIES False
```
- RAW d_n rise with block length everywhere (d3/d2 1.9-6.8), but the matched null rises almost as much: plug-in bias. Raw d3/d2 ratios must NOT be reported as hidden irreversibility; only the excess E over the null is interpretable.
- Pre-specified qualifying rule (Holm < 0.05 with E > 0, binomial excess of p < 0.05 flies, under null A AND null B):
  QUALIFIES: fumin dark (E +0.040 nats/h, 13% of flies p < 0.05), per0DD whole (E +0.059, 20%).
  CS DD: whole-record row qualifies (E +0.044, 28%), but amendment A designated the 12-h halves as the rows to read for CS DD, and neither half qualifies (Holm 0.064, 0.10; half the data each). By the rule: CS DD does NOT qualify.
  Not qualifying: CS light, CS dark (Holm 0.01 but only 4% of flies p < 0.05), per0LD light/dark, fumin light, sss light/dark.
- Guard (i), wake-only blocks: per0DD excess persists without S (Delta3_QW E +0.068, p 2e-5), so it is not the 5-min sleep criterion there. fumin dark: wake-only excess is tiny (+0.002), so its excess sits in blocks containing S and the sleep-criterion confound is NOT excluded for fumin dark.
- Per fly the effect is rarely detectable (13-28% of flies p < 0.05 where it qualifies): a group-level effect, small per fly.
- Model predictions: the HMM's predicted Delta3 brackets the observed in 80-96% of fly-phases (>= 80% in both qualifying blocks: fumin dark 0.91, per0DD 0.80), but its median prediction is BELOW the observed there (0.072 vs 0.097; 0.058 vs 0.104). MC2 brackets 96-100% with medians ABOVE the observed. Both bracket mostly because 50 simulated records are wide.
- Reading: the short memory carries detectable extra irreversibility beyond the pair statistics in 2 of 10 pre-specified blocks (per0DD clean; fumin dark with the sleep-criterion confound open), not in CS LD or in the designated CS DD halves. As a physics motivation for a hidden layer this is WEAK: present in a minority of blocks, small per fly, and the HMM only roughly reproduces it.

## POST HOC, descriptive (user point 2026-10-31: compare observable vs hidden per fly) — per-fly HMM EPR vs observed-chain EPR and the 20p triplet bound (code perfly_bound_check.py, this commit)
Narrowest block: one fly's light/dark minutes pooled over its days (DD whole). Bound = sigma_MC (exact, that fly's first-order chain) + E (that fly's 20p excess over its own null A). Non-degenerate flies with a Q/W reference; flies with infinite HMM EPR excluded from the ratios (fraction shown).
```
per fly-phase; EPR in k_B/h; bound = sigma_MC + E (E from 20p, that fly vs its own null). Non-degenerate flies with a Q/W reference.
CS     light n 25 (HMM EPR infinite 0.00) | sigma_MC median 0.035 | bound 0.037 | HMM 0.032 | per fly: HMM > sigma_MC in 0.56 (paired Wilcoxon p 0.75), HMM >= bound in 0.52, median HMM/bound 1.50 [IQR 0.15-18.76]
CS     dark  n 25 (HMM EPR infinite 0.00) | sigma_MC median 0.115 | bound 0.167 | HMM 0.281 | per fly: HMM > sigma_MC in 0.92 (paired Wilcoxon p 2.2e-05), HMM >= bound in 0.60, median HMM/bound 1.11 [IQR 0.84-1.94]
CSDD   whole n 25 (HMM EPR infinite 0.00) | sigma_MC median 0.053 | bound 0.134 | HMM 0.114 | per fly: HMM > sigma_MC in 0.92 (paired Wilcoxon p 6.4e-05), HMM >= bound in 0.64, median HMM/bound 1.37 [IQR 0.57-1.57]
per0LD light n 27 (HMM EPR infinite 0.04) | sigma_MC median 0.011 | bound 0.073 | HMM 0.015 | per fly: HMM > sigma_MC in 0.69 (paired Wilcoxon p 0.08), HMM >= bound in 0.50, median HMM/bound 1.01 [IQR 0.28-3.45]
per0LD dark  n 27 (HMM EPR infinite 0.04) | sigma_MC median 0.073 | bound 0.089 | HMM 0.163 | per fly: HMM > sigma_MC in 0.81 (paired Wilcoxon p 0.00059), HMM >= bound in 0.73, median HMM/bound 2.59 [IQR 0.80-15.05]
per0DD whole n 23 (HMM EPR infinite 0.00) | sigma_MC median 0.113 | bound 0.152 | HMM 0.208 | per fly: HMM > sigma_MC in 0.87 (paired Wilcoxon p 0.00048), HMM >= bound in 0.57, median HMM/bound 1.18 [IQR 0.67-2.38]
fumin  light n 49 (HMM EPR infinite 0.14) | sigma_MC median 0.170 | bound 0.194 | HMM 0.159 | per fly: HMM > sigma_MC in 0.78 (paired Wilcoxon p 0.00043), HMM >= bound in 0.61, median HMM/bound 1.49 [IQR 0.73-2.49]
fumin  dark  n 53 (HMM EPR infinite 0.34) | sigma_MC median 0.127 | bound 0.276 | HMM 0.193 | per fly: HMM > sigma_MC in 0.76 (paired Wilcoxon p 0.00011), HMM >= bound in 0.44, median HMM/bound 0.91 [IQR 0.52-1.84]
sss    light n 50 (HMM EPR infinite 0.26) | sigma_MC median 0.007 | bound 0.052 | HMM 0.008 | per fly: HMM > sigma_MC in 0.71 (paired Wilcoxon p 0.034), HMM >= bound in 0.51, median HMM/bound 0.68 [IQR 0.00-3.01]
sss    dark  n 53 (HMM EPR infinite 0.36) | sigma_MC median 0.035 | bound 0.063 | HMM 0.042 | per fly: HMM > sigma_MC in 0.72 (paired Wilcoxon p 0.11), HMM >= bound in 0.47, median HMM/bound 0.83 [IQR 0.18-4.76]
```
- CORRECTION of my chat statement (2026-10-31) "the HMM's hidden EPR is above these model-free bounds everywhere (per0DD 0.21 against ~0.17)": that compared GROUP MEDIANS. Per fly, the HMM's EPR reaches the triplet bound in only 44-73% of fly-phases (per0DD 57%, fumin dark 44%, CS dark 60%).
- Per fly, HMM EPR > sigma_MC in 56-92% of fly-phases; paired Wilcoxon p < 0.05 in 7 of 10 blocks (not CS light, per0LD light, sss dark).
- The per-fly bound is noisy (E per fly has a wide null spread; ratios IQR span 0.5-2.4 typically), so single-fly shortfalls are not individually established; the paired group tests are the interpretable part.
- Infinite HMM EPR (one-way edges; fumin 14-34%, sss 26-36%) is excluded above; counted as above the bound, the 'HMM >= bound' fractions rise in those blocks.

## PRESPEC 20q — thermodynamic uncertainty relation per fly (2026-10-31; PRESPEC 52ae990 + amendment C fdcc6e5 + amendment D (after the run, mechanical); code fdcc6e5, report c463b63)
Narrowest block: one fly's whole DD record (primary); LD one fly's light or dark minutes pooled over days (descriptive). B = J^2/D of the counted forward-cycle current; tau = 3 h primary. Every ratio is per fly; group lines are medians of per-fly ratios and paired tests.
```
20q. All per fly x phase; tau = 3 h primary. B = J^2/D (k_B/h). Ratios are medians over flies of per-fly ratios.
   [per0DD whole: excluded, observed chain without a cycle: 1; no estimate (blocks < 4 or D <= 0): 0]
per0DD whole n 24 [PRIMARY] | J +0.514/h D 3.237/h blocks 31 | B_obs 0.107 sigma_MC 0.111 | S1 B_obs/median(B* chain) 0.92 (Wilcoxon p 0.14, Holm 0.14; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.90 (p 0.11, Holm 0.11; >1 in 0.42) | sigma_HMM >= B_c in 0.87, HMM sims bracket B_obs 0.96 | Q_MC 0.99 Q_obs 0.90 Q_HMM 0.66 | kappa max 1.0045 | tau 2h/6h: S1 0.91/0.94 S2 0.90/0.92
        verdict: S1 precision beyond observed chain not supported; S2 TUR demands hidden dissipation not supported
   [CSDD whole: excluded, observed chain without a cycle: 0; no estimate (blocks < 4 or D <= 0): 0]
CSDD   whole n 25 [PRIMARY] | J +0.323/h D 2.399/h blocks 31 | B_obs 0.055 sigma_MC 0.053 | S1 B_obs/median(B* chain) 0.75 (Wilcoxon p 0.0028, Holm 0.0056; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.75 (p 0.0023, Holm 0.0045; >1 in 0.36) | sigma_HMM >= B_c in 0.88, HMM sims bracket B_obs 0.96 | Q_MC 0.99 Q_obs 0.75 Q_HMM 0.45 | kappa max 1.0031 | tau 2h/6h: S1 0.98/0.80 S2 0.97/0.78
        verdict: S1 precision beyond observed chain not supported; S2 TUR demands hidden dissipation not supported
   [CS light: excluded, observed chain without a cycle: 1; no estimate (blocks < 4 or D <= 0): 0]
CS     light n 24 [descriptive (LD)] | J +0.177/h D 2.944/h blocks 15 | B_obs 0.024 sigma_MC 0.037 | S1 B_obs/median(B* chain) 0.70 (Wilcoxon p 0.00065; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.70 (p 0.00043; >1 in 0.21) | sigma_HMM >= B_c in 0.67, HMM sims bracket B_obs 0.96 | Q_MC 1.00 Q_obs 0.70 Q_HMM 0.73 | kappa max 1.0023 | tau 2h/6h: S1 0.83/0.77 S2 0.83/0.77
   [CS dark: excluded, observed chain without a cycle: 0; no estimate (blocks < 4 or D <= 0): 0]
CS     dark  n 25 [descriptive (LD)] | J +0.521/h D 1.842/h blocks 16 | B_obs 0.117 sigma_MC 0.115 | S1 B_obs/median(B* chain) 0.96 (Wilcoxon p 0.89; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.95 (p 0.77; >1 in 0.48) | sigma_HMM >= B_c in 0.76, HMM sims bracket B_obs 0.96 | Q_MC 0.99 Q_obs 0.95 Q_HMM 0.43 | kappa max 1.0080 | tau 2h/6h: S1 1.07/1.03 S2 1.05/0.95
   [per0LD light: excluded, observed chain without a cycle: 1; no estimate (blocks < 4 or D <= 0): 0]
per0LD light n 26 [descriptive (LD)] | J +0.135/h D 1.985/h blocks 15 | B_obs 0.020 sigma_MC 0.018 | S1 B_obs/median(B* chain) 0.52 (Wilcoxon p 0.00017; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.51 (p 0.00013; >1 in 0.19) | sigma_HMM >= B_c in 0.88, HMM sims bracket B_obs 1.00 | Q_MC 1.00 Q_obs 0.51 Q_HMM 0.22 | kappa max 1.0051 | tau 2h/6h: S1 0.76/0.46 S2 0.74/0.44
   [per0LD dark: excluded, observed chain without a cycle: 0; no estimate (blocks < 4 or D <= 0): 0]
per0LD dark  n 27 [descriptive (LD)] | J +0.417/h D 2.860/h blocks 16 | B_obs 0.099 sigma_MC 0.072 | S1 B_obs/median(B* chain) 0.74 (Wilcoxon p 0.0055; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.73 (p 0.0039; >1 in 0.22) | sigma_HMM >= B_c in 0.81, HMM sims bracket B_obs 0.89 | Q_MC 0.99 Q_obs 0.73 Q_HMM 0.45 | kappa max 1.0035 | tau 2h/6h: S1 0.90/0.62 S2 0.89/0.60
   [fumin light: excluded, observed chain without a cycle: 4; no estimate (blocks < 4 or D <= 0): 15]
fumin  light n 45 [descriptive (LD)] | J +0.334/h D 1.048/h blocks 7 | B_obs 0.112 sigma_MC 0.163 | S1 B_obs/median(B* chain) 0.96 (Wilcoxon p 0.3; flies p<.05 0.02, binom 0.9) | S2 B_c/sigma_MC 0.81 (p 0.11; >1 in 0.42) | sigma_HMM >= B_c in 0.76, HMM sims bracket B_obs 0.91 | Q_MC 0.95 Q_obs 0.81 Q_HMM 0.50 | kappa max 1.0096 | tau 2h/6h: S1 0.90/nan S2 0.87/nan
   [fumin dark: excluded, observed chain without a cycle: 14; no estimate (blocks < 4 or D <= 0): 1]
fumin  dark  n 39 [descriptive (LD)] | J +0.292/h D 0.714/h blocks 8 | B_obs 0.123 sigma_MC 0.132 | S1 B_obs/median(B* chain) 0.80 (Wilcoxon p 0.073; flies p<.05 0.05, binom 0.59) | S2 B_c/sigma_MC 0.69 (p 0.0093; >1 in 0.31) | sigma_HMM >= B_c in 0.77, HMM sims bracket B_obs 0.97 | Q_MC 0.90 Q_obs 0.69 Q_HMM 0.25 | kappa max 1.0090 | tau 2h/6h: S1 0.84/1.00 S2 0.70/0.90
   [sss light: excluded, observed chain without a cycle: 20; no estimate (blocks < 4 or D <= 0): 10]
sss    light n 30 [descriptive (LD)] | J -0.125/h D 0.508/h blocks 7 | B_obs 0.059 sigma_MC 0.046 | S1 B_obs/median(B* chain) 0.70 (Wilcoxon p 0.027; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.68 (p 0.0087; >1 in 0.27) | sigma_HMM >= B_c in 0.73, HMM sims bracket B_obs 0.97 | Q_MC 0.95 Q_obs 0.68 Q_HMM 0.39 | kappa max 1.0043 | tau 2h/6h: S1 0.67/nan S2 0.66/nan
   [sss dark: excluded, observed chain without a cycle: 19; no estimate (blocks < 4 or D <= 0): 1]
sss    dark  n 34 [descriptive (LD)] | J -0.021/h D 0.951/h blocks 8 | B_obs 0.055 sigma_MC 0.043 | S1 B_obs/median(B* chain) 0.57 (Wilcoxon p 0.001; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.54 (p 0.00041; >1 in 0.24) | sigma_HMM >= B_c in 0.68, HMM sims bracket B_obs 1.00 | Q_MC 0.97 Q_obs 0.54 Q_HMM 0.14 | kappa max 1.0041 | tau 2h/6h: S1 0.63/0.77 S2 0.61/0.71
```
- PRE-RUN CHECKS (before amendment C was committed): random-chain TUR (continuous generator max B/sigma 1.000; discrete 1-min chains up to 1.074, fitted fly chains <= 1.005); estimator unbiased over 30 records of 1e6 min (J z = -0.19; spread 0.016 vs theory 0.015).
- S2 (TUR demands hidden dissipation): NOT SUPPORTED in either primary block. per0 DD: B_c/sigma_MC 0.90 (Holm 0.11); CS DD 0.75 (Holm 0.0045, but BELOW 1: the significance is in the opposite direction). No LD block has a median above 1 (0.51-0.95, descriptive). The observed chain's own dissipation suffices for the observed precision of the cycle current.
- S1 (current more regular than the observed chain produces): NOT SUPPORTED. per0 DD 0.92 (ns), no fly individually significant. CS DD 0.75: the real current is NOISIER than the chain predicts, as the PRESPEC anticipated from the free-running rhythm inflating D (sensitivity: 0.98 at 2-h blocks, 0.80 at 6-h). LD blocks likewise noisier (0.52-0.96), consistent with within-phase and day-to-day drift (20c, 20o).
- Efficiency of precision (descriptive): the observed chains sit at the bound (Q_MC 0.90-1.00; near-equilibrium unicyclic). The data reach Q_obs 0.90 (per0 DD), 0.75 (CS DD) relative to sigma_MC; relative to the HMM's dissipation Q_HMM 0.66 (per0 DD), 0.45 (CS DD), 0.14-0.73 in LD. sigma_HMM >= B_c in 67-88% of flies; HMM simulations bracket B_obs in 89-100%.
- Reading: no TUR evidence for hidden dissipation. The cycle current is about as precise as a Markov cycle with the observed chain's dissipation can be (per0 DD), or less precise where slow modulation adds variance (CS DD, LD). If the HMM's larger dissipation is real, the sleep-wake cycle uses it inefficiently (Q_HMM ~ 0.5).
- Excluded fly-phases (amendment D): observed chain without a cycle per0DD 1, CS light 1, per0LD light 1, fumin 4/14 (light/dark), sss 20/19; no estimate (blocks < 4): fumin light 15, sss light 10, others <= 1.

## 20q amendment E — rule of three for one-way edges (user request after results; 2026-10-31; PRESPEC 6586c0d, code sqw16b.py + report a0e5ca3)
CORRECTION to the 20q entry above: its last bullet labelled every amendment-D exclusion "observed chain without a cycle". Wrong for most. Classified from each phase's directed counts:
  (i) one-way edge, cycle present (sigma infinite): fumin 2/10, sss 7/14 (light/dark)
  (ii) net cycle count exactly 0 (counts symmetric on every edge; detailed balance; TUR trivially 0 >= 0): CS light 1, per0LD light 1, per0DD 1, fumin 1/2, sss 4/1
  (iii) no cycle (edge absent both ways, or a state absent in the phase): fumin 1/2, sss 9/4
Amendment E applies the rule of three (b* = min(3, k), as sqw_ref.epr_count_bound) to (i) only; (ii) and (iii) stay excluded.
Changed blocks only (all others, including both PRIMARY DD blocks, are identical):
```
fumin  light n 46 [descriptive (LD)] | J +0.334/h D 1.063/h blocks 7 | B_obs 0.107 sigma_MC 0.149 | S1 B_obs/median(B* chain) 0.98 (Wilcoxon p 0.35; flies p<.05 0.02, binom 0.91) | S2 B_c/sigma_MC 0.84 (p 0.13; >1 in 0.43) | sigma_HMM >= B_c in 0.76, HMM sims bracket B_obs 0.91 | Q_MC 0.95 Q_obs 0.84 Q_HMM 0.44 | kappa max 1.0096 | tau 2h/6h: S1 0.91/nan S2 0.88/nan
fumin  dark  n 49 [descriptive (LD)] | J +0.292/h D 0.640/h blocks 8 | B_obs 0.130 sigma_MC 0.093 | S1 B_obs/median(B* chain) 0.92 (Wilcoxon p 0.67; flies p<.05 0.04, binom 0.71) | S2 B_c/sigma_MC 0.81 (p 0.25; >1 in 0.41) | sigma_HMM >= B_c in 0.82, HMM sims bracket B_obs 0.98 | Q_MC 0.92 Q_obs 0.81 Q_HMM 0.16 | kappa max 1.0090 | tau 2h/6h: S1 1.00/1.08 S2 0.87/0.99
sss    light n 36 [descriptive (LD)] | J -0.125/h D 0.421/h blocks 7 | B_obs 0.088 sigma_MC 0.035 | S1 B_obs/median(B* chain) 0.93 (Wilcoxon p 0.4; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.80 (p 0.23; >1 in 0.36) | sigma_HMM >= B_c in 0.78, HMM sims bracket B_obs 0.97 | Q_MC 0.97 Q_obs 0.80 Q_HMM 0.29 | kappa max 1.0043 | tau 2h/6h: S1 0.74/nan S2 0.69/nan
sss    dark  n 48 [descriptive (LD)] | J -0.042/h D 0.546/h blocks 8 | B_obs 0.064 sigma_MC 0.019 | S1 B_obs/median(B* chain) 0.80 (Wilcoxon p 0.062; flies p<.05 0.00, binom 1) | S2 B_c/sigma_MC 0.73 (p 0.029; >1 in 0.42) | sigma_HMM >= B_c in 0.75, HMM sims bracket B_obs 1.00 | Q_MC 0.99 Q_obs 0.73 Q_HMM 0.01 | kappa max 1.0041 | tau 2h/6h: S1 0.93/1.00 S2 0.84/0.97
```
- With the 33 one-way-edge fly-phases included, every changed block moves TOWARD 1 but no median exceeds it: S2 B_c/sigma_MC 0.81-0.84 (fumin), 0.73-0.80 (sss); S1 0.80-0.98. This although b* makes sigma a 95% LOWER bound, i.e. biases toward 'violation'. The 20q reading is unchanged: no TUR evidence for hidden dissipation, in any block, either way of handling one-way edges.
- Q_HMM falls (sss dark 0.01) because those flies' HMM EPR is infinite or very large (one-way hidden edges): an efficiency relative to the HMM is not meaningful there.

## PRESPEC 20s-A — Plan A quantities at the observable (S/Q/W) level (2026-10-31; PRESPEC 0b017f5, code ec1ef8e, report 732fa08)
Narrowest block: one fly's light or dark minutes pooled over its days (DD whole; C3: CS 6-h ZT blocks pooled over days). Per fly x phase; medians over flies with fly-bootstrap 95% CIs. Pre-run checks: observed-symbol route counter = sqw_ref.route_counts on complete records; hours identical to the hidden-level ones.
```
A1  observable quantities per fly x phase (median over flies [95% fly-bootstrap CI]); J cycles/h, EPR nats/h, A nats/cycle
CS     light n 25 (chain with cycle 24) | c_obs +0.042 [-0.006,+0.065] (>0 in 0.64) | count J +0.062 [+0.000,+0.105] (>0 in 0.64) | count EPR +0.038 [+0.012,+0.072] (rule of 3 used in 0.00) | chain J +0.060 A +0.20 EPR 0.037 (inf 0.00)
        HMM bracket (n 25): count J +0.020, count EPR 0.041, model EPR 0.032 | per fly HMM/obs: J 0.97 [IQR 0.23-1.08], EPR 1.34 [IQR 1.06-2.63] | sign(J) agree 0.83
CS     dark  n 25 (chain with cycle 25) | c_obs +0.147 [+0.099,+0.179] (>0 in 0.96) | count J +0.167 [+0.104,+0.188] (>0 in 0.96) | count EPR +0.116 [+0.054,+0.189] (rule of 3 used in 0.00) | chain J +0.167 A +0.69 EPR 0.115 (inf 0.00)
        HMM bracket (n 25): count J +0.201, count EPR 0.301, model EPR 0.281 | per fly HMM/obs: J 1.22 [IQR 1.12-1.69], EPR 2.10 [IQR 1.60-3.26] | sign(J) agree 1.00
per0LD light n 27 (chain with cycle 26) | c_obs +0.042 [+0.010,+0.086] (>0 in 0.70) | count J +0.062 [+0.000,+0.146] (>0 in 0.67) | count EPR +0.012 [+0.003,+0.060] (rule of 3 used in 0.00) | chain J +0.049 A +0.26 EPR 0.018 (inf 0.00)
        HMM bracket (n 27): count J +0.047, count EPR 0.030, model EPR 0.015 | per fly HMM/obs: J 0.99 [IQR 0.42-1.42], EPR 3.63 [IQR 1.19-9.37] | sign(J) agree 0.88
per0LD dark  n 27 (chain with cycle 27) | c_obs +0.096 [+0.041,+0.117] (>0 in 0.81) | count J +0.167 [+0.083,+0.208] (>0 in 0.78) | count EPR +0.073 [+0.045,+0.140] (rule of 3 used in 0.00) | chain J +0.141 A +0.46 EPR 0.072 (inf 0.00)
        HMM bracket (n 27): count J +0.197, count EPR 0.177, model EPR 0.163 | per fly HMM/obs: J 1.17 [IQR 0.95-1.47], EPR 1.94 [IQR 1.35-4.11] | sign(J) agree 0.89
per0DD whole n 25 (chain with cycle 24) | c_obs +0.118 [+0.073,+0.164] (>0 in 0.76) | count J +0.167 [+0.097,+0.271] (>0 in 0.76) | count EPR +0.110 [+0.052,+0.180] (rule of 3 used in 0.00) | chain J +0.171 A +0.60 EPR 0.111 (inf 0.00)
        HMM bracket (n 23): count J +0.233, count EPR 0.208, model EPR 0.208 | per fly HMM/obs: J 1.15 [IQR 1.00-1.41], EPR 1.59 [IQR 1.20-2.75] | sign(J) agree 0.96
fumin  light n 49 (chain with cycle 47) | c_obs +0.167 [+0.095,+0.238] (>0 in 0.76) | count J +0.125 [+0.042,+0.167] (>0 in 0.73) | count EPR +0.132 [+0.046,+0.206] (rule of 3 used in 0.04) | chain J +0.124 A +1.01 EPR 0.163 (inf 0.04)
        HMM bracket (n 49): count J +0.121, count EPR 0.150, model EPR 0.160 | per fly HMM/obs: J 1.11 [IQR 0.95-1.32], EPR 1.48 [IQR 1.10-4.70] | sign(J) agree 0.88
fumin  dark  n 53 (chain with cycle 49) | c_obs +0.250 [+0.182,+0.284] (>0 in 0.79) | count J +0.083 [+0.042,+0.125] (>0 in 0.81) | count EPR +0.093 [+0.046,+0.150] (rule of 3 used in 0.19) | chain J +0.089 A +1.36 EPR 0.132 (inf 0.20)
        HMM bracket (n 53): count J +0.109, count EPR 0.143, model EPR 0.192 | per fly HMM/obs: J 1.15 [IQR 1.01-1.56], EPR 1.55 [IQR 1.01-3.57] | sign(J) agree 0.96
sss    light n 50 (chain with cycle 37) | c_obs -0.012 [-0.139,+0.000] (>0 in 0.20) | count J +0.000 [-0.042,+0.000] (>0 in 0.18) | count EPR +0.016 [+0.005,+0.037] (rule of 3 used in 0.14) | chain J -0.042 A -0.41 EPR 0.046 (inf 0.19)
        HMM bracket (n 50): count J -0.019, count EPR 0.031, model EPR 0.008 | per fly HMM/obs: J 0.99 [IQR 0.25-1.10], EPR 1.36 [IQR 0.88-2.66] | sign(J) agree 0.81
sss    dark  n 53 (chain with cycle 48) | c_obs +0.000 [-0.083,+0.000] (>0 in 0.36) | count J +0.000 [-0.042,+0.000] (>0 in 0.34) | count EPR +0.029 [+0.012,+0.036] (rule of 3 used in 0.26) | chain J -0.018 A -0.07 EPR 0.043 (inf 0.29)
        HMM bracket (n 53): count J -0.013, count EPR 0.044, model EPR 0.042 | per fly HMM/obs: J 1.01 [IQR 0.42-1.38], EPR 1.22 [IQR 0.55-2.67] | sign(J) agree 0.89
CSDD   whole n 25 (chain with cycle 25) | c_obs +0.103 [+0.033,+0.140] (>0 in 0.80) | count J +0.115 [+0.031,+0.177] (>0 in 0.80) | count EPR +0.053 [+0.012,+0.145] (rule of 3 used in 0.00) | chain J +0.111 A +0.50 EPR 0.053 (inf 0.00)

A1/C3  CS in 6-h ZT blocks (observable)
  ZT0-6    n 25 | c_obs +0.018 [-0.033,+0.054] | count J -0.042 [-0.083,+0.083] | count EPR +0.045 [+0.018,+0.085]
  ZT6-12   n 25 | c_obs +0.043 [+0.013,+0.101] | count J +0.125 [+0.042,+0.208] | count EPR +0.082 [+0.035,+0.107]
  ZT12-18  n 25 | c_obs +0.152 [+0.112,+0.205] | count J +0.167 [+0.083,+0.208] | count EPR +0.165 [+0.105,+0.269]
  ZT18-24  n 25 | c_obs +0.133 [+0.101,+0.247] | count J +0.167 [+0.083,+0.250] | count EPR +0.096 [+0.048,+0.233]
  night - day per fly (c_obs): median +0.119, >0 in 0.80, paired Wilcoxon p 0.00038 (n 25)
  night - day per fly (J): median +0.083, >0 in 0.76, paired Wilcoxon p 0.013 (n 25)
  night - day per fly (EPR): median +0.108, >0 in 0.76, paired Wilcoxon p 0.00081 (n 25)

A2  EPR vs J at the observable level: count J and count EPR (rule of 3). Points = fly x phase (both phases pooled), chains with a cycle and finite values.
  CS     n  49 | M1 a 1.54 RSS 0.295 | M2 c 3.55 RSS 0.104 | better M2 quadratic (bootstrap share M1 0.10) | exponent 1.61 [1.16,1.97] | Onsager L = 0.272 (fly bootstrap 0.228-0.306)
  per0LD n  53 | M1 a 1.25 RSS 0.193 | M2 c 3.50 RSS 0.069 | better M2 quadratic (bootstrap share M1 0.00) | exponent 2.19 [1.82,2.81] | Onsager L = 0.286 (fly bootstrap 0.253-0.315)
  per0DD n  24 | M1 a 1.21 RSS 0.066 | M2 c 2.61 RSS 0.063 | better M2 quadratic (bootstrap share M1 0.43) | exponent 1.89 [1.47,2.38] | Onsager L = 0.352 (fly bootstrap 0.293-0.396)
  fumin  n  96 | M1 a 1.87 RSS 0.963 | M2 c 3.66 RSS 0.898 | better M2 quadratic (bootstrap share M1 0.43) | exponent 1.14 [0.86,1.36] | Onsager L = 0.243 (fly bootstrap 0.191-0.260)
  sss    n  85 | M1 a 1.76 RSS 0.331 | M2 c 6.61 RSS 0.236 | better M2 quadratic (bootstrap share M1 0.06) | exponent 1.59 [1.22,1.96] | Onsager L = 0.145 (fly bootstrap 0.117-0.174)
  CSDD   n  25 | M1 a 1.10 RSS 0.028 | M2 c 3.72 RSS 0.018 | better M2 quadratic (bootstrap share M1 0.23) | exponent 2.11 [1.59,2.55] | Onsager L = 0.262 (fly bootstrap 0.223-0.308)
    per0LD vs CS (1/L) Wald z -1.15 p 0.25 BH 0.25
    per0DD vs CS (1/L) Wald z -4.23 p 2.3e-05 BH 4.7e-05
    fumin vs CS (1/L) Wald z +2.13 p 0.033 BH 0.044
    sss vs CS (1/L) Wald z +10.72 p 8.1e-27 BH 3.2e-26

A2  EPR vs J at the observable level: exact observed-chain J and EPR. Points = fly x phase (both phases pooled), chains with a cycle and finite values.
  CS     n  49 | M1 a 1.56 RSS 0.230 | M2 c 3.46 RSS 0.056 | better M2 quadratic (bootstrap share M1 0.04) | exponent 2.00 [1.63,2.27] | Onsager L = 0.281 (fly bootstrap 0.242-0.290)
  per0LD n  53 | M1 a 1.23 RSS 0.197 | M2 c 3.46 RSS 0.080 | better M2 quadratic (bootstrap share M1 0.00) | exponent 2.26 [2.00,2.61] | Onsager L = 0.289 (fly bootstrap 0.251-0.327)
  per0DD n  24 | M1 a 1.22 RSS 0.066 | M2 c 2.63 RSS 0.061 | better M2 quadratic (bootstrap share M1 0.41) | exponent 1.90 [1.50,2.36] | Onsager L = 0.352 (fly bootstrap 0.303-0.393)
  fumin  n  84 | M1 a 1.98 RSS 0.700 | M2 c 3.81 RSS 0.757 | better M1 linear (bootstrap share M1 0.72) | exponent 1.33 [1.13,1.49] | Onsager L = 0.232 (fly bootstrap 0.180-0.249)
  sss    n  64 | M1 a 1.82 RSS 0.189 | M2 c 6.42 RSS 0.169 | better M2 quadratic (bootstrap share M1 0.34) | exponent 1.55 [1.24,1.86] | Onsager L = 0.145 (fly bootstrap 0.115-0.175)
  CSDD   n  25 | M1 a 1.08 RSS 0.028 | M2 c 3.67 RSS 0.019 | better M2 quadratic (bootstrap share M1 0.28) | exponent 2.05 [1.54,2.49] | Onsager L = 0.265 (fly bootstrap 0.222-0.311)
    per0LD vs CS (1/L) Wald z -0.69 p 0.49 BH 0.49
    per0DD vs CS (1/L) Wald z -4.15 p 3.3e-05 BH 6.6e-05
    fumin vs CS (1/L) Wald z +3.86 p 0.00011 BH 0.00015
    sss vs CS (1/L) Wald z +11.38 p 5.1e-30 BH 2e-29

A3  energy landscape from the observed chains (nats; E1 = quiet wake = 0)
CS     light n 24 | E2-E1 -0.491 [-0.632,-0.411] | E3-E1 -0.909 [-1.192,-0.695] | counted - predicted: Xn -0.058 (rho 0.81, n 24), Yn -0.059 (rho 0.85, n 24)
CS     dark  n 25 | E2-E1 -0.582 [-0.838,-0.393] | E3-E1 -1.782 [-1.960,-1.711] | counted - predicted: Xn -0.024 (rho 0.91, n 25), Yn -0.020 (rho 0.97, n 25)
per0LD light n 26 | E2-E1 -0.572 [-0.920,-0.378] | E3-E1 -1.714 [-2.114,-1.094] | counted - predicted: Xn -0.018 (rho 0.93, n 26), Yn -0.006 (rho 0.97, n 26)
per0LD dark  n 27 | E2-E1 -0.507 [-0.681,-0.289] | E3-E1 -1.584 [-2.120,-1.201] | counted - predicted: Xn +0.002 (rho 0.97, n 27), Yn +0.003 (rho 0.96, n 27)
per0DD whole n 24 | E2-E1 -0.337 [-0.455,-0.273] | E3-E1 -1.765 [-1.874,-1.550] | counted - predicted: Xn +0.005 (rho 0.98, n 24), Yn +0.001 (rho 0.97, n 24)
fumin  light n 47 | E2-E1 -1.031 [-1.094,-0.914] | E3-E1 +0.641 [+0.435,+1.000] | counted - predicted: Xn +0.007 (rho 0.99, n 47), Yn +0.006 (rho 0.96, n 47)
fumin  dark  n 49 | E2-E1 -1.459 [-1.611,-1.307] | E3-E1 +1.002 [+0.609,+1.396] | counted - predicted: Xn +0.007 (rho 0.93, n 48), Yn +0.004 (rho 0.99, n 48)
sss    light n 37 | E2-E1 -1.333 [-1.656,-1.143] | E3-E1 +1.015 [+0.804,+1.370] | counted - predicted: Xn +0.004 (rho 0.99, n 35), Yn +0.006 (rho 0.99, n 35)
sss    dark  n 48 | E2-E1 -1.127 [-1.308,-1.043] | E3-E1 +1.367 [+0.878,+1.654] | counted - predicted: Xn +0.000 (rho 0.98, n 44), Yn +0.000 (rho 0.98, n 44)
CSDD   whole n 25 | E2-E1 -0.730 [-0.839,-0.571] | E3-E1 -1.263 [-1.437,-1.059] | counted - predicted: Xn -0.068 (rho 0.96, n 25), Yn -0.050 (rho 0.97, n 25)
```
Reading against the PLANS.md claim list:
- C2 direction, observable: forward (c_obs and count J > 0) in CS dark (96% of flies), per0LD dark (78-81%), per0DD (76%), fumin light/dark (73-81%), CS DD (80%); weakly forward in CS light and per0LD light (64-70%); sss light median c_obs -0.012 [-0.139, 0.000], > 0 in only 20% (reversed or zero), sss dark ~0. The HMM agrees in sign of J in 81-100% of flies.
- C3 holds at the observable level: CS night minus day per fly, c_obs +0.119 (80% of flies, p 0.0004), J +0.083 (p 0.013), EPR +0.108 (p 0.0008).
- C4 observable values (median count J cycles/h, count EPR nats/h): CS 0.06/0.04 (light), 0.17/0.12 (dark); per0LD 0.06/0.01, 0.17/0.07; per0DD 0.17/0.11; fumin 0.13/0.13, 0.08/0.09; sss 0.00/0.02, 0.00/0.03; CS DD 0.12/0.05. HMM bracket per fly: J x1.0-1.2, EPR x1.2-3.6.
- C5 at the observable level: EPR grows faster than linearly with J (quadratic better) in CS, per0LD, sss clearly; per0DD and fumin ambiguous (fumin linear with exact chain values) - same pattern as 20j. Onsager L: CS 0.27, per0LD 0.29, per0DD 0.35, fumin 0.24, sss 0.145 (both point types agree within 0.01). CHANGES vs 20j: per0LD vs CS is NOT different at the observable level (Wald p 0.25-0.49; 20j hidden said per0LD > CS); per0DD > CS (Wald BH < 1e-4, bootstrap CIs 0.29-0.40 vs 0.23-0.31, slight overlap); fumin < CS (BH 0.044 / 0.00015, CIs overlap); sss < CS robust (BH ~1e-26, CIs disjoint). The Wald test is known to overstate (20j note); the robust statement is sss < CS, with per0DD > CS and fumin < CS weaker.
- C6 holds: E3 - E1 negative in CS (-0.9 light, -1.8 dark), per0 (-1.6 to -1.8), CS DD (-1.3); positive in fumin (+0.6, +1.0) and sss (+1.0, +1.4). Landscape prediction vs counted routing on the observed symbols: rho 0.81-0.99, median offsets <= 0.07 (consistency check, as stated in 20l).

## 20s-A addendum — numbers for the Methods text at the observable level (2026-10-31, code 944b9d4; same procedures as the 20j / onsager_L sensitivity lines; descriptive)
```
CS     phase 0: Spearman(count J, chain J) 0.99 (n 24)
CS     phase 1: Spearman(count J, chain J) 0.99 (n 25)
per0LD phase 0: Spearman(count J, chain J) 0.99 (n 26)
per0LD phase 1: Spearman(count J, chain J) 0.99 (n 27)
per0DD phase 0: Spearman(count J, chain J) 1.00 (n 24)
fumin  phase 0: Spearman(count J, chain J) 0.99 (n 47)
fumin  phase 1: Spearman(count J, chain J) 0.98 (n 49)
sss    phase 0: Spearman(count J, chain J) 0.99 (n 37)
sss    phase 1: Spearman(count J, chain J) 0.98 (n 48)
CSDD   phase 0: Spearman(count J, chain J) 1.00 (n 25)
range 0.98-1.00
CS     L origin 0.272 | free intercept: slope change -3.5%, intercept +0.013 nats/h
CSDD   L origin 0.262 | free intercept: slope change -2.5%, intercept +0.005 nats/h
per0LD L origin 0.286 | free intercept: slope change +0.0%, intercept -0.000 nats/h
per0DD L origin 0.352 | free intercept: slope change -7.9%, intercept +0.023 nats/h
fumin  L origin 0.243 | free intercept: slope change -11.2%, intercept +0.069 nats/h
sss    L origin 0.145 | free intercept: slope change -4.3%, intercept +0.012 nats/h
```
- Count J vs exact observed-chain J per fly: Spearman 0.98-1.00 in every block. Free intercept vs through the origin: slope changes 0 to -11% (fumin -11%, per0DD -8%); with the intercept, L = 0.152 (sss), 0.269 (CS DD), 0.274 (fumin), 0.282 (CS), 0.286 (per0LD), 0.382 (per0DD): the order of the five original genotypes is unchanged (CS DD and fumin, 0.005 apart, swap).

## 20s-A addendum 2 — Onsager L vs CS by the fly-bootstrap difference (2026-10-31, code 5e6a295; the procedure the Methods text names; count points)
```
CSDD   - CS: L difference 95% CI and p (array([-0.05138066,  0.04472766]), np.float64(0.773))
per0LD - CS: L difference 95% CI and p (array([-0.03219124,  0.06580453]), np.float64(0.465))
per0DD - CS: L difference 95% CI and p (array([0.01328367, 0.13997391]), np.float64(0.026))
fumin  - CS: L difference 95% CI and p (array([-0.08499084,  0.01722534]), np.float64(0.17))
sss    - CS: L difference 95% CI and p (array([-0.16762543, -0.07750639]), np.float64(0.0))
```
- By the bootstrap difference (each fly's two phases resampled together): sss < CS (p < 0.001), per0DD > CS (p 0.026); fumin vs CS NOT different (p 0.17; the Wald BH 0.044 in the 20s-A entry overstates, as noted there); per0LD (p 0.47) and CS DD (p 0.77) not different.
- C5 therefore reads: EPR grows faster than linearly with J; L is lower in sss and higher in per0 DD than in CS; per0 LD, fumin and CS DD are not distinguishable from CS. (Supersedes the C5 wording in the 20s-A entry's reading.)

## Note (2026-10-31): CS DD input files were already cut
Sheyum confirms the CS DD files (CS_DD_activfiles.zip, *_from1stLD.txt, 4.000 d) were cut the same way as the per0 DD
cutdata files: the first 24 h of DD removed before export. The CS DD rows of 20p, 20q and 20s-A, and lClaude's 20r-A,
therefore compare like with like; no re-run needed.

## Correction to 20s-A (2026-11-01; raised by lClaude's MATLAB port, PORT_VALIDATION.md stage 1, matlab-port 29815b5)
The MATLAB port reproduces every 20s-A median at printed precision (0 disagreements). It flagged two reporting defects:
- "Chain with a cycle" exclusion (|J_chain| < 1e-12) lumps three kinds. Of the 28 excluded fly-phases with a Q/W reference: 11
  exactly symmetric counts (net J = 0; a cycle with zero current), 15 an edge never seen in either direction (rates only bounded),
  2 a state absent (sss 1 and 38, light: truly no cycle). By block: CS L 1, per0LD L 1, per0DD 1, fumin L 2 / D 4, sss L 13 / D 5.
  The exclusion stands for chain-based quantities and Onsager points; the Methods must name the three kinds.
- The chain-EPR medians in the 20s-A table dropped infinite values (one-way edges, the most irreversible flies). With Inf ranked
  highest: fumin L 0.163 -> 0.170, fumin D 0.132 -> 0.189, sss L 0.046 -> 0.090, sss D 0.043 -> 0.109; other blocks unchanged.
  The Inf-ranked median, with the Inf share, is the value to report. Count-based EPR (rule of three) was unaffected.
- Port calibration (400 null replicates, equal L, EPR-proportional noise): Wald p < 0.05 in 22% (nominal 5%), fly-bootstrap
  difference 5.2%; supports the bootstrap difference for the L comparisons (addendum 2).

## PRESPEC 20y — circuit silencing (constitutive Kir2.1; empty / dfb / vnc split-GAL4), observable cycle (2026-11-01; PRESPEC 7088f64, committed before running; code cd8aaf2; y_kir.log / y_kir.json)
Flies: empty 19, dfb 25, vnc 34; none dead; every fly x phase has a Q/W reference; no-cycle fly-phases: vnc light 1, vnc
dark 1 (both kind ii, symmetric counts). Common non-CS background; males; LD; one run, one incubator. Narrowest block:
one fly's light (or dark) minutes over 8 days. Tests two-sided Mann-Whitney vs empty; diff = median difference with
fly-bootstrap 95% CI; PS = probability of superiority.
POSITIVE CONTROL (sleep, min/h; Holm over 4):
  light: dfb -0.8 [-5.3, +0.8] Holm 0.17 | vnc -14.6 [-18.9, -11.5] Holm 2e-08 (38.5 -> 23.9)
  dark : dfb -7.9 [-10.6, -1.8] Holm 0.001 (42.6 -> 34.7) | vnc -17.4 [-21.7, -13.1] Holm 2e-08 (42.6 -> 25.3)
PRIMARY (c_obs, J, EPR x light/dark x dfb/vnc; Holm over 12): NO CHANGE in any of the 12 (all Holm >= 0.66).
  Largest: J dark dfb +0.104 cycles/h [+0.042, +0.167] (MW p 0.055, Holm 0.66: the bootstrap CI excludes 0, the
  pre-specified test does not); EPR dark dfb +0.058 [-0.009, +0.122]. The control's own cycle is weak in this background
  (J light +0.010, dark +0.083 cycles/h).
S1 transitions (Holm over 24): vnc: Q->S down (light 0.107 -> 0.058, dark 0.130 -> 0.071), S->W up (light 0.006 ->
  0.026, dark 0.015 -> 0.023), S->Q up (both), Q->W up (both), W->S down in dark (0.056 -> 0.026). dfb: S->W up (both),
  S->Q up (dark), Q->S down (dark, Holm 0.046), W->S up (light). All Holm < 0.05 as listed; others ns.
S2 landscape (Holm over 8): E_S - E_Q (E31) RAISED in all four (dfb +0.37 light, +0.58 dark; vnc +1.08 light, +1.05
  dark nats); E21 unchanged.
S3 Onsager L: empty 0.250 [0.239, 0.283], dfb 0.376 [0.292, 0.434] (diff p 0.003), vnc 0.284 [0.251, 0.326] (p 0.14).
MONITOR CHECK: within-genotype monitor differences (vnc rc2 vs wc; empty rc2 vs rc) are all small against the genotype
  effects (largest: vnc sleep light -3.6 min/h vs genotype -14.6) and none p < 0.2 -> no result flagged.
SENSITIVITY (day 0 excluded): primary unchanged (all Holm >= 0.61).
VERDICT: constitutive silencing of the vnc population reduces sleep by ~40% in light and dark, and of the dfb population
  by ~19% at night only; NEITHER changes the direction, flux or dissipation of the W->Q->S->W circulation detectably. The
  changes sit in the sleep transitions (entry from Q less likely, exit more likely) and in the energy of S relative to Q
  (shallower sleep state), i.e. in the symmetric (landscape) part of the dynamics, not in its driving.
Caveats (from the PRESPEC): constitutive (developmental effects not excluded); control is enhancerless full GAL4, drivers
  are split-GAL4 (hemidriver insertions not controlled); background not CS, so no comparison with the main cohorts;
  primary nulls are 'not detected' with the CIs above, in a background whose cycle is weak.

## PRESPEC 20z Part C — exit route vs time asleep in the Kir2.1 flies (2026-11-01; PRESPEC 24c358b; code 2d92d67; z_partC.log/.json)
Also: sleep bouts exported for Part A (kir_sleep_bouts_20z.csv): empty 5132, dfb 8671, vnc 9149 bouts (>= 300 s; record
edges dropped). Part A (MATLAB, lClaude) not yet run.
C1 (descriptive; group mean D = mean ln(sleep length | quiet exit) - mean ln(... | active exit); within-fly
permutation null, 2000):
  empty light +0.253 (p 0.006) | dark -0.086 (p 0.41)
  dfb   light +0.344 (p 0.0005) | dark -0.077 (p 0.028)
  vnc   light +0.100 (p 0.0055) | dark -0.078 (p 0.0135)
  The exit route depends on time asleep in this background, with OPPOSITE signs by phase: in the light, flies leave
  longer bouts through quiet wake; in the dark, longer bouts tend to end in active wake (the CS dark direction of 20k,
  where D was -0.293, but weaker here). Different background from CS: not compared.
C2 (PRIMARY for Part C; per-fly D vs empty, Mann-Whitney, Holm over 4): NO CHANGE (dfb light Holm 1, vnc light 0.32,
  dfb dark 1, vnc dark 1).
Verdict Part C: silencing does not detectably change how the exit from sleep depends on time asleep. The footprint of
  sleep-length memory is present in all three groups.

## 2026-11-01  Corrections and notes from the MATLAB port, stage 3 (lClaude, matlab-port 4448209); no number re-run
- 20q entry: the "no estimate (blocks < 4 or D <= 0)" counts were pooled over the three block lengths (2, 3, 6 h) by
  sqw16_report. At the primary 3 h they are fumin light 1 (printed 15) and sss light 0 (printed 10). The n's printed on
  those lines are the 3-h ones and are correct; no verdict changes.
- 20q entry: Q_obs and S2 are the same per-fly quantity (B_c / sigma_MC), printed twice.
- sqw_ref.simulate maps an all-zero transition row to the LAST state. Two stored 20b fits (sss flies 1 and 40, 0-based)
  have such a row (H3, light phase, no S there), so in those two flies' HMM-simulated records a fly in H3 at lights-on
  stays asleep through the light phase. Affects only sss-light HMM-simulated statistics of 20p/20q (descriptive; no
  primary or verdict involves them; the port, which fills such rows uniformly, reproduces every verdict). Not re-run;
  the defect is recorded here and in sqw_ref's docstring is to be read with this note.
- make_golden_planA.py: the light matrix was labelled "forward-biased"; its cycle current is negative (reverse-biased).
  Label corrected; golden values unchanged.
- G12 tolerance (lClaude Q3): the exact TUR D and B are second central differences of the log Perron root (h = 1e-3);
  eigenvalue round-off ~1e-16 is amplified ~6e7, so agreement between two implementations is ~1e-7. Accepted: D and B
  are checked at 1e-6 relative.
- Wording: Fig A1 legend, FIGURE_RECIPES K and PORTING_GUIDE section 11 said "model-based upper bracket"; changed to
  "model-based estimate (not a bound)", as in PLANS C4 since 2026-11-01. Fig A1 regenerated.

## 2026-11-01  PRESPEC 20z Part A — NOT RUN, by decision (Sheyum); ANALYSIS FREEZE
Part A (sleep-bout duration law of the Kir2.1 flies, MATLAB) was pre-registered (24c358b) and handed to lClaude, and is
withdrawn before any fit was run. Reason: silenced flies already leave sleep sooner (20y S1), so a shorter slow
component would restate the sleep loss; nothing in 20y suggested a disproportionate loss of a long-lived component.
kir_sleep_bouts_20z.csv stays in the repository, unused. Part C (run, ledger above) stands.
ANALYSIS FREEZE from this entry: no new PRESPEC unless a referee asks or the controlled deprivation experiment is run.
Still to finish (already running, pre-registered): 20v amendment F, CS DD verdict (cClaudeII). C12 toned down
(see PLANS.md): silencing reduces sleep through fewer entries and earlier exits; E_S - E_Q follows from occupancy and is
not an independent result; the cycle's drive did not change detectably in a background where the cycle is weak.

## 2026-11-01  Note (lClaude, figure exports 6b8c6bb): the 20o line "HMM_6 - MC1_6 (gain left after drift)" is computed
over ALL flies, while R_mem / R_drift use flies with HMM gain > 3 nats; no figure or claim uses the all-fly line.

## 2026-11-01  Note (lClaude, matlab-port cd2f86f / 2ab85b0): Monte Carlo sensitivity of one 20k star; no verdict changed
20k R1 observed, per0 LD light: ledger p 0.005 (2000 within-fly permutations, seed 20), Holm 0.04 (*). Holm here is 8p,
so the star needs p < 0.00625, inside Monte Carlo error at 2000 permutations (the port's own 2000-permutation draw gave
p 0.009, Holm 0.072). Diagnostic with 20000 permutations (seeds 20, 21; port, not committed as a result): p 0.0041 /
0.0043, Holm 0.033 / 0.034, so the ledger's star stands. Wording: the per0 LD light memory result is significant but
near the threshold; CS dark (p 0, Holm 0) is the robust one. Also: BoutHazard's SurvivalHandle overlay (plot/ModelHazard
only) was fixed in cd2f86f; RiseNullP never used that path, so no C8 or 20r number changes.

## 2026-11-01  DESCRIPTIVE figure (no test): direction-dependent dwells in CS at night (fig_dwell_direction.py)
Same definitions as PRESPEC 20v (CS LD dark was a descriptive block there, E_WT +0.137 nats/h). 25 flies.
Quiet wake: stays into sleep (W->Q->S, n 649) and out of sleep (S->Q->W, n 433) have nearly identical survival curves
(per-fly mean 2.68 vs 2.38 min; longer into sleep in 64% of flies). Active wake: stays out of sleep (S->W->Q, n 585)
last longer than their time-reverse into sleep (Q->W->S, n 418): per-fly mean 4.43 vs 3.47 min (medians over flies),
longer out of sleep in 80% of flies, with a longer tail. Reading: in this block the direction dependence sits in ACTIVE
wake, not quiet wake; the 'two kinds of quiet wake' interpretation floated in conversation is not what the data show.

## 2026-11-02  Summary note: HMM order selection, K = 2, 3, 4 (stored 20b fits; fig_hmm_order.py; no new fit)
BIC (k = (K-1) + nP K(K-1) + 2K) per fly; fraction of flies with the lowest BIC at K = 2 / 3 / 4:
  n = minutes:        CS 0/96/4%, per0 LD 15/78/7%, per0 DD 8/76/16%, fumin 6/85/9%, sss 5/95/0%
  n = symbol changes: CS 0/88/12%, per0 LD 4/89/7%, per0 DD 4/56/40%, fumin 2/72/26%, sss 5/91/4%
Median BIC(2) - BIC(3): +187 to +334 (n = minutes); median BIC(4) - BIC(3): +22 to +81. Flies flagged (K = 2 or 4
better than 3 by > 10): CS 1, per0 LD 3, per0 DD 5, fumin 7, sss 3. Reading: K = 3 is selected among HMMs in most
flies of every genotype; the lighter penalty (n = changes) moves some per0 DD (40%) and fumin (26%) flies to K = 4,
descriptive only. Separately (20n), the K = 3 HMM is itself not preferred over the plain observed chain in 72-77% of
flies: the order question and the hidden-vs-observed question are different comparisons.

## 2026-11-02  Correction (found by lClaude, MATLAB port 19d0ed6): sss reversal figure counted round-off signs
fig_sss_reversal first counted the sign of J_chain for flies whose observed chain has NO cycle (|J| ~ 1e-15, sign set by
floating-point round-off; 13 of 50 sss-light flies, 5 of 53 sss-dark). Fixed by the 20s-A rule: |J| < 1e-12 is a
no-cycle fly-phase, set to 0, plotted at 0, left out of the % and of the Wilcoxon test. sss light: 37 flies with a
cycle, J < 0 in 70%, Wilcoxon p 0.0016 (was 64% / p 0.0037 over 50); HMM unchanged (56%, p 7e-5); mean over all 50
unchanged (-0.038). sss dark: 48 with a cycle, 56% negative, p 0.66 (was 0.59). Verdict unchanged (reversal by day).
Also recorded (lClaude): the hidden-level 20k CS dark star rests on the resolution of 400 simulations (smallest p 2/401,
Holm 9p = 0.045); the observed-level CS dark result (p 0, Holm 0) is the robust statement of C7.

## 2026-11-02  Note (lClaude): Wilcoxon tie handling, sss dark sign test (fig_sss_reversal); no verdict affected
48 flies with a cycle; one exact tie in |J| (two flies at -1/24 and +1/24). Python (scipy 1.18.1, wilcoxon default
method='auto'): with ties it uses the normal approximation without continuity correction, p = 0.6554797630917468
(method='exact' gives 0.6656758094474071). MATLAB signrank: exact with average ranks 0.675; normal approximation 0.670.
Each side keeps its default. sss light (37 flies) has no tie, so both sides run the exact test and agree.

## 2026-11-02  Note: what the K = 2 and K = 4 HMMs are (stored 20b fits; no new fit) - evidence for W/Q/S
Dominant emitted symbol of each hidden state. K = 2: one wake state (emitting Q and W) + one sleep state in every fly
(the W/S description with Q/W as emission noise); rejected against K = 3 by BIC (median dBIC +187 to +334, ledger note
above). K = 4, the extra state is: a second ACTIVE-wake state (Q,W,W,S) in CS 17/25, per0 LD 17/27, fumin 47/53, sss
49/57; a second SLEEP state (Q,W,S,S, i.e. W/Q/S/deep-sleep) in per0 DD 16/25 (CS 2, per0 LD 6, fumin 3, sss 2).
K = 4 is rejected against K = 3 in most flies (median dBIC +22 to +81); per0 DD, where the extra state is a second
sleep state, is the genotype with most K = 4 support (16% / 40% of flies by the two BIC penalties).

## 2026-11-02  Descriptive check (no test): landscape quantities, observed chain vs HMM, per fly (s_observable.json, l_landscape.json)
E_S - E_Q (state energy): medians observed / hidden CS L -0.94/-1.08, CS D -1.78/-1.85, per0 LD -1.74/-1.73 and
-1.58/-1.61, per0 DD -1.75/-1.85, fumin 0.64/0.74 and 0.97/1.07, sss 1.19/1.13 and 1.38/1.38; per-fly Spearman 0.83-0.97.
Branching-corrected landscape prediction F_SW: same sign in 84-100% of flies and rho 0.58-0.90 in CS, per0 LD/DD and
fumin; weaker in sss (same sign 70%, rho 0.51-0.56; light median -0.12 observed vs +0.23 hidden). Reading: the landscape
energies are robust to the quiet/active boundary; the routing prediction, which depends on the sparse S->Q rate, is
robust except in sss, where it should not be interpreted.

## 2026-11-02  AMENDMENT (estimator convention, Sheyum): rule of three for model-based quantities; no 'infinite'
sqw_ref section 16 (rule_of_three_matrix, model_energetics_r3); sqw_r3.py -> sqw_out/r3_model.json. For a one-way edge
the fitted matrix is completed with the unseen count min(3, k) (row renormalized); pairs unseen both ways stay zero
(no cycle). Applies to chain affinity A, chain (model) EPR, landscape barriers, and the HMM's model EPR. Count-based
EPR (epr_count_bound) unchanged. Used in 33 observed fly-phases (fumin 2/10, sss 7/14; light/dark) and 59 hidden.
Medians over fly-phases with a cycle, old (infinite ranked highest) -> rule of three:
  chain A:   fumin L +1.03 -> +0.88, D +1.54 -> +1.03; sss L -0.01 -> -0.41 (reversed, as C2), D +0.52 -> -0.05
  chain EPR: fumin L 0.170 -> 0.135, D 0.189 -> 0.093; sss L 0.090 -> 0.035, D 0.109 -> 0.019 (nats/h)
  HMM model EPR: per0 LD 0.017 -> 0.013 / 0.179 -> 0.147; fumin 0.239 -> 0.115 / 0.490 -> 0.116; sss 0.078 -> 0.010 / 0.196 -> 0.009
  CS, CS DD, per0 DD and per0 LD chain values unchanged (no one-way edges). No fly-phase with a cycle remains non-finite.
SI Table S2 'chain affinity |A|' (pooled phases): fumin 1.09 -> 1.04, sss 0.79 -> 0.51 (earlier values had dropped the
infinite cases). Count-based results (Figs A1, A2, L, A_eff) are unaffected.

## 2026-11-02 — Rule of three: edge-case revision (lClaude review of 045407f)

Code: `sqw_ref.rule_of_three_matrix` / `model_energetics_r3`, `sqw_r3.py`, `sqw17.py`, `fig_planA.py` (this commit).

- **(i) Order dependence.** With three states, a row can carry two one-way edges only if it has NO observed exit,
  so (i) and (ii) were the same case. The function now recovers n_a once from the ORIGINAL row,
  n_a = sum_{j!=a} N[a,j] / (1 - P[a,a]), fills every one-way edge of that row against it, and renormalizes once.
- **(ii) Fallback.** Removed. A row with no observed exit (a state entered and never left in the phase) is left
  unchanged: the stationary chain has no cycle there. If the result would be non-finite and |J| < 1e-12,
  `model_energetics_r3` returns EPR = 0 and A = undefined (the existing no-cycle convention, excluded from summaries).
  Finite round-off values are left as computed.
- **Effect.** Observed level: no value changed, apart from round-off. Hidden level: 5 fly–phases where the HMM made
  a state absorbing (fumin 10 L, fumin 12 D, sss 15 L, sss 22 L, sss 28 L). Their A_hmm changed from ±inf or a
  fabricated value to undefined, and sss 15 L's model EPR changed from 0.0088 (an artefact of the sequential
  fallback) to 0. Every group median in the amendment table is unchanged, except the HMM model EPR for fumin D,
  which is 0.116 (it was 0.121 in the run just before this revision; the amendment entry already says 0.116).
- **Python reference now matches MATLAB's default.** `observable_quantities` and `sqw17.block_stats` compute chain
  A/EPR and the landscape on the rule-of-three matrix; J stays on the fitted matrix. `s_observable.json` was NOT
  regenerated, so it still holds the infinite convention for the 33 observed fly–phases. `fig_planA.py` overlays
  `r3_model.json` onto it. `verify_planA`'s check of observable_quantities = 20s-A will therefore differ on those
  33 fly–phases, which is expected.
- **Landscape (Fig A3).** E_W − E_Q and E_S − E_Q medians are unchanged in every group. The predicted routing
  changed in 2/10/7/14 fly–phases (fumin L/D, sss L/D). The medians that moved: F_WS sss D −0.50 → −0.36,
  F_SW fumin D −0.74 → −0.65. All F values are finite before and after.
- **Hidden r3 count.** It depends on the posterior paths: 59 in this Python run, 63 in one MATLAB run. Methods V8
  now says "about 60 (59–63)".

## 2026-11-02 — One-way transitions: hidden model vs observed chain (SI S3 sentence; descriptive, no test)

From `r3_model.json` after the edge-case revision, over 332 fly–phases with both a chain and a hidden model:
one-way edge in the hidden model only, 31; in the observed chain only (the hidden model fills it), 6; at both levels, 27.
Earlier I reported "32 vs 6". The one-fewer is sss 15 L, whose absorbing row is no longer filled.
By group, hidden only: fumin L 6, fumin D 8, sss L 8, sss D 7, per0 LD L 1, per0 LD D 1.
Observed only: sss L 2, sss D 2, fumin L 1, fumin D 1.
Hidden r3 total in this run is 58 (31 + 27), so the Methods range now reads 58–63.

## 2026-11-02 — SI Table S2 correction
The sleepless "chain affinity" entry read 0.79 (stale). The rule-of-three median |A| over fly–phases with a cycle is 0.51; the other rows were already correct (CS 0.47, CS DD 0.50, per0 LD 0.42, per0 DD 0.64, fumin 1.04). Column renamed "Chain |A|, median".

## PRESPEC 22 — cycle flux and direction vs sleep amount, within genotype (2026-11-03; PRESPEC 482898d, committed before running; code sqw22.py, this commit; s22_sleep_vs_J.json, fig22_J_vs_sleep)
Sleep = min S per hour of the block. Within-block Spearman rho; 10000 permutations (seed 22) as the null, at each
block's own n; Holm over 14 tests.
```
block      n  | sleep med | rho(sleep,c_obs) p Holm | rho(sleep,J | cycle) p Holm (n) | no-cycle n, sleep med vs cycle
CS L      25 | 30.7 | +0.03 p 0.90 Holm 1     | +0.06 p 0.76 Holm 1     (24) | 1
CS D      25 | 41.3 | -0.26 p 0.20 Holm 1     | -0.16 p 0.43 Holm 1     (25) | 0
per0 DD   25 | 42.2 | -0.06 p 0.77 Holm 1     | -0.25 p 0.23 Holm 1     (24) | 1
fumin L   49 |  6.8 | -0.05 p 0.72 Holm 1     | +0.37 p 0.012 Holm 0.16 (47) | 2, 2.7 vs 7.1
fumin D   53 |  3.2 | -0.00 p 0.98 Holm 1     | +0.59 p 0.0002 Holm 0.003 (49) | 4, 1.0 vs 3.3
sss L     50 |  3.0 | -0.05 p 0.75 Holm 1     | -0.26 p 0.11 Holm 1     (37) | 13, 0.7 vs 3.5
sss D     53 |  2.9 | +0.23 p 0.097 Holm 1    | +0.18 p 0.22 Holm 1     (48) | 5, 0.8 vs 3.2
secondary (not in the Holm family): CS DD c_obs +0.48 p 0.016, J +0.38 p 0.061; per0 LD L/D all |rho| < 0.1
```
- PRIMARY (c_obs, the direction per transition): no block shows any dependence on sleep (all Holm 1). The stratified
  Fisher z over the 7 blocks is +0.002 (rho ~ 0.00), within-block permutation p 0.98.
- CO-PRIMARY (J): fumin dark rho +0.59, Holm 0.003. c_obs is null in the same block, so by the pre-stated rule this
  is the MECHANICAL RATE LINK (a fly that sleeps more makes more transitions, so more cycles per hour), NOT direction.
- No-cycle fly-phases are the shortest sleepers in every block that has them (sss L: 13 flies, median 0.7 against
  3.5 min/h).
- fumin/sss overlap (secondary). DARK: matched sleep (median 3.1 vs 2.9 min/h; 52 vs 53 flies), c_obs +0.25 vs 0.00,
  J +0.087 vs -0.018 cycles/h. LIGHT: fumin sleeps more within the overlap (6.4 vs 3.4), c_obs +0.15 vs -0.03.
  Genotype, not sleep, orders the direction.
- Decision rule: (a) not met (stratified p 0.98), (b) not met. The act 3 claim STANDS, and gains a direct test:
  sleep amount sets how OFTEN the cycle turns (in fumin), never WHICH WAY.
- CS DD c_obs +0.48 (p 0.016, secondary): not a result. Noted for the reader only.

## POST HOC to PRESPEC 22 — the same question at the hidden level (2026-11-03; Sheyum's request AFTER seeing the observed result; code sqw22h.py, this commit; s22h_hidden.json, fig22_J_vs_sleep_obs_hidden)
Labelled post hoc: PRESPEC 22 named this kind of addition post hoc. x = model sleep, 60 * pi_S of the fly's phase
matrix P3 (min/h). Outcomes:
- J_hmm: count J averaged over the 200 posterior paths, as in fig_sss_reversal;
- d: net forward turns per sleep onset, (N_SW - N_WS)/(N_QS + N_WS), computed on each path and then averaged
  (reported if defined on >= half of the paths). d is the hidden analogue of c_obs, rate-free.
Same 7 blocks, 10000 permutations (seed 221), Holm over 14.
```
block    n  | model sleep med | rho(sleep,d) p Holm   | rho(sleep,J_hmm | cycle) p Holm (n)
CS L    25 | 30.0 | +0.08 p 0.72 Holm 1  | +0.12 p 0.57 Holm 1 (25)
CS D    25 | 41.3 | -0.32 p 0.12 Holm 1  | -0.26 p 0.20 Holm 1 (25)
per0 DD 23 | 41.2 | +0.27 p 0.20 Holm 1  | -0.11 p 0.62 Holm 1 (23)
fumin L 49 |  7.1 | +0.17 p 0.24 Holm 1  | +0.39 p 0.009 Holm 0.10 (46)
fumin D 53 |  3.0 | -0.02 p 0.90 Holm 1  | +0.54 p 0.0004 Holm 0.006 (50)
sss L   50 |  2.9 | -0.21 p 0.16 Holm 1  | -0.51 p 0.002 Holm 0.023 (38)
sss D   53 |  2.9 | +0.14 p 0.31 Holm 1  | +0.12 p 0.43 Holm 1 (46)
stratified d: rho ~ +0.02, p 0.75
fumin/sss overlap: dark sleep 3.0 vs 2.9 min/h, d +0.28 vs -0.03, J +0.109 vs -0.013;
                   light sleep 6.5 vs 3.4, d +0.17 vs -0.12, J +0.105 vs -0.042
```
- Direction per sleep onset: independent of sleep in every block, as at the observed level.
- J: the rate link appears with the sign of each block's direction. fumin dark is forward, so more sleep means more
  forward turns (rho +0.54). sss light is reversed, so more sleep means more BACKWARD turns per hour (rho -0.51,
  Holm 0.023; observed level -0.26, same sign, n.s.). This is the C14 statement, now at both levels: sleep sets how
  OFTEN the cycle turns, genotype sets WHICH WAY.

## 2026-11-03 Sensitivity (post hoc 22h): hidden J against OBSERVED sleep, removing the shared HMM fit from x
Model sleep and observed sleep agree per fly (Spearman 0.99-1.00 in all four blocks checked). J_hmm against observed
sleep: sss L -0.49 (p 0.003, n 38), fumin D +0.53 (p 0.0002), fumin L +0.40 (p 0.006), sss D +0.14 (p 0.37).
These are unchanged from the model-sleep values. The sss-light statement (more sleep, more backward turns per hour)
does not come from sharing a fit. Draft text: DRAFT_act3_C14.md.

## PRESPEC 25 — direction of measurable cycles in 4-h / 6-h windows within flies (2026-11-03; PRESPEC f939ba6, Amendment A 8671668 committed before results; code sqw25.py, this commit; sqw25.log, s25_windows.json)
Measurable = two-sided exact binomial test of N_SW against N_WS in the window, p < 0.05. Null: 500 simulated records
per fly, from a clock-matched chain (primary) or the 12-h chain (secondary).
```
block       flies win/fly | measurable fwd  back | clock null: back mean, p_B, Holm | fwd null mean
per0 LD 6h   27  16 |   0  0 | 0.1  p 1  Holm 1 | 1.1
per0 LD 4h   27  24 |   0  0 | 0.1  p 1  Holm 1 | 0.6
per0 DD 6h   25  16 |   2  0 | 0.2  p 1  Holm 1 | 2.6
per0 DD 4h   25  24 |   0  0 | 0.1  p 1  Holm 1 | 1.5
CS LD 6h/4h  25     | 1/1  0/0 | p 1 | 1.2/0.6
CS DD 6h/4h  25     | 0/0  0/0 | p 1 | 1.2/0.6
sss 6h/4h    57     | 0/0  0/0 | p 1 | 0.2/0.1   (Amendment A: windows with missing minutes excluded)
12-h null: identical conclusions.
```
- Outcome NOT anticipated by the PRESPEC: almost no window, in any genotype, has a measurable cycle (4 forward and 0
  backward among about 2,000 windows). The real data and the constant-process null agree on this. By the decision
  rule there is NO excess of backward windows (no evidence of backward episodes). But "per0 flies turn forward when
  they measurably cycle" cannot be stated either, because they almost never measurably cycle in 4-6 h.
- Why (descriptive): a 6-h window holds a median of 5-10 sleep <-> active-wake transitions (sss 2), with a mean net
  of +0.6 (CS, CS DD, per0 LD) and +0.9 (per0 DD) forward cycles; sss -0.13. Signs of the net count per window:
  forward 49-59% and backward 26-28% (sss 17% / 25%; the rest are 0). Rough number of hours one fly needs for its
  net count to reach 2 sigma (binomial, 4 * total rate / net rate^2): 290 h (per0 DD) to 590 h (per0 LD); sss about
  5,000 h. A SINGLE fly's direction is therefore below its own noise for hours to days. The cycle is a weak bias on
  a noisy walk, and it becomes visible only as steps accumulate over days and across flies.
- Descriptive companion (fig25_cumulative_walk, not a test): over the whole record each fly's cumulative net forward
  count ends positive in 92% (CS LD), 80% (CS DD), 85% (per0 LD) and 84% (per0 DD) of flies (CS LD corrected from 'similar' 2026-11-03). The mean is about
  +10 to +11 cycles over 3-4 days. sss: 29% positive, 59% negative, mean -1.0 over 2 days.
- Rule 4 respected: no window size, measurability rule or merge was changed after seeing the result.
- Not run, because it was not pre-specified: whether the 15-20% of CS/per0 flies that end NEGATIVE over the whole
  record are as many as a constant forward process gives. The 12-h analyses already pool these flies; that question
  would need its own PRESPEC.

## 2026-11-03 Descriptive: completed loops and their durations (Sheyum's question; no test; code cycle_times.py, this commit; cycle_times.json)
Completed loops are found by loop erasure on each fly's minute symbols. A 3-state loop erased from the path counts as
one completed cycle; it is forward if it is a rotation of W->Q->S->W. Its duration is the time from entering the
loop's first state to returning there.
CHECK: net completed loops per hour equal the chain J in every block (e.g. CS D +0.165 vs +0.165, sss L -0.038 vs -0.038).
```
block    | loops/h fwd  back  net | h per NET cycle | loop duration fwd median/mean | back median/mean (min)
CS L     | 0.311 0.274 +0.037 | 27  | 25/32 | 24/33
CS D     | 0.324 0.159 +0.165 |  6  | 45/54 | 32/45
CS DD    | 0.309 0.204 +0.105 | 9.5 | 33/43 | 30/38
per0 LD L| 0.288 0.195 +0.093 | 11  | 31/44 | 30/43
per0 LD D| 0.378 0.258 +0.120 |  8  | 28/37 | 28/36
per0 DD  | 0.419 0.258 +0.161 |  6  | 32/38 | 30/36
fumin L  | 0.221 0.094 +0.128 |  8  | 18/33 | 16/24
fumin D  | 0.153 0.051 +0.102 | 10  | 18/35 | 14/20
sss L    | 0.043 0.081 -0.038 | backward, ~26 h per net backward cycle | 19/21 | 16/21
sss D    | 0.075 0.074 +0.002 | ~none | 16/22 | 15/18
```
Reading: a completed loop of either direction takes about half an hour (median 25-45 min in CS/per0, 15-20 min in
fumin/sss). Flies complete one every 2.5-3.5 h (CS/per0), but most are cancelled by loops in the opposite direction.
The NET forward cycle takes 6-11 h (27 h in CS by day). Forward loops are longer than backward ones in CS at night
(median 45 vs 32 min) and about equal elsewhere. That is descriptive only, related in kind to C9* (dwell times
depend on direction); not tested.

## 2026-11-03 Act 1 opening figure (descriptive): figAct1_cumulative_walk (CS LD, CS DD; fig_act1_walk.py)
The y-axis is the cumulative (sleep->active wake) minus (active wake->sleep) count. It equals the net number of
completed cycles to within the loop in progress: |difference| <= 1 at every minute of every fly in all six genotypes
(checked). CS LD: 92% of 25 flies end net forward, mean +9.7 in 96 h (daily-mean J 0.10/h x 96 h = 9.7). CS DD: 80%,
mean +10.0. Placement across the acts in PLANS (2026-11-03).

## PRESPEC 26 — persistence of loop direction (2026-11-03; PRESPEC 9a8ff19, committed before running; code sqw26.py, this commit; sqw26.log, s26_loopseq.json, fig26_loop_sequence)
S = the fraction of consecutive completed loops with the same direction. E = S_obs - mean S_null. Primary null:
clock-matched chain (4-h windows); 500 simulated records per fly.
```
genotype flies(excl) loops | frac fwd | S obs | S shuffle | CLOCK null S, E median, E>0, p, Holm | 12-h null S, E median, p, Holm
per0 DD  25(0)  1472 | 0.63 | 0.526 | 0.528 | 0.561, -0.016, 0.32, p 0.034, Holm 0.068 | 0.546, -0.000, p 0.62, Holm 1
per0 LD  27(0)  1450 | 0.60 | 0.544 | 0.511 | 0.547, -0.029, 0.44, p 0.51,  Holm 0.51  | 0.526, -0.015, p 0.75, Holm 1
CS LD    25(0)  1282 | 0.62 | 0.510 | 0.519 | 0.549, -0.026, 0.44, p 0.33,  Holm 0.65  | 0.534, -0.011, p 0.81, Holm 0.81
CS DD    25(0)  1230 | 0.63 | 0.558 | 0.521 | 0.556, +0.015, 0.52, p 0.60,  Holm 0.65  | 0.531, +0.036, p 0.15, Holm 0.30
fumin    30(23)  510 | 0.73 | 0.617 | 0.583 | 0.628, -0.048, p 0.052 (descriptive)
sss       8(49)  123 | 0.42 | 0.530 | 0.553 | 0.633, -0.120, p 0.20 (descriptive; 49 flies < 10 pairs)
secondary: per0 DD vs CS DD, E difference -0.031, Mann-Whitney p 0.30; per0 LD vs CS LD -0.003, p 0.65
```
- Decision: NEITHER episodes nor a restoring tendency in any genotype (all Holm >= 0.07). Successive loop directions
  are what the observed chain predicts: a constant bias at the loop scale, as stable in clockless per0 as in CS (no
  per0-CS difference). Run-length distributions follow the chain (fig26 d). Long runs are slightly rarer than the
  chain predicts in CS LD and per0 DD; descriptive, not tested.
- Note, NOT a result: per0 DD's E is slightly negative under the clock-matched null (p 0.034, Holm 0.068) and exactly
  0 under the 12-h null. The clock-matched null's S is higher than the 12-h null's in EVERY genotype, including
  clockless per0 DD. A plausible reason, untested: six 4-h matrices estimated from 4 days carry sampling scatter in
  the bias, which itself makes runs. For per0 DD the 12-h (whole-record) chain is physically the better null, and
  there E = 0.
- Physical reading: a fly's loops behave like independent tosses of a biased coin (about 60:40 forward in CS and
  per0), given its chain, with no switching between forward-running and backward-running modes at any timescale the
  loop sequence resolves.

## 2026-11-04 Corrections after lClaude's MATLAB port (e4e1d43); no verdict changes
1. PRESPEC 22 ranking ties. J and c_obs are quantised (many values exactly 1/24, 1/12, 1/8 cycles/h). Values that are
   mathematically equal differed by round-off and were ranked as distinct, and Python and MATLAB break such ties
   differently. sqw22.py and sqw22h.py now rank round(x, 10). Python and the port then agree. Observed rho(sleep, J):
   fumin L +0.3678 -> +0.3689, fumin D +0.5893 -> +0.5875 (Holm 0.003), sss L -0.2595 -> -0.2666, sss D +0.1804 ->
   +0.1747, CS L +0.0643 -> +0.0631, per0 LD L -0.0841 -> -0.0793. rho(sleep, c_obs): fumin L -0.0517 -> -0.0505,
   fumin D -0.0031 -> -0.0075, sss L -0.0474 -> -0.0458, sss D +0.2322 -> +0.2342. Stratified c_obs rho 0.00,
   p 0.98 -> 0.97. Hidden level unchanged (continuous values). Only fumin dark J has Holm < 0.05, as before.
   Not yet checked: other analyses that rank J or c_obs (e.g. signed-rank tests on J) may carry the same round-off
   ties.
2. Completed loops vs chain J (2026-11-03 entry). "Net completed loops per hour equal the chain J in every block" was
   too strong. They agree to <= 0.002 cycles/h (largest: sss D +0.0019, per0 LD D -0.0018, CS L -0.0013); exact to
   3 decimals only in some blocks.
3. PRESPEC 26 secondary Mann-Whitney. Recomputed on the port's own simulations, per0 DD vs CS DD gives 0.383
   (Python 0.304) and per0 LD vs CS LD 0.558 (0.647). The simulation spread alone moves these by ~0.08. Quote
   "p ~ 0.3-0.4" and "p ~ 0.6". SI and draft text updated.
4. PRESPEC 25. The sss 6-h backward-share null median depends on the few simulated sets with any measurable window
   (port 0.5, Python 0.0). It is not meaningful; do not quote it.
5. Rule of three. The sss light HMM model EPR median is 0.0096 in one implementation and 0.0094 in the other; quote
   0.009-0.010. r3_model.json is now in port_ref/.
6. sss reversal (C2 headline). The observed-chain Wilcoxon on 37 sss light flies with a cycle had p 0.0016 from
   scipy's EXACT signed-rank distribution, which assumes no ties. With round-off ties made real, only 28 of the 37
   |J| values are distinct. The tie-corrected p is 0.0022 (normal approximation 0.0021-0.0022). The reversal stands
   (70% backward); quote "p = 0.002". sss dark: 0.6555 -> 0.637 (MATLAB exact earlier 0.675); quote "p ~ 0.6-0.7,
   no net direction". fig_sss_reversal.py now ranks round(J, 10). Report and PLANS already said "p 0.002".

## 2026-11-04 Documents updated with the post-freeze analyses (no new results)
- Methods V8: four run-in paragraphs in "Direction of circulation" (completed loops and the cumulative walk; direction in
  short windows, PRESPEC 25; persistence of loop direction, PRESPEC 26; sleep amount and the cycle, PRESPEC 22 + post hoc
  hidden level). The statistics paragraph now states rounding to 10 decimals before ranking, with average ranks for ties.
  The software paragraph now gives the tie-aware signed-rank rule (exact only without ties and n <= 50) and betainc for
  binomial tails. New references: Kalpazidou 2006, Jiang, Qian & Qian 2004 (loop/cycle decomposition).
- SI (draft of 4 November): Fig. S12 (five-genotype cumulative walk) and Table S5 (completed loops) in S7; S10 tie handling,
  sss reversal p 0.002 (0.0016 if round-off ties were treated as distinct), simulation-dependent p as ranges; new S12
  (sleep amount and the direction of the cycle) with Table S6 (all 28 correlations, both levels); S11 lists the November
  reproductions.
- Report: tags carry the current numbers and the MATLAB reproduction.

## PRESPEC 27 — which state's exits carry the clock's rhythm in the cycle flux (2026-11-06; PRESPEC 58c6ec0, committed before running; code sqw27.py, this commit; sqw27.log, s27_decomp.json, fig27_clock_decomposition)
GATE passed: the full model reproduces C10 (CS DD A 0.0628 vs 0.063; CS LD 0.0774 vs 0.077).
R_i = share of the rhythm REMOVED when state i's exits are flattened; O_i = rhythm from state i's exits alone, relative
to the full rhythm. Intervals are 95% fly bootstrap (1000).
```
CS DD  A 0.063 [0.034,0.100] | Q: R -1.00 [-3.38,+0.04] O 2.49 [1.56,4.42] | W: R -1.24 [-2.24,-0.53] O 1.36 [0.75,2.52] | S: R -0.32 [-1.82,+0.46] O 1.05 [0.43,2.71]
CS LD  A 0.077 [0.037,0.130] | Q: R +0.54 [-0.87,+0.84] O 1.14 | W: R +0.49 [-0.02,+0.79] O 0.47 | S: R -0.46 [-1.65,+0.03] O 0.87
per0 LD A 0.071 | all R intervals span 0 | per0 DD (control) A 0.006: not interpreted (129/1000 replicates with A < 0.01)
```
- Decision rule: NO state meets it in any genotype -> "the rhythm is shared across states".
- Reading: in CS DD the clock modulates the exits from EVERY state, more strongly than the net flux shows. Each
  state's exits alone would make a rhythm as large as the observed one or larger (O 1.0-2.5). Flattening any one of
  them ENLARGES the rhythm (R < 0; for active wake the interval excludes 0). The single-state rhythms peak at
  different times (fig27 a), so they partly cancel: the cycle-flux rhythm is the small residue of larger, opposing
  modulations.
- Descriptive (old Fig. 3A analogue): every exit probability has a daily rhythm in CS DD (relative amplitude 0.20-0.70;
  largest W->S 0.70 [0.49,0.97], peak ~20 h) and essentially none in per0 DD (<= 0.04). So the clock acts on all six
  transitions, not on one state. Sleep-occupancy rhythm: shared about equally in CS DD (RS 0.28-0.34). In CS LD it is
  carried mainly by sleep exits (RS 0.73 [0.33,0.90]), where light and clock cannot be separated.
- This overturns the old Fig. 3A-C reading ("H1 is the primary source"). With identified states, no single state is the
  source.

## PRESPEC 24 — 23E10>Kir2.1 vs 23E10>Kir2.1-NC (2026-11-06; PRESPEC c5d7349, committed before computing any behaviour; code sqw24.py, this commit; sqw24.log, s24_23E10.json)
Flies: Kir 59 (4 died, 1 excluded with < 2 days; 55 with 8 days); NC 64 (16 died, 13 excluded; 48 with 8 days). The
difference in mortality is noted. Genotype is confounded with monitor (4brc2 vs 4bWC).
- PRIMARY, J dark, one-sided (Kir > NC): Kir +0.005 vs NC -0.010 cycles/h (n 58/49), diff +0.016 [-0.010, +0.042],
  p 0.066, Cliff +0.17 -> NOT CONFIRMED. Without day 0 (sensitivity, not primary): p 0.048.
- Context: this background sleeps ~50 min/h in both phases, and its cycle is essentially absent (J ~0 at night in both
  groups). Sensitivity to a flux change is therefore low.
- Family A (Holm 6): nothing (smallest EPR dark p 0.038, Holm 0.23).
- Sleep: day +2.0 min/h (Holm 0.016); night unchanged. 23E10 silencing did NOT reduce sleep, unlike the dFB and VNC
  split lines of 20y.
- Transitions (Holm 12): wake transitions RISE: W->Q day +0.072 (Holm 2e-6) and night +0.050 (0.024); W->S day +0.043
  (1e-5); Q->W day +0.060 (0.006). S->Q day falls -0.002 (0.035).
- Landscape: printed as depths (E_Q - E_W, E_Q - E_S; the PRESPEC named E_W - E_Q and E_S - E_Q, which are the same
  tests with the sign reversed). Sleep well DEEPER by day, +0.15 nats (Holm 0.043). dFB/VNC split lines made it
  shallower.
- Across backgrounds (descriptive): the sign agrees with the dFB split for J (light -, dark +), c_obs dark, EPR light
  and most transitions (W->Q, W->S, Q->W, S->W up). It disagrees for sleep amount and sleep-well depth. 23E10 flux
  changes are about 1/7 of the dFB split's (dark J +0.016 vs +0.104).
- Reading: the 20y dFB night-flux hint is NOT replicated in this background. Silencing 23E10 makes wake more labile
  (more wake-to-quiet and wake-to-sleep switching) without reducing sleep, and in a near-cycle-free background.

2026-11-06 PRESPEC 24 note: Sheyum confirmed the 23E10 flies are males in LD 12:12 (the PRESPEC assumption).

## 2026-11-06 POST HOC (Sheyum, after PRESPEC 24's result): 23E10 sleep, day by day (sqw24_days.py)
Not pre-specified. Reported for every day, so no window is chosen after looking. Uncorrected Mann-Whitney.
Days 0-3: silenced flies sleep MORE, not less (light +2.6 min/h, p 0.0005; dark +2.1, p 0.038). Per day, the silenced
group sleeps more than the control in every light phase and in dark phases 0-4. Days 4-7: the difference shrinks
(light +0.9, p 0.066; dark +0.3, p 0.57); the control's sleep rises over the recording (dark 47.0 -> 52.6). There is no
sign of a sleep reduction in any day or phase. Answer: no sleep reduction in the first 4 days either.

## PRESPEC 23 — Shaker minisleep (2026-11-06; PRESPEC 8571978, committed before computing any behaviour; code sqw23.py, this commit; s23_shmns.json, fig23_shmns)
64 flies, none died or were excluded; days used: 4 (42 flies), 3 (7), 2 (15).
```
light: n 58 (3 no cycle) | sleep 8.8 min/h | J median -0.042, J<0 in 76% | Wilcoxon p 0.00017, Holm 0.00034 | c_obs median -0.077 | E_S-E_Q +0.59 [+0.22,+1.18]
dark : n 64 (2 no cycle) | sleep 16.4 min/h | J median -0.013, J<0 in 52% | Wilcoxon p 0.24, Holm 0.24 | c_obs -0.003 | E_S-E_Q -0.05 [-0.32,+0.18]
C14 (Holm over 4): sleep vs c_obs light +0.06, dark -0.12; sleep vs J light -0.17 (p 0.21), dark -0.09; all Holm >= 0.83
Onsager L: Sh^mns 0.282 [0.224,0.321] vs CS 0.272 [0.230,0.307], diff +0.010, p 0.79
```
- Decision rule: "Sh^mns REVERSES the cycle by day, like sss" (P1 Holm 0.0003, median J < 0). No net direction at night,
  also like sss.
- C14 holds within Sh^mns: direction does not depend on sleep amount. The day J-sleep slope is negative (-0.17, n.s.),
  the same sign as sss.
- Unlike sss, the Onsager conductance is NOT lowered (equal to CS). The reversal is therefore not tied to low
  conductance.
- Sleep well by day is shallow (E_S - E_Q > 0), as in fumin and sss.
- Reading: two mutants that reduce Shaker function (sss, a Shaker regulator; Sh^mns, the channel itself) both reverse
  the cycle by day. fumin, a short sleeper through dopamine, runs it forward. This is consistent with the daytime
  reversal following the Shaker pathway and not short sleep. Caveat: comparisons with CS, fumin and sss cross
  recording runs and years.

## PRESPEC 28 — R60D05 (EPG) > Kir2.1 vs > Kir2.1-NC (2026-11-06; PRESPEC 25110ce, committed before computing any behaviour; code sqw28.py = sqw24.py with paths, this commit; sqw28.log, s28_epg.json, fig28_epg_J)
Flies: silenced 64 (7 died, 5 excluded), control 64 (11 died, 10 excluded); 8 days for 58 / 53.
- PRIMARY (c_obs, J, EPR x light/dark, Holm 6): NO CHANGE (all Holm 1). J dark +0.021 [-0.010, +0.042], p 0.41;
  J light 0.000. As with 23E10, this background's night-time cycle is near zero in both groups.
- Sleep: day +3.2 min/h (49.6 vs 46.4; Holm 0.004); night unchanged. Silencing did not reduce sleep.
- Transitions by day: quiet wake -> active wake DOWN (-0.036, Holm 0.002), quiet wake -> sleep UP (+0.013, Holm
  0.012). Others Holm >= 0.18.
- Landscape (depths): E_Q - E_W lower by day and night (-0.16, Holm 0.002; -0.21, Holm 0.008). E_Q - E_S deeper by
  day (+0.17, Holm 0.025).
- Reading (rule: "sleep only"): EPG silencing slightly raises daytime sleep by routing quiet wake toward sleep
  rather than active wake. The S/Q/W cycle's direction, flux and dissipation do not change detectably.

## 2026-11-06 POST HOC (Sheyum's question): size of the 20y dFB night-flux effect, and dFB against VNC
Descriptive effect sizes; not a test of any claim.
Dark count J medians: dFB +0.188, control +0.083, VNC +0.031 cycles/h.
- dFB vs control: Cliff +0.34, 72% of dFB flies above the control median (pre-specified MW p 0.055, Holm 0.66).
- VNC vs control: Cliff -0.23 (p 0.17).
- dFB vs VNC (POST HOC, same experiment and background): Cliff +0.45, MW p 0.0036. Light phase: nothing (all |Cliff|
  <= 0.22).
Wording agreed for the paper: dFB silencing is accompanied by a large but statistically unconfirmed increase in
night-time cycle flux, opposite in direction to VNC silencing. 23E10 (PRESPEC 24) did not confirm it, but that cross
also failed to reduce sleep, so it is a weak test of the hypothesis.

## PRESPEC 29 — fly-to-fly heterogeneity of direction (2026-11-07; PRESPEC ee691ad, committed before running; code sqw29.py, this commit; sqw29.log, s29_hetero.json, fig29_retest)
T1 = test-retest Spearman of per-fly J, days {0,2} vs {1,3}. T2 = between-fly SD of whole-record J against 500
cohorts simulated from the genotype-pooled chain.
```
block         | OBS T1 rho (n) p       | T2 SD obs vs null, p | HIDDEN T1 rho (n) p
sss light     | +0.17 (50) p 0.12 Holm 0.48 | 0.082 vs 0.080, p 0.43 Holm 0.61 | +0.38 (54) p 0.0025 Holm 0.0025
Sh^mns light  | +0.11 (58) p 0.20 Holm 0.61 | 0.113 vs 0.097, p 0.29 Holm 0.61 | +0.70 (64) p 0.0001 Holm 0.0002
sss dark      | +0.21 p 0.058 | p 0.32 | +0.50 p 0.0001
Sh^mns dark   | +0.18 p 0.071 | p 0.29 | +0.67 p 0.0001
CS light/dark | +0.05 / +0.16 (n.s.) | p 0.33 / 0.084 | +0.09 / +0.70
CS DD         | +0.43 p 0.017 | 0.108 vs 0.073, p 0.004 | (no fits)
per0 LD L/D   | +0.10 / +0.21 (n.s.) | p 0.028 / 0.048 | +0.26 / +0.61
per0 DD       | +0.52 p 0.004 | 0.156 vs 0.086, p 0.002 | +0.65
fumin L/D     | +0.25 p 0.04 / +0.15 | p 0.45 / 0.012 | +0.51 / +0.57
```
- PRIMARY (observed, Holm 4): sss light and Sh^mns light show NO fly-to-fly differences (all Holm >= 0.48). By rule:
  "the spread of directions is what one shared process gives at this record length". sss is "not resolved" (2-day
  records).
- The apparent split into forward and backward flies in sss and Sh^mns is sampling noise around one weak backward
  bias: a fly's direction on days 0 and 2 does not predict it on days 1 and 3.
- Reference: stable individual differences exist in constant darkness (CS DD rho +0.43, per0 DD +0.52, both with
  excess spread). They are differences in RATE around a forward median (80% of flies forward), not distinct
  directions: a 1- vs 2-component mixture prefers one group (descriptive).
- HIDDEN T1 is high everywhere (+0.38 to +0.70), including blocks with no observed reliability (CS dark, Sh^mns). It
  is NOT interpretable as fly-to-fly differences: each fly's HMM is fitted on its whole record, so both halves'
  posterior paths share the fly's fitted transition matrix, which correlates them by construction (shared
  estimation). The PRESPEC did not anticipate this. A valid hidden-level test would refit the HMM separately on each
  half, or calibrate against cohorts simulated from a common chain and fitted the same way. Not run.
- Descriptive, outside the decision rule (which requires T1 and T2): a mixture fit on Sh^mns light per-fly J prefers
  2 components (BIC -97.7 vs -88.6). With no reliability and no excess spread, this reflects the shape of noisy values
  (tails), not established groups.
- The old per0 "two groups": at the observed level, per0 LD shows no test-retest reliability (rho +0.10 / +0.21), and
  per0 DD's reliable differences are in rate around a forward median. There is no support for direction groups.

## 2026-11-09 Documents: Sh^mns added (no new results)
PLANS: claim C15, act 3 row updated. SI (draft of 9 November): new S13 with Fig. S14 (fig23_shmns) and Fig. S15 (fig29_retest). Report: C15 finding after the sss reversal; act 3 row updated.

## 2026-11-09 Methods V8 updated (no new results)
Added: Shmns genotype and record handling, and the death rule (animals); R23E10 and R60D05 lines with non-conducting Kir2.1 controls (neurogenetics; Jenett et al. 2012); the 23E10 / EPG experiments, including the one-sided primary for R23E10 (silencing section); the clock decomposition, PRESPEC 27 (circadian section); fly-to-fly differences, PRESPEC 29, with the reason the hidden-level version is not reported (direction section).

## 2026-11-09 Methods V8: equations restored
V8 had no equation objects since 2026-11-02: the step that accepted V7's tracked changes (acc3.docx) dropped all OMML (374 in V6 and V7, 0 after). V7 was re-accepted directly on the XML (accept_xml.py: deletions removed, insertions unwrapped, emptied equation zones and paragraphs dropped); text identical to before except that two equation numbers are no longer run together. V8 rebuilt from it: Eqs. 1-18 and the unnumbered display equations are present (86 math zones). LibreOffice cannot render this OMML in its PDF preview (V6 shows the same blanks), so it was checked in the XML; Word renders it natively.

2026-11-09 follow-up: the re-accept had also removed the empty paragraph of each equation table's spacer cell, leaving cells without a paragraph (invalid; Word garbled the text around Eqs. 17-18). Fixed: paragraphs inside table cells are never removed. V8 rebuilt; 0 empty cells, 86 equation zones; the page layout around the bout-fitting equations is normal again.

2026-11-09 follow-up 2: Mendeley citation fields (3 in V7) were being split by V8 paragraph rewrites, so Word showed raw ADDIN CSL_CITATION code. All fields are now flattened to their visible text (markers and instructions removed; text that shares a run is kept), as Sheyum asked; references to be re-linked by him. V8 text identical to before except two equation numbers no longer run together; 86 equation zones; no empty table cells.

## 2026-11-09 Documents: routing deviations dropped, Fig. A3c moved to SI (no new results)
Methods V8: former Eqs. 15-16 (routing deviation, observed minus predicted) and their two paragraphs removed; subheading now "Routing fraction"; equations run 1-16 (likelihood equations now 15-16); range references updated (Eqs. 1-14, 7-14). Fig. A3 main = panels a-b (state energies); panel c (Eq. 14 prediction vs Eqs. 12-13 counts) is now SI Fig. S6 (figS_A3c_routing). SI figures after S5 renumbered +1 (loops S12, walk S13, Sh^mns S15, test-retest S16); references in SI, report, PLANS and DRAFT_act2_loops updated.

## PRESPEC 30 — long-bout sleep after 9-h deprivation (2026-11-10; PRESPEC a439a0c, committed before the data were in this session; code sqw30.py, this commit; s30_longbouts.json, fig30_longbouts)
Data: CS_9hrdeprExp (SHA-256 ee3bd9d4...), 26 flies, 821,901 s. Long bout = bridged sleep bout >= 25 min (>= 30 min
also reported). Delta = recovery day - days 0-2; placebo = day 2 - days 0-1.
- PRIMARY (long-bout sleep, day 4, 24 h): Delta +144 min (p 0.022), but the placebo is +101 min; excess -29 min,
  paired p 0.75. NO REBOUND beyond the day-to-day drift.
- SECONDARY (excess over placebo; Holm over 8): all Holm 0.67-1. Day 5 excess -3 min, day 6 +37 min; >= 30 min -1 min;
  long-bout share -0.036; mean bout duration -0.9 min; ZT0-6 long-bout sleep +28 min (p 0.44); long-bout exit to
  active wake -0.061 (p 0.42); entry from quiet wake -0.042 (p 0.084).
- Descriptive (medians): long-bout sleep rises steadily through the baseline days: 565 -> 633 -> 709 min (days 0-2),
  then 771, 802, 765, 728, 792 (days 4-8); day 3 (deprivation) 388. All-bout sleep 934 -> 1000 (days 0-2), about
  1010-1090 after. Long-bout share 0.64 -> 0.73 over baseline. Mean bout duration 22.7 -> 27.2 min over baseline.
  The drift is itself a long-bout drift. Day 4 lies BELOW the baseline trend extrapolated linearly (about 850 min),
  not above it.
- Reading (fixed rule): "no long-bout rebound detectable beyond the drift". This is WEAK evidence (Chowdhury et al.
  2023: rebound invisible without yoked controls; here a 9-h deprivation and no parallel controls). For the controlled
  experiment: parallel undeprived AND yoked flies, and long-bout sleep and bout duration over recovery days 1-3,
  pre-registered.

## PRESPEC 29 Amendment A — hidden test-retest with SEPARATE fits per half (2026-11-10; amendment a133e8d, committed before running; code sqw29b.py, this commit; s29b_flies.jsonl, s29b_hidden_split.json)
Each fly fitted twice (days {0,2} and {1,3}, the other half masked), 200 FFBS paths per half. 251 flies. Degenerate
fits: per0 DD 4, sss 6, others 0. The run was interrupted by machine replacements and resumed from per-fly saves.
```
block        | hidden T1 (separate fits) rho (n) p      | observed T1 rho, p (for comparison)
sss light    | +0.17 (54) p 0.11, Holm 0.11             | +0.17, p 0.12
Sh^mns light | +0.27 (64) p 0.019, Holm 0.038           | +0.11, p 0.20
sss dark     | +0.11 p 0.23                             | +0.21, p 0.058
Sh^mns dark  | +0.39 p 0.0016                           | +0.18, p 0.071
CS light/dark| -0.32 p 0.94 / +0.39 p 0.027             | +0.05 / +0.16
per0 LD L/D  | +0.06 p 0.39 / +0.36 p 0.034             | +0.10 / +0.21
per0 DD      | +0.25 p 0.13                             | +0.52, p 0.004
fumin L/D    | +0.19 p 0.087 / +0.21 p 0.070            | +0.25 / +0.15
```
- The shared-fit inflation is gone: the earlier hidden values (+0.38 to +0.70) drop to the observed range.
- Sh^mns light: hidden T1 +0.27, Holm 0.038, while the observed T1 and T2 are null. By the amendment's rule this is
  "possible hidden-level consistency" in Sh^mns, NOT subgroups: flies whose hidden flux is more negative on some days
  tend to be so on others. This concerns the SIZE of the daytime reversal per fly. A 1- vs 2-group split was already
  not supported (observed T1/T2 null).
- sss light: no consistency at either level (2-day records, single-day fits).
- Pattern across blocks: hidden-level consistency tends to appear at night (CS, per0 LD, Sh^mns), where flux is
  larger. Descriptive.

## 2026-11-12 POST HOC SUBSET: deprivation re-analysed without flies 1-15 (20x + post hoc P1-P2, and PRESPEC 30)
Why: the experimenter reports that the beam-break recordings of flies 1-15 are likely faulty (technical). The
exclusion was decided AFTER both analyses were known, on technical grounds. Everything below is a post hoc subset
analysis with the pre-specified code unchanged. Subset (subset_CS_9hrdeprExp.zip): 13 flies, LD18-26 and LD28-31;
every file is byte-identical to the same-named file of the full set. Logs: hmm_audit/depr_subset/.
- 20x Stage 0: ZT0-6 sleep rebound +37 min [+3, +59], p 0.027 -> PASS (as in the full set).
- 20x primary (c_obs, count J, count EPR in ZT0-6): no change beyond the placebo (paired p 0.95 / 0.67 / 0.50);
  EPR's rise is matched by the placebo trend (+0.092, time-trend p 0.013).
- Transitions: W->S x1.59 (Holm < 0.001), but the post hoc placebo arm moves it x1.36: not separable (contrast p
  0.43). Q->S contrast +0.26, p 0.009, Holm 0.054: the largest, but short of Holm. All six: "not separable from the
  trend".
- P2 (wake activity, ZT0-6): -0.033 after deprivation against 0.000 on placebo days, paired p 0.043. One uncorrected
  post hoc readout in a post hoc subset: a hint for the controlled experiment, not a result.
- PRESPEC 30 (long bouts): no rebound. Day 4 +35 min against placebo +101 (excess -80, p 0.38). All 8 secondary
  readouts Holm 1. Long-bout drift over baseline days again strong (553 -> 616 -> 745 min).
- Reading: removing the suspect flies does not change any verdict. With 13 flies the power is lower still; the two
  hints (quiet wake -> sleep up, wake activity down in the recovery morning) can be pre-registered for the new
  experiment.

## 2026-12-01 Documents: PRESPEC 29 Amendment A, PRESPEC 30 and the post hoc deprivation subset added (no new results)
Built from Sheyum's re-uploaded Methods V8 and SI (both the 2026-11-09 versions) by docs_in/update_2026_12_01.py;
outputs docs_in/out/. Methods: the "Differences between flies" paragraph now describes the separate-fit hidden
test-retest (replacing "not reported"); new paragraphs "Long sleep bouts" (PRESPEC 30) and "Post hoc subset" in the
deprivation section; reference Chowdhury et al. 2023 added. SI: S13 gains the hidden test-retest paragraph; S8 gains
the long-bout paragraph, new Fig. S14 (fig30_longbouts) and the post hoc subset paragraph; former Figs. S14-S16
renumbered S15-S17; "Sh^mns" written as Shᵐⁿˢ throughout. Report (version 33): Figs. S16-S17, hidden test-retest
line, long bouts and subset in the deprivation note. Numbers as in the ledger entries of 2026-11-10 and 2026-11-12.

## 2026-12-14 New deprivation data received: format and timing check only (no behaviour computed)
CS_2_groups_2_deprivations.zip (SHA-256 497bab474b132393...), four folders, 1-s beam-crossing counts (integers
0-28, no gaps or negatives), one fly per file. Folder "groupK" = deprivation experiment K (Sheyum).
- group1 depr: 30 files (ids 1-32 without 10, 14), 468,670 s (5.424 d) each.
- group1 control: 30 files (ids 2-32 without 24), 217,799 s (2.521 d) each.
- group2 control: 31 files (ids 1-31), 468,662 s (5.424 d) each.
- group2 depr: 29 files (ids 1-31 without 10, 14), 217,656 s (2.519 d) each.
No two folders share an identical stretch of recording (600-s blocks compared for the first three common ids), so no
file is a duplicate. Within each experiment the two groups have different lengths; recordings of equal length pair
the same cohort across experiments (exp 1 deprived = exp 2 control). Fraction of seconds with any count < 1% in
group1 control 9, 16 and group1 depr 9 (flagged for the death rule; not yet judged). Questions to Sheyum before the
PRESPEC: start ZT and coverage of each file, fly identity across experiments, the missing ids.

## 2026-12-14 Correction to the entry above (Sheyum): folder "groupK" = fly COHORT, not experiment
Experiment 1 (9 h, intermittent): group1 depr (30 flies, 5.424 d) vs group2 control (31 flies, 5.424 d).
Experiment 2 (~3.5 h, continuous): group2 depr (29 flies, 2.519 d) vs group1 control (30 flies, 2.521 d).
Lengths now match within each experiment. Cohort 1: deprived in exp 1, control in exp 2; cohort 2 the reverse.

## PRESPEC 31 — controlled deprivation, two experiments (2026-12-14; PRESPEC fa61603 + Amendments A 6963521, B c857579, rationale/weighting 1d4abf7/136d6c0, all committed before computing; code sqw31_timing.py, sqw31.py, fig31.py, this commit; depr31/timing.json, depr31/flies/, depr31/s31_depr.json, figures/fig31_depr)
Data: CS_2_groups_2_deprivations.zip (SHA-256 497bab47...). Contrast throughout: deprived Delta vs control Delta
(each fly against its own E1 baseline), Mann-Whitney, medians, bootstrap 95% interval of the difference.
Stage T: E1 starts at ZT0 (all lights-off at 0 min; two lights-on located 50-57 min early = morning anticipation;
rule -> median offset 0). E2 starts at ZT18:51 (four transitions agree, -50 to -52 min), deprivation ends 71 min
after start = ZT20:02 (deprived 2-4x control activity, then near zero from minute 72).
Records: E1 30 deprived (1 dead: cohort 1 fly 9) vs 31 controls; E2 29 deprived vs 28 controls (matched to E1).
Compliance: E1 deprived slept 76 min in ZT15-24 against 416 at baseline (sleep lost median 335 min, range 103-436);
E1 CONTROLS slept 375 against 396 and dropped to about 22 min in the first hour of deprivation (from about 47): the
running device or handling disturbed the controls too (descriptive). E2: in the recorded 71 min of deprivation,
deprived 0.3 min sleep, controls 46 min.
- GATE E1 (sleep ZT0-6 of day 3): deprived -0.3 min, controls +4.3; diff -4.5 [-26, +27], p 0.40 -> FAIL.
  By the fixed rule E1 is "deprivation not demonstrated" (no rebound despite 335 min scored loss); its cycle readouts
  are not interpreted. Every E1 family null (H, C, P: all Holm 1; secondary all Holm >= 0.38). Dose: sleep lost vs
  Delta sleep ZT0-6 rho +0.03, p 0.89. Per-day sleep of deprived flies on days 3-4 (979, 972 min) equals baseline.
- GATE E2 (sleep ZT20:02-24 of the deprivation night): deprived +16.1 min (p 0.003), controls -17.5 (p 0.004);
  diff +33.5 [+17, +51], Cliff +0.60, p 9.5e-5 -> PASS. Long-bout sleep in that window +60 min [+29, +85]
  (descriptive, p 1.2e-4). The rebound is over by the morning: L1 sleep diff -18.5, Holm 0.49.
- E2 families (L1 = ZT0-6 next morning; RD1 = next day): H all Holm >= 0.49; C (c_obs, J, EPR) Holm 0.68 each;
  P not confirmed (Q->S diff -0.003, Holm 0.56; wake activity 0, Holm 0.87); secondary all Holm 1.
- E2 descriptive, ZT20-24 (dark, ~4 h; not a pre-specified test): J deprived -0.13 vs controls +0.44 cycles/h,
  diff -0.57 [-0.76, -0.13], p 0.0009, Cliff -0.51; P(S->W) deprived -0.012 vs controls +0.013, diff -0.025, p 7e-8,
  Cliff -0.83; c_obs diff -0.15, p 0.053. Absolute medians: deprived J 0.38 -> 0.25, P(S->W) 0.028 -> 0.023,
  mean bout 19 -> 23 min; controls J 0.25 -> 0.76, P(S->W) 0.026 -> 0.042, mean bout 27 -> 21 min. Half or more of
  the contrast is the CONTROLS waking more than at their E1 baseline (later week; cohort 1 was deprived in E1).
  Holm over the 11 descriptive R0 readouts would leave P(S->W) and J below 0.01; still descriptive by the PRESPEC.
- Carry-over (cohort 1 as E2 control vs cohort 2 as E1 control, descriptive): all p >= 0.18 except wake activity
  (0 vs -0.017, p 0.009).
Reading (fixed rule): E2 carries the weight (rebound demonstrated); E1 does not (no rebound). In E2, sleep pressure
strong enough to give a rebound did NOT change the cycle's direction, flux or dissipation the next morning, nor any
transition, long-bout or bout-duration readout. In the first ~4 h of recovery itself (descriptive), deprived flies
woke into active wake less often than controls, and their cycle flux was lower relative to controls; this is the
rebound seen through the cycle (fewer wakings), not a reversal. The pre-registered hints (Q->S up, wake activity down)
are not confirmed in either experiment.

## 2026-12-14 Interpretation of E1 (Sheyum; an assumption, not a result)
Working assumption for PRESPEC 31's E1: flies rested between agitation episodes in a way the 5-min criterion scores
as wake (immobility runs shorter than 5 min, cut by the next episode within 3 min), so the 9-h protocol fragmented
scored sleep without creating the debt that drives a rebound. Not yet checked; a post hoc descriptive check is possible
(immobile seconds and immobility run lengths during the deprivation window against the same window at baseline).

## PRESPEC 32 (POST HOC, descriptive) — the first 4 h of recovery against the same ZT at baseline (2026-12-14; PRESPEC 765215f committed before running; code sqw32.py, fig32.py, this commit; depr31/s32_recovery.json, figures/fig32_recovery)
Windows: E2 ZT20:02-24 (dark) vs E1 days 0-1 same minutes; E1 ZT0-4 of day 3 vs days 0-2. 29 deprived / 28 control
(E2); 29 / 31 (E1). Pooled chains with fly-bootstrap 95% intervals; per-fly Deltas with Mann-Whitney (Holm for
orientation over 16).
E2, deprived flies, recovery against their own baseline:
- Occupancy S 0.59 -> 0.65, W 0.26 -> 0.21, Q 0.15 -> 0.14 (E_S - E_Q -1.36 -> -1.52).
- Transitions (pooled): S->W 0.032 -> 0.020 per min (log2 ratio about -0.65, interval excludes 0); Q->W 0.37 -> 0.28
  (excludes 0); Q->S 0.071 -> 0.099 (excludes 0); W->S, W->Q, S->Q intervals include 0. Escape from S 0.043 -> 0.035.
- Hourly: P(S->W) 0.55% vs 2.44% at baseline in ZT20-21, 1.54 vs 2.62 in ZT21-22, at baseline from ZT22 on;
  sleep 51 vs 44 min in the first hour. Recovery is front-loaded into about 2 h.
- Durations: quiet-wake runs 2.1 -> 2.6 min (per fly, p 0.002); sleep bouts 19 -> 23 min (n.s.); wake bouts unchanged;
  pooled survival curves nearly overlap.
- Cycle (pooled chain): J 0.29 [0.18, 0.41] -> 0.31 [0.19, 0.42] cycles/h; affinity 0.95 [0.63, 1.31] -> 1.05
  [0.64, 1.53] nats/turn; EPR 0.27 -> 0.32 nats/h. UNCHANGED: fewer one-way transitions both ways, same net flux and
  the same odds per turn.
E2, control flies: disturbed in the same hours (sleep 37 vs 48 min in ZT20-21; P(S->W) 3.3% vs 1.3%), back to
baseline by ZT22-23. Pooled J 0.19 -> 0.53, A 0.71 -> 1.77, EPR 0.14 -> 0.94; sleep bouts 27 -> 21 min. Cause unknown
(device running until ZT20:02 nearby, handling at recording start, age, or carry-over from E1). The deprived-vs-control
differences of PRESPEC 31's R0 (J p 0.0009, S->W p 7e-8) are therefore partly control arousal; per-fly Holm
(orientation): S->W 1e-6, occupancy W 1e-4, S 0.001, J 0.011, sleep-bout duration 0.064, the rest >= 0.57.
E1 (ZT0-4, light, no debt): nothing moves in either group (J, A, EPR near 0 throughout; all per-fly Holm 1).
Reading (descriptive, post hoc): during the rebound, deprived flies consolidate sleep by suppressing waking into
active wake and by steering quiet wake toward sleep; traffic around the cycle falls, but its net flux and affinity per
turn stay at baseline. Needs a pre-specified repeat with controls kept away from the device.

## PRESPEC 33 (POST HOC, descriptive) — recovery in branching ratios, PRE and POST references (2026-12-14; PRESPEC 1f80fb6, addendum committed before its run; code sqw33.py, sqw33_hourly.py, fig33.py, this commit; depr31/s33_branching.json, s33_hourly_AJ.json, figures/fig33_branching)
beta_Q = Q->S/(Q->S+Q->W), beta_W = W->S/(W->S+W->Q), beta_S = S->W/(S->W+S->Q); A = logit beta_Q + logit beta_S
- logit beta_W (exact; dwell times cancel). PRE = E1 baseline, POST = later nights of the same E2 recording, same ZT.
E2 deprived, ZT20:02-24 pooled (PRE / REC / POST):
- beta_S 0.735 / 0.580 / 0.680: REC lower than both (REC-PRE [-0.25, -0.06]; REC-POST [-0.18, -0.006]). Controls
  the other way (0.659 / 0.774 / 0.685). Per-fly deprived vs control change: p 0.0024 (vs PRE), 0.028 (vs POST).
- beta_Q 0.159 / 0.260 / 0.236: REC above PRE but NOT above POST ([-0.03, +0.08]); controls likewise
  (0.174 / 0.227 / 0.207). CORRECTION to PRESPEC 32's reading: the rise of Q->S is a difference between recording
  weeks or sessions, not a recovery effect.
- beta_W 0.169 / 0.145 / 0.200: REC below POST ([-0.115, -0.000]).
- A 0.95 / 1.05 / 0.96 and J 0.29 / 0.31 / 0.30 over the 4 h: unchanged against both references.
Hourly (addendum; 1000 fly bootstraps): deprived ZT20-21 J -0.02 [-0.16, 0.13] vs +0.32 PRE / +0.38 POST (REC-POST
[-0.64, -0.15], REC-PRE [-0.57, -0.12]); A -0.12 [-1.35, 1.04] (REC-POST [-3.16, -0.30]). In that hour beta_S 0.42
(PRE 0.71, POST 0.64) and beta_W 0.41 (0.25, 0.18): flies fall asleep straight from active wake and wake into quiet
wake, i.e. both legs take the backward route, and the cycle stalls. ZT22-23: J +0.62 [0.37, 0.90], above both
(REC-POST [0.15, 0.65]); A 1.71. ZT21-22 and ZT23-24 at baseline. The 4-h conservation of J and A is an average of a
1-h stall and a later overshoot. Controls: J and A raised in ZT20-21 (0.66, 2.2) then near baseline.
E1 (ZT0-4, no debt): no recovery-specific change in any beta, A or J.
Reading (post hoc, descriptive; hypotheses for a pre-registered repeat): under high sleep pressure the cycle loses its
direction for about an hour (entry from active wake, exit to quiet wake), then over-runs forward and returns.

## PRESPEC 34 (POST HOC, descriptive) — branches of A and state depths in 2-h bins, E2 deprived (2026-12-15; PRESPEC 398afd2 committed before running; code sqw34.py, fig34.py, this commit; depr31/s34_bins.json, figures/fig34_branches)
29 deprived flies; bins ZT20:02-22, ZT22-24 (dark), ZT0-2 (light, after lights-on). Values: before / recovery / later.
- ZT20-22: logit beta_S +0.89 / -0.28 / +0.53 (REC-POST -0.81 [-1.34, -0.30]); logit beta_Q -0.96 / -0.40 / -0.69
  (REC-POST +0.29 [-0.25, 0.82]; REC-PRE +0.56 [0.07, 1.0]); -logit beta_W flat. A 1.10 / 0.36 / 1.07 (REC-POST
  [-1.75, 0.31]); J 0.34 / 0.08 / 0.29. E_W - E_Q -0.56 / -0.21 / -0.48 (active wake shallower; excludes 0 against
  both); E_S - E_Q -1.99 / -2.23 / -2.08 (n.s.).
- ZT22-24: -logit beta_W 1.87 / 2.21 / 1.49 (REC-POST +0.72 [0.19, 1.36]); logit beta_S partly recovered; A 0.82 /
  1.59 / 0.83 (REC-POST [-0.01, 1.61]); J 0.23 / 0.51 / 0.27. Depths within the reference range (post differs from pre).
- ZT0-2 (light): nothing outside the intervals (A 0.21 / -0.41 / 0.09; J 0.06 / -0.12 / 0.02).
Reading: different branches move in successive bins (first the sleep-exit branch, then the active-wake-exit
branch); A falls, then rises, and the 4-h average returns to baseline. Compensation is across time, not within a bin.

## 2026-12-15 Documents: controlled deprivation and the anatomy of recovery added (no new results)
SI (docs_in/update_2026_12_15.py -> docs_in/out/SupplementaryInformation_2026-12-15.docx): new S14 "Controlled sleep
deprivation and the anatomy of recovery" (design, E1, E2, anatomy over 4 h, hourly and 2-h, physical and
neurobiological interpretation, limits) with Figs. S18 (fig31), S19 (fig33), S20 (fig34); S8 retitled "without
parallel controls" and points to S14. Report v34: deprivation note shortened; two new findings (fig31; fig34 + fig33);
story Support row, Limits and the C11 row updated. Numbers as in the PRESPEC 31-34 entries.
References cited in S14 that are not yet in the Methods list: Borbely 1982, Daan et al. 1984, Huber et al. 2004,
Liu et al. 2016, Donlea et al. 2014 and 2018 (cited from memory; to verify).

## 2026-12-15 Methods: controlled deprivation and recovery analysis added (no new results)
docs_in/update_methods_2026_12_15.py -> docs_in/out/MaterialsMethods_V8_2026-12-15.docx. Four paragraphs in the
deprivation section: design, timing and records, contrasts (PRESPEC 31 + Amendments A, B), recovery analysis
(post hoc; branching ratios, the affinity identity, depths, PRE/POST references, windows). References added: Borbely
1982, Daan et al. 1984, Donlea et al. 2014, 2018, Huber et al. 2004, Liu et al. 2016 (from memory; to verify).
Wiggin et al. 2020 removed: its clause in the HMM motivation ("processes visible only in transition probabilities")
and its reference (Sheyum's critique, 2026-12-14). 84 equation zones, no empty table cells.

## PRESPEC 34 addendum (POST HOC, descriptive) — entropy production across window lengths (2026-12-15; addendum committed before running; code sqw34_epr.py, this commit; depr31/s34_epr.json)
E2 deprived, 29 flies; EPR of the pooled chain (nats/h), PRE / REC / POST; EPR = J*A holds exactly in every window.
- 4 h (ZT20-24): 0.27 / 0.32 / 0.29 (REC-POST [-0.24, 0.38]): unchanged.
- 2 h: ZT20-22 0.38 / 0.03 / 0.32 (REC-POST [-0.68, 0.09]); ZT22-24 0.19 / 0.81 / 0.22 (REC-POST [-0.01, 1.35]);
  ZT0-2 0.01 / 0.05 / 0.00.
- 1 h: ZT20-21 0.34 / 0.002 / 0.60 (REC-POST [-1.30, -0.07]); ZT21-22 0.42 / 0.17 / 0.14; ZT22-23 0.07 / 1.06 /
  0.17 (REC-PRE [0.13, 2.19], REC-POST [0.18, 1.98]); ZT23-24 0.36 / 0.54 / 0.27.
- Time average of the hourly EPR over ZT20-24: 0.30 / 0.44 / 0.29 (REC-POST [-0.18, 0.60]), against 0.32 for the
  4-h pooled chain: pooling the hours hides part of the dissipation (joint convexity of (a-b)ln(a/b), the log-sum
  inequality), as coarse-graining states does.
Reading: dissipation swings more than J or A (it is their product): near zero for the first hour, about 6x the
reference in ZT22-23. Whether recovery costs more dissipation in total is not resolved (+50% time-averaged, interval
includes 0).

## PRESPEC 34 addendum B (POST HOC, descriptive) — J, A, EPR at three window lengths, one baseline (2026-12-15; addendum committed before running; code sqw34_scales.py, fig35.py, this commit; depr31/s34_scales.json, figures/fig35_scales)
E2 deprived, 29 flies; baseline = PRE + POST counts pooled. Recovery vs baseline (interval of the difference):
- 4 h: J 0.29 -> 0.31 [-0.11, 0.14]; A 0.95 -> 1.05 [-0.34, 0.63]; EPR 0.28 -> 0.32 [-0.19, 0.36].
- 2 h: ZT20-22 J 0.32 -> 0.08 [-0.46, -0.04], A 1.09 -> 0.36 [-1.68, 0.14], EPR 0.35 -> 0.03 [-0.63, -0.01];
  ZT22-24 J 0.24 -> 0.51 [0.03, 0.47], A 0.81 -> 1.59 [0.01, 1.58], EPR 0.20 -> 0.81 [0.05, 1.34].
- 1 h: ZT20-21 J 0.36 -> -0.02 [-0.59, -0.17], A 1.28 -> -0.12 [-2.75, -0.09], EPR 0.46 -> 0.00 [-0.89, -0.07];
  ZT21-22 n.s.; ZT22-23 J 0.18 -> 0.62 [0.14, 0.71], A 0.63 -> 1.71 [0.23, 2.0], EPR 0.11 -> 1.06 [0.20, 2.19];
  ZT23-24 n.s.
- Time-averaged EPR over ZT20-24: baseline 0.28 / 0.27 / 0.28 (4-h / 2-h / 1-h windows), recovery 0.32 / 0.42 / 0.44;
  recovery - baseline at 1 h [-0.09, 0.58].
Documents: SI S14 paragraph "Dissipation at three window lengths" + Fig. S21 (fig35), physics paragraph amended;
Methods recovery paragraph +2 sentences (docs_in/update_2026_12_15b.py -> *_2026-12-15b.docx); report v35 (fig35 plate).
