# PRESPEC 31 — controlled sleep deprivation: two experiments, two cohorts, undisturbed controls in parallel

Date 2026-12-14. This is the exception the analysis freeze allowed (PLANS: "unless ... the controlled deprivation
experiment is run"). Written and committed BEFORE any sleep, activity, symbol or cycle quantity has been computed from
these recordings. Seen so far: file names, lengths and ids, value format, and that no two folders share a stretch of
recording (ledger 2026-12-14). Analyses of the earlier, uncontrolled experiment (20x, PRESPEC 30, the post hoc subset)
are known and motivate the readouts below.

## Design (Sheyum, 2026-12-14)
CS males, LD 12:12, 1-s beam-crossing counts. Two cohorts, recorded in parallel, swapped between experiments.
A file number is the same fly in both experiments.

| | deprived | undisturbed control | recording |
|---|---|---|---|
| E1, 9 h intermittent (about 30 s of agitation at a random time in every 3-min window) | cohort 1: "group1 depr", 30 flies (ids 1-32 without 10, 14) | cohort 2: "group2 control", 31 flies (ids 1-31) | starts ZT0; 468,670 s (5.42 d) |
| E2, about 3.5 h continuous agitation | cohort 2: "group2 depr", 29 flies (ids 1-31 without 10, 14) | cohort 1: "group1 control", 30 flies (ids 2-32 without 24) | starts about ZT18, about 1 h before deprivation ends (about ZT19); 217,656-217,799 s (2.52 d) |

E1: days 0-2 baseline; deprivation ZT15-24 of day 2 (the third night); recovery from ZT0 of day 3 (days 3, 4 and
about 10 h of day 5). E2 has no in-run baseline: each fly's baseline is its own E1 days 0-2 (cohort 2's E1 days are
undisturbed; cohort 1's E1 days 0-2 precede its E1 deprivation). The gap between E1 and E2 is not yet known and is
recorded when Sheyum gives it. There are no yoked controls: mechanical side effects of agitation are not controlled.

Matched flies for E2 (present in both experiments): cohort 2, 29 (ids 1-31 without 10, 14); cohort 1, 28
(ids 2-32 without 10, 14, 24).

## Stage T — timing (computed first, from activity of CONTROL flies only, before anything else)
- E1 lights: group-mean activity (fraction of seconds with a count, 1-min bins) of E1 controls; lights-on and
  lights-off located as the largest rise within +-90 min of each expected ZT0 and ZT12. PASS if all lie within
  10 min of the expected time. If not, the E1 offset is set to the median located offset and reported.
- E2 offset: the same procedure on E2 controls around the expected first lights-on (recording start + 6 h) and the
  following transitions; the E2 start ZT is set from the median located offset (expected about ZT18).
- E2 end of deprivation: the last minute, within the first 3 h of E2, in which the deprived group's mean activity
  exceeds three times the control group's mean in the same minute. Recovery windows of E2 start at the next whole
  minute (expected about ZT19). Reported with the control-only lights estimate; neither looks at sleep.
- E2 records are placed on the ZT clock by prepending missing time before their start, so day indices are ZT-aligned.

## Records
- Death rule (as Methods): a fly is dead from the start of its first 12 h without any count; its record is cut 24 h
  before that point. A fly lacking a readout's window is left out of that readout only; numbers are reported.
- Sleep: bridged 5-min criterion at 1 s (sqw_ref.sleep_bouts). Symbols S/Q/W per minute as 20x
  (planB_20x.symbols_baseline_ref): each fly's light and dark wake references come from ITS E1 days 0-2 and are applied
  to all of its E1 and E2 minutes. E2 flies without an E1 record are left out of E2 (cohort 1 ids 10, 14).
- Deprivation windows (E1 day 2 ZT15-24; E2 from recording start to the end of deprivation) are excluded from every
  readout except the compliance and dose measures.

## Contrasts
For a readout X in a window: per fly, Delta = X(recovery window) - mean of X(same ZT window, E1 days 0-2).
Primary test = deprived against control Delta, two-sided Mann-Whitney (values rounded to 10 decimals; Cliff's delta;
95% bootstrap interval of the difference in medians, 2000 resamples within groups, seed 2026). This
difference-in-differences removes the day-to-day drift common to both groups. Each group's Delta against 0 (Wilcoxon)
is reported descriptively; the control group's Delta is the measured drift that 20x had to estimate by placebo.

## E1 (the primary experiment)
Stage 0 gate (did deprivation work?): sleep in ZT0-6 of day 3, deprived Delta > control Delta, p < 0.05.
Reported in any case; if it fails, the readouts below are reported as "no rebound to explain", not interpreted.
Compliance (descriptive): sleep during E1 day 2 ZT15-24 in each group; sleep lost per deprived fly = mean sleep in
ZT15-24 of days 0-1 minus sleep in day 2 ZT15-24.

Family E1-H (homeostasis; Holm over 3):
- H1 long-bout sleep (bouts >= 25 min, PRESPEC 30 definitions) over the whole of day 3 (ZT0-24);
- H2 mean duration of sleep bouts starting on day 3;
- H3 sleep in ZT0-6 of day 3 against controls, the gate itself, counted in this family.

Family E1-C (the cycle, ZT0-6 of day 3; Holm over 3): c_obs, count J, count EPR (rule of three), as 20x.

Family E1-P (the two hints from the post hoc subset, pre-registered here with their direction; Holm over 2):
- P1 the probability of quiet wake -> sleep: per fly, the transition probability Q->S in the window (count of Q->S
  over minutes in Q with a successor), Delta as above; predicted HIGHER after deprivation;
- P2 the median active fraction of wake minutes; predicted LOWER after deprivation.
A hint is confirmed only if the Holm p < 0.05 AND the sign is the predicted one.

Secondary, E1 (Holm over 10, all as deprived-against-control Delta):
long-bout sleep on day 4; the >= 30-min criterion on day 3; the long-bout share of sleep on day 3; long-bout exit to
active wake and entry from quiet wake on day 3; the other five transition probabilities (W->S, W->Q, Q->W, S->Q, S->W)
in ZT0-6 of day 3.

Descriptive, E1: per day and group, median sleep, long-bout sleep, bout number and duration (days 0-4), and ZT0-6
cycle readouts per day. Dose-response in deprived flies: Spearman of sleep lost against Delta sleep ZT0-6, Delta
long-bout sleep day 3, Delta J and Delta c_obs (reported, not corrected).

## E2 (the second protocol; secondary experiment)
Windows fixed now: N = end of deprivation to ZT24 of that night (about 5 h, dark); L = ZT0-6 of the first light phase
after deprivation; D1 = the first whole ZT0-24 day after deprivation (long-bout readouts).
Baselines: the same ZT windows of each fly's E1 days 0-2.
Stage 0 (E2): sleep in N, deprived Delta > control Delta, p < 0.05.
Family E2 (Holm over 6): sleep in L; long-bout sleep over D1; c_obs, J and EPR in L; Q->S in L (predicted higher).
Descriptive: the same readouts in N (flux and EPR in a 5-h window are noisy; PRESPEC 25 found 4-6-h windows carry
little direction per fly); compliance: sleep in the recorded part of the deprivation (about 1 h).
Carry-over check (descriptive): cohort 1 was deprived in E1 and is the control in E2. Its E2 Delta (against its own
pre-deprivation E1 days 0-2) is set beside cohort 2's E1 control Delta, to see whether an earlier deprivation leaves
the E2 controls shifted.

## Across experiments (descriptive only)
Rebound size per hour of deprivation and its time course, intermittent 9 h (E1) against continuous 3.5 h (E2). The two
protocols differ in duration, timing, recovery phase, order and cohort, so no test is made.

## Reading (fixed now)
- E1 gate pass, E1-C null: "sleep pressure strong enough to produce a rebound leaves the cycle's direction, flux and
  dissipation unchanged" - the homeostat sets sleep amount, not the drive of the cycle; this extends act 3 (sleep
  amount sets the rate, never the direction) from a correlation across flies to an intervention within flies.
- E1-C positive: sleep pressure changes the cycle; say which readout and sign. Wording: "deprivation changes X", never
  "the homeostat acts on X".
- E1-H: whether recovery sleep is carried by long bouts (Chowdhury et al. 2023) once the drift is controlled.
- P1/P2: confirmed or not; nothing else from the subset is carried forward.
- Gate fail: "no rebound detectable against parallel controls with this protocol".
- No other window, day, threshold or readout is added after looking (rule 4). Anything else is labelled post hoc.

## Output
`sqw31.py` (per-fly results saved one file at a time under hmm_audit/depr31/, resumable; derived values only, no raw
data) -> `s31_depr.json`, `fig31_*`. Ledger entry with commit hashes. Raw data stays in the scratchpad.

## Amendment A (2026-12-14, before any computation; Sheyum): the two experiments are treated alike
"Primary" and "secondary" experiment are withdrawn: no experiment has priority. The sections "E1 (the primary
experiment)" and "E2 (the second protocol; secondary experiment)" above are REPLACED by the following, which applies
identically to E1 and E2. Everything else (design, Stage T, records, contrasts, reading) stands.

Recovery time is counted from the end of deprivation, on the ZT clock:
- R0 = the first hours after deprivation, up to the next lights-off-to-on boundary or 6 h: E1 ZT0-6 of day 3 (light);
  E2 end of deprivation to ZT24 (about 5 h, dark). The two differ in light phase; this is the protocol, not a choice.
- L1 = ZT0-6 of the first light phase after deprivation (E1: day 3, the same as R0; E2: the morning after).
- RD1, RD2 = the first and second whole ZT0-24 days after deprivation (E1: days 3, 4; E2: the two whole days
  recorded after the deprivation night; both experiments have two).
Baseline for every fly in both experiments: the same ZT window on ITS E1 days 0-2 (E1 controls: undisturbed days;
cohort 1: days before its E1 deprivation). Contrast: deprived against control Delta, Mann-Whitney, as above.

Per experiment, the same families, each Holm-corrected within that experiment:
- Gate: sleep in R0 (deprived Delta > control Delta, p < 0.05). Reported in any case.
- Family H (Holm over 3): long-bout sleep (>= 25 min) over RD1; mean duration of sleep bouts starting in RD1;
  sleep in L1.
- Family C (Holm over 3): c_obs, count J, count EPR in L1.
- Family P (Holm over 2; predicted direction must hold): Q->S probability in L1 higher; median active fraction of wake
  minutes in L1 lower.
- Secondary (Holm over 10): long-bout sleep over RD2; the >= 30-min criterion over RD1; long-bout share of sleep in
  RD1; long-bout exit to active wake and entry from quiet wake in RD1; the other five transition probabilities in L1.
- Descriptive: c_obs, J, EPR and the six transitions in R0 (for E1 this is L1; for E2 a 5-h dark window, noisy per
  PRESPEC 25); per-day medians of sleep, long-bout sleep, bout number and duration; compliance (sleep during the
  recorded part of deprivation: all 9 h in E1, about the last 1 h in E2).
- Dose-response: E1 only, because only E1 records the whole deprivation (sleep lost per deprived fly against Delta
  sleep in R0, Delta long-bout sleep in RD1, Delta J and Delta c_obs in L1; Spearman, uncorrected).
- Carry-over check (E2, descriptive): as above.
Reporting: the two experiments side by side in every table and figure, E1 and E2 in recording order. Across-protocol
comparison stays descriptive.
Rationale (Sheyum): each experiment has one strength and one weakness. E1 has its own in-run baseline, but its
deprivation is leaky (flies can rest between agitation episodes). E2 has a shorter but tighter deprivation, but no
in-run baseline (it borrows each fly's E1 baseline). Neither dominates, so they are weighed equally.
Weighting rule (Sheyum, fixed before any computation): E2 is the likelier to have inflicted real sleep loss, since it
leaves no rest before deprivation ends. Which experiment carries more weight in the reading is decided by the measured
extra recovery sleep (the gate: deprived minus control Delta sleep in R0, with its interval), not by any cycle
result. An experiment without a rebound is read as "deprivation not demonstrated" and its cycle readouts are not
interpreted.

## Amendment B (2026-12-14, before any computation): baselines around E1's deprivation night
Found while writing the code: E1's deprivation (day 2 ZT15-24) lies INSIDE the baseline days 0-2. It is cohort 1's
own deprivation night, and cohort 1's E1 days are also its E2 baseline. Fixed, identically for every fly in both
cohorts and both experiments:
- Windows that overlap ZT15-24 (whole days RD1, RD2; E2's R0 night window) take baseline days 0-1. Windows inside
  ZT0-15 (R0 of E1, L1) take days 0-2, which are clean.
- Wake references r_f (light, dark) come from E1 seconds [0, day 2 ZT15), i.e. days 0-1 and day 2 up to ZT15, so the
  deprivation night never sets the Q/W boundary.
- Ratio readouts (c_obs, J, EPR, transition probabilities, wake activity, mean bout duration, long-bout share, exit
  and entry fractions) are computed on the pooled minutes or bouts of the baseline days, as in 20x. Amount readouts
  (sleep, long-bout sleep) are the mean per baseline day, as in PRESPEC 30.
- Wake activity = median active fraction (seconds with a count / 60) over Q and W minutes of the window.
- Transition probability i->j = pairs i->j arriving in the window / all pairs leaving i (self included) arriving in
  the window.
