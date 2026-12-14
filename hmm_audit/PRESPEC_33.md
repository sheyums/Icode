# PRESPEC 33 — recovery in branching ratios, against the same flies before AND after (POST HOC)

Date 2026-12-14. POST HOC: requested by Sheyum after PRESPEC 32's results and after his point that per-state transition
probabilities partly restate dwell times (P(Wake)/P(Doze) identity: escape from a state is ~1/mean dwell, so a raw
transition probability moves with bout length by construction). Descriptive; p values for orientation only.
Records, symbols, fly sets and the E2 / E1 4-h windows exactly as PRESPEC 32.

## Quantities (from minute transition counts C, self transitions included)
- Branching ratios (the share of a state's exits that go one way; independent of how long the state lasts):
  beta_Q = Q->S / (Q->S + Q->W), beta_W = W->S / (W->S + W->Q), beta_S = S->W / (S->W + S->Q).
- Mean dwell per state (min) = 1 / (1 - P_ii): the part that tracks bout length.
- Cycle affinity in branching form: A = logit(beta_Q) + logit(beta_S) - logit(beta_W). Exact identity: escape
  rates cancel, so A depends on branching alone.
- Chain cycle flux J (cycles/h), as PRESPEC 32.

## References (three conditions per fly, same ZT minutes)
- PRE: E1 baseline (E2 window: E1 days 0-1; E1 window ZT0-4: E1 days 0-2), as PRESPEC 32.
- REC: the recovery window (E2 day 0 ZT20:02-24; E1 day 3 ZT0-4).
- POST: the same minutes on the later whole days of the same recording (E2 days 1-2; E1 days 4-5).
For both groups (deprived, control) in both experiments.

## Summaries
- Pooled over flies per group and condition, fly-bootstrap 95% intervals (2000, seed 2026), for beta_Q, beta_W,
  beta_S, A, J and the three dwells; differences REC-PRE and REC-POST with bootstrap intervals.
- Per fly: beta's and dwells; Wilcoxon REC vs PRE and REC vs POST within each group; Mann-Whitney of deprived vs
  control change (REC-PRE and REC-POST). Holm over the per-fly branching comparisons for orientation.
- Hourly (E2, ZT20 to ZT12 next day): pooled beta_S and beta_Q per hour in REC, PRE (E1 days 0-1) and POST (night hours:
  E2 days 1-2; day hours: E2 day 2).

## Output
sqw33.py -> depr31/s33_branching.json; fig33_branching (new figure; fig32 kept as the record). Ledger entry.

## Addendum (2026-12-14, after seeing the hourly branching ratios): hourly A and J with intervals
The hourly ratios suggested that in deprived flies the first hour of recovery has A near 0 and later hours exceed
baseline, so the 4-h conservation of A could be an average of a stall and an overshoot. Added, descriptive only:
pooled A and J per hour (E2, ZT20-24; deprived and control; PRE / REC / POST as above) with fly-bootstrap 95%
intervals (1000, seed 2027), and the difference REC - POST per hour. Code sqw33_hourly.py.
