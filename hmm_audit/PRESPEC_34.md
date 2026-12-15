# PRESPEC 34 — how the branches of the affinity and the state depths move during 6 h of recovery (POST HOC)

Date 2026-12-15. POST HOC: requested by Sheyum after PRESPEC 33 (which showed a 1-h stall and a later overshoot of
J and A, and a 4-h average of A unchanged). Descriptive only. E2 deprived flies only (controls not shown, as asked).
Records, symbols, fly set and the branching definitions as PRESPEC 33.

Bins (2 h each, none crossing a light change): B1 = ZT20:02-22, B2 = ZT22-24 (dark), B3 = ZT0-2 (light, the morning
after). REC = the recovery night (E2 day 0 for B1-B2, E2 day 1 for B3). PRE = E1 days 0-1, same minutes.
POST = later nights of E2 (days 1-2) for B1-B2; E2 day 2 for B3 (day 1 ZT0-2 is itself inside the 6 h).

Per bin and condition, pooled over flies, fly-bootstrap 95% intervals (2000, seed 2028):
- the three branches of A: logit beta_Q, logit beta_S, -logit beta_W, and their sum A;
- REC-PRE and REC-POST differences of each branch and of A;
- state depths relative to quiet wake, E_S - E_Q = -ln(n_S/n_Q), E_W - E_Q = -ln(n_W/n_Q), n = minutes in the
  state with a successor (occupancy; note that a deeper sleep well partly restates more sleep);
- J (chain flux) for reference.
Output: sqw34.py -> depr31/s34_bins.json; figures/fig34_branches. Ledger entry.
