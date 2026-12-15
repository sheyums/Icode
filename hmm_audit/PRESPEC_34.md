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

## Addendum (2026-12-15, Sheyum's question after seeing J and A in 1-h and 2-h windows): entropy production
For the E2 deprived flies, PRE / REC / POST, in the 4-h window, the three 2-h bins and the four hours of ZT20-24:
the chain's stationary EPR (Schnakenberg sum over the three edges, nats/h), with the check EPR = J*A (exact for a
single-cycle network), and the time average of the hourly EPR over ZT20-24 against the EPR of the 4-h pooled chain
(the two differ when J and A move together in time). Fly bootstrap, 1000 resamples, seed 2029. Descriptive.
Code sqw34_epr.py.

## Addendum B (2026-12-15, Sheyum's request): one baseline, three window lengths
Baseline = each deprived fly's PRE and POST minute-transition counts summed (same clock minutes before deprivation and
on later nights). For ZT20:02-24 at three window lengths (one 4-h window; 2-h bins ZT20-22, 22-24; 1-h bins), pooled
over flies: J, A and EPR for baseline and recovery, fly-bootstrap 95% intervals (1000, seed 2030), and the time
average of EPR over the 2-h and 1-h windows against the 4-h value. Descriptive. Code sqw34_scales.py, fig35_scales.
