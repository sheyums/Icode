# PRESPEC 32 — anatomy of recovery: the first 4 h after deprivation against the same ZT at baseline (POST HOC)

Date 2026-12-14. POST HOC: asked by Sheyum after PRESPEC 31's results were known, including its descriptive R0
readouts for E2 (J, EPR, c_obs, the six transition probabilities, long-bout sleep, sleep). Everything here is
descriptive; p values are reported for orientation only and labelled post hoc. Data, records, symbols, baselines,
death rule and fly sets exactly as PRESPEC 31 (+ Amendments A, B); code reuses sqw31.Rec.

## Windows (fixed now)
- E2: R4 = ZT20:02-24 of the deprivation night (3.97 h, dark), the whole of recovery before lights-on. A 6-h window
  would cross lights-on and mix phases, so 4 h is used. Baseline: the same minutes on each fly's E1 days 0-1.
- E1: R4 = ZT0-4 of day 3 (the first 4 h after its deprivation; light). Baseline: ZT0-4 of E1 days 0-2.
- Time course (descriptive): hourly from the end of deprivation to ZT12 of the next light phase (E2: ZT20-36; E1:
  ZT0-12), and the same ZT hours at baseline.

## Readouts, per group (deprived, control) x condition (baseline, recovery)
1. Occupancy of S, Q, W (fraction of valid minutes) and state energies E_S - E_Q = -ln(pi_S/pi_Q),
   E_W - E_Q = -ln(pi_W/pi_Q) (observed occupancies).
2. The full 3x3 minute transition matrix (self transitions included), pooled over the flies of a group: counts summed,
   rows normalised. From it: chain cycle flux J_chain and Schnakenberg EPR_chain at the chain's stationary state
   (per hour), the cycle affinity A = ln[P(W->Q) P(Q->S) P(S->W) / (P(W->S) P(S->Q) P(Q->W))], and the escape rate
   from each state. 95% intervals by bootstrap over flies (2000, seed 2026).
3. Per fly: count J, count EPR (rule of three), c_obs, as PRESPEC 31.
4. Bouts starting in the window (each bout kept at its full length): sleep bouts (bridged 5-min criterion), wake bouts
   (gap between consecutive sleep bouts), and Q and W runs (consecutive minutes of one symbol inside wake). Pooled
   empirical survival curves per group and condition; per fly, mean durations.
5. Hourly time course: sleep, P(S->W) and P(W->S) per hour (pooled per group), recovery against baseline.

## Comparisons (descriptive)
For each readout: recovery against baseline within each group, and the deprived change against the control change
(per-fly readouts: Mann-Whitney on per-fly Delta; pooled readouts: bootstrap interval of the difference in changes).
Holm over all per-fly Delta comparisons of section 3 and 4 together, for orientation only.

## Reading
Descriptive only. A statement of the form "during recovery X changes while Y does not" needs a pre-specified repeat.
No other window or readout is added after looking; anything further is labelled as such.

## Output
sqw32.py -> depr31/s32_recovery.json, figures/fig32_recovery. Ledger entry.
