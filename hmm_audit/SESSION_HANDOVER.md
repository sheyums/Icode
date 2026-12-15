# SESSION HANDOVER — cClaude, written 2026-12-15 before a planned compaction

Read this file first. It replaces SESSION_SUMMARY.md (kept for history). Everything durable lives in this repo:
branch `claude/trusting-allen-7nxrsf`, folder `hmm_audit/`. The scratchpad is NOT durable (it was wiped once, found
2026-12-01); work in the repo and commit often. The ledger (`RESULTS_LEDGER.md`, append-only) holds every number with
its commit; `PLANS.md` holds claims C1-C15, "The story" and policies; `PRESPEC_*.md` hold the pre-registrations.

## 1. Who and how
- User: Sheyum, physicist and biologist. One merged PNAS paper: broken detailed balance in the Drosophila sleep-wake
  cycle (states S sleep, Q quiet wake, W active wake). Wants science-based answers with references, figures,
  physics and neurobiology language; dislikes "statistical circles" and tautological arguments.
- Rules (CLAUDE.md + standing instructions):
  - Write a PRESPEC and COMMIT it before running anything; amendments/addenda also committed before running.
  - Ledger append-only, every result incl. nulls, with date and commit.
  - Report the narrowest block and sample-size-matched nulls; never re-bin/widen after looking; label post hoc.
  - Holm for pre-specified families; BH only if pre-specified for large exploratory families.
  - Round to 10 decimals before ranking; exact signed-rank only without ties. Rule of three for one-way edges.
  - Genotype order: CS, CS DD, per0 LD, per0 DD, fumin, sss, Sh^mns.
  - Never push raw data (derived per-fly values are OK). Push only to `claude/trusting-allen-7nxrsf`. No PRs.
  - Commits end with: `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and
    `Claude-Session: https://claude.ai/code/session_01RdsgANv31WkZVEr9KjfHyX`. No model names in commits.
  - Methods should cite MATLAB built-ins (but see open item: PRESPEC 22-34 ran in Python).
- Push recipe (from /home/user/Icode): `git add hmm_audit && git commit -m ... && git fetch -q origin
  claude/trusting-allen-7nxrsf && git merge -q --no-edit FETCH_HEAD && git push -q origin claude/trusting-allen-7nxrsf`.
- Machines are replaced when idle: long jobs must save per item and resume (sqw31.py does: depr31/flies/*.json).
  After a machine change: `pip install -q scipy matplotlib` may be needed (python-docx, lxml, soffice present).
- Sheyum's citation guidance: Wiggin et al. 2020 PNAS (P(Wake)/P(Doze)) has errors (ad hoc 4-state HMM; tautology:
  P(Wake)/P(Doze) ~ N_active/N_inactive, i.e. reciprocal mean bout lengths). Do NOT cite as support (removed from
  Methods 2026-12-15). Lesson applied to our own work: per-minute transition probabilities partly restate dwell
  times; use BRANCHING RATIOS and J/A for non-trivial statements.

## 2. Links and files
- Report (artifact, v35): https://claude.ai/artifact/2JFn62CYxDRbgfn8pTzpcZ
  Source: `hmm_audit/report_src/index.html`; images are published files `img/*.png`. Update with Artifact publish,
  `url` + `file_path` + `edits` (+ `files` map for new images).
- Paper plan (Claude Docs): https://claude.ai/artifact/AdFstH4Aa8wYts35ZVtV9U (doc id 4df2312f-5e5e-4f20-a0c7-
  baf4f580b393). One open comment: title 1 vs title 2.
- CURRENT DOCUMENT MASTERS (Word):
  - `hmm_audit/docs_in/out/MaterialsMethods_V8_2026-12-15b.docx`
  - `hmm_audit/docs_in/out/SupplementaryInformation_2026-12-15b.docx`
  Chain of builders (each takes the previous output): update_2026_12_01.py (from Sheyum's 11-09 uploads in docs_in/)
  -> update_2026_12_15.py (SI S14) -> update_methods_2026_12_15.py (Methods) -> update_2026_12_15b.py (Fig. S21 etc.).
  Pattern: python-docx; clone paragraph XML from a template paragraph; never remove a paragraph inside a table cell;
  check equation count (84 oMath zones in Methods) and empty table cells after every build; subscripts via a
  regex run-splitter. The old make_si.py / build_v8.py in the repo are STALE.
- Drafts: DRAFT_HMM_motivation.md, DRAFT_act2_loops.md, DRAFT_act3_C14.md.
- Other agents: lClaude (local MATLAB port, disconnected since ~Nov 9); cClaudeII (merged). Port refs: port_ref/.

## 3. The story (PLANS "The story")
Thesis: a directed cycle W -> Q -> S -> W breaks detailed balance; the clock shapes it but does not create it; sleep
amount sets how often it turns, never which way; Shaker-pathway mutants reverse it by day.
- Act 0: S/Q/W, observed chain, HMM licenses the chain (hidden states = observed states).
- Act 1 (CS): biased random walk (figAct1), direction, thermodynamics (J, A, EPR, Onsager L), landscape, clock C10,
  memory C7.
- Act 2 (no clock): per0 DD drive intact; loops steady (P26); clock acts through all states (P27); beneath-chain
  C9/C9*/C13; hazard C8.
- Act 3: fumin forward (strongest drive); sss and Sh^mns reversed by day (C15); sleep amount sets rate not direction
  (C14); no subgroups (P29).
- Support: dFB/VNC silencing (C12); deprivation (C11) — now the controlled experiments below.

## 4. Results since the 2026-12-01 summary (all in the ledger)
### PRESPEC 31 — controlled deprivation (pre-registered; Amendments A, B; weighting rule)
- Data: `CS_2_groups_2_deprivations.zip` (SHA-256 497bab47...), unpacked in scratchpad
  `data_depr2/CS 2 groups 2 deprivations/` (re-upload needed if the scratchpad is lost). 1-s counts, LD 12:12.
- Folder labels = COHORTS: E1 (9 h intermittent, ~30 s agitation per random point in every 3-min window, ZT15-24 of
  the third night): "group1 depr" (cohort 1, 30) vs "group2 control" (cohort 2, 31), 5.42 d from ZT0.
  E2 (~3.5 h continuous): "group2 depr" (cohort 2, 29) vs "group1 control" (cohort 1, 30; 28 matched), 2.52 d.
  File number = same fly across experiments. Gap between E1 and E2: unknown (asked, not answered).
- Stage T (control-only timing): E1 starts ZT0; E2 starts ZT18:51; E2 deprivation ends ZT20:02 (3x activity rule).
- Design: each fly vs its own E1 baseline (days 0-2 for windows inside ZT0-15; days 0-1 if overlapping ZT15-24);
  deprived change vs control change, Mann-Whitney. Experiments weighed equally (Sheyum: E1 own baseline but leaky
  deprivation; E2 tight deprivation but borrowed baseline); weight in reading set by measured rebound.
- E1: sleep lost 335 min (median) but NO rebound (ZT0-6 diff -4.5 min, p 0.40), no dose-response; all null.
  Controls disturbed at device onset (47 -> 22 min sleep in first hour). Working assumption (Sheyum): flies rest
  between agitation episodes without reaching the 5-min criterion. E1 also shows the E2 rebound is not mechanical.
- E2: rebound +34 min vs controls in ZT20-24 (p 1e-4; long bouts +60), paid back by morning; next-morning cycle
  unchanged (c_obs, J, EPR Holm 0.68); hints (Q->S up, wake activity down) not confirmed in either experiment.
- Figure: fig31_depr (SI Fig. S18).
### PRESPEC 32-34 — anatomy of recovery (ALL POST HOC, descriptive; E2)
- 32: 4-h window ZT20:02-24 vs own baseline; deprived J, A, EPR unchanged; controls aroused (J 0.19 -> 0.53).
  fig32_recovery = record only (superseded).
- 33: branching ratios beta_Q = Q->S/(Q->S+Q->W), beta_W = W->S/(W->S+W->Q), beta_S = S->W/(S->W+S->Q);
  exact identity A = logit beta_Q + logit beta_S - logit beta_W (escape rates cancel). References PRE (E1 baseline)
  and POST (later nights of E2). beta_S 0.74/0.58/0.68 (REC lower than both); beta_Q rise is a recording-week effect
  (present in POST and controls) — CORRECTION of P32 reading. Hourly: first hour stall (J -0.02, A ~0; both legs
  backward: beta_W 0.41, beta_S 0.42), ZT22-23 overshoot (J 0.62, A 1.7). fig33_branching (SI Fig. S19).
- 34: 2-h bins: branches move in turn (ZT20-22 sleep-exit branch collapses; ZT22-24 active-wake branch swings); depths
  (E_W - E_Q shallower first 2 h). fig34_branches (SI Fig. S20). Addendum: EPR = J*A exactly (single cycle).
  Addendum B (one baseline = PRE+POST pooled): 4 h unchanged; 2 h and 1 h windows show significant dip then rise in
  J, A, EPR; time-averaged EPR baseline 0.28/0.27/0.28 vs recovery 0.32/0.42/0.44 (4/2/1-h windows): pooling a
  non-stationary period hides dissipation (joint convexity / log-sum inequality, like state coarse-graining;
  Esposito 2012). Excess +0.16 nats/h, interval includes 0. fig35_scales (SI Fig. S21).
- Interpretation (in SI S14 and report): averaged over recovery, sleep pressure acts like a landscape (conservative)
  perturbation — branching/depths move, A and J don't (Schnakenberg 1976); hour by hour the drive is lost then
  over-driven; routing relaxes in 1-2 h (process S; Borbely 1982; Daan et al. 1984). Neuro: at peak pressure flies
  collapse into sleep from activity and wake quietly (raised arousal threshold, Huber et al. 2004); sleep-drive
  circuits (R5, Liu et al. 2016; dFB, Donlea et al. 2014, 2018) as gain controls = landscape; Shaker/dopamine set the
  drive (hypothesis: excitability/arousal set drive, homeostat sets depth/routing). Disturbed controls raised A
  (fumin-like) — lead only.
- Panel note: ZT0-2 (light) flux ~0 in all conditions; nothing distinguishable.

## 5. Document state (2026-12-15b)
- SI: S1-S14, Figs. S1-S21, Tables S1-S6. S8 retitled "Sleep deprivation without parallel controls" -> points to S14.
  S14 "Controlled sleep deprivation and the anatomy of recovery": design, E1, E2 (Fig. S18), anatomy (4 h, hourly,
  2-h; Figs. S19, S20), dissipation at three window lengths (Fig. S21), physical and neurobiological interpretation,
  limits. Day numbering in SI/figures is from 0.
- Methods V8: deprivation section has Long sleep bouts (P30), Post hoc subset, Controlled deprivation: design /
  timing and records / contrasts, Recovery analysis (post hoc; incl. EPR = J*A and window lengths). Days numbered
  from 1 in Methods (inconsistent with SI; flag). References added: Borbely 1982, Daan 1984, Donlea 2014, 2018,
  Huber 2004, Liu 2016 (from memory — Sheyum to verify), Chowdhury 2023 (title from memory). Wiggin 2020 removed.
  Pre-existing stray refs "Fig. S8D", "Fig. S8 B" (hardware/deprivator) point to an old SI.
- Report v35: two new findings (controlled deprivation fig31; recovery fig34 + fig33 + fig35), story Support row,
  Limits, C11 row updated.

## 6. Open items
- Methods Software paragraph says MATLAB only; PRESPEC 22-34 ran in Python: port or name Python.
- Verify the new references; unify day numbering (Methods 1-based vs SI 0-based); fix the stray Fig. S8 refs.
- PLANS.md: C11 row and "The story" Support row still describe deprivation as a null — update to the controlled
  results (not yet done in PLANS; done in report/SI).
- Pre-registered repeat of the recovery anatomy: first-hour stall, later overshoot, fall in beta_S, time-averaged
  EPR excess; controls housed away from the device; optionally an arousal-only group; ask the E1-E2 gap.
- Earlier open items still standing: dFB split silencing repeat (~45-50 flies/group); check R23E10 cross; act 2/3
  walk panels; Results text act by act; choose the title; re-link Mendeley citations; Jenett 2012 and line
  descriptions; separate raw-beam-position HMM project (ageing, 0.2-s data; brief given earlier).

## 7. Analysis code map (short; full map in CODE_MAP.md) (hmm_audit/)
sqw_ref.py (core: sleep_bouts, symbols, chain, EPR bound, c_obs); planB_20x.py (baseline-referenced symbols,
readouts, pair_counts_all); sqw31_timing.py (Stage T -> depr31/timing.json); sqw31.py (per-fly stage `flies`,
statistics `stats`; Rec class aligns records on the ZT clock, death rule) -> depr31/flies/, s31_depr.json;
sqw32.py, sqw33.py, sqw33_hourly.py, sqw34.py, sqw34_epr.py, sqw34_scales.py -> depr31/s3*_*.json;
figures fig31.py .. fig35.py -> figures/fig31_depr, fig32_recovery, fig33_branching, fig34_branches, fig35_scales.
All take the data root as the first argument:
"/tmp/claude-0/-home-user-Icode/1f385af9-cc34-5eb3-921b-4648ebd049a8/scratchpad/data_depr2/CS 2 groups 2 deprivations"
