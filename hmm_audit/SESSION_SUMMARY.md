> SUPERSEDED by SESSION_HANDOVER.md (2026-12-15). Kept for history.

# Session summary for cClaude, written 2026-12-01 before context compaction

Read this first after compaction. Durable records live in this repo (branch claude/trusting-allen-7nxrsf,
folder hmm_audit/): RESULTS_LEDGER.md (append-only, every number with commit), PLANS.md (claims C1-C15,
"The story" in acts, policies), START_HERE.md (reading guide), PRESPEC_*.md. This file indexes them.

## IMPORTANT: the scratchpad was wiped (machine replaced, found 2026-12-01)
Lost locally: scratchpad/hmm_audit working copy, sqw_out/ JSONs (except copies in hmm_audit/port_ref/),
scratchpad/methods_in/ (Methods + SI build pipeline: accept_xml.py, fix_eqnum.py, mm_v6.docx, V7 tracked docx,
current make_si.py / build_v8.py / v8_rewrites.py), scratchpad/summary/ (report HTML source), all unpacked data
(data_* folders) and the upload folder. The repo copies of make_si.py, build_v8.py, v8_rewrites.py are STALE
(2026-11-02). Still available: the published report (read it back with the Artifact tool), the paper-plan doc,
everything committed here, and the docx files Sheyum downloaded (latest Methods V8 and SI, 2026-11-09).
To rebuild docs: ask Sheyum to re-upload his latest Methods V8 / SI docx and edit those directly, or rebuild
the pipeline. Raw data must be re-uploaded for any new analysis.
2026-12-01 update: Sheyum re-uploaded both docs; saved as hmm_audit/docs_in/Methods_V8_upload_2026-12-01.docx and
SI_upload_2026-12-01.docx. Checked: both saved 2026-11-09 ~23:45 UTC and contain every 11-09 change (Eqs 1-16, routing
deviations dropped, Fig S6 routing, S12-S16, Sh^mns, death rule, R23E10/R60D05). These ARE the latest versions; edit them.
2026-12-01: those three later analyses (PRESPEC 29 Amendment A, PRESPEC 30, deprivation subset) were ADDED by
docs_in/update_2026_12_01.py -> docs_in/out/MaterialsMethods_V8_2026-12-01.docx and SupplementaryInformation_2026-12-01.docx
(the current masters). SI figures now S1-S17 (S14 long bouts, S15 Kir, S16 Sh^mns, S17 test-retest). Report source:
hmm_audit/report_src/index.html (publish with url + edits).
New working practice: work directly in /home/user/Icode/hmm_audit (repo) and commit often; scratchpad is not durable.

## Who / how
- User: Sheyum (physicist/biologist). One merged PNAS paper on the Drosophila S/Q/W sleep-wake cycle and broken
  detailed balance. Wants physics/neurobiology language, figures, references; dislikes "statistical circles".
- Rules: PRESPEC committed BEFORE running; append-only ledger; narrowest block, sample-size-matched nulls; no
  re-binning; post hoc labelled. Holm for primary families; BH only if pre-specified for large exploratory
  families. Round to 10 decimals before ranking; signed-rank exact only without ties. Rule of three for one-way
  edges. Genotype order CS, CS DD, per0 LD, per0 DD, fumin, sss, Sh^mns. No raw data pushed. Commits end with the
  Co-Authored-By / Claude-Session lines. No PRs unless asked. No model names in commits.
- Push: in /home/user/Icode: git add; commit; git fetch origin claude/trusting-allen-7nxrsf; git merge --no-edit
  origin/claude/trusting-allen-7nxrsf; git push -u origin claude/trusting-allen-7nxrsf.
- Machines get replaced when idle: long jobs must save per item and resume.
- Other agents: lClaude (local MATLAB port; Remote Control session "local HMM Viterbi bias", disconnected since
  ~Nov 9); cClaudeII (merged). Port reference JSONs: hmm_audit/port_ref/.

## Links
- Report: https://claude.ai/artifact/2JFn62CYxDRbgfn8pTzpcZ
- Paper plan (Claude Docs): https://claude.ai/artifact/AdFstH4Aa8wYts35ZVtV9U (titles, thesis, acts 0-3,
  supporting/null table, punchlines, figure plan, not-claimed list, open items; one comment asks title 1 vs 2).
- Drafts: DRAFT_HMM_motivation.md, DRAFT_act2_loops.md, DRAFT_act3_C14.md.

## Document state (as last delivered, 2026-11-09)
- Methods V8: equations 1-16 (routing deviations dropped), Mendeley fields flattened to plain text, new paragraphs
  for PRESPEC 22/25/26/27/29, Sh^mns and death rule, R23E10/R60D05; Sheyum confirmed it renders fine in Word.
- SI (16 figs, 6 tables, S1-S13): Fig S6 routing (moved from main A3c), S12 loops (act 2 cites S12a,b), S13 walk,
  S15 Sh^mns, S16 test-retest [renumbered 12-01: S16 Sh^mns, S17 test-retest]; Tables S5 loops, S6 C14 correlations.

## Story (PLANS "The story")
Thesis: directed cycle W->Q->S->W breaks detailed balance; the clock shapes but does not create it; sleep amount
sets how often it turns, never which way; Shaker-pathway mutants reverse it by day.
Act 0 setup (S/Q/W, chain, HMM licenses chain) | Act 1 CS (walk figAct1, direction, thermodynamics, landscape
panels a-b, clock C10, memory C7) | Act 2 no clock (per0 DD drive intact; loops steady PRESPEC 26; clock acts
through all states PRESPEC 27; beneath-chain C9/C9*/C13; hazard C8) | Act 3 (fumin forward; sss and Sh^mns
reversed by day C15; C14; PRESPEC 29 no subgroups) | Support: silencing, deprivation nulls.

## Post-freeze results (details in ledger)
- 22/C14: direction independent of sleep (pooled rho 0.00, p 0.97); fumin D J rho +0.59; hidden sss L -0.51.
- 23/C15 Sh^mns (64 flies): 76% backward by day, Holm 0.0003; night n.s.; Onsager L 0.28 (normal).
- 24 R23E10 Kir vs NC: J dark +0.016, p 0.066 (not confirmed); sleep NOT reduced: cross may have failed.
- 25 short windows: nothing measurable in 4-6 h. 26 loops: constant bias, per0 = CS. 27 clock: shared, cancelling.
- 28 R60D05/EPG: cycle unchanged; daytime sleep +3.2 min/h.
- 29 heterogeneity: observed no subgroups; corrected hidden (separate fits per half) Sh^mns light rho 0.27,
  Holm 0.038 = "possible hidden-level consistency", not subgroups.
- 30 deprivation long bouts (>= 25 min; Chowdhury et al. 2023 eLife 12:e91355): no rebound beyond the drift;
  drift is a long-bout drift (+1.2 h/day). Weak evidence (no yoked/undisturbed controls).
- Deprivation subset (flies 18-31 minus 27; beams of 1-15 faulty per experimenter; POST HOC): no verdict changes;
  hints Q->S +26% beyond placebo (Holm 0.054), wake activity lower in recovery morning (p 0.043).
- dFB split night flux 0.19 vs 0.08 cycles/h (Cliff 0.34, p 0.055); dFB vs VNC post hoc p 0.004: a large,
  unconfirmed lead.
- Descriptive: completed loops ~0.3/h each way; net cycle ~6 h (CS night), ~27 h (day); loop lasts ~25-45 min.

## Open items
- Controlled deprivation experiment (parallel undisturbed + yoked; pre-register long-bout sleep, bout duration,
  recovery days 1-3, and the subset hints). Sheyum is gearing up for it.
- Possibly repeat dFB split silencing (~45-50 flies/group, one-sided night flux). Check R23E10 cross with co-author.
- Act 2/3 walk panels; write Results act by act; choose the title.
- Port Python-only analyses to MATLAB or name Python in Software; re-link Mendeley citations; check Jenett 2012 and
  the R23E10/R60D05 line descriptions.
- Separate new project (another agent): HMM on raw 0.2-s beam-position data, 8-week ageing experiment; brief given
  in chat (hierarchical vs time-dependent HMM; finer resolution can only reveal more irreversibility; survivor bias).

## 2026-12-14 Controlled deprivation (PRESPEC 31; ledger has numbers)
Data CS_2_groups_2_deprivations.zip (in scratchpad data_depr2/; folders = fly cohorts: E1 = group1 depr vs group2
control, 9 h intermittent; E2 = group2 depr vs group1 control, ~3.5 h continuous, starts ZT18:51, ends ZT20:02).
E1: no rebound vs controls (gate fail) despite 335 min lost; controls disturbed at device onset. E2: rebound +34 min in
ZT20-24 (gate pass); next-morning cycle unchanged; within ZT20-24 (descriptive) fewer S->W, lower J vs controls.
Hints (Q->S, wake activity) not confirmed. Code sqw31*.py, fig31.py; results depr31/.
- Sheyum (2026-12-14): Wiggin et al. 2020 (PNAS, P(Wake)/P(Doze)) has errors: an ad hoc, unjustified 4-state HMM
  and a tautological argument. Do not cite it as support; if cited at all, only critically.
- 2026-12-15: recovery results (PRESPEC 31-34) are in SI S14 (Figs. S18-S20; current SI master =
  docs_in/out/SupplementaryInformation_2026-12-15.docx, built by update_2026_12_15.py) and report v34. Methods not yet
  updated for PRESPEC 31-34; S14's new references not yet in the Methods reference list.
- 2026-12-15: Methods master = docs_in/out/MaterialsMethods_V8_2026-12-15.docx (PRESPEC 31-34 paragraphs, six new
  references, Wiggin 2020 removed). Software paragraph still says MATLAB only; PRESPEC 22-34 analyses ran in Python.
- 2026-12-15b: current masters = docs_in/out/SupplementaryInformation_2026-12-15b.docx (S14 with Figs. S18-S21) and
  MaterialsMethods_V8_2026-12-15b.docx; report v35.
