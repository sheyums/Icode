# CODE MAP — which script makes which number, figure and document, and from which data

Started 2026-12-15 (first version). Supersedes the provenance tables in `SCRIPTS_INDEX.md` (2026-10-31) for
everything after PRESPEC 20s; that file is kept for the older analyses. Paths are relative to `hmm_audit/` unless they
start with `../` (repository root) or `/tmp` (this machine's scratchpad).

How the map was built: the SI figure ↔ file links in section 3 were checked by matching the MD5 of every image
embedded in `docs_in/out/SupplementaryInformation_2026-12-15b.docx` against `figures/*.png` and
`../analysis_20r/figC8/*.png` (21/21 matched). Script → output links come from each script's `savefig` and
`json.dump` calls; script → input links from its `json.load`/`np.load`/`loadtxt` calls.

## 0. What survives where (read this first)

| Layer | Where | Durable? |
|---|---|---|
| Raw 1-s count files | scratchpad (`/tmp/.../scratchpad/...`), never in git (rule: no raw data pushed) | **No.** Only `data_depr2/` is on this machine now; all other raw sets are gone and must be re-uploaded to re-run anything upstream |
| Intermediate results of PRESPEC 20b–30 | `sqw_out/*.json` (created inside `hmm_audit/`, never committed) | **No — lost** with an earlier machine. The numbers are in `RESULTS_LEDGER.md`; six files survive as copies in `port_ref/` |
| Intermediate results of PRESPEC 31–34 | `depr31/` (per-fly JSON and statistics) | Yes, committed |
| Older intermediate results | top-level `*.json`, `*.jsonl`, `*.csv` (list in section 6) | Yes, committed |
| Figures | `figures/*.png|pdf` | Yes, committed |
| Word masters | `docs_in/out/*_2026-12-15b.docx` | Yes, committed |

Consequence: S1, S2, S15, S19, S20, S21 and report C10 can be re-drawn from the repository alone (S8 in MATLAB from
`../analysis_20r/`; S11 and S18 partly); the rest need the raw data re-uploaded and the upstream analysis re-run (column "Redraw from repo"
in section 3).

## 1. Raw data inventory

All 1-s beam-crossing counts, one integer per line, starting at ZT0 unless stated. Upload names and SHA-256 prefixes
are as recorded in the ledger/PRESPECs.

| Dataset | Upload | Path the code expects (scratchpad) | Read by | On this machine? |
|---|---|---|---|---|
| CS, fumin, per0 LD, per0 DD, sss (main genotypes, LD/DD) | counts uploads, Oct 2026 | `counts/<group>/**/*.txt`, groups `CS fumin per0LD per0DD sss` (`v18.CD`) | v18, cycle, sqw, sqw2…sqw29, planB_* | No |
| CS DD | `CS_DD_activfiles.zip` (`*_from1stLD.txt`, 4.000 d) | `counts/CSDD/` (via `sqw.files('CSDD')`, per0DD path) | sqw15, sqw16, sqw17, planB_20vF, planB_21 | No |
| per0 DD cut files (20r) | `per0DD_activity_files_1sec_res.zip` | MATLAB: `../analysis_20r/` (SHA list `per0DD_input_sha256.txt`) | analysis_20r/*.m | n/a (MATLAB, local) |
| Scored HMM `.mat` (lab pipeline) | Oct 2026 | `data/` (`common.D`) | common.py, analysis_A–E, epr_min | No |
| Kir2.1: empty / dFB / VNC split-GAL4 | `empty_kir.zip` (01d30b98…), `dfb_kir.zip` (d455d42d…), `vnc_kir.zip` (927f6c7d…) | `data_kir/` | sqw20y, sqw20z | No |
| Sh^mns LD | `shk-mns_LD.zip` (9697ee5a…) | `data_shmns/` | sqw23 | No |
| 23E10 > Kir2.1 vs NC | `23E10_x_Kir.zip` (33449da5…), `23E10_x_NC.zip` (6ee4d9fe…) | `data_23E10/` | sqw24, sqw24_days | No |
| R60D05 (EPG) > Kir2.1 vs NC | `epg_silenced.zip` (6fddf6c2…), `epg_control.zip` | `data_epg/` | sqw28 | No |
| 9-h deprivation, no controls (26 CS) | `CS_9hrdeprExp.zip` (ee3bd9d4…); subset `subset_CS_9hrdeprExp.zip` | `data_depr/` | planB_20x(+posthoc), planB_f3f4, planB_f4_lost, sqw30 | No |
| Controlled deprivation, 2 cohorts × 2 experiments | `CS_2_groups_2_deprivations.zip` (497bab47…) | `data_depr2/CS 2 groups 2 deprivations/` (passed as argv[1]) | sqw31_timing, sqw31–sqw34*, fig31 | **Yes** |

Folder labels in `data_depr2` are COHORTS: E1 = "group1 depr" vs "group2 control"; E2 = "group2 depr" vs
"group1 control"; file number = same fly in both experiments.

Hard-coded roots: most scripts before PRESPEC 31 hard-code
`/tmp/claude-0/-home-user-Icode/1f385af9-cc34-5eb3-921b-4648ebd049a8/scratchpad/<folder>` (variables `CD`, `D`,
or a `sys.path` line). PRESPEC 31–34 scripts and `planB_*` take the root as an argument instead.

## 2. Shared core modules (imported, not run)

| Module | Role | Notes |
|---|---|---|
| `sqw_ref.py` | Reference implementation: `read_counts`, `sleep_bouts` (bridged 5-min rule), `sqw_symbols` (S/Q/W minutes, wake reference r_f, θ), `phases`, pair/route counts, chain, EPR and rule-of-three bound, c_obs, Plan A section 15 | The one module ported to MATLAB (`../sqw/`, tested against `golden/`) |
| `v18.py` | `sleep_runs` (bridging), and the count-data root `CD` | PRESPEC 18 |
| `cycle.py` | `fly()`: transition classification for the signed cycle current | PRESPEC 19 |
| `sqw.py`, `sqw_common.py` | file lists (`files(g)`), `symbols`, `OUTD = sqw_out/`, HMM fitting helpers | PRESPEC 20 |
| `sqw2_common.py` | HMM with shared emissions and light/dark transition matrices; `seqs()`, `load()` | PRESPEC 20b |
| `sqw13.py`, `sqw15.py` | chain fit vs HMM; `seqs()` incl. CS DD; block KL | reused by 16, 17, 22, 25, 26, 29 |
| `planB_20u.py`, `planB_20x.py` | per-fly fitting cache; baseline-referenced symbols, readouts, `pair_counts_all` | reused by 20vF, 21, 31 |
| `sqw31.py` | `Rec` class: aligns a fly's record on the ZT clock, death rule (12 h without counts → cut 24 h before), E1/E2 windows; constants `E2_END_MIN` etc. | imported by sqw32–34*, fig31 |

## 3. Paper map — SI figures (current master `SupplementaryInformation_2026-12-15b.docx`)

"Upstream" is the analysis that produced the figure script's input. "Redraw" = can the figure be regenerated from
the repository without raw data.

| SI | Content | Figure file | Figure script | Input | Upstream (PRESPEC) | Redraw from repo | MATLAB port |
|---|---|---|---|---|---|---|---|
| S1 | HMM order by BIC | `figS_hmm_order_bic` | `fig_hmm_order.py` | `sqw20b_fit2_theta0.5.jsonl` | sqw2.py (20b) | yes | `plotSqwHMMOrder.m` |
| S2 | Emission matrices | `fig1_hmm_emissions` | `fig_emission.py` | `sqw20b_fit2_theta0.5.jsonl` | sqw2.py (20b) | yes | `exportHmmEmissionsFigure.m` |
| S3 | 30-s vs 1-min | `fig17_resolution_30s_vs_1min` | `sqw12_report.py` | `sqw_out/m_resolution.json` | sqw12.py (20m) | no | — |
| S4 | Current, flux, EPR, observed vs HMM | `figA1_direction_flux_SI_hmm` | `fig_planA.py` | `sqw_out/s_observable.json`, `r3_model.json` | sqw17.py (20s-A) | no (`port_ref/r3_model.json` only) | `exportDirectionFluxFigure.m` |
| S5 | sss reversed by day | `fig_sss_reversal` | `fig_sss_reversal.py` | `sqw_out/s_observable.json` | sqw17.py (20s-A); sqw22h | no | `exportSssReversalFigure.m` |
| S6 | Landscape vs counted routing | `figS_A3c_routing` | `fig_planA.py` | as S4 | sqw17.py | no | — |
| S7 | Exit route vs sleep length, obs/hidden | `figS_C7_memory_with_hmm_check` (= `fig16_R1_memory_main`) | `fig_R1_main.py` | `sqw_out/k_route_duration.json`, `k_summary`, `l_landscape` | sqw10.py (20k), sqw11.py (20l) | no (`route_duration_*_theta0.5.csv` hold the bout records) | `exportSleepMemoryHiddenFigure.m` |
| S8 | Wake-bout hazard, 4 bin counts | `../analysis_20r/figC8/figC8_wake_hazard.png` | `../analysis_20r/wakeHazardFigure.m` (MATLAB) | `../analysis_20r/*_bouts_20r.mat` | 20r (MATLAB, BoutHazard) | yes, in MATLAB | is the source |
| S9 | Hidden layer vs observed chain | `figA4_beneath_the_surface` | `fig_beneath.py` | `sqw_out/n_main, o_memory_drift, p_blockkl(_ddhalves), q_tur` | sqw13–16 (20n–q) | no | `exportHiddenVsObservedFigure.m` |
| S10 | Direction-dependent dwell, CS night | `fig_dwell_direction_CS_night` | `fig_dwell_direction.py` | raw counts | — (descriptive) | no | `exportDwellDirectionFigure.m` |
| S11 | Activity at wake-bout ends, 1 s | `fig_planB21_profiles_primary` | `fig_planB_21.py <root> <CSDD>` | raw counts (profiles cached in `fig_planB21_profiles.json`) | planB_21.py (21) | partly (json) | `exportWakeEndProfilesFigure.m` |
| S12 | Loop-direction persistence | `fig26_SI_ab` | `fig26_si.py` | `s26_loopseq.json` | sqw26.py (26) | no: json in `port_ref/`, but the barcodes re-read raw symbols (`sqw15.seqs`) | `exportLoopPersistenceFigure.m` |
| S13 | Cumulative net forward cycles | `fig25_cumulative_walk` | `fig25_walk.py` | `s25_windows.json` | sqw25.py (25) | no: json in `port_ref/`, but the walks re-read raw symbols (`sqw15.seqs`) | `exportWindowDirectionFigures.m` |
| S14 | Long-bout sleep after 9-h deprivation | `fig30_longbouts` | `fig30.py` | `sqw_out/s30_longbouts.json` | sqw30.py (30) | no | — |
| S15 | Kir2.1 silencing (dFB, VNC) | `figC12_kir_silencing` | `fig_kir.py` | `y_kir.json` | sqw20y.py (20y) | yes | `exportKirSilencingFigure.m` |
| S16 | Sh^mns J, light/dark | `fig23_shmns` | `fig23.py` | `sqw_out/s23_shmns.json`, `s_observable.json` | sqw23.py (23) | no | — |
| S17 | Test–retest of J | `fig29_retest` | `fig29.py` | `sqw_out/s29_hetero.json` | sqw29.py, sqw29b.py (29, 29A) | no | — |
| S18 | Controlled deprivation | `fig31_depr` | `fig31.py <root>` | `depr31/s31_depr.json` + raw (hourly sleep) | sqw31_timing.py, sqw31.py (31) | panels from json yes; hourly traces need `data_depr2` | — |
| S19 | Recovery in branching ratios | `fig33_branching` | `fig33.py` | `depr31/s33_branching.json`, `s33_hourly_AJ.json` | sqw33.py, sqw33_hourly.py (33) | yes | — |
| S20 | Branches of A, depths, 2-h bins | `fig34_branches` | `fig34.py` | `depr31/s34_bins.json` | sqw34.py (34) | yes | — |
| S21 | J, A, EPR at 4/2/1-h windows | `fig35_scales` | `fig35.py` | `depr31/s34_scales.json` | sqw34_scales.py (34 addendum B) | yes | — |

Not in the SI but produced in this line of work: `fig32_recovery` (fig32.py ← `depr31/s32_recovery.json` ← sqw32.py;
record only, superseded by S19–S21); `depr31/s34_epr.json` (sqw34_epr.py; numbers in the ledger, no figure).

## 4. Report figures (main-text candidates; report v35)

| Report image | Figure script | Upstream | MATLAB port |
|---|---|---|---|
| `figAct1_cumulative_walk` | `fig_act1_walk.py` | `cycle_times.json` ← cycle_times.py (copy in `port_ref/`) + raw symbols (`sqw15.seqs`) | `exportCumulativeWalkFigure.m` |
| `figA1_direction_flux_observable` | `fig_planA.py` | sqw17.py | `exportDirectionFluxFigure.m` |
| `figA2_epr_j_onsager_observable` | `fig_planA.py` | sqw17.py | `exportEprOnsagerFigure.m` |
| `figA3_landscape_observable` | `fig_planA.py` | sqw17.py | `exportLandscapeFigure.m` |
| `figS_A1_with_hmm_check` | retired name of `figA1_direction_flux_SI_hmm` (removed from `figures/` in ff18c9e); the report still shows the old published copy | sqw17.py | `exportDirectionFluxFigure.m` |
| `figC10_clock_face` | `fig_clockface.py [planB_20wB.json]` | planB_20wB.py (20w-B) | `exportClockFaceFigure.m` |
| `figC7_sleep_memory_observed` | `fig_R1_obs.py` | sqw10.py (20k) | `exportSleepMemoryFigure.m` |
| `figC8_wake_hazard` | `../analysis_20r/wakeHazardFigure.m` | 20r | source |
| `fig22_J_vs_sleep_obs_hidden` | `sqw22h.py` (writes the figure itself) | sqw22.py (22), sqw22h (post hoc) | `exportSleepVsCycleFigure.m` |
| `fig26_loop_sequence` | `fig26.py` | sqw26.py (26) | `exportLoopPersistenceFigure.m` |
| others | as SI rows S1, S2, S5, S7, S9–S11, S13, S15, S16, S18–S21 | | |

Figures in `figures/` not used by the SI or the report (fig1–fig19 numbered series, fig24, fig25 counts/rasters,
fig27, fig28, fig32) are earlier or supporting figures; each is listed with its script in section 5.

## 5. Analysis scripts by pre-registration

Outputs go to `sqw_out/` (lost) unless marked † (committed). "fig" = figure written by the script itself.

| PRESPEC | Script(s) | Writes |
|---|---|---|
| 5, 5b, 6–9 | pooled.py, pooled_LD.py, hetero.py, within_fly.py, irrev.py, within_fly9.py | logs only (history) |
| 10, 11 | counts_analysis.py, counts_C3_resume.py; flatK.py | `C3_results.jsonl`†, `flatK_*`† |
| 12–14 | hhmm.py, hhmm_day.py, hhmm_fly.py, validate13*.py | `validate13*.jsonl`† (history) |
| 15–17 | epr_min.py (+_check), e23.py, taper.py, figs.py | `epr_min.json`†, `taper.json`†; fig1–4 |
| 18 | v18.py, figs_pm5.py | `v18*.json`†; fig*_pm5_bridged |
| 19 | cycle.py, fig_cycle.py | `cycle.json`†; fig5 |
| 20, 20b | sqw.py; sqw2.py (+_report, _countJ, _synth, _checks) | `route2_0.5.json` (copy: `sqw20b_route2_theta0.5.json`†), `sqw20b_fit2_theta0.5.jsonl`† |
| 20c, 20d, 20e | sqw3.py (+_report); sqw4.py; sqw5.py (+_report, _jeffreys) | `d_*.json`, `e_*.json` |
| 20f, 20g, 20h | sqw6.py; sqw7.py, sqw7b.py, roundtrip_table.py; sqw8.py, fig_dwell.py | `g_*.json`, `h_*.json`, `roundtrip_per_fly_theta0.5.csv`†; fig8–10 |
| 20i, 20j | sens_missing.py; sqw9.py, onsager_L.py | `j_points.json`; fig11, fig12 |
| 20k, 20l | sqw10.py (+_report), export_route_duration.py; sqw11.py | `k_route_duration.json`, `route_duration_*_theta0.5.csv`†, `l_landscape.json`; fig13, 13b–c, 14, 15 |
| 20m–20q | sqw12 (+_report); sqw13 (+_report); sqw14 (+_report); sqw15, sqw15b (+_report); sqw16, sqw16b (+_report) | `m_resolution`, `n_main`, `o_memory_drift`, `p_blockkl(_ddhalves)`, `q_tur(_r3)`; fig17; `e_perfly_20p.csv`† |
| 20s-A | sqw17.py (+_report, _methods_numbers); fig_planA.py; verify_planA.py | `s_observable.json`; figA1–A3 |
| 20t | planB_f1f5.py (+_report), planB_f2.py, planB_f3f4.py, planB_f4_lost.py | `planB_f*.json`† |
| 20u, 20v | planB_20u.py (+_validate); planB_20v.py, planB_20vF.py | `planB_20u_*.json`†, `planB_20v*.json`† |
| 20w, 20w-B | planB_20w.py; planB_20wB.py; fig_clockface.py | `planB_20w*.json`†; figC10 |
| 20x | planB_20x.py, planB_20x_posthoc.py | `planB_20x*.json`† |
| 20y, 20z | sqw20y.py, fig_kir.py; sqw20z.py | `y_kir.json`†, `z_partC.json`†, `kir_sleep_bouts_20z.csv`†; figC12 |
| 20r | `../analysis_20r/*.m` (MATLAB) | `.mat`, reports, figC8 |
| 21 | planB_21.py, fig_planB_21.py | `planB_21.json`†, `fig_planB21_profiles.json`† |
| 22 | sqw22.py; sqw22h.py (post hoc) | `s22_*.json` (copies in `port_ref/`); fig22 |
| 23 | sqw23.py, fig23.py | `s23_shmns.json`; fig23 |
| 24, 28 | sqw24.py, sqw24_days.py, fig24.py; sqw28.py, fig28.py | `s24_23E10.json`, `s28_epg.json`; fig24, fig28 |
| 25, 26 | sqw25.py, fig25.py, fig25_walk.py; sqw26.py, fig26.py, fig26_si.py | `s25_windows`, `s26_loopseq` (copies in `port_ref/`) |
| 27 | sqw27.py, fig27.py | `s27_decomp.json`; fig27 |
| 29, 29A | sqw29.py, sqw29b.py, fig29.py | `s29_hetero.json`, `s29b_hidden_split.json`; fig29 |
| 30 | sqw30.py, fig30.py | `s30_longbouts.json`; fig30 |
| 31 (+A, B) | sqw31_timing.py → sqw31.py `flies` → sqw31.py `stats`; fig31.py | `depr31/timing.json`†, `depr31/flies/c{1,2}_NN.json`†, `depr31/s31_depr.json`† |
| 32 (post hoc) | sqw32.py, fig32.py | `depr31/s32_recovery.json`† |
| 33 (post hoc) | sqw33.py, sqw33_hourly.py, fig33.py | `depr31/s33_branching.json`†, `s33_hourly_AJ.json`† |
| 34 (post hoc, +addenda) | sqw34.py, sqw34_epr.py, sqw34_scales.py; fig34.py, fig35.py | `depr31/s34_bins.json`†, `s34_epr.json`†, `s34_scales.json`† |

Descriptive / unplanned scripts (labelled so in their headers): aging_check.py, cycle_times.py, perfly_bound_check.py,
fig_dwell_direction.py, fig_act1_walk.py, fig_epr_j*.py, fig_xy3.py, fig_perfly_D.py, fig_memory_dissipation.py,
fig_tur.py, analysis_B13_unplanned.py, route_bins.py.

### Re-running PRESPEC 31–34 (the only chain runnable on this machine)
```bash
R="/tmp/claude-0/-home-user-Icode/1f385af9-cc34-5eb3-921b-4648ebd049a8/scratchpad/data_depr2/CS 2 groups 2 deprivations"
cd hmm_audit
python3 sqw31_timing.py "$R"            # depr31/timing.json
python3 sqw31.py flies "$R"             # depr31/flies/*.json (resumable, one file per fly)
python3 sqw31.py stats "$R"             # depr31/s31_depr.json
python3 sqw32.py "$R"; python3 sqw33.py "$R"; python3 sqw33_hourly.py "$R"
python3 sqw34.py "$R"; python3 sqw34_epr.py "$R"; python3 sqw34_scales.py "$R"
python3 fig31.py "$R"; python3 fig32.py; python3 fig33.py; python3 fig34.py; python3 fig35.py
```
Needs numpy, scipy, matplotlib (`pip install -q scipy matplotlib` after a machine change).

## 6. Documents

| Product | Built by | From |
|---|---|---|
| `docs_in/out/*_2026-12-01.docx` | `docs_in/update_2026_12_01.py` | Sheyum's uploads `docs_in/Methods_V8_upload_2026-12-01.docx`, `SI_upload_2026-12-01.docx` |
| SI `_2026-12-15` | `docs_in/update_2026_12_15.py` | previous SI |
| Methods `_2026-12-15` | `docs_in/update_methods_2026_12_15.py` | previous Methods |
| **Masters `_2026-12-15b`** | `docs_in/update_2026_12_15b.py` | the two `_2026-12-15` files |
| Report (artifact v35) | `report_src/index.html` (images published as `img/*.png`) | `figures/` |
| Golden vectors for the MATLAB port | make_golden.py, make_golden_planA.py | synthetic input → `golden/`† |
| STALE builders (do not use) | make_si.py, build_v8.py, build_tracked.py, v8_rewrites.py | older SI/Methods versions |

## 7. MATLAB side

- `../sqw/` — lClaude's port of `sqw_ref.py` (Plan A observable core, HMM, figures `export*Figure.m`; README there).
  Tested against `golden/`. Covers analyses up to PRESPEC 26 figures; **nothing for PRESPEC 22–34 statistics or
  figures S14, S16–S21** (open item: Methods' Software paragraph says MATLAB only).
- `../analysis_20r/` — PRESPEC 20r per0 DD / CS DD wake-hazard analysis in MATLAB, using the repo's `BoutHazard.m`
  and `CompareBoutModels.m`; source of SI Fig. S8.
- Repository root `*.m` — the bout-duration fitting suite (see `../CLAUDE.md`).

## 8. Gaps this map exposed

1. `sqw_out/` was never committed and is gone: the inputs of SI Figs. S3–S7, S9, S14, S16, S17 and of report
   figures A1–A3 and C7 exist only as ledger numbers. To redraw them, re-upload the raw sets in section 1 and re-run
   the upstream scripts. Suggest committing the derived (non-raw) `sqw_out/*.json` next time they exist.
2. S10, S11, S12, S13, S18 (hourly traces) and report Act1 read raw counts or symbols directly.
3. The report still shows `figS_A1_with_hmm_check`, a retired name; the current file is `figA1_direction_flux_SI_hmm`
   (check whether the published image is the same picture before the next report update).
4. The MATLAB port stops before PRESPEC 22; Methods says MATLAB only (already an open item).
