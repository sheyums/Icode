# SI: new section S14 (controlled deprivation, PRESPEC 31; anatomy of recovery, PRESPEC 32-34, post hoc) with
# Figs. S18-S20, and a pointer from S8. No new results: numbers from RESULTS_LEDGER (2026-12-14/15).
# Usage: python3 -I update_2026_12_15.py <si_in> <fig31> <fig33> <fig34> <si_out>
import sys, copy, docx
from docx.shared import Emu
si_in, f31, f33, f34, si_out = sys.argv[1:6]
S = docx.Document(si_in); QN = docx.oxml.ns.qn

def find(start):
    h = [p for p in S.paragraphs if p.text.startswith(start)]; assert len(h) == 1, (start, len(h)); return h[0]

def clone_after(anchor, template, runs):
    """New paragraph after `anchor` with `template`'s paragraph properties; runs = [(text, bold)]."""
    new = copy.deepcopy(template._p)
    for r in list(new):
        if r.tag != QN('w:pPr'): new.remove(r)
    anchor._p.addnext(new); p = docx.text.paragraph.Paragraph(new, anchor._parent)
    for text, bold in runs:
        run = p.add_run(text)
        if template.runs and template.runs[-1]._r.rPr is not None: run._r.insert(0, copy.deepcopy(template.runs[-1]._r.rPr))
        run.bold = bold or None
    return p

BODY = find('26 CS males, 9 h of deprivation'); HEAD = find('S13. Shaker minisleep'); CAP = find('Fig. S17.')
IMG = [p for p in S.paragraphs if p._p.xpath('.//w:drawing') and not p.text.strip()][0]

def image_after(anchor, path):
    ip = copy.deepcopy(IMG._p)
    for r in list(ip):
        if r.tag != QN('w:pPr'): ip.remove(r)
    anchor._p.addnext(ip); p = docx.text.paragraph.Paragraph(ip, anchor._parent)
    p.add_run().add_picture(path, width=Emu(5760720)); return p

def caption_after(anchor, num, text):
    cp = copy.deepcopy(CAP._p); anchor._p.addnext(cp); p = docx.text.paragraph.Paragraph(cp, anchor._parent)
    p.runs[0].text = f'Fig. {num}. '; p.runs[1].text = text
    for r in p.runs[2:]: r._r.getparent().remove(r._r)
    return p

# pointer from S8
S8 = find('S8. Sleep deprivation: a null result'); S8.runs[0].text = 'S8. Sleep deprivation without parallel controls: a null result'
for r in S8.runs[1:]: r.text = ''
for r in BODY.runs:
    if 'A repeat with undeprived and yoked controls recorded in parallel is needed.' in r.text:
        r.text = r.text.replace('A repeat with undeprived and yoked controls recorded in parallel is needed.',
                                'A repeat with undisturbed controls recorded in parallel is reported in S14.')

last = S.paragraphs[-1]
h = clone_after(last, HEAD, [('S14. Controlled sleep deprivation and the anatomy of recovery', False)])
P = [
 [('Design (pre-registered). ', True), ('CS males in LD 12:12 were recorded at 1 s in two cohorts that were swapped between two '
  'experiments, each with undisturbed controls recorded in parallel. In experiment 1 (E1), cohort 1 (30 flies) was deprived for '
  '9 h (ZT 15–24 of the third night) by about 30 s of agitation at a random time in every 3-min window; cohort 2 (31 flies) was '
  'the control. In experiment 2 (E2), cohort 2 (29 flies) was deprived by about 3.5 h of continuous agitation and cohort 1 '
  '(28 flies) was the control. E2 recording began at ZT 18:51 and deprivation ended at ZT 20:02 (both located from the activity '
  'of the flies: lights-on and lights-off from the controls, the end of deprivation from the drop in the deprived flies’ '
  'activity), so recovery began about 4 h before lights-on. Each fly’s baseline is its own undisturbed E1 days at the same '
  'clock time, and the test is the deprived flies’ change against the controls’ change (Mann–Whitney). The two '
  'experiments were weighed equally, and the weight given to each in the reading was fixed in advance to follow its measured '
  'rebound, not any cycle result.', False)],
 [('E1: sleep lost, no rebound. ', True), ('Deprived flies slept 76 min during the 9 h against 416 min on baseline nights '
  '(median sleep lost 335 min, range 103–436), yet recovered no sleep: in ZT 0–6 of the next day they slept 4.5 min less than '
  'controls relative to baseline (95% interval −26 to +27 min, p = 0.40). Flies that lost more sleep did not recover more '
  '(Spearman 0.03, p = 0.89), and long-bout sleep, bout durations, the cycle and the transitions over the next days were '
  'unchanged (all Holm ≥ 0.38). The controls were themselves disturbed when the device started (sleep fell from about 47 to 22 '
  'min in the first hour; Fig. S18a). The intermittent protocol leaves gaps of up to 3 min between episodes; flies appear to rest '
  'in these gaps without ever reaching the 5-min sleep criterion, so scored sleep falls while sleep pressure does not build. '
  'E1 also controls for E2: E1 flies received more agitation than E2 flies, without any rebound, so the rebound in E2 follows '
  'sleep loss rather than mechanical stimulation.', False)],
 [('E2: a rebound paid back within the night. ', True), ('In the recorded part of the deprivation, deprived flies slept 0.3 min '
  'against 46 min for controls. In ZT 20–24 they slept 34 min more than controls relative to baseline (95% interval +17 to +51; '
  'p = 1 × 10⁻⁴), mostly in bouts of at least 25 min (+60 min). By the next morning the debt was paid (ZT 0–6 sleep, Holm 0.49). '
  'The cycle the next morning was unchanged: observable current, cycle flux and entropy production (Holm 0.68 each), the '
  'transitions, long-bout sleep and bout durations (all Holm ≥ 0.49). The two hints from the post hoc subset of the earlier '
  'experiment (S8; quiet wake → sleep up, wake activity down) were not confirmed in either experiment (Fig. S18).', False)],
]
anchor = h
for runs in P: anchor = clone_after(anchor, BODY, runs)
anchor = image_after(anchor, f31)
anchor = caption_after(anchor, 'S18', 'Controlled deprivation (pre-registered). (a, b) Sleep per hour (mean ± s.e.m.) of deprived (red) '
  'and control (blue) flies around E1 (a) and E2 (b); dashed, the same flies at baseline; pink, deprivation; grey, dark. (c) Change '
  'in sleep in the first hours of recovery (E1 ZT 0–6, E2 ZT 20–24) against each fly’s own baseline; bars, medians. (d) E2, '
  'ZT 20–24 (descriptive): change in cycle flux J and in the probability per minute of sleep → active wake; part of the difference '
  'comes from the controls, which were aroused in these hours. (e) E1: sleep lost during the 9 h against the change in ZT 0–6 sleep.')
P2 = [
 [('Anatomy of recovery (post hoc, descriptive; Figs. S19, S20). ', True), ('Transition probabilities per minute partly restate '
  'how long a state lasts: the probability of leaving a state is close to the reciprocal of its mean dwell, so it moves whenever '
  'bouts lengthen. Recovery was therefore described by branching ratios, the share of a state’s exits that go one way, which '
  'do not depend on dwell: β_Q = Q→S/(Q→S + Q→W), β_W = W→S/(W→S + W→Q), β_S = S→W/(S→W + S→Q). The cycle affinity is exactly '
  'A = logit β_Q + logit β_S − logit β_W, because escape rates cancel. Each deprived fly’s recovery was compared with the same '
  'clock hours before deprivation (its E1 baseline, recorded about a week earlier) and on the later nights of the same recording.', False)],
 [('Over the 4 h before lights-on, ', True), ('the routing changed but the cycle did not. Sleep exits to active wake fell '
  '(β_S 0.74 before, 0.58 in recovery, 0.68 on later nights; lower than both references) while controls moved the other way '
  '(0.66, 0.77, 0.69; deprived against control change p = 0.002 against before, 0.03 against later nights). The cycle flux '
  '(0.29, 0.31, 0.30 cycles per hour) and the affinity (0.95, 1.05, 0.96 nats per turn) were unchanged. Quiet-wake exits to sleep '
  'were also higher than before (β_Q 0.16 → 0.26), but equally so on later nights (0.24) and in controls, so that change '
  'belongs to the recording week, not to recovery.', False)],
 [('Hour by hour, ', True), ('the cycle stalled and then overshot (Fig. S19e). In the first hour (ZT 20–21) deprived flies fell '
  'asleep straight from active wake (β_W 0.41, against 0.25 before and 0.18 later) and woke into quiet wake (β_S 0.42, against '
  '0.71 and 0.64): both legs took the backward route, and the cycle flux was −0.02 cycles per hour (95% interval −0.16 to +0.13) '
  'against 0.32 before and 0.38 later. In ZT 22–23 it rose to 0.62 (0.37 to 0.90), above both, and then returned. In 2-h bins '
  '(Fig. S20), different branches of the affinity moved in turn: in ZT 20–22 the sleep-exit branch collapsed (logit β_S −0.81 '
  'against later nights, interval −1.34 to −0.30) and A fell from about 1.1 to 0.36; in ZT 22–24 the active-wake branch swung the '
  'other way (−logit β_W +0.72, 0.19 to 1.36) and A rose to 1.59 (references about 0.8). The dip and the rise cancel over the 4 h. '
  'Active wake was less occupied in the first 2 h (E_W − E_Q −0.21, against −0.56 before and −0.48 later); the sleep well was '
  'slightly deeper (−2.23 against −1.99 and −2.08, within the intervals). After lights-on (ZT 0–2) the flux was close to zero in '
  'all three conditions, as it is by day in CS, and no change could be distinguished.', False)],
 [('Physical interpretation. ', True), ('In a Markov network, a perturbation that changes only the energies of states or the '
  'heights of symmetric barriers changes the rates but leaves every cycle affinity unchanged; only a non-conservative force changes '
  'A (Schnakenberg, 1976). Averaged over the recovery, sleep pressure acts like the first kind: the branching and the depths move, '
  'the affinity and the flux do not, and the dissipation (roughly J·A) is unchanged, so recovery sleep is not costlier on average. '
  'On the scale of an hour it is not conservative: at peak pressure the cycle loses its direction, close to detailed balance, and '
  'then relaxes back through an overshoot, as a driven system does when its drive is switched off and restored. The routing of '
  'sleep exits relaxes within 1–2 h, a direct measure of the decay of sleep pressure (process S of the two-process model; '
  'Borbély, 1982; Daan et al., 1984).', False)],
 [('Neurobiological interpretation. ', True), ('At peak pressure flies collapse into sleep from activity without passing through '
  'quiet wake, and their brief awakenings stay quiet, without full activation, consistent with the raised arousal threshold of '
  'rebound sleep (Huber et al., 2004). Sleep pressure is thought to be carried by the activity of R5 ellipsoid-body neurons '
  '(Liu et al., 2016) and the excitability of dorsal fan-shaped body neurons (Donlea et al., 2014, 2018), which act as gain controls '
  'on the thresholds for entering and leaving sleep; a gain change of that kind acts on the landscape. By contrast, mutants of '
  'Shaker-dependent excitability (sleepless, Shᵐⁿˢ) reverse the direction of the cycle by day, and fumin (dopamine) drives it '
  'hardest (S12, S13). This suggests two separable axes: excitability and arousal signalling set the drive, the homeostat sets the '
  'depth and the routing. This is a hypothesis.', False)],
 [('Limits. ', True), ('The anatomy of recovery is post hoc and comes from one experiment (29 deprived flies) with thin hourly '
  'windows; the hourly flux was examined after the hourly branching. The controls were aroused in the same hours for an unknown '
  'reason (the device running nearby until ZT 20:02, handling at the start of the recording, age, or carry-over in cohort 1, '
  'deprived in E1), so this description rests on each deprived fly against itself before and after. E1 cannot test it, because '
  'it built no sleep debt. A pre-registered repeat should test the first-hour stall, the later overshoot and the fall in β_S, '
  'with controls housed away from the device.', False)],
]
for runs in P2[:3]: anchor = clone_after(anchor, BODY, runs)
anchor = image_after(anchor, f33)
anchor = caption_after(anchor, 'S19', 'Recovery in branching ratios, E2 (post hoc). (a, b) Hourly β_S and β_W of deprived (red) and '
  'control (blue) flies in recovery (solid), before (dashed; E1 baseline) and on later nights (dotted); grey, the first 4 h. '
  '(c) Branching ratios over ZT 20–24, pooled over flies (squares before, dots recovery, diamonds later nights). (d) The affinity '
  'as the sum of its branches; circles, A with its interval. (e) Cycle flux hour by hour (dashed before, dotted later nights). '
  'Intervals: 95%, bootstrap over flies.')
anchor = image_after(anchor, f34)
anchor = caption_after(anchor, 'S20', 'Branches of the affinity and state depths in 2-h bins over the first 6 h after deprivation, E2 '
  'deprived flies (post hoc). (a) Branches (bars; faint, before and later nights) and the affinity A (circles). (b) Recovery minus '
  'later nights (dots) and minus before (faint squares) for each branch and for A. (c) State depths relative to quiet wake, '
  'E(state) − E(Q) = −ln[n(state)/n(Q)], n = minutes in the state; lower is more occupied. (d) Cycle flux. Shaded: ZT 0–2 is light. '
  'Intervals: 95%, bootstrap over flies.')
for runs in P2[3:]: anchor = clone_after(anchor, BODY, runs)
import re
def subscripts(par):
    for r in list(par.runs):
        if not re.search(r'[βE]_[QWS]', r.text): continue
        parts = re.split(r'([βE])_([QWS])', r.text); r.text = parts[0]; prev = r
        for k in range(1, len(parts), 3):
            for txt, sub in ((parts[k], False), (parts[k + 1], True), (parts[k + 2], False)):
                if not txt: continue
                nr = copy.deepcopy(r._r); prev._r.addnext(nr); run = docx.text.run.Run(nr, par)
                run.text = txt; run.font.subscript = True if sub else None; prev = run
for par in S.paragraphs: subscripts(par)
assert not any(re.search(r'[βE]_[QWS]', par.text) is None and '_' in par.text and 'β' in par.text for par in S.paragraphs)
S.save(si_out); print('ok')
