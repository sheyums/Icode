# Methods: controlled deprivation (PRESPEC 31 + Amendments A, B) and the post hoc recovery analysis (PRESPEC 32-34);
# six references; Wiggin et al. 2020 removed as support (Sheyum, 2026-12-14). No new results.
# Usage: python3 -I update_methods_2026_12_15.py <methods_in> <methods_out>
import sys, copy, re, docx
m_in, m_out = sys.argv[1:3]; M = docx.Document(m_in); QN = docx.oxml.ns.qn

def find(start):
    h = [p for p in M.paragraphs if p.text.startswith(start)]; assert len(h) == 1, (start, len(h)); return h[0]

def clone_after(anchor, template, text):
    new = copy.deepcopy(template._p)
    for r in list(new):
        if r.tag != QN('w:pPr'): new.remove(r)
    anchor._p.addnext(new); p = docx.text.paragraph.Paragraph(new, anchor._parent); run = p.add_run(text)
    if template.runs and template.runs[0]._r.rPr is not None: run._r.insert(0, copy.deepcopy(template.runs[0]._r.rPr))
    return p

def subscripts(par):
    for r in list(par.runs):
        if not re.search(r'[βE]_[QWSi]', r.text): continue
        parts = re.split(r'([βE])_([QWSi])', r.text); r.text = parts[0]; prev = r
        for k in range(1, len(parts), 3):
            for txt, sub in ((parts[k], False), (parts[k + 1], True), (parts[k + 2], False)):
                if not txt: continue
                nr = copy.deepcopy(r._r); prev._r.addnext(nr); run = docx.text.run.Run(nr, par); run.text = txt
                run.font.subscript = True if sub else None; prev = run

BODY = find('CS males (n = 26) were recorded for 9.5 days')
anchor = find('Post hoc subset.')
T = [
 'Controlled deprivation: design. Two further experiments used undisturbed controls recorded in parallel. CS males were '
 'loaded in two cohorts (32 and 31 flies), kept in LD 12:12 and recorded at 1-s resolution; the cohorts were swapped between '
 'the experiments, and a fly kept its monitor position, so each fly could be followed across both. In experiment 1, cohort 1 '
 '(30 flies recorded) was deprived during ZT 15–24 of the third night with the sleep deprivator (above), and cohort 2 (31 flies) '
 'was the control; recovery began at the next ZT 0. In experiment 2, cohort 2 (29 flies recorded) was deprived by about 3.5 h of '
 'continuous agitation, without pauses, and cohort 1 (28 flies with records in both experiments) was the control; recording '
 'began about 1 h before deprivation ended. The two experiments were weighed equally: experiment 1 has its own baseline but an '
 'intermittent deprivation, experiment 2 a continuous deprivation but no baseline of its own. The weight each carries in the '
 'reading was fixed in advance to follow its measured rebound, not any cycle result.',
 'Controlled deprivation: timing and records. Light transitions were located from the control flies only, as the largest rise '
 'in group-mean activity (fraction of seconds with a count, 1-min bins; mean of the next 10 min minus the previous 10 min) within '
 '90 min of each expected transition. Experiment 1 began at ZT 0 (every lights-off at the expected minute; two lights-on 50–57 min '
 'early, the flies’ morning anticipation). Experiment 2 began at ZT 18:51 (four transitions agreed to within 2 min). The end '
 'of deprivation in experiment 2 was the last minute, within the first 3 h, in which the deprived flies’ mean activity exceeded '
 'three times that of the controls (ZT 20:02). Experiment 2 records were placed on the ZT clock by prepending missing time. The '
 'death rule was applied to each record. Symbols were assigned as above, with each fly’s light and dark wake references taken '
 'from its experiment-1 record up to ZT 15 of the third day, so that the deprivation night never set the Q/W threshold, and applied '
 'to both of its records. Deprivation windows were excluded from every readout except the measures of sleep during deprivation.',
 'Controlled deprivation: contrasts. For each readout and window, a fly’s change was its value in the recovery window minus '
 'its value in the same clock window on its own experiment-1 baseline days: days 1–3 for windows within ZT 0–15, days 1–2 for '
 'windows overlapping ZT 15–24, because the third night was cohort 1’s deprivation night. Ratio readouts were computed on '
 'the pooled minutes or bouts of the baseline days, amounts as means per day. Deprived and control changes were compared by '
 'two-sided Mann–Whitney tests, with Cliff’s delta and a bootstrap interval of the difference in medians (2000 resamples within '
 'groups). Windows were defined by time since deprivation: the first hours of recovery (experiment 1, ZT 0–6; experiment 2, '
 'ZT 20:02–24), ZT 0–6 of the first light phase after deprivation, and the first and second whole days after it. In each '
 'experiment the same families were tested: a gate (sleep in the first hours of recovery, deprived change above control change); '
 'homeostasis (long-bout sleep and mean bout duration on the first day, sleep in ZT 0–6; Holm over three); the cycle (cobs, Jcycle '
 'and entropy production in ZT 0–6; Holm over three); the two readouts suggested by the post hoc subset above, each with its '
 'predicted direction (quiet wake → sleep probability higher, wake activity lower, in ZT 0–6; Holm over two); and ten secondary '
 'readouts (long-bout sleep on the second day, the 30-min criterion, the long-bout share, long-bout exit and entry routes and the '
 'other five transition probabilities; Holm over ten). In experiment 1, sleep lost per deprived fly (mean sleep in ZT 15–24 of '
 'baseline nights minus sleep during deprivation) was related to its changes by Spearman correlation. The design, readouts and '
 'decision rules, and two amendments made before any computation, were committed before the recordings were analysed.',
 'Recovery analysis (post hoc). After the results above were known, recovery in experiment 2 was described further. Because '
 'the probability per minute of leaving a state is close to the reciprocal of its mean dwell, it changes whenever bouts lengthen. '
 'Routing was therefore described by branching ratios, the share of a state’s exits that go one way: β_Q = Q→S/(Q→S + Q→W), '
 'β_W = W→S/(W→S + W→Q) and β_S = S→W/(S→W + S→Q), from minute transition counts. The cycle affinity can be written exactly as '
 'A = logit β_Q + logit β_S − logit β_W, because the escape rates cancel in the ratio of the forward and backward products, so '
 'the affinity depends on branching alone. State depths relative to quiet wake were E_i − E_Q = −ln(n_i/n_Q), with n the minutes '
 'spent in each state, and Jcycle was taken from the stationary state of the chain. Counts were pooled over the flies of a group, '
 'with 95% intervals from a bootstrap over flies (2000 resamples; 1000 for hourly values). Each deprived fly’s recovery '
 'window was compared with the same clock minutes before deprivation (its experiment-1 baseline) and after recovery (the later '
 'whole days of the same recording). Windows were the 4 h before lights-on (ZT 20:02–24), each hour, and three 2-h bins over the '
 'first 6 h (ZT 20:02–22, 22–24 and 0–2; the after-recovery reference for ZT 0–2 used the second following day). These '
 'analyses are descriptive; p values are given for orientation only.',
]
for t in T: anchor = clone_after(anchor, BODY, t); subscripts(anchor)

# Wiggin et al. 2020: remove as support
for p in M.paragraphs:
    for r in p.runs:
        if ' and processes visible only in transition probabilities (Wiggin et al., 2020)' in r.text:
            r.text = r.text.replace(' and processes visible only in transition probabilities (Wiggin et al., 2020)', '')
assert not any('Wiggin et al., 2020' in p.text for p in M.paragraphs), 'Wiggin citation split across runs'
for p in M.paragraphs:
    if p.text.startswith('Wiggin TD, Goodwin PR'): p._p.getparent().remove(p._p)

REFS = ['Borbély AA (1982) A two process model of sleep regulation. Hum Neurobiol 1:195–204.',
        'Daan S, Beersma DGM, Borbély AA (1984) Timing of human sleep: recovery process gated by a circadian pacemaker. Am J Physiol 246:R161–R183.',
        'Donlea JM, Pimentel D, Miesenböck G (2014) Neuronal machinery of sleep homeostasis in Drosophila. Neuron 81:860–872.',
        'Donlea JM, Pimentel D, Talbot CB, Kempf A, Omoto JJ, Hartenstein V, Miesenböck G (2018) Recurrent circuitry for balancing sleep need and sleep. Neuron 97:378–389.',
        'Huber R, Hill SL, Holladay C, Biesiadecki M, Tononi G, Cirelli C (2004) Sleep homeostasis in Drosophila melanogaster. Sleep 27:628–639.',
        'Liu S, Liu Q, Tabuchi M, Wu MN (2016) Sleep drive is encoded by neural plastic changes in a dedicated circuit. Cell 165:1347–1360.']
head = find('References'); refs = []; started = False
for p in M.paragraphs:
    if p._p is head._p: started = True; continue
    if started and p.text.strip(): refs.append(p)
key = lambda s: s.lower()
for ref in REFS:
    prev = None
    for p in refs:
        if p.text[:1].isupper() and key(p.text) < key(ref): prev = p
    new = clone_after(prev, refs[0], ref); refs.insert(refs.index(prev) + 1, new)
M.save(m_out); print('ok')
