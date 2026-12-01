# Add three post-9-November analyses to Methods V8 and the SI (no new results; text from RESULTS_LEDGER):
#  1. PRESPEC 29 Amendment A (hidden test-retest, separate fits per half)
#  2. PRESPEC 30 (long-bout sleep after deprivation, Chowdhury et al. 2023)
#  3. post hoc deprivation subset (flies 1-15 excluded)
# Usage: python3 -I update_2026_12_01.py <methods_in> <si_in> <fig_png> <methods_out> <si_out>
import sys, copy, re, docx
from docx.shared import Emu

m_in, s_in, fig, m_out, s_out = sys.argv[1:6]

def clone_after(anchor, text, template=None):
    """New paragraph after `anchor`, with the paragraph and first-run formatting of `template` (default `anchor`)."""
    tpl = template if template is not None else anchor
    new = copy.deepcopy(tpl._p)
    for r in list(new):
        if r.tag != docx.oxml.ns.qn('w:pPr'):
            new.remove(r)
    anchor._p.addnext(new)
    p = docx.text.paragraph.Paragraph(new, anchor._parent)
    run = p.add_run(text)
    if tpl.runs and tpl.runs[0]._r.rPr is not None:
        run._r.insert(0, copy.deepcopy(tpl.runs[0]._r.rPr))
    return p

def find(doc, start):
    hits = [p for p in doc.paragraphs if p.text.startswith(start)]
    assert len(hits) == 1, (start, len(hits))
    return hits[0]

def replace_in_runs(p, old, new):
    """Replace text inside a single run (asserts it is not split across runs)."""
    for r in p.runs:
        if old in r.text:
            r.text = r.text.replace(old, new)
            return
    raise AssertionError(('not in one run', old))

# ---------------------------------------------------------------- Methods
M = docx.Document(m_in)

p41 = find(M, 'Differences between flies.')
replace_in_runs(p41,
    'The same test–retest on hidden-level flux is not reported: each fly’s model is fitted to its whole record, which couples the two halves.'
    if 'fitted to its whole record' in p41.text and '’s model' in p41.text else
    "The same test–retest on hidden-level flux is not reported: each fly's model is fitted to its whole record, which couples the two halves.",
    'For hidden-level flux a model fitted to the whole record would couple the two halves, so each fly was fitted '
    'twice, once to days 0 and 2 and once to days 1 and 3, with the minutes of the other days treated as missing '
    '(the likelihood sums over them, so no transition is assumed across a gap); the flux of each half was averaged '
    'over 200 posterior paths drawn from that half’s own fit, and the two halves share nothing but the fly. Flies with '
    'a degenerate fit in either half were excluded. The hidden-level tests fixed in advance were sleepless and '
    'Shᵐⁿˢ in the light phase (Holm correction over the two); a positive hidden-level correlation with null '
    'observed tests was to be read as consistency of each fly’s rate, not as subgroups.')

p147 = find(M, 'CS males (n = 26) were recorded for 9.5 days')
pl = clone_after(p147,
    'Long sleep bouts. Recovery sleep after deprivation is carried mainly by long sleep bouts (Chowdhury et al., 2023). '
    'This analysis was specified after the analysis above was known, but before any bout-level quantity had been '
    'computed from these recordings. Sleep in bouts lasting at least 25 min (and, as a fixed second criterion, at '
    'least 30 min) was summed per fly and day (ZT 0–24; a bout crossing midnight was split at midnight, and a bout’s '
    'duration and its entry and exit routes were assigned to the day on which it began). The primary readout was '
    'long-bout sleep on the first recovery day, contrasted with the baseline days and with the same placebo contrast '
    'as above; a rebound was to be claimed only if the change was positive by a Wilcoxon signed-rank test and exceeded '
    'the placebo change by a paired Wilcoxon test. Eight secondary readouts were tested against the placebo change '
    '(Holm correction over eight): long-bout sleep on the second and third recovery days, the 30-min criterion, the '
    'share of sleep in long bouts, the mean duration of all sleep bouts, long-bout sleep in ZT 0–6, the fraction of '
    'long bouts ending in active wake, and the fraction entered from quiet wake.')
clone_after(pl,
    'Post hoc subset. After both analyses were complete, the experimenter reported that the beam-break recordings of '
    'flies 1–15 were probably faulty, for technical reasons. Both analyses were therefore repeated, with the code '
    'unchanged, on the 13 remaining flies (positions 18–26 and 28–31). Because the exclusion was decided after the '
    'results were known, the subset analysis is reported as post hoc.')

refs = [p for p in M.paragraphs if p.text.startswith('Benjamini Y, Hochberg Y (1995)')]
assert len(refs) == 1
after = refs[0]
# keep the reference list alphabetical: insert after the last reference that sorts before "Chowdhury"
started = False
for p in M.paragraphs:
    if p is refs[0] or p._p is refs[0]._p:
        started = True
    if started and p.text.strip() and p.text < 'Chowdhury' and not p.style.name.startswith('Heading'):
        after = p
    if started and p.text > 'Chowdhury':
        break
clone_after(after,
    'Chowdhury B, Abhilash L, Ortega A, Liu S, Shafer OT (2023) Homeostatic control of deep sleep and molecular '
    'correlates of sleep pressure in Drosophila. eLife 12:e91355.')
M.save(m_out)

# ---------------------------------------------------------------- SI
S = docx.Document(s_in)

# renumber Figs. S14-S16 -> S15-S17 (a new figure enters section S8, before the silencing figure)
for p in S.paragraphs:
    for r in p.runs:
        if re.search(r'S1[4-6]\b', r.text):
            r.text = re.sub(r'(Figs?\. S)1([4-6])\b', lambda m: m.group(1) + '1' + str(int(m.group(2)) + 1), r.text)

dep = find(S, '26 CS males, 9 h of deprivation')
replace_in_runs(dep, 'A repeat with undeprived controls recorded in parallel is needed.',
                'A repeat with undeprived and yoked controls recorded in parallel is needed.')

lb = clone_after(dep,
    'Long sleep bouts (pre-registered). In flies, recovery sleep is carried by long bouts, and was seen most clearly '
    'against yoked controls (Chowdhury et al., 2023). Sleep in bouts of at least 25 min rose on the first recovery '
    'day by a median of 144 min (p = 0.022), but it also rose by 101 min between baseline days, without deprivation; '
    'the excess over that drift was −29 min (paired p = 0.75). None of eight secondary readouts differed from the '
    'drift (Holm ≥ 0.67): long-bout sleep on the second and third recovery days, the 30-min criterion, the share of '
    'sleep in long bouts, the mean bout duration, long-bout sleep in the recovery morning, and the routes into and '
    'out of long bouts. The drift is itself a drift of long bouts: over the three baseline days, long-bout sleep rose '
    'from 565 to 633 to 709 min per day (medians), its share of sleep from 0.64 to 0.73, and the mean bout duration '
    'from 22.7 to 27.2 min. The first recovery day (771 min) lies below the baseline trend extended (about 850 min), '
    'not above it (Fig. S14). Without undeprived and yoked flies recorded in parallel, this is weak evidence against '
    'a rebound.')

img_tpl = [p for p in S.paragraphs if p.paragraph_format.alignment is not None and not p.text.strip()
           and p._p.xpath('.//w:drawing')][0]
ip = copy.deepcopy(img_tpl._p)
for r in list(ip):
    if r.tag != docx.oxml.ns.qn('w:pPr'):
        ip.remove(r)
lb._p.addnext(ip)
ipara = docx.text.paragraph.Paragraph(ip, lb._parent)
ipara.add_run().add_picture(fig, width=Emu(5760720))

cap_tpl = find(S, 'Fig. S15. Constitutive Kir2.1 silencing')   # renumbered above
cap = copy.deepcopy(cap_tpl._p)
ip.addnext(cap)
cpar = docx.text.paragraph.Paragraph(cap, lb._parent)
cpar.runs[0].text = 'Fig. S14. '
cpar.runs[1].text = ('Long-bout sleep after 9 h of deprivation (26 CS males). (a) Sleep per day in bouts of at least '
    '25 min (blue) and in all bouts of at least 5 min (grey); thin lines, single flies; thick lines, medians; shaded, '
    'the deprivation night (ZT 15–24). Days are numbered from 0: days 0–2 are baseline, day 3 the deprivation day and '
    'day 4 the first recovery day. (b) Per fly, the change in long-bout sleep after deprivation (day 4 against days '
    '0–2) against the change between baseline days (day 2 against days 0–1). Points above the diagonal would indicate '
    'recovery beyond the drift.')
for r in cpar.runs[2:]:
    r._r.getparent().remove(r._r)

clone_after(cpar,
    'Post hoc: excluding suspect recordings. After these analyses, the experimenter reported that the recordings of '
    'flies 1–15 were probably faulty, for technical reasons. Repeating both analyses unchanged on the remaining 13 '
    'flies changed no conclusion. Morning sleep rose after deprivation (+37 min, 95% interval +3 to +59 min, '
    'p = 0.027); observable current, flux and entropy production did not change beyond the drift (paired p 0.50–0.95); '
    'and long-bout sleep rose by 35 min against a drift of 101 min (excess −80 min, p = 0.38; all secondary readouts '
    'Holm = 1). Falling asleep directly from active wake became more likely (×1.59), but as much as between baseline '
    'days (×1.36). Two readouts moved beyond the drift without surviving correction: falling asleep from quiet wake '
    '(+0.26 beyond the drift, p = 0.009, Holm 0.054) and wake activity in the recovery morning (−0.033, against 0.000 '
    'between baseline days; p = 0.043, uncorrected, a readout added after the first analysis). With 13 flies these are '
    'hypotheses for a controlled experiment, not results.', template=dep)

rt = find(S, 'Are there forward-running and backward-running flies')
clone_after(rt,
    'At the hidden level, each fly was fitted separately to the two halves of its record (Methods). In the light '
    'phase the test–retest correlation was +0.17 in sleepless (p = 0.11, Holm 0.11) and +0.27 in Shᵐⁿˢ (p = 0.019, '
    'Holm 0.038; pre-registered, 6 sleepless flies with a degenerate fit excluded). In Shᵐⁿˢ, a fly whose hidden flux '
    'runs more strongly backward on some days tends to do so on others: the size of the daytime reversal differs '
    'between flies, but there are still no forward-running and backward-running subgroups, which the observed tests '
    'exclude. In the other blocks hidden-level correlations ranged from −0.32 to +0.39 (descriptive) and were largest '
    'at night, where the flux is larger (CS +0.39, per0 LD +0.36, Shᵐⁿˢ +0.39).')

# Sh^mns typed with a caret in the SI: use the superscript characters already used in Methods
for p in S.paragraphs:
    for r in p.runs:
        if 'Sh^mns' in r.text:
            r.text = r.text.replace('Sh^mns', 'Shᵐⁿˢ')
S.save(s_out)
print('ok')
