# SI S14 and Methods: dissipation at three window lengths (PRESPEC 34 addendum B, post hoc). No new results.
# Usage: python3 -I update_2026_12_15b.py <si_in> <methods_in> <fig35> <si_out> <methods_out>
import sys, copy, docx
from docx.shared import Emu
si_in, m_in, f35, si_out, m_out = sys.argv[1:6]; QN = docx.oxml.ns.qn
S = docx.Document(si_in)
def find(doc, start):
    h = [p for p in doc.paragraphs if p.text.startswith(start)]; assert len(h) == 1, (start, len(h)); return h[0]
def strip(p_el):
    for r in list(p_el):
        if r.tag != QN('w:pPr'): p_el.remove(r)
BODY = find(S, 'E2: a rebound paid back within the night.'); CAP = find(S, 'Fig. S20.'); IMG = CAP._p.getprevious()
def para_after(anchor, runs):
    new = copy.deepcopy(BODY._p); strip(new); anchor._p.addnext(new); p = docx.text.paragraph.Paragraph(new, anchor._parent)
    for text, bold in runs:
        r = p.add_run(text); r._r.insert(0, copy.deepcopy(BODY.runs[-1]._r.rPr)); r.bold = bold or None
    return p
txt = ('Because the S/Q/W network has a single cycle, its stationary entropy production is exactly σ = J·A, so dissipation '
 'follows the product of flux and affinity and swings more than either. With the baseline taken as the same clock minutes '
 'before deprivation and on later nights together, the 4-h window shows no change (J 0.29 → 0.31 cycles per hour, A 0.95 → '
 '1.05 nats per turn, σ 0.28 → 0.32 nats per hour). In 2-h windows all three fall in ZT 20–22 (J 0.32 → 0.08, σ 0.35 → 0.03) '
 'and rise in ZT 22–24 (J 0.24 → 0.51, A 0.81 → 1.59, σ 0.20 → 0.81). In 1-h windows the cycle stops in the first hour '
 '(J 0.36 → −0.02, A 1.28 → −0.12, σ 0.46 → 0.00) and is driven hardest two hours later (J 0.18 → 0.62, A 0.63 → 1.71, '
 'σ 0.11 → 1.06); each of these differences has an interval that excludes zero. At baseline the time average of σ over the 4 h '
 'does not depend on window length (0.28, 0.27 and 0.28 nats per hour for 4-, 2- and 1-h windows); in recovery it rises as the '
 'windows shorten (0.32, 0.42 and 0.44; recovery minus baseline in 1-h windows −0.09 to +0.58). Pooling a non-stationary '
 'period into one window averages the fluxes before dissipation is computed. Because each edge’s contribution '
 '(a − b) ln(a/b) is jointly convex in its two fluxes, pooling can only lower the apparent dissipation (the log-sum '
 'inequality), just as merging states does (Esposito, 2012). A steady baseline loses nothing by pooling; a recovering fly does.')
p = para_after(CAP, [('Dissipation at three window lengths (post hoc; Fig. S21). ', True), (txt, False)])
ip = copy.deepcopy(IMG); strip(ip); p._p.addnext(ip); ipar = docx.text.paragraph.Paragraph(ip, p._parent)
ipar.add_run().add_picture(f35, width=Emu(5760720))
cp = copy.deepcopy(CAP._p); ip.addnext(cp); cpar = docx.text.paragraph.Paragraph(cp, p._parent)
cpar.runs[0].text = 'Fig. S21. '
cpar.runs[1].text = ('Cycle flux J, affinity A and entropy production σ = J·A over the 4 h of recovery before lights-on '
 '(ZT 20:02–24), E2 deprived flies (n = 29; post hoc), computed in one 4-h window (top), two 2-h windows (middle) and four '
 '1-h windows (bottom). Red, recovery; grey, baseline (the same clock minutes before deprivation and on later nights, pooled); '
 'lines, pooled chain; bands, 95% bootstrap intervals over flies; *, the recovery − baseline interval excludes 0. Right: σ '
 'averaged over the 4 h from windows of each length.')
for r in cpar.runs[2:]: r._r.getparent().remove(r._r)
PH = find(S, 'Physical interpretation.')
old = 'and the dissipation (roughly J·A) is unchanged, so recovery sleep is not costlier on average.'
new = 'and the entropy production of the averaged chain (σ = J·A) is unchanged.'
hit = [r for r in PH.runs if old in r.text]; assert len(hit) == 1; hit[0].text = hit[0].text.replace(old, new)
PH.runs[-1].text = PH.runs[-1].text + (' Resolved hour by hour, dissipation is first suppressed and then raised, and its '
 'time average may exceed the baseline (by about 0.16 nats per hour, with an interval that includes zero); whether recovery '
 'costs extra dissipation is open.')
S.save(si_out)

Mth = docx.Document(m_in); RA = find(Mth, 'Recovery analysis (post hoc).')
plain = [r for r in RA.runs if not r.font.subscript][-1]
r = RA.add_run(' Entropy production was σ = J·A, exact for a single-cycle network at its stationary state. It was computed in '
 'windows of 4, 2 and 1 h against a baseline that pooled the before and after-recovery minutes, and its time average over the '
 '4 h was compared across window lengths.')
r._r.insert(0, copy.deepcopy(plain._r.rPr))
Mth.save(m_out); print('ok')
