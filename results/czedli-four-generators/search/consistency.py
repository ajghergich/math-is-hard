"""Check that the numbers printed in NOTE.md match the evidence files.

Every check here extracts a number from a *specific sentence or table row* of
the note and compares it with a value computed by one of the programs.  It does
not ask whether a string appears somewhere in the file: an earlier version did,
and that let four fabricated figures through, because each of them still
appeared elsewhere in the note.

Run from anywhere; paths resolve against this file, not the working directory.
Set NOTE_PATH to check a different copy.  Output files are looked for in ../out
first (the published layout), then beside this script (the working layout).
Exits nonzero if any check fails.
"""
import re, os, json, sys

HERE = os.path.dirname(os.path.abspath(__file__))

def _note_path():
    env = os.environ.get('NOTE_PATH')
    if env:
        return env
    for c in (os.path.join(HERE, '..', 'NOTE.md'),
              os.path.join(HERE, '..', '..', 'writeup', 'czedli', 'NOTE.md')):
        if os.path.exists(c):
            return c
    sys.exit('consistency.py: cannot find NOTE.md; set NOTE_PATH')

NOTE = open(_note_path()).read()

def ev(f):
    for c in (os.path.join(HERE, '..', 'out', f), os.path.join(HERE, f)):
        if os.path.exists(c):
            return open(c).read()
    sys.exit('consistency.py: cannot find output file %s' % f)

def js(f):
    return json.loads(ev(f))

def cert(f):
    for c in (os.path.join(HERE, '..', 'certificates', f), os.path.join(HERE, f)):
        if os.path.exists(c):
            return json.load(open(c))
    sys.exit('consistency.py: cannot find certificate %s' % f)

checks, skipped = [], []
def chk(label, found, expected):
    checks.append((label, found, expected, found == expected))
def skip(label, why):
    skipped.append('%s (%s)' % (label, why))

def n(x):
    """The integer written in x, commas allowed.  None if x is None."""
    return None if x is None else int(str(x).replace(',', ''))

def grab(label, pattern, group=1):
    """Pull one number out of the note by a pattern that pins its context.
    A pattern that does not match, or matches more than once, is itself a
    failure: the sentence it was written against has moved or been duplicated."""
    ms = re.findall(pattern, NOTE)
    chk('%s: located in the note' % label, len(ms), 1)
    if len(ms) != 1:
        return None
    m = ms[0]
    return n(m[group - 1] if isinstance(m, tuple) else m)

# ---------------------------------------------------------------- §2.6 windows
win = {}
for f in ('win1.out', 'win2.out', 'win3.out', 'win4.out'):
    d = js(f)
    win[d['window']] = (d['tested'], d['generating'])

for w, (tested, gen) in sorted(win.items()):
    row = w.replace(',', ', ')
    pat = r'\| %s \| ([\d,]+) \| ([\d,]+) \|' % re.escape(row)
    chk('window %s tested' % w, grab('window %s row' % w, pat, 1), tested)
    ms = re.findall(pat, NOTE)
    chk('window %s generating' % w, n(ms[0][1]) if len(ms) == 1 else None, gen)

chk('grand total of candidates',
    grab('grand total', r'([\d,]+) candidates tested'),
    sum(t for t, _ in win.values()))
chk('witnesses in the 3,4,5,6 window',
    grab('70,560 sentence', r'The ([\d,]+) are fewer than they look'),
    win['3,4,5,6'][1])

# ------------------------------------------------------------- §3.2 Quo(4) census
c4 = js('count4.out')
chk('four-subsets of Quo(4)',
    grab('census sentence, total', r'Of the ([\d,]+) four-element subsets of'),
    c4['four_subsets_tested'])
chk('generating four-subsets',
    grab('census sentence, generating', r'four-element subsets of `Quo\(4\)`, exactly ([\d,]+)\s*\n?generate'),
    c4['generating'])

ql = js('quo4_lower.out')
chk('three-subsets of Quo(4)',
    grab('Corollary 2 sentence', r'we closed all ([\d,]+) three-element subsets'),
    ql['three_subsets_tested'])
chk('largest three-subset closure',
    grab('largest closure sentence', r'largest closure any of them reaches has (\d+) elements'),
    ql['largest_closure'])

# ------------------------------------------------------- §2.5 three-element sets
tg7 = js('three_gen7.out')
chk('Equ(7) triples',
    grab('112,036,750 sentence', r'that is all\s*\n?([\d,]+) ways to pick three'),
    tg7['triples'])
chk('largest Equ(7) triple closure',
    grab('closures list', r'being 8, 12, 16 and (\d+)'),
    tg7['largest_closure'])

# --------------------------------------------------------------- orbit counts
orb = re.findall(r'\{.*?\n\}', ev('orbits.out'), re.S)
o7, o4 = json.loads(orb[0]), json.loads(orb[1])
chk('Equ(7) classes under relabelling',
    grab('fourteen classes', r'the ([\d,]+) fall into exactly 14'),
    o7['equ7_generating_sets'])
chk('Equ(7) class size',
    grab('class size', r'each of the full size (\d+)'),
    o7['equ7_class_sizes'][0])
chk('Equ(7) class count stated as fourteen',
    'fourteen' in NOTE and o7['equ7_classes_under_relabelling'] == 14, True)
chk('Quo(4) classes',
    grab('42 classes', r'the 1,372 fall into (\d+) classes'),
    o4['quo4_classes_under_relabel_and_reversal'])
chk('Quo(4) sets are all antichains', o4['quo4_all_generating_sets_are_antichains'], True)

# ----------------------------------------------------------------- closures
vn = js('vnote_final.out')
chk('Quo(4) size',
    grab('355 closure', r'`\{R₁, R₂, R₃, R₄\}` under binary meet and join has (\d+) elements'),
    vn['Quo4_size'])
chk('Equ(7) size',
    grab('877 closure', r'`\{μ₁, μ₂, μ₃, μ₄\}` under binary meet and join has (\d+) elements'),
    vn['Equ7_size'])

vd = js('vdisplayed.out')
chk('Equ(7) displayed lines', grab('16 lines', r'(\d+) lines for the first'), vd['equ7_lines_displayed'])
chk('Quo(4) displayed lines', grab('24 lines', r'(\d+) for the second'), vd['quo4_lines_displayed'])

# --------------------------------------------------------------- certificates
chk('Quo(4) certificate length',
    grab('351 lines', r'The machine certificate here runs to ([\d,]+) lines'),
    len(cert('quo4_cert.json')['steps']))
chk('Equ(7) certificate length',
    grab('873 lines', r'one operation — runs to ([\d,]+) lines'),
    len(cert('equ7_cert.json')['steps']))

# ------------------------------------------------------- §4 sampling controls
vc = js('verify_c.txt')
hits, draws, pct = vc['equ7_random4subsets']
chk('sampling hits', grab('976 of 60,000', r'([\d,]+)\s*\n?\s*of 60,000 samples'), hits)
chk('sampling draws', grab('60,000 draws', r'of ([\d,]+) samples, which is'), draws)
_rate = re.findall(r'which is (1\.\d+)%', NOTE)
chk('sampling rate: located in the note', len(_rate), 1)
chk('sampling rate', float(_rate[0]) if len(_rate) == 1 else None, pct)
chk("Czedli's Equ(4) count", grab('50 sets', r'([\d,]+) four-element generating sets of\s*\n?\s*`Equ\(4\)`'), vc['equ4_num_4gen_sets'])
chk("Czedli's Equ(5) count", grab('5,305 sets', r'and ([\d,]+) of `Equ\(5\)`'), vc['equ5_num_4gen_sets'])

# the two stated rates must be consistent with the stated factor
_r = re.findall(r'which is 1\.627%', NOTE)
_w = re.findall(r'one candidate\s*\n?in ([\d,]+)', NOTE)
_f = re.findall(r'about\s*\n?\s*(\d+) times smaller', NOTE)
if _r and _w and _f:
    chk('the "times smaller" factor matches the two stated rates',
        int(_f[0]), round(pct / (100.0 / n(_w[0]))))
else:
    chk('the three rate figures are all present',
        '%d/%d/%d' % (len(_r), len(_w), len(_f)), '1/1/1')

# ------------------------------------------------------------- §2.7 eligibility
try:
    el = js('eligible.out')
    _none = re.findall(r'choices of `\{u, v\}`, none works', NOTE)
    chk('the note says no role assignment works', len(_none), 1)
    chk('the note says 21 point pairs were tried',
        grab('21 pairs', r'all (\d+)\s*\n?choices of `\{u, v\}`'), 21)
    chk('eligible assignments for our witness',
        len(el['witness_eligible_assignments']), 0)
    chk("eligible assignments for Czedli's six-point system",
        grab('44 combinations', r'gives ([\d,]+) role-and-pair combinations'),
        el['czedli_lemma25_eligible_count'])
except SystemExit:
    skip('eligibility counts', 'eligible.out not present; run search/eligible.py')

# --------------------------------------------------------------------- report
bad = [c for c in checks if not c[3]]
print(json.dumps({'checks': len(checks), 'failed': len(bad), 'skipped': len(skipped),
                  'failures': [{'check': c[0], 'note_says': c[1], 'evidence_says': c[2]} for c in bad],
                  'skipped_checks': skipped}, indent=1))
for label, found, expected, ok in checks:
    print(('  ok   ' if ok else '  FAIL ') + label +
          ('' if ok else '  (note %r vs evidence %r)' % (found, expected)))
for label in skipped:
    print('  skip ' + label)
sys.exit(1 if bad else 0)
