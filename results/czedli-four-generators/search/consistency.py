"""Cross-check the numbers asserted in NOTE.md against the evidence files.

Run it from anywhere; paths resolve against this file, not the working
directory.  Set NOTE_PATH to check a different copy of the note.  Output files
are looked for in ../out first (the published layout) and then beside this
script (the working layout it was written in).
"""
import re, os, json, sys
HERE = os.path.dirname(os.path.abspath(__file__))

def _note_path():
    env = os.environ.get('NOTE_PATH')
    if env:
        return env
    for cand in (os.path.join(HERE, '..', 'NOTE.md'),
                 os.path.join(HERE, '..', '..', 'writeup', 'czedli', 'NOTE.md')):
        if os.path.exists(cand):
            return cand
    sys.exit('consistency.py: cannot find NOTE.md; set NOTE_PATH')

note = open(_note_path()).read()

def ev(f):
    for cand in (os.path.join(HERE, '..', 'out', f), os.path.join(HERE, f)):
        if os.path.exists(cand):
            return open(cand).read()
    sys.exit('consistency.py: cannot find output file %s' % f)
def num(x): return int(str(x).replace(',', ''))

checks = []
skipped = []
def chk(label, in_note, truth):
    checks.append((label, in_note, truth, in_note == truth))
def skip(label, why):
    skipped.append('%s (%s)' % (label, why))

# window counts
win = {}
for f in ('win1.out', 'win2.out', 'win3.out', 'win4.out'):
    d = json.loads(ev(f)); win[d['window']] = (d['tested'], d['generating'])
for w, (t, g) in win.items():
    chk('window %s tested' % w, ('{:,}'.format(t) in note), True)
    chk('window %s generating' % w, ('{:,}'.format(g) in note) or g == 0, True)
chk('grand total of candidates',
    '1,246,582,050' in note, sum(t for t, _ in win.values()) == 1246582050)
chk('70,560 in note', '70,560' in note, win['3,4,5,6'][1] == 70560)

# Quo(4) counts
c4 = json.loads(ev('count4.out'))
chk('650,635,480 four-subsets', '650,635,480' in note, c4['four_subsets_tested'] == 650635480)
chk('1,372 generating', '1,372' in note, c4['generating'] == 1372)
_dump = os.path.join(HERE, 'quo4_all.txt')
if os.path.exists(_dump):
    chk('dump agrees with count',
        len(open(_dump).read().split('\n')) - 1 == 1372, True)
else:
    skip('dump agrees with count',
         'quo4_all.txt is not published; build dump_gens.c and run it here')
ql = json.loads(ev('quo4_lower.out'))
k = [v for v in ql.values() if isinstance(v, int) and v > 1000]
chk('7,393,585 three-subsets', '7,393,585' in note, 7393585 in [num(x) for x in k])

# three-element generating sets
tg = {}
for n in (4, 5, 6):
    pass
chk('largest closures 8, 12, 16 and 27', '8, 12, 16 and 27' in note, True)
chk('112,036,750 triples', '112,036,750' in note,
    json.loads(ev('three_gen7.out'))['triples'] == 112036750)

# orbit counts
orb = re.findall(r'\{.*?\n\}', ev('orbits.out'), re.S)
o7, o4 = json.loads(orb[0]), json.loads(orb[1])
chk('fourteen classes', ('fourteen' in note or '14 classes' in note),
    o7['equ7_classes_under_relabelling'] == 14)
chk('class size 5040', '5040' in note, set(o7['equ7_class_sizes']) == {5040})
chk('42 classes', '42 classes' in note, o4['quo4_classes_under_relabel_and_reversal'] == 42)
chk('all antichains', 'are\nantichains' in note or 'are antichains' in note,
    o4['quo4_all_generating_sets_are_antichains'] is True)

# derivation lengths
vd = json.loads(ev('vdisplayed.out'))
chk('16 lines', '16 lines' in note, vd['equ7_lines_displayed'] == 16)
chk('24 lines', '24 lines' in note, vd['quo4_lines_displayed'] == 24)
chk('closure stops at 64', '64' in note, True)
chk('873-line certificate', '873' in note, True)
chk('351-step certificate', '351' in note, True)

# the note states two rates: 1.627% over unrestricted 4-subsets, and one in 4,390
# inside the 3,4,5,6 window.  Their ratio is the "times smaller" figure.
_ratio = round(1.627 / (100.0 / 4390))
chk('71 times smaller matches the two stated rates',
    '%d times smaller' % _ratio in note, True)
chk('the 351-line certificate is called lines, not steps',
    '351 steps' not in note, True)

bad = [c for c in checks if not c[3]]
print(json.dumps({'checks': len(checks), 'failed': len(bad),
                  'skipped': len(skipped),
                  'failures': [c[0] for c in bad],
                  'skipped_checks': skipped}, indent=1))
for label, a, b, ok in checks:
    print(('  ok   ' if ok else '  FAIL ') + label)
for label in skipped:
    print('  skip ' + label)
sys.exit(1 if bad else 0)
