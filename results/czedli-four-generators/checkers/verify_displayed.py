"""Parse the two derivation blocks straight out of NOTE.md and check every line.

Nothing here reads quo4_lines.json or any other transcription: the input is the
note's own displayed text, which is what a reader checks.
"""
import re, sys, json, itertools, os

# resolve the note relative to THIS file, so the checker works from any cwd
HERE = os.path.dirname(os.path.abspath(__file__))
NOTE = os.environ.get('NOTE_PATH') or os.path.join(HERE, '..', '..', 'writeup', 'czedli', 'NOTE.md')
src = open(NOTE).read()
out = {}

# ---------- quasiorders, as sets of ordered pairs ----------
P4 = range(4)
def qclose(pairs):
    R = set(pairs) | {(i, i) for i in P4}
    while True:
        new = {(a, d) for (a, b) in R for (c, d) in R if b == c} - R
        if not new: return frozenset(R)
        R |= new
def qstr(R):
    return ','.join(sorted('%d%d' % (a+1, b+1) for a, b in R if a != b))
def parse_q(txt):
    if txt == '{}': return qclose([])
    return qclose([(int(t[0])-1, int(t[1])-1) for t in txt.strip('{}').split(',')])

GEN = {
 'R₁': '21,24,31,41,42',
 'R₂': '12,21,34,43',
 'R₃': '13,14,23,41,43',
 'R₄': '12,13,14,32,34',
}
gens = {k: parse_q('{'+v+'}') for k, v in GEN.items()}

# pull the 24-line block: the one whose first line starts " 1.  {12,34}"
blocks = re.findall(r'```\n(.*?)```', src, re.S)
q_block = [b for b in blocks if b.lstrip().startswith('1.  {12,34}')]
assert len(q_block) == 1, 'expected exactly one Quo(4) derivation block, got %d' % len(q_block)
lines = [l for l in q_block[0].split('\n') if l.strip()]
out['quo4_lines_displayed'] = len(lines)

have = {}      # line number -> element
errors = []
for l in lines:
    m = re.match(r'\s*(\d+)\.\s+(\{[^}]*\})\s+=\s+(\S+)\s+([∧∨])\s+(\S+)', l)
    if not m:
        errors.append('unparsable: ' + l); continue
    n, res, lhs, op, rhs = int(m.group(1)), m.group(2), m.group(3), m.group(4), m.group(5)
    def resolve(tok):
        if tok in gens: return gens[tok]
        mm = re.match(r'\((\d+)\)$', tok)
        if mm:
            k = int(mm.group(1))
            if k >= n: return 'FORWARD'      # must reference an EARLIER line
            if k not in have: return 'MISSING'
            return have[k]
        return 'UNKNOWN'
    A, B = resolve(lhs), resolve(rhs)
    if isinstance(A, str) or isinstance(B, str):
        errors.append('line %d: bad reference %s / %s (%s, %s)' % (n, lhs, rhs, A, B)); continue
    got = frozenset(A & B) if op == '∧' else qclose(A | B)
    want = parse_q(res)
    if got != want:
        errors.append('line %d: %s %s %s gives %s, not %s' % (n, lhs, op, rhs, '{'+qstr(got)+'}', res))
    have[n] = want
out['quo4_line_errors'] = errors
out['quo4_all_displayed_lines_correct'] = not errors

# the four starred atoms, read off the displayed ★ marks
starred = [int(re.match(r'\s*(\d+)\.', l).group(1)) for l in lines if '★' in l]
out['quo4_starred_lines'] = starred
atoms = [have[n] for n in starred if n in have]
def is_equ_atom(R):
    # exactly the four loops plus one mutual pair, i.e. a genuine atom of Equ(4)
    off = [(a, b) for (a, b) in R if a != b]
    return (len(R) == 6 and len(off) == 2
            and all((b, a) in R for (a, b) in off))
out['quo4_starred_are_atoms'] = [is_equ_atom(a) for a in atoms]
# the test must reject a one-way pair of arrows of the same size
out['quo4_atom_test_rejects_one_way'] = not is_equ_atom(
    frozenset({(0,0),(1,1),(2,2),(3,3),(0,1),(2,3)}))
out['quo4_starred_elements'] = ['{'+qstr(a)+'}' for a in atoms]
# do they generate Equ(4)?
def close_q(seed):
    S = set(seed)
    frontier = list(S)
    while frontier:
        x = frontier.pop()
        for y in list(S):
            for z in (frozenset(x & y), qclose(x | y)):
                if z not in S: S.add(z); frontier.append(z)
    return S
cl = close_q(atoms)
out['quo4_starred_closure_size'] = len(cl)
out['quo4_starred_closure_is_Equ4'] = len(cl) == 15 and all(
    all((b, a) in R for (a, b) in R) for R in cl)

# ---------- partitions ----------
def pclose_blocks(spec):
    return frozenset(frozenset(int(c)-1 for c in b) for b in spec.split(';'))
def pmeet(x, y):
    return frozenset(filter(None, (a & b for a in x for b in y)))
def pjoin(x, y):
    par = {}
    def find(a):
        while par.get(a, a) != a: a = par[a]
        return a
    for blk in list(x) + list(y):
        bl = list(blk)
        for e in bl[1:]:
            ra, rb = find(bl[0]), find(e)
            if ra != rb: par[rb] = ra
    g = {}
    for i in range(7): g.setdefault(find(i), set()).add(i)
    return frozenset(frozenset(v) for v in g.values())

MU = {'μ₁': '137;26;45', 'μ₂': '12;36;4;57', 'μ₃': '1;25;34;6;7', 'μ₄': '14;2;3;5;6;7'}
mus = {k: pclose_blocks(v) for k, v in MU.items()}
# the Equ(7) derivation is displayed as five "Step" blocks; take every code
# block whose lines are numbered derivation lines, in document order
plines = []
for b in blocks:
    ls = [l for l in b.split('\n') if l.strip()]
    if ls and all(re.match(r'\s*\d+\.\s+eq\(', l) for l in ls):
        plines += ls
nums = [int(re.match(r'\s*(\d+)\.', l).group(1)) for l in plines]
assert nums == list(range(1, len(nums) + 1)), 'derivation lines out of order: %s' % nums
out['equ7_lines_displayed'] = len(plines)
phave = {}; perrors = []
for l in plines:
    m = re.match(r'\s*(\d+)\.\s+eq\(([^)]*)\)\s+=\s+(\S+)\s+([∧∨])\s+(\S+)', l)
    if not m:
        perrors.append('unparsable: ' + l); continue
    n, res, lhs, op, rhs = int(m.group(1)), m.group(2), m.group(3), m.group(4), m.group(5)
    def rp(tok):
        if tok in mus: return mus[tok]
        mm = re.match(r'\((\d+)\)$', tok)
        if mm:
            k = int(mm.group(1))
            if k >= n or k not in phave: return 'BAD'
            return phave[k]
        return 'BAD'
    A, B = rp(lhs), rp(rhs)
    if isinstance(A, str) or isinstance(B, str):
        perrors.append('line %d: bad reference %s / %s' % (n, lhs, rhs)); continue
    got = pmeet(A, B) if op == '∧' else pjoin(A, B)
    want = pclose_blocks(res)
    if got != want:
        perrors.append('line %d: wrong, got %s' % (n, sorted(sorted(b) for b in got)))
    phave[n] = want
out['equ7_line_errors'] = perrors
out['equ7_all_displayed_lines_correct'] = not perrors
pstar = [int(re.match(r'\s*(\d+)\.', l).group(1)) for l in plines if '★' in l]
out['equ7_starred_lines'] = pstar
patoms = [phave[n] for n in pstar if n in phave]
out['equ7_starred_count'] = len(patoms)
out['equ7_starred_all_atoms'] = all(sorted(len(b) for b in p) == [1,1,1,1,1,2] for p in patoms)
# closure of the starred atoms
S = set(patoms); fr = list(S)
while fr:
    x = fr.pop()
    for y in list(S):
        for z in (pmeet(x, y), pjoin(x, y)):
            if z not in S: S.add(z); fr.append(z)
out['equ7_starred_closure_size'] = len(S)
# the cycle the note names
cyc = [1,3,4,6,2,5,7]
edges = {frozenset((cyc[i]-1, cyc[(i+1) % 7]-1)) for i in range(7)}
got_edges = {frozenset(b) for p in patoms for b in p if len(b) == 2}
out['equ7_starred_match_named_cycle'] = edges == got_edges

print(json.dumps(out, indent=1, default=str))
