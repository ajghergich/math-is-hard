"""Parse the two derivation blocks straight out of NOTE.md and check every line.

Nothing here reads quo4_lines.json or any other transcription: the input is the
note's own displayed text, which is what a reader checks.

How a printed answer is read.  The arrows are taken LITERALLY, exactly as the
note prints them, plus the diagonal that every quasiorder must contain.  No
transitive closure is applied to a parsed answer.  An earlier version closed the
stated answer while parsing it, so an answer with an arrow missing still passed:
the closure quietly put the arrow back.  Here the parsed answer is compared to
the recomputed meet or join for EQUALITY, transitivity of the printed answers is
a separate named check, and only a computed join may add arrows.

Every failed check makes the process exit nonzero.  Set NOTE_PATH to point the
checker at a particular note; otherwise it looks beside this file.
"""
import re, sys, json, os

# ---------- locate the note ----------
HERE = os.path.dirname(os.path.abspath(__file__))
NOTE = os.environ.get('NOTE_PATH')
if not NOTE:
    for cand in (os.path.join(HERE, '..', '..', 'writeup', 'czedli', 'NOTE.md'),
                 os.path.join(HERE, '..', 'NOTE.md')):
        if os.path.exists(cand):
            NOTE = cand
            break
if not NOTE or not os.path.exists(NOTE):
    sys.stderr.write('verify_displayed.py: no NOTE.md found; set NOTE_PATH\n')
    sys.exit(2)
src = open(NOTE).read()

out = {}
CHECKS = {}          # name -> pass/fail; every one of these must come out true


def check(name, value):
    """Record a value that is also a pass/fail gate on the exit status."""
    out[name] = value
    if isinstance(value, bool):
        CHECKS[name] = value
    elif isinstance(value, (list, tuple)):
        CHECKS[name] = bool(value) and all(bool(v) for v in value)
    else:
        raise TypeError('check(%r) needs a bool or a list of bools' % name)
    return value


def record(name, value):
    """Record a value that is reported but is not itself a gate."""
    out[name] = value
    return value


LABEL_RE = re.compile(r'at\((\d+),\s*(\d+)\)')

# =========================  Quo(4), section 3.3  =========================
P4 = range(4)
DIAG4 = frozenset((i, i) for i in P4)


def qclose(pairs):
    """Transitive closure, plus the diagonal.  Used ONLY to compute a join."""
    R = set(pairs) | set(DIAG4)
    while True:
        new = {(a, d) for (a, b) in R for (c, d) in R if b == c} - R
        if not new:
            return frozenset(R)
        R |= new


def parse_q(txt):
    """Literal parse of a printed answer: the arrows shown, plus the diagonal."""
    body = txt.strip().strip('{}').strip()
    pr = set(DIAG4)
    if body:
        for t in body.split(','):
            t = t.strip()
            pr.add((int(t[0]) - 1, int(t[1]) - 1))
    return frozenset(pr)


def qstr(R):
    return ','.join(sorted('%d%d' % (a + 1, b + 1) for a, b in R if a != b))


def q_is_transitive(R):
    return all((a, d) in R for (a, b) in R for (c, d) in R if b == c)


def q_is_reflexive(R):
    return DIAG4 <= R


GEN = {
 'R₁': '21,24,31,41,42',
 'R₂': '12,21,34,43',
 'R₃': '13,14,23,41,43',
 'R₄': '12,13,14,32,34',
}
gens = {k: parse_q('{' + v + '}') for k, v in GEN.items()}

# pull the 24-line block: the one whose first line starts " 1.  {12,34}"
blocks = re.findall(r'```\n(.*?)```', src, re.S)
q_block = [b for b in blocks if b.lstrip().startswith('1.  {12,34}')]
if len(q_block) != 1:
    sys.stderr.write('verify_displayed.py: expected exactly one Quo(4) '
                     'derivation block, got %d\n' % len(q_block))
    sys.exit(2)
lines = [l for l in q_block[0].split('\n') if l.strip()]
QUO4_EXPECTED_LINES = 24
record('quo4_lines_displayed', len(lines))
check('quo4_has_all_24_lines', len(lines) == QUO4_EXPECTED_LINES)

have = {}      # line number -> the answer AS PRINTED
errors = []
qnums = []
for l in lines:
    m = re.match(r'\s*(\d+)\.\s+(\{[^}]*\})\s+=\s+(\S+)\s+([∧∨])\s+(\S+)', l)
    if not m:
        errors.append('unparsable: ' + l)
        continue
    n, res, lhs, op, rhs = int(m.group(1)), m.group(2), m.group(3), m.group(4), m.group(5)
    qnums.append(n)

    def resolve(tok, _n=n):
        if tok in gens:
            return gens[tok]
        mm = re.match(r'\((\d+)\)$', tok)
        if mm:
            k = int(mm.group(1))
            if k >= _n:
                return 'FORWARD'      # must reference an EARLIER line
            if k not in have:
                return 'MISSING'
            return have[k]
        return 'UNKNOWN'
    A, B = resolve(lhs), resolve(rhs)
    if isinstance(A, str) or isinstance(B, str):
        errors.append('line %d: bad reference %s / %s (%s, %s)' % (n, lhs, rhs, A, B))
        continue
    # a meet is an intersection; only a JOIN may add arrows
    got = frozenset(A & B) if op == '∧' else qclose(A | B)
    want = parse_q(res)
    if got != want:
        errors.append('line %d: %s %s %s gives {%s}, not %s'
                      % (n, lhs, op, rhs, qstr(got), res))
    have[n] = want
record('quo4_line_errors', errors)
check('quo4_all_displayed_lines_correct', not errors)

# line numbering runs 1..24 with no gaps and no repeats
check('quo4_line_numbering_1_to_24', qnums == list(range(1, QUO4_EXPECTED_LINES + 1)))
record('quo4_line_numbers', qnums)

# the printed answers are quasiorders in their own right -- checked HERE, on its
# own, instead of being silently enforced by closing them during the parse
q_nontransitive = sorted(n for n, R in have.items() if not q_is_transitive(R))
q_nonreflexive = sorted(n for n, R in have.items() if not q_is_reflexive(R))
record('quo4_nontransitive_lines', q_nontransitive)
check('quo4_displayed_answers_transitive', not q_nontransitive)
check('quo4_displayed_answers_reflexive', not q_nonreflexive)
check('quo4_generators_are_quasiorders',
      [q_is_transitive(g) and q_is_reflexive(g) for g in gens.values()])

# the four starred atoms, read off the displayed ★ marks
starred = [int(re.match(r'\s*(\d+)\.', l).group(1)) for l in lines if '★' in l]
record('quo4_starred_lines', starred)
atoms = [have[n] for n in starred if n in have]
check('quo4_four_starred_lines_resolved', len(atoms) == 4)


def is_equ_atom(R):
    # exactly the four loops plus one mutual pair, i.e. a genuine atom of Equ(4)
    off = [(a, b) for (a, b) in R if a != b]
    return (len(R) == 6 and len(off) == 2
            and all((b, a) in R for (a, b) in off))


check('quo4_starred_are_atoms', [is_equ_atom(a) for a in atoms])
# the test must reject a one-way pair of arrows of the same size
check('quo4_atom_test_rejects_one_way', not is_equ_atom(
    frozenset({(0, 0), (1, 1), (2, 2), (3, 3), (0, 1), (2, 3)})))
record('quo4_starred_elements', ['{' + qstr(a) + '}' for a in atoms])

# the starred lines must give EXACTLY the four edges of the cycle 1-2-3-4-1
QUO4_CYCLE = [1, 2, 3, 4]
CYCLE_EDGES_4 = {frozenset((QUO4_CYCLE[i] - 1, QUO4_CYCLE[(i + 1) % 4] - 1)) for i in range(4)}
star_edges_4 = [{frozenset(p) for p in R if p[0] != p[1]} for R in atoms]
record('quo4_cycle_edges_expected',
       sorted(sorted(e + 1 for e in edge) for edge in CYCLE_EDGES_4))
record('quo4_starred_edges',
       [sorted(sorted(e + 1 for e in edge) for edge in es) for es in star_edges_4])
_edges_exact = (len(atoms) == 4
                and all(len(es) == 1 for es in star_edges_4)
                and set().union(set(), *star_edges_4) == CYCLE_EDGES_4)
check('quo4_starred_give_exactly_cycle_edges', _edges_exact)

# the ★ margin labels must name the atom the line actually computes
q_label_bad = []
q_labelled = []
for l in lines:
    lab = LABEL_RE.search(l)
    if not lab:
        continue
    n = int(re.match(r'\s*(\d+)\.', l).group(1))
    q_labelled.append(n)
    said = frozenset((int(lab.group(1)) - 1, int(lab.group(2)) - 1))
    R = have.get(n, frozenset())
    got_off = {frozenset(p) for p in R if p[0] != p[1]}
    if got_off != {said} or not is_equ_atom(R):
        q_label_bad.append('line %d: margin says at(%s,%s), line computes {%s}'
                           % (n, lab.group(1), lab.group(2), qstr(R)))
record('quo4_labelled_lines', q_labelled)
record('quo4_margin_label_errors', q_label_bad)
check('quo4_margin_labels_match_atoms', not q_label_bad and set(starred) <= set(q_labelled))


# do they generate Equ(4)?
def close_q(seed):
    S = set(seed)
    frontier = list(S)
    while frontier:
        x = frontier.pop()
        for y in list(S):
            for z in (frozenset(x & y), qclose(x | y)):
                if z not in S:
                    S.add(z)
                    frontier.append(z)
    return S


cl = close_q(atoms)
record('quo4_starred_closure_size', len(cl))
check('quo4_starred_closure_is_Equ4', len(cl) == 15 and all(
    all((b, a) in R for (a, b) in R) for R in cl))

# =========================  Equ(7), section 2.3  =========================
N7 = 7


def pclose_blocks(spec):
    return frozenset(frozenset(int(c) - 1 for c in b) for b in spec.split(';'))


def p_is_partition(p):
    seen = set()
    for b in p:
        if seen & b:
            return False
        seen |= b
    return seen == set(range(N7))


def pmeet(x, y):
    return frozenset(filter(None, (a & b for a in x for b in y)))


def pjoin(x, y):
    par = {}

    def find(a):
        while par.get(a, a) != a:
            a = par[a]
        return a
    for blk in list(x) + list(y):
        bl = list(blk)
        for e in bl[1:]:
            ra, rb = find(bl[0]), find(e)
            if ra != rb:
                par[rb] = ra
    g = {}
    for i in range(N7):
        g.setdefault(find(i), set()).add(i)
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
EQU7_EXPECTED_LINES = 16
record('equ7_lines_displayed', len(plines))
record('equ7_line_numbers', nums)
check('equ7_has_all_16_lines', len(plines) == EQU7_EXPECTED_LINES)
check('equ7_line_numbering_1_to_16', nums == list(range(1, EQU7_EXPECTED_LINES + 1)))

phave = {}
perrors = []
for l in plines:
    m = re.match(r'\s*(\d+)\.\s+eq\(([^)]*)\)\s+=\s+(\S+)\s+([∧∨])\s+(\S+)', l)
    if not m:
        perrors.append('unparsable: ' + l)
        continue
    n, res, lhs, op, rhs = int(m.group(1)), m.group(2), m.group(3), m.group(4), m.group(5)

    def rp(tok, _n=n):
        if tok in mus:
            return mus[tok]
        mm = re.match(r'\((\d+)\)$', tok)
        if mm:
            k = int(mm.group(1))
            if k >= _n or k not in phave:
                return 'BAD'
            return phave[k]
        return 'BAD'
    A, B = rp(lhs), rp(rhs)
    if isinstance(A, str) or isinstance(B, str):
        perrors.append('line %d: bad reference %s / %s' % (n, lhs, rhs))
        continue
    got = pmeet(A, B) if op == '∧' else pjoin(A, B)
    want = pclose_blocks(res)
    if got != want:
        perrors.append('line %d: wrong, got %s' % (n, sorted(sorted(b) for b in got)))
    phave[n] = want
record('equ7_line_errors', perrors)
check('equ7_all_displayed_lines_correct', not perrors)

p_notpart = sorted(n for n, p in phave.items() if not p_is_partition(p))
record('equ7_nonpartition_lines', p_notpart)
check('equ7_displayed_answers_are_partitions', not p_notpart)
check('equ7_generators_are_partitions', [p_is_partition(p) for p in mus.values()])

pstar = [int(re.match(r'\s*(\d+)\.', l).group(1)) for l in plines if '★' in l]
record('equ7_starred_lines', pstar)
patoms = [phave[n] for n in pstar if n in phave]
record('equ7_starred_count', len(patoms))
check('equ7_starred_all_atoms',
      bool(patoms) and all(sorted(len(b) for b in p) == [1, 1, 1, 1, 1, 2] for p in patoms))

# the ★/at(i,j) margin labels must name the atom the line actually computes
p_label_bad = []
p_labelled = []
for l in plines:
    lab = LABEL_RE.search(l)
    if not lab:
        continue
    n = int(re.match(r'\s*(\d+)\.', l).group(1))
    p_labelled.append(n)
    said = frozenset((int(lab.group(1)) - 1, int(lab.group(2)) - 1))
    blks = phave.get(n, frozenset())
    pairs = {frozenset(b) for b in blks if len(b) == 2}
    if pairs != {said} or sorted(len(b) for b in blks) != [1, 1, 1, 1, 1, 2]:
        p_label_bad.append('line %d: margin says at(%s,%s), line computes %s'
                           % (n, lab.group(1), lab.group(2),
                              sorted(sorted(b) for b in blks)))
record('equ7_labelled_lines', p_labelled)
record('equ7_margin_label_errors', p_label_bad)
check('equ7_margin_labels_match_atoms', not p_label_bad and set(pstar) <= set(p_labelled))

# closure of the starred atoms
S = set(patoms)
fr = list(S)
while fr:
    x = fr.pop()
    for y in list(S):
        for z in (pmeet(x, y), pjoin(x, y)):
            if z not in S:
                S.add(z)
                fr.append(z)
record('equ7_starred_closure_size', len(S))
check('equ7_starred_closure_is_Equ7', len(S) == 877)

# the cycle the note names
cyc = [1, 3, 4, 6, 2, 5, 7]
edges = {frozenset((cyc[i] - 1, cyc[(i + 1) % N7] - 1)) for i in range(N7)}
got_edges = {frozenset(b) for p in patoms for b in p if len(b) == 2}
check('equ7_starred_match_named_cycle', edges == got_edges)

print(json.dumps(out, indent=1, default=str))

failed = sorted(k for k, v in CHECKS.items() if not v)
if failed:
    sys.stderr.write('verify_displayed.py: FAILED CHECKS (%d): %s\n'
                     % (len(failed), ', '.join(failed)))
    sys.exit(1)
