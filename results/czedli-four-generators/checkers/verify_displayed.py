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

What the text must look like, and why it is anchored at BOTH ends.  A second
earlier version matched each line with an unanchored pattern and read an arrow
as t[0], t[1] -- the first two characters of a token.  Both are now fixed, and
the fixes are what the three "wellformed" checks per branch report:

  * A derivation line is EXACTLY "n.  <answer> = <operand> <op> <operand>",
    with nothing after it but an optional margin made of one ★ and at most one
    at(x,y) label.  Exactly two operands and exactly one operator per line.  A
    third operand, a second operator or any other trailing text is a malformed
    line, not something to ignore.
  * Every token is validated in full, never sliced.  An arrow is exactly two
    characters, both points of the lattice, and distinct from each other; the
    same arrow may not be printed twice.  A partition eq(...) must use every
    point exactly once across all of its blocks -- no point missing, none
    repeated, no block empty.
  * EVERY at(x,y) label on a line is read, not just the first, and a labelled
    line carries exactly one.  Every labelled line must compute exactly the atom
    its label names.

How a deleted or garbled label is caught.  The set of labelled lines in each
derivation is PINNED below (QUO4_LABELLED_LINES, EQU7_LABELLED_LINES) and
compared for equality with the set actually found.  Deleting a label, moving it
to another line, or adding one therefore fails a named check even though a
missing label breaks no arithmetic.  The pinned sets are a property of the
derivations, which are fixed text: Quo(4) labels its four starred lines, and
Equ(7) labels its seven starred lines plus line 14, the off-cycle helper atom
at(2,4), which is labelled but deliberately not starred.  Changing a derivation
means changing the pinned set in the same commit.

On reflexivity.  There is no "displayed answers are reflexive" check.  The note
never prints a loop: the diagonal is part of the notation, supplied by the
parser, so a reflexivity test on a parsed answer cannot fail and would only look
like a check.  What CAN go wrong in the text is a printed loop such as "11", and
that is rejected by the arrow-token rule above.

Blocks are located by shape, not by their first line, so a garbled answer makes
one line malformed instead of making a whole block disappear from the run.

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


class BadShape(Exception):
    """The line is not n.  <answer> = <operand> <op> <operand> [margin]."""


class BadAnswer(Exception):
    """The printed answer itself is malformed: a bad arrow, a bad partition."""


LABEL_RE = re.compile(r'at\((\d+),\s*(\d+)\)')
NUMBERED_RE = re.compile(r'^\s*(\d+)\.\s')

# a derivation line, anchored at BOTH ends; an operand may not contain an
# operator or an "=" sign, so a third operand cannot hide inside one
_OPERAND = r'[^\s∧∨=]+'
QUO_LINE_RE = re.compile(
    r'^\s*(\d+)\.\s+(\{[^{}]*\})\s+=\s+(%s)\s+([∧∨])\s+(%s)\s*(.*?)\s*$' % (_OPERAND, _OPERAND))
EQU_LINE_RE = re.compile(
    r'^\s*(\d+)\.\s+(eq\([^()]*\))\s+=\s+(%s)\s+([∧∨])\s+(%s)\s*(.*?)\s*$' % (_OPERAND, _OPERAND))


def parse_margin(tail, n):
    """Read EVERY at(x,y) label in a line's margin.

    Returns (starred, [(x, y), ...]).  Anything in the margin that is not one ★
    and at most one label is a malformed line.
    """
    labels = LABEL_RE.findall(tail)
    rest = LABEL_RE.sub('', tail).replace('★', '').strip()
    if rest:
        raise BadShape('line %d: unexpected text after the two operands: %r' % (n, rest))
    if tail.count('★') > 1:
        raise BadShape('line %d: %d ★ marks' % (n, tail.count('★')))
    if len(labels) > 1:
        raise BadShape('line %d: %d at(...) labels; a labelled line carries exactly one'
                       % (n, len(labels)))
    return '★' in tail, [(int(a), int(b)) for a, b in labels]


# ---------- the code blocks that hold derivation lines ----------
# A block qualifies on SHAPE: every non-blank line begins "n. ".  It is then
# sorted into the Quo(4) derivation or the Equ(7) one by what its first line
# prints as an answer.  Selecting on shape means a garbled answer cannot drop a
# whole block out of the run.
_quo_blocks, _equ_blocks, _odd_blocks = [], [], []
for _b in re.findall(r'```\n(.*?)```', src, re.S):
    _ls = [l for l in _b.split('\n') if l.strip()]
    if not _ls or not all(NUMBERED_RE.match(l) for l in _ls):
        continue
    _head = re.sub(r'^\s*\d+\.\s+', '', _ls[0])
    if _head.startswith('{'):
        _quo_blocks.append(_ls)
    elif _head.startswith('eq('):
        _equ_blocks.append(_ls)
    else:
        _odd_blocks.append(_ls)
record('numbered_blocks_unclassified', len(_odd_blocks))
check('every_numbered_block_is_a_derivation_block', not _odd_blocks)

if len(_quo_blocks) != 1:
    sys.stderr.write('verify_displayed.py: expected exactly one Quo(4) '
                     'derivation block, got %d\n' % len(_quo_blocks))
    sys.exit(2)
if not _equ_blocks:
    sys.stderr.write('verify_displayed.py: no Equ(7) derivation block found\n')
    sys.exit(2)

# =========================  Quo(4), section 3.3  =========================
P4 = range(4)
POINTS4 = '1234'
DIAG4 = frozenset((i, i) for i in P4)
QUO4_EXPECTED_LINES = 24
QUO4_LABELLED_LINES = {3, 10, 15, 24}      # see the module docstring


def qclose(pairs):
    """Transitive closure, plus the diagonal.  Used ONLY to compute a join."""
    R = set(pairs) | set(DIAG4)
    while True:
        new = {(a, d) for (a, b) in R for (c, d) in R if b == c} - R
        if not new:
            return frozenset(R)
        R |= new


def parse_q(txt):
    """Literal parse of a printed answer: the arrows shown, plus the diagonal.

    Every token is validated in FULL: exactly two characters, both points of
    Quo(4), distinct from each other, and no arrow printed twice.
    """
    body = txt.strip()
    if not (body.startswith('{') and body.endswith('}')):
        raise BadAnswer('answer %r is not wrapped in braces' % txt)
    body = body[1:-1].strip()
    pr = set(DIAG4)
    if body:
        toks = [t.strip() for t in body.split(',')]
        for t in toks:
            if len(t) != 2:
                raise BadAnswer('%r is not a two-character arrow' % t)
            if t[0] not in POINTS4 or t[1] not in POINTS4:
                raise BadAnswer('%r uses a character that is not a point of Quo(4)' % t)
            if t[0] == t[1]:
                raise BadAnswer('%r is a loop; the note leaves the diagonal implicit' % t)
            pr.add((int(t[0]) - 1, int(t[1]) - 1))
        if len(set(toks)) != len(toks):
            raise BadAnswer('an arrow is printed twice in %r' % txt)
    return frozenset(pr)


def qstr(R):
    return ','.join(sorted('%d%d' % (a + 1, b + 1) for a, b in R if a != b))


def q_is_transitive(R):
    return all((a, d) in R for (a, b) in R for (c, d) in R if b == c)


GEN = {
 'R₁': '21,24,31,41,42',
 'R₂': '12,21,34,43',
 'R₃': '13,14,23,41,43',
 'R₄': '12,13,14,32,34',
}
gens, gen_errors = {}, []
for _k, _v in GEN.items():
    try:
        gens[_k] = parse_q('{' + _v + '}')
    except BadAnswer as e:
        gen_errors.append('%s: %s' % (_k, e))
record('quo4_generator_errors', gen_errors)
check('quo4_generators_wellformed', not gen_errors)
# reflexivity is notational (parse_q supplies the diagonal), so transitivity is
# the whole content of "these four are quasiorders"
check('quo4_generators_are_quasiorders', [q_is_transitive(g) for g in gens.values()])

lines = _quo_blocks[0]
record('quo4_lines_displayed', len(lines))
check('quo4_has_all_24_lines', len(lines) == QUO4_EXPECTED_LINES)

have = {}          # line number -> the answer AS PRINTED
shape_errors = []  # the line is not of the required form
answer_errors = [] # the printed answer itself is malformed
errors = []        # references and arithmetic
qnums = []
q_starred, q_labels = [], {}
for l in lines:
    n = int(NUMBERED_RE.match(l).group(1))
    qnums.append(n)
    m = QUO_LINE_RE.match(l)
    if not m:
        shape_errors.append('line %d: unparsable: %s' % (n, l.strip()))
        continue
    res, lhs, op, rhs, tail = m.group(2), m.group(3), m.group(4), m.group(5), m.group(6)
    try:
        starred, labels = parse_margin(tail, n)
    except BadShape as e:
        shape_errors.append(str(e))
        continue
    if starred:
        q_starred.append(n)
    if labels:
        q_labels[n] = labels[0]
    try:
        want = parse_q(res)
    except BadAnswer as e:
        answer_errors.append('line %d: %s' % (n, e))
        continue

    def resolve(tok, _n=n):
        if tok in gens:
            return gens[tok]
        mm = re.fullmatch(r'\((\d+)\)', tok)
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
    if got != want:
        errors.append('line %d: %s %s %s gives {%s}, not %s'
                      % (n, lhs, op, rhs, qstr(got), res))
    have[n] = want
record('quo4_malformed_lines', shape_errors)
check('quo4_printed_lines_wellformed', not shape_errors)
record('quo4_malformed_answers', answer_errors)
check('quo4_printed_answers_wellformed', not answer_errors)
record('quo4_line_errors', errors)
check('quo4_all_displayed_lines_correct', not errors)

# line numbering runs 1..24 with no gaps and no repeats
check('quo4_line_numbering_1_to_24', qnums == list(range(1, QUO4_EXPECTED_LINES + 1)))
record('quo4_line_numbers', qnums)

# the printed answers are transitive in their own right -- checked HERE, on its
# own, instead of being silently enforced by closing them during the parse
q_nontransitive = sorted(n for n, R in have.items() if not q_is_transitive(R))
record('quo4_nontransitive_lines', q_nontransitive)
check('quo4_displayed_answers_transitive', not q_nontransitive)

# the four starred atoms, read off the displayed ★ marks
record('quo4_starred_lines', q_starred)
atoms = [have[n] for n in q_starred if n in have]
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

# the labelled lines are exactly the pinned set, and each label names the atom
# its own line computes
record('quo4_labelled_lines', sorted(q_labels))
record('quo4_labelled_lines_expected', sorted(QUO4_LABELLED_LINES))
check('quo4_labelled_lines_are_the_expected_set', set(q_labels) == QUO4_LABELLED_LINES)
q_label_bad = []
for n, (x, y) in sorted(q_labels.items()):
    said = frozenset((x - 1, y - 1))
    R = have.get(n, frozenset())
    got_off = {frozenset(p) for p in R if p[0] != p[1]}
    if got_off != {said} or not is_equ_atom(R):
        q_label_bad.append('line %d: margin says at(%d,%d), line computes {%s}'
                           % (n, x, y, qstr(R)))
record('quo4_margin_label_errors', q_label_bad)
check('quo4_margin_labels_match_atoms',
      not q_label_bad and set(q_starred) <= set(q_labels))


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
POINTS7 = '1234567'
EQU7_EXPECTED_LINES = 16
EQU7_LABELLED_LINES = {2, 3, 5, 7, 9, 12, 14, 16}   # 14 is labelled, not starred


def parse_p(txt):
    """Literal parse of a printed eq(...) answer.

    Every point of Equ(7) must appear exactly once across all the blocks: no
    point missing, none repeated, no empty block.
    """
    body = txt.strip()
    if not (body.startswith('eq(') and body.endswith(')')):
        raise BadAnswer('answer %r is not of the form eq(...)' % txt)
    spec = body[3:-1]
    blks, used = [], []
    for b in spec.split(';'):
        if not b:
            raise BadAnswer('empty block in %r' % body)
        for c in b:
            if c not in POINTS7:
                raise BadAnswer('%r in %r is not a point of Equ(7)' % (c, body))
        used += list(b)
        blks.append(frozenset(int(c) - 1 for c in b))
    if len(used) != len(set(used)):
        raise BadAnswer('a point is repeated in %r' % body)
    if set(used) != set(POINTS7):
        missing = sorted(set(POINTS7) - set(used))
        raise BadAnswer('%r leaves out point(s) %s' % (body, ','.join(missing)))
    return frozenset(blks)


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


MU = {'μ₁': 'eq(137;26;45)', 'μ₂': 'eq(12;36;4;57)',
      'μ₃': 'eq(1;25;34;6;7)', 'μ₄': 'eq(14;2;3;5;6;7)'}
mus, mu_errors = {}, []
for _k, _v in MU.items():
    try:
        mus[_k] = parse_p(_v)
    except BadAnswer as e:
        mu_errors.append('%s: %s' % (_k, e))
record('equ7_generator_errors', mu_errors)
check('equ7_generators_are_partitions',
      not mu_errors and all(p_is_partition(p) for p in mus.values()))

# the Equ(7) derivation is displayed as five "Step" blocks; take them in
# document order
plines = [l for b in _equ_blocks for l in b]
nums = [int(NUMBERED_RE.match(l).group(1)) for l in plines]
record('equ7_lines_displayed', len(plines))
record('equ7_line_numbers', nums)
check('equ7_has_all_16_lines', len(plines) == EQU7_EXPECTED_LINES)
check('equ7_line_numbering_1_to_16', nums == list(range(1, EQU7_EXPECTED_LINES + 1)))

phave = {}
pshape, panswer, perrors = [], [], []
p_starred, p_labels = [], {}
for l in plines:
    n = int(NUMBERED_RE.match(l).group(1))
    m = EQU_LINE_RE.match(l)
    if not m:
        pshape.append('line %d: unparsable: %s' % (n, l.strip()))
        continue
    res, lhs, op, rhs, tail = m.group(2), m.group(3), m.group(4), m.group(5), m.group(6)
    try:
        starred, labels = parse_margin(tail, n)
    except BadShape as e:
        pshape.append(str(e))
        continue
    if starred:
        p_starred.append(n)
    if labels:
        p_labels[n] = labels[0]
    try:
        want = parse_p(res)
    except BadAnswer as e:
        panswer.append('line %d: %s' % (n, e))
        continue

    def rp(tok, _n=n):
        if tok in mus:
            return mus[tok]
        mm = re.fullmatch(r'\((\d+)\)', tok)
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
    if got != want:
        perrors.append('line %d: wrong, got %s' % (n, sorted(sorted(b) for b in got)))
    phave[n] = want
record('equ7_malformed_lines', pshape)
check('equ7_printed_lines_wellformed', not pshape)
record('equ7_nonpartition_lines', panswer)
check('equ7_displayed_answers_are_partitions', not panswer)
record('equ7_line_errors', perrors)
check('equ7_all_displayed_lines_correct', not perrors)

record('equ7_starred_lines', p_starred)
patoms = [phave[n] for n in p_starred if n in phave]
record('equ7_starred_count', len(patoms))
check('equ7_starred_all_atoms',
      bool(patoms) and all(sorted(len(b) for b in p) == [1, 1, 1, 1, 1, 2] for p in patoms))

# the labelled lines are exactly the pinned set, and each label names the atom
# its own line computes
record('equ7_labelled_lines', sorted(p_labels))
record('equ7_labelled_lines_expected', sorted(EQU7_LABELLED_LINES))
check('equ7_labelled_lines_are_the_expected_set', set(p_labels) == EQU7_LABELLED_LINES)
p_label_bad = []
for n, (x, y) in sorted(p_labels.items()):
    said = frozenset((x - 1, y - 1))
    blks = phave.get(n, frozenset())
    pairs = {frozenset(b) for b in blks if len(b) == 2}
    if pairs != {said} or sorted(len(b) for b in blks) != [1, 1, 1, 1, 1, 2]:
        p_label_bad.append('line %d: margin says at(%d,%d), line computes %s'
                           % (n, x, y, sorted(sorted(b) for b in blks)))
record('equ7_margin_label_errors', p_label_bad)
check('equ7_margin_labels_match_atoms',
      not p_label_bad and set(p_starred) <= set(p_labels))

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

# ======================  controls on the parser itself  ======================
# Good and broken cases for the rules above: a checker that cannot reject
# anything is not a check.  Each entry must come out true.


def _raises(exc, fn, *a):
    try:
        fn(*a)
    except exc:
        return True
    except Exception:
        return False
    return False


def _line_ok(regex, line):
    """Run a whole line through the shape rules: the pattern AND the margin.

    An extra operand or operator is caught by the margin rule (the pattern
    itself leaves it in the tail), so a control on the pattern alone would not
    show that such a line is rejected.
    """
    m = regex.match(line)
    if not m:
        return False
    return not _raises(BadShape, parse_margin, m.group(6), 0)


PARSER_CONTROLS = [
    ('rejects a third operand',
     lambda: not _line_ok(QUO_LINE_RE, ' 3.  {14,41} = (2)  ∧ R₃ ∧ R₂')),
    ('rejects a second operator',
     lambda: not _line_ok(QUO_LINE_RE, ' 4.  {21} = R₂   ∧ R₁ ∨ R₄')),
    ('rejects a third operand on an eq line',
     lambda: not _line_ok(EQU_LINE_RE, ' 2.  eq(1;2;3;4;57;6)   = (1) ∧ μ₂ ∧ μ₃')),
    ('rejects trailing prose',
     lambda: not _line_ok(QUO_LINE_RE, ' 1.  {12,34}  = R₂   ∧ R₄   see below')),
    ('accepts a plain line',
     lambda: _line_ok(QUO_LINE_RE, ' 1.  {12,34}  = R₂   ∧ R₄')),
    ('accepts a starred and labelled line',
     lambda: _line_ok(QUO_LINE_RE, ' 3.  {14,41}  = (2)  ∧ R₃     ★ at(1,4)')),
    ('accepts a real eq line',
     lambda: _line_ok(EQU_LINE_RE, ' 2.  eq(1;2;3;4;57;6)   = (1) ∧ μ₂            ★  at(5,7)')),
    ('rejects a three-character arrow', lambda: _raises(BadAnswer, parse_q, '{213}')),
    ('rejects a non-point arrow', lambda: _raises(BadAnswer, parse_q, '{15}')),
    ('rejects a printed loop', lambda: _raises(BadAnswer, parse_q, '{21,11}')),
    ('rejects a repeated arrow', lambda: _raises(BadAnswer, parse_q, '{21,21}')),
    ('accepts a real answer', lambda: parse_q('{14,41}') is not None),
    ('rejects a repeated point', lambda: _raises(BadAnswer, parse_p, 'eq(134457;26)')),
    ('rejects a missing point', lambda: _raises(BadAnswer, parse_p, 'eq(1345;26)')),
    ('rejects an empty block', lambda: _raises(BadAnswer, parse_p, 'eq(137;;26;45)')),
    ('accepts a real partition', lambda: parse_p('eq(13457;26)') is not None),
    ('rejects two labels in a margin',
     lambda: _raises(BadShape, parse_margin, '★ at(2,3) at(1,4)', 24)),
    ('rejects trailing text in a margin',
     lambda: _raises(BadShape, parse_margin, '∧ R₂', 3)),
    ('accepts a one-label margin', lambda: parse_margin('★ at(2,3)', 24) == (True, [(2, 3)])),
    ('accepts an unstarred label', lambda: parse_margin('at(2,4)', 14) == (False, [(2, 4)])),
    ('accepts an empty margin', lambda: parse_margin('', 1) == (False, [])),
]
_control_bad = [name for name, fn in PARSER_CONTROLS if not fn()]
record('parser_control_failures', _control_bad)
check('parser_controls_pass', not _control_bad)

print(json.dumps(out, indent=1, default=str))

failed = sorted(k for k, v in CHECKS.items() if not v)
if failed:
    sys.stderr.write('verify_displayed.py: FAILED CHECKS (%d): %s\n'
                     % (len(failed), ', '.join(failed)))
    sys.exit(1)
