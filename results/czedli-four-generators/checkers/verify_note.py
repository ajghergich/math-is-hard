"""Independent check of the hand derivations printed in NOTE.md.

Nothing is shared with lat.py or deep/czedli/verify_*.py.  Partitions are
frozensets of frozensets (meet = pairwise intersection, join = union-find).
Quasiorders are frozensets of ordered pairs (meet = intersection, join =
transitive closure of the union).  Every line is re-typed below in the SAME
notation NOTE.md prints, so this checks the note's text.

Inputs are resolved relative to THIS FILE, not the working directory, and a
missing or wrong-sized input exits nonzero instead of skipping a branch.  BOTH
branches are length-checked: the Equ(7) derivation must be exactly 16 lines and
the Quo(4) one exactly 24.  An earlier repair length-checked only Quo(4), so
deleting the last Equ(7) line left 15 lines that were all individually correct
and the run still passed.

Every boolean this script reports is a gate on the exit status: a false value
makes the process exit nonzero and names itself on stderr.  Values that are not
pass/fail -- sizes, line numbers, closure sizes, the list of which SIX-atom
subsets still generate (where false is the desired answer) -- are recorded with
record() instead, and a derived check() states the property those values are
supposed to show.  Adding a key to the output means deciding which of the two it
is; check() refuses anything that is not a bool or a list of bools.
"""
import itertools, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))

out = {}
CHECKS = {}          # name -> pass/fail; every one of these must come out true
DIAGNOSTICS = []     # extra detail printed on stderr when something fails


def check(name, value):
    """Record a value that is also a pass/fail gate on the exit status."""
    out[name] = value
    if isinstance(value, bool):
        CHECKS[name] = value
    elif (isinstance(value, (list, tuple)) and value
          and all(isinstance(v, bool) for v in value)):
        CHECKS[name] = all(value)
    else:
        raise TypeError('check(%r) needs a bool or a non-empty list of bools, got %r'
                        % (name, value))
    return value


def record(name, value):
    """Record a value that is reported but is not itself a gate.

    Use this for counts, line numbers, and for a list whose false entries are
    the DESIRED answer; state the property separately with check().
    """
    out[name] = value
    return value


def die(msg, code=2):
    """Fail loudly: a missing or malformed input is never a silent skip."""
    sys.stderr.write('verify_note.py: %s\n' % msg)
    sys.exit(code)

# =======================  Part 1: Equ(7), section 2.3  =======================
N = 7
def eq(s):
    bl = [frozenset(int(c) for c in p) for p in s.split(';') if p]
    seen = set().union(*bl) if bl else set()
    assert len(seen) == sum(len(b) for b in bl), 'overlap in ' + s
    for x in range(1, N+1):
        if x not in seen: bl.append(frozenset([x]))
    assert set().union(*bl) == set(range(1, N+1)), 'not a partition: ' + s
    return frozenset(bl)
def pmeet(X, Y): return frozenset(a & b for a in X for b in Y if a & b)
def pjoin(X, Y):
    p = {x: x for x in range(1, N+1)}
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for B in list(X) + list(Y):
        B = sorted(B)
        for y in B[1:]: p[f(y)] = f(B[0])
    cl = {}
    for x in range(1, N+1): cl.setdefault(f(x), set()).add(x)
    return frozenset(frozenset(v) for v in cl.values())
def pat(x, y): return eq('%d%d' % (x, y))

MU = {'m1': eq('137;26;45'), 'm2': eq('12;36;4;57'),
      'm3': eq('1;25;34;6;7'), 'm4': eq('14;2;3;5;6;7')}
LINES7 = [
 ('13457;26',     '137;26;45',    'v', '14;2;3;5;6;7'),
 ('1;2;3;4;57;6', '13457;26',     '^', '12;36;4;57'),
 ('1;2;34;5;6;7', '13457;26',     '^', '1;25;34;6;7'),
 ('1257;346',     '12;36;4;57',   'v', '1;25;34;6;7'),
 ('17;2;3;4;5;6', '1257;346',     '^', '137;26;45'),
 ('1257;36;4',    '17;2;3;4;5;6', 'v', '12;36;4;57'),
 ('1;25;3;4;6;7', '1257;36;4',    '^', '1;25;34;6;7'),
 ('134;25;6;7',   '1;25;34;6;7',  'v', '14;2;3;5;6;7'),
 ('13;2;4;5;6;7', '134;25;6;7',   '^', '137;26;45'),
 ('137;2456',     '1;25;3;4;6;7', 'v', '137;26;45'),
 ('12;346;57',    '1;2;34;5;6;7', 'v', '12;36;4;57'),
 ('1;2;3;46;5;7', '137;2456',     '^', '12;346;57'),
 ('124;36;57',    '12;36;4;57',   'v', '14;2;3;5;6;7'),
 ('1;24;3;5;6;7', '137;2456',     '^', '124;36;57'),
 ('1;246;3;5;7',  '1;2;3;46;5;7', 'v', '1;24;3;5;6;7'),
 ('1;26;3;4;5;7', '1;246;3;5;7',  '^', '137;26;45'),
]
# The Equ(7) branch is length-checked exactly like the Quo(4) one below: a
# derivation that is individually correct line by line but short of 16 lines
# does not reach the seven cycle atoms, and must not pass.
EQU7_EXPECTED_LINES = 16
if len(LINES7) != EQU7_EXPECTED_LINES:
    die('LINES7 has %d lines, expected exactly %d'
        % (len(LINES7), EQU7_EXPECTED_LINES))
CYCLE = [1, 3, 4, 6, 2, 5, 7]
CYC = [tuple(sorted((CYCLE[k], CYCLE[(k+1) % N]))) for k in range(N)]

def all_parts(s):
    if not s: yield []; return
    for p in all_parts(s[1:]):
        yield [[s[0]]] + p
        for i in range(len(p)): yield p[:i] + [[s[0]] + p[i]] + p[i+1:]
EQU7 = {frozenset(frozenset(b) for b in p) for p in all_parts(list(range(1, N+1)))}

def pclosure(gens):
    S = list(dict.fromkeys(gens)); inS = set(S); i = 0
    while i < len(S):
        a = S[i]
        for j in range(i+1):
            b = S[j]
            for x in (pmeet(a, b), pjoin(a, b)):
                if x not in inS: inS.add(x); S.append(x)
        i += 1
    return inS

def run7(lines):
    av = set(MU.values())
    for k, (res, L, op, R) in enumerate(lines, 1):
        a, b = eq(L), eq(R)
        if a not in av or b not in av: return k, 'input not available'
        got = pmeet(a, b) if op == '^' else pjoin(a, b)
        if got != eq(res): return k, 'wrong result'
        av.add(got)
    return None, av

record('Equ7_size', len(EQU7))
check('Equ7_size_is_877', len(EQU7) == 877)
record('equ7_lines', len(LINES7))
record('generator_block_counts', sorted(len(m) for m in MU.values()))
bad, av7 = run7(LINES7)   # av7: available partitions, or the failure reason
check('all_16_lines_correct', bad is None)
record('first_bad_line', bad if bad else None)
if bad is not None:
    DIAGNOSTICS.append('Equ(7) derivation line %d is wrong: %s' % (bad, av7))
check('cycle_is_hamiltonian', sorted(CYCLE) == list(range(1, N+1)))
check('all_7_cycle_atoms_derived',
      bad is None and all(pat(x, y) in av7 for x, y in CYC))
record('cycle_atoms', [list(p) for p in CYC])
check('seven_cycle_atoms_generate_Equ7',
      pclosure([pat(x, y) for x, y in CYC]) == EQU7)
# NOTE: this records, for each k, whether the SIX remaining atoms still generate.
# All false is the DESIRED answer, so it is a record(), not a check(); the
# property it is meant to show is the check() on the next line.
_six = [pclosure([pat(x, y) for x, y in CYC[:k] + CYC[k+1:]]) == EQU7
        for k in range(N)]
record('six_remaining_atoms_still_generate', _six)
check('dropping_any_cycle_atom_breaks_generation', not any(_six))
record('six_remaining_atoms_closure_sizes', [
    len(pclosure([pat(x, y) for x, y in CYC[:k] + CYC[k+1:]])) for k in range(N)])
check('four_generators_generate_Equ7', pclosure(list(MU.values())) == EQU7)
flipped = list(LINES7); flipped[8] = (flipped[8][0], flipped[8][1], 'v', flipped[8][3])
check('control_flipped_line_9_fails', run7(flipped)[0] is not None)
check('mu4_is_an_atom', len(MU['m4']) == N - 1)

# =======================  Part 2: Quo(4), section 3.3  =======================
M = 4
DIAG = frozenset((i, i) for i in range(1, M+1))
def qo(s):
    """'21,24,31' -> quasiorder with those arrows plus the diagonal."""
    pr = set(DIAG)
    for t in s.split(','):
        t = t.strip()
        if t: pr.add((int(t[0]), int(t[1])))
    return frozenset(pr)
def qmeet(X, Y): return X & Y
def qjoin(X, Y):
    T = set(X | Y)
    while True:
        new = {(a, d) for (a, b) in T for (c, d) in T if b == c} - T
        if not new: return frozenset(T)
        T |= new
def is_qo(R):
    if not DIAG <= R: return False
    return all((a, d) in R for (a, b) in R for (c, d) in R if b == c)
def is_sym(R): return all((b, a) in R for (a, b) in R)
QUO4 = set()
P = [(i, j) for i in range(1, M+1) for j in range(1, M+1)]
for m in range(1 << 16):
    R = frozenset(P[t] for t in range(16) if m >> t & 1)
    if is_qo(R): QUO4.add(R)
EQU4 = {R for R in QUO4 if is_sym(R)}
RG = {'R1': qo('21,24,31,41,42'), 'R2': qo('12,21,34,43'),
      'R3': qo('13,14,23,41,43'), 'R4': qo('12,13,14,32,34')}
record('Quo4_size', len(QUO4))
check('Quo4_size_is_355', len(QUO4) == 355)
record('Equ4_size', len(EQU4))
check('Equ4_size_is_15', len(EQU4) == 15)
check('generators_are_quasiorders', all(is_qo(g) for g in RG.values()))
check('R1_not_symmetric', not is_sym(RG['R1']))
def qclosure(gens):
    S = list(dict.fromkeys(gens)); inS = set(S); i = 0
    while i < len(S):
        a = S[i]
        for j in range(i+1):
            b = S[j]
            for x in (qmeet(a, b), qjoin(a, b)):
                if x not in inS: inS.add(x); S.append(x)
        i += 1
    return inS
cl = qclosure(list(RG.values()))
check('four_generators_generate_Quo4', cl == QUO4)
check('closure_contains_bottom_and_top',
      [frozenset(DIAG) in cl, frozenset(P) in cl])
# The 24-line Quo(4) derivation is a REQUIRED input, resolved relative to this
# file so the working directory cannot make the branch disappear.  Earlier this
# was opened by bare name from the cwd and skipped in silence when not found,
# which dropped the whole branch from a run made at the release root.
QUO4_PATH = os.path.join(HERE, 'quo4_lines.json')
if not os.path.exists(QUO4_PATH):
    die('required input not found: %s' % QUO4_PATH)
try:
    QUO4_DATA = json.load(open(QUO4_PATH))
except ValueError as e:
    die('%s is not valid JSON: %s' % (QUO4_PATH, e))
for key in ('lines', 'targets', 'cycle'):
    if key not in QUO4_DATA:
        die('%s has no %r key' % (QUO4_PATH, key))
LINES4 = QUO4_DATA['lines']
QUO4_EXPECTED_LINES = 24
if len(LINES4) != QUO4_EXPECTED_LINES:
    die('%s has %d lines, expected exactly %d'
        % (QUO4_PATH, len(LINES4), QUO4_EXPECTED_LINES))
QCYCLE = QUO4_DATA['cycle']
if (not isinstance(QCYCLE, list)
        or not all(isinstance(v, int) for v in QCYCLE)
        or len(QCYCLE) != M):
    die('%s has a %r cycle; expected a list of %d point numbers'
        % (QUO4_PATH, QCYCLE, M))

av = set(RG.values()); badq = None
for k, (res, L, op, R) in enumerate(LINES4, 1):
    a, b = qo(L), qo(R)
    if a not in av or b not in av: badq = (k, 'input not available'); break
    got = qmeet(a, b) if op == '^' else qjoin(a, b)
    if got != qo(res): badq = (k, 'wrong result'); break
    av.add(got)
TG = QUO4_DATA['targets']
record('quo4_lines', len(LINES4))
check('quo4_all_lines_correct', badq is None)
record('quo4_first_bad_line', badq)
if badq is not None:
    DIAGNOSTICS.append('Quo(4) derivation line %d is wrong: %s' % (badq[0], badq[1]))
check('quo4_targets_reached', badq is None and all(qo(t) in av for t in TG))
check('quo4_targets_generate_Equ4', qclosure([qo(t) for t in TG]) == EQU4)
# The 'cycle' field used to be read and never checked: it could say anything.
# The targets are the atoms along that cycle, so they must be exactly its edges
# -- one mutual pair each, each a different edge of the cycle, all four covered.
record('quo4_cycle', QCYCLE)
check('quo4_cycle_is_hamiltonian', sorted(QCYCLE) == list(range(1, M+1)))
_cyc_edges = {frozenset((QCYCLE[i], QCYCLE[(i+1) % M])) for i in range(M)}
_target_edges, _targets_are_atoms = set(), []
for _t in TG:
    _R = qo(_t)
    _off = {frozenset(p) for p in _R if p[0] != p[1]}
    _targets_are_atoms.append(len(_off) == 1 and is_sym(_R))
    _target_edges |= _off
record('quo4_cycle_edges_expected', sorted(sorted(e) for e in _cyc_edges))
record('quo4_target_edges', sorted(sorted(e) for e in _target_edges))
check('quo4_targets_are_exactly_cycle_edges',
      len(TG) == M and all(_targets_are_atoms) and _target_edges == _cyc_edges)

print(json.dumps(out, indent=1))

for line in DIAGNOSTICS:
    sys.stderr.write('verify_note.py: %s\n' % line)
failed = sorted(k for k, v in CHECKS.items() if not v)
if failed:
    sys.stderr.write('verify_note.py: FAILED CHECKS (%d): %s\n'
                     % (len(failed), ', '.join(failed)))
    sys.exit(1)
