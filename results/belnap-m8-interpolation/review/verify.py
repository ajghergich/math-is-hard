"""Independent check of the proposed constant-free DIP counterexample.

From the Math is Hard root, run this file with Python 3 and assertions enabled.
The program uses no files from the frozen packet. Order types below implement
the relational operations without using either source's operation tables.
"""
import signal
from itertools import product, permutations
from operator import and_, or_

signal.alarm(60)

# Kramer and Maddux, section 2, Table 1 and Figure 1 (arXiv:1901.01555).
# Each bit names one of the relations =, <, > on Q.
E, L, G = 1, 2, 4
M = range(8)
def rel(x, y):
    return E if x == y else L if x < y else G

# The ranks 0, 1, 2 realize all order types of three rational points.
# For fixed endpoints, density and absence of endpoints realize every
# compatible type. The three ranks are not the base set of the algebra.
triples = set(product(range(3), repeat=3))
types = {(rel(x, y), rel(z, x), rel(z, y)) for x,y,z in triples}
def residual(A, B):
    bad = 0
    for xy, zx, zy in types:
        if A & zx and not B & zy:
            bad |= xy
    return 7 ^ bad

def comp(A, B):
    out = 0
    for x, y, z in triples:
        if rel(x,z) & A and rel(z,y) & B:
            out |= rel(x,y)
    return out

def neg(A):
    return 7 ^ ((A & E) | ((A & L) << 1) | ((A & G) >> 1))

def D(A):
    return bool(A & E)

arrow = [[residual(A,B) for B in M] for A in M]
def imp(A,B):
    return arrow[A][B]

def mul(A,B):
    return neg(imp(A,neg(B)))

assert len(types) == 13
assert all(mul(x,y) == comp(x,y) and D(imp(x,y)) == (x & y == x)
           for x,y in product(M, repeat=2))

# Belnap, Entailment and Relevance (1960), p. 145. The column numbers
# 0 through 7 stand for -3, -2, -1, -0, +0, +1, +2, +3, respectively.
signed = (0,G,L,L|G,E,L|E,G|E,7)
for op, table in [
    (imp,  "77777777 06060067 00550507 00040007 01234567 00220507 01010067 00000007"),
    (and_, "00000000 01010011 00220202 01230213 00004444 00224545 01014466 01234567"),
    (or_,  "01234567 11336767 23235577 33337777 46574567 57575577 66776767 77777777")]:
    assert [signed.index(op(x,y)) for x,y in product(signed,repeat=2)] == [
        int(i) for i in table if i != " "]
assert [neg(x) for x in signed] == list(reversed(signed))
assert [x for x in signed if D(x)] == list(signed[4:])
print("Belnap (1960), p. 145: all implication, meet, join, negation and designation entries match")

# Independent transcription of Swirydowicz, LP-95-03, pp. 3-4.
# A = neg(a), B = neg(b), t = meet(a,b), f = join(A,B).
names = "0aAbBtf1"
rows = ["11111111", "0aA000A1", "0aa000a1", "000bB0B1",
        "000bb0b1", "0aAbBtf1", "000000t1", "00000001"]
negrow = "1AaBbft0"
cube = dict(zip(names, (0,E|L,L,E|G,G,E,L|G,7)))
def iso(h):
    if any((c in "abt1") != D(h[c]) or neg(h[c]) != h[n]
           for c,n in zip(names,negrow)):
        return False
    return all(imp(h[x],h[y]) == h[v] and
               (cube[x] & cube[y] == cube[x]) == (h[x] & h[y] == h[x])
               for x,row in zip(names,rows) for y,v in zip(names,row))

assert iso(cube)
all_maps = [p for p in permutations(M) if iso(dict(zip(names,p)))]
print("order types", len(types), "matches for 64 arrows, 8 negations, order and D", all_maps)
assert len(all_maps) == 2
# Apply the same checks in both presentations.
def check(V, a, b, t, f, bot, top, N, I, meet, join, isD):
    def times(x,y):
        return N(I(x,N(y)))
    def s(x,y):
        return times(x,meet(y,N(y)))
    def c(y,z):
        w = meet(y,z)
        return I(times(w,w),w)
    def delta(y):
        return times(times(f,f),meet(y,N(y)))
    vals = list(product(V,repeat=3))
    assert times(f,f) == top
    print("sigma(b,a), alpha(1,f)", s(b,a),c(top,f))
    assert (s(b,a),c(top,f)) == (top,bot)
    # LP-95-03, pp. 1-2. Test the Hilbert axioms and the two rules.
    for x,y,z in vals:
        assert all(map(isD, [
            I(x,x), I(I(x,y),I(I(y,z),I(x,z))), I(x,I(I(x,y),y)),
            I(I(x,I(x,y)),I(x,y)), I(meet(x,y),x), I(meet(x,y),y),
            I(meet(I(x,y),I(x,z)),I(x,meet(y,z))), I(x,join(x,y)),
            I(y,join(x,y)), I(meet(I(x,y),I(z,y)),I(join(x,z),y)),
            I(meet(x,join(y,z)),join(meet(x,y),z)),
            I(I(x,N(y)),I(y,N(x))), I(N(N(x)),x)
        ]))
        assert not (isD(x) and isD(I(x,y))) or isD(y)
        assert not (isD(x) and isD(y)) or isD(meet(x,y))
    print("R axioms A1-A13, modus ponens and adjunction OK")
    for use_y,use_z in product([False,True],repeat=2):
        def pre(x,y,z):
            p = s(x,y)
            if use_y:
                p = meet(p,I(y,y))
            if use_z:
                p = meet(p,I(z,z))
            return p
        fails = [(x,y,z) for x,y,z in vals if not isD(I(pre(x,y,z),c(y,z)))]
        print("use y, z",use_y,use_z,"failures",len(fails),"of",len(vals))
        assert bool(fails) == (not (use_y and use_z))
    assert not any(isD(s(x,y)) and not isD(c(y,z)) for x,y,z in vals)
    # One reflexivity instance suffices. If sigma is nonempty, w is idempotent.
    for x,y,z in vals:
        w = meet(y,z)
        assert s(x,y) == bot or times(w,w) == w
        assert isD(I(meet(s(x,y),I(w,w)),c(y,z)))
    print("use only (y and z) -> (y and z): 0 failures of",len(vals))
    assert all(isD(I(s(x,y),delta(y))) and
               isD(I(meet(delta(y),t),c(y,z))) for x,y,z in vals)
    print("matrix entailment and both constant-language implications OK")
    # In the expansion, top = f.f and bottom = neg(top). These two
    # Boolean tests are useful for checking the scope of the qualifier.
    def designated_test(u):
        return times(top,meet(u,t))
    def equal_test(u,v):
        return designated_test(meet(I(u,v),I(v,u)))
    for u,v in product(V,repeat=2):
        assert designated_test(u) == (top if isD(u) else bot)
        assert equal_test(u,v) == (top if u == v else bot)
        assert isD(I(meet(t,u),v)) == (not isD(u) or isD(v))
    h = {a:top, N(a):bot}
    for u,v in product(h,repeat=2):
        assert isD(u)==isD(h[u]) and h[N(u)]==N(h[u])
        for op in (meet, join, I, times):
            assert h[op(u,v)] == op(h[u],h[v])
    lower = {y for y in V if any(isD(s(x,y)) for x in V)}
    upper = {y for y in V if all(isD(c(y,z)) for z in V)}
    print("lower, upper", [v for v in V if v in lower], [v for v in V if v in upper])
    for use_mul in [False,True]:
        ops = (meet,join,I) + ((times,) if use_mul else ())
        fs = {tuple(V)}
        sizes = [1]
        while True:
            new = fs | {tuple(map(N,g)) for g in fs}
            new.update(tuple(map(op,g,k)) for op in ops for g,k in product(fs,repeat=2))
            sizes.append(len(new))
            if new == fs:
                break
            fs = new
        ds = {frozenset(y for y,r in zip(V,g) if isD(r)) for g in fs}
        works = [d for d in ds if lower <= d <= upper]
        print("fusion primitive",use_mul,"unary counts with last repeat",sizes,
              "sets",len(ds),"separators",len(works))
        assert not works

check(M,3,5,1,6,0,7,neg,imp,and_,or_,D)
inv = {v:k for k,v in cube.items()}
check(names,"a","b","t","f","0","1",lambda x:negrow[names.index(x)],
      lambda x,y:rows[names.index(x)][names.index(y)],
      lambda x,y:inv[cube[x]&cube[y]],lambda x,y:inv[cube[x]|cube[y]],
      lambda x:x in "abt1")

