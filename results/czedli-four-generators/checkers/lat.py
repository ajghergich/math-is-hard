"""Shared Equ(n)/Quo(n) toolkit for the write-up: bitmask relations.

Written here rather than imported from the deep/czedli checkers, but its
transitive closure is the same algorithm as checker A's, so code that uses this
module is NOT an independent check of checker A.  See section 4 of NOTE.md."""
import itertools

def diag(n): return sum(1 << (i*n+i) for i in range(n))

def tclose(R, n):
    rows = [(R >> (i*n)) & ((1 << n)-1) for i in range(n)]
    for k in range(n):
        bk = 1 << k; rk = rows[k]
        for i in range(n):
            if rows[i] & bk: rows[i] |= rk
    out = 0
    for i in range(n): out |= rows[i] << (i*n)
    return out

def eq_from_blocks(blocks, n):
    R = 0
    for B in blocks:
        for x in B:
            for y in B: R |= 1 << (x*n+y)
    return R

def blocks_of(R, n):
    seen=set(); bl=[]
    for i in range(n):
        if i in seen: continue
        B=sorted(j for j in range(n) if R>>(i*n+j)&1); seen|=set(B); bl.append(B)
    return bl

def blnum(R, n): return len(blocks_of(R, n))

def all_equ(n):
    res=[]
    def rec(s,mx):
        if len(s)==n:
            res.append(eq_from_blocks(
                [[i for i in range(n) if s[i]==c] for c in range(max(s)+1)], n)); return
        for c in range(mx+2): rec(s+[c], max(mx,c))
    rec([0],0); return res

def at(x,y,n): return eq_from_blocks([[x,y]], n) | diag(n)

def pretty(R, n, base=1):
    return 'eq(' + ';'.join(''.join(str(x+base) for x in B) for B in blocks_of(R,n)) + ')'
