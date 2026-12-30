"""Exact one-leg Gram blocks and a smaller positive repair when possible."""

import argparse
from fractions import Fraction as F
from itertools import product

import numpy as np

from ball import Ball
from exact_tensor import BINS, BITS, D, G, JS, SOURCE, STARTS, build
from local_checker import Cavity, EDGES, Local, REPAIR_BITS, require, scalar_interval, summary
from log_context import state_id


def exact_grams(dense, full_control=False):
    weights = np.broadcast_to(BINS[:,None,None]*BINS[None,:,None]*BINS[None,None,:],
                              (16,D,D,D)).ravel().tolist()
    blocks = [[i for i,j in enumerate(JS) if j==k] for k in (0,1)]
    grams = []
    for e in EDGES:
        flat = np.moveaxis(dense,1+e,0).reshape(D,-1)
        moments = []
        for group in blocks:
            source = [flat[STARTS[i]].tolist() for i in group]
            data = {}
            for a in range(len(group)):
                for b in range(a+1):
                    num = sum(i*j*w for i,j,w in zip(source[a],source[b],weights) if i and j)
                    data[a,b] = data[b,a] = F(num,1 << (2*BITS))
            moments.append((group,data))
        grams.append(moments)
        if full_control:
            expected = [[F(0) for _ in range(D)] for _ in range(D)]
            for group,data in moments:
                for (a,b),value in data.items():
                    i,j = group[a],group[b]
                    for m in range(2*JS[i]+1):
                        expected[STARTS[i]+m][STARTS[j]+m] = value
            rows = flat.tolist()
            for i in range(D):
                for j in range(i+1):
                    num = sum(x*y*w for x,y,w in zip(rows[i],rows[j],weights) if x and y)
                    target = expected[i][j]
                    if target:
                        assert BINS[i]==BINS[j]
                        assert F(num*int(BINS[i]),1 << (2*BITS))==target
                    else:
                        assert num==0
    return grams


def residuals(grams,s,alpha):
    exact_r = tuple(x*x for x in s)
    blocks = []
    for moments in grams:
        full = [[F(0) for _ in range(D)] for _ in range(D)]
        diagonal_preconditioned_margin = []
        for group,data in moments:
            matrix = [[(exact_r[STARTS[i]]*(a==b)-alpha*data[a,b])
                       for b,j in enumerate(group)] for a,i in enumerate(group)]
            for a,i in enumerate(group):
                for b,j in enumerate(group):
                    assert JS[i]==JS[j]
                    for m in range(2*JS[i]+1):
                        full[STARTS[i]+m][STARTS[j]+m] = matrix[a][b]
            for a in range(len(group)):
                x = s[STARTS[group[a]]]
                center = matrix[a][a]/(x*x)
                remainder = sum(abs(matrix[a][b])/(x*s[STARTS[j]])
                                for b,j in enumerate(group) if b!=a)
                diagonal_preconditioned_margin.append(center-remainder)
            # Exact positive LDL test for this block, with no interval rounding.
            for a in range(len(group)):
                d = matrix[a][a]
                if d<=0:
                    return []
                for i,j in product(range(a+1,len(group)),repeat=2):
                    matrix[i][j] -= matrix[i][a]*matrix[a][j]/d
        blocks.append((full,min(diagonal_preconditioned_margin)))
    return blocks


class ExactGramLocal(Local):
    """The same exact local state, with exact rational residual blocks."""

    def __init__(self,bits=REPAIR_BITS,source=SOURCE,expected_hash=None,auto=False,
                 full_control=False):
        require(1<=bits<=64,"repair scale is outside exact checker domain")
        super().__init__(REPAIR_BITS,source=source,expected_hash=expected_hash,announce=False)
        dense,s,norm,energy,_,digest = build(source=source,expected_hash=expected_hash)
        assert (s,norm,energy,digest)==(self.s,self.raw_norm,self.raw_internal,self.digest)
        grams = exact_grams(dense,full_control)
        for e in EDGES:
            block_trace = sum((2*JS[i]+1)*data[a,a]
                              for group,data in grams[e] for a,i in enumerate(group))
            assert block_trace==norm
        choice = range(52,REPAIR_BITS-1,-1) if auto else (bits,)
        for new_bits in choice:
            alpha = 1-F(1,1 << new_bits)
            tau = 1-alpha*norm
            results = residuals(grams,s,alpha) if tau>0 else []
            if results:
                self.a,self.tau,self.h = alpha,tau,alpha*G*energy
                self.state_sha256 = state_id(dense,s,alpha)
                self.residuals = [Ball.fractions([x/tau for row in M for x in row]).reshape(D,D)
                                  for M,_ in results]
                self.relative_gersh = [x for _,x in results]
                self.positivity = [float(Ball.fraction(x*((min(s) if x>=0 else max(s))**2))
                                         .endpoints()[0]) for x in self.relative_gersh]
                self.bits = new_bits
                break
        else:
            raise ValueError("exact positive residual blocks failed")
        summary(stage="exact positive marginal blocks",source_sha256=self.digest,
                a=str(self.a),tau=str(self.tau),repair_bits=self.bits,
                full_integer_gram_control=full_control,
                relative_gershgorin_lower=[float(Ball.fraction(x).endpoints()[0])
                                           for x in self.relative_gersh])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source",default=SOURCE)
    p.add_argument("--source-sha256")
    p.add_argument("--bits",type=int,default=REPAIR_BITS)
    p.add_argument("--auto",action="store_true")
    p.add_argument("--square",action="store_true")
    p.add_argument("--full-control",action="store_true")
    args = p.parse_args()
    local = ExactGramLocal(args.bits,args.source,args.source_sha256,args.auto,args.full_control)
    canonical = local.check_canonical()
    cavity = Cavity(local)
    defect,radius,_ = cavity.solve()
    leaf = cavity.check_leaf()
    summary(stage="validated exactly rebuilt marginal response",base=scalar_interval(cavity.base),
            shift_upper=float(cavity.repair_bound.endpoints()[1]),
            canonical_check_upper=canonical,inverse_defect_upper=defect,response_radius=radius,
            leaf_check_upper=leaf)
    if args.square:
        w,d = cavity.cycle(((3,2),(0,3),(1,0),(2,1)))
        summary(stage="validated exactly rebuilt marginal square",
                weight=scalar_interval(w),derivative=scalar_interval(d))
    if args.auto:
        try:
            ExactGramLocal(local.bits+1,args.source,args.source_sha256)
        except ValueError as error:
            require(str(error)=="exact positive residual blocks failed","unexpected control failure")
            summary(stage="one smaller exact repair rejected")
        else:
            raise ValueError("bad repair scale passed")


if __name__=="__main__":
    main()
