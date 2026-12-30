"""Local Frobenius certificates and perturbation budgets without dense four-leg tensors."""

import argparse
from fractions import Fraction as F
from itertools import combinations,product

import numpy as np

from ball import Ball, up
from exact_tensor import BITS, D, G, JS, SIZES, SOURCE, STARTS, nearest_radical, read_source, templates
from local_checker import Cavity, EDGES, H0, Local, REPAIR_BITS, ZOPS, axis_operator, summary


def subsets(sides):
    for k in range(len(sides)+1):
        yield from combinations(sides,k)


def square(x):
    return x*x


def upper(x):
    return float(x.endpoints()[1])


def upper_sqrt(x):
    return float(up(np.sqrt(max(0.,upper(x)))))


def exact_group_stats(source,expected_hash):
    y,_ = read_source(source,expected_hash)
    p = 0
    groups = tuple(product(range(len(JS)),repeat=4))
    n0,n1,dr = [],[],[]
    for legs in groups:
        raw,rounded,bound = F(0),0,0
        for _,N,_ in templates(*(JS[e] for e in legs)):
            raw += F.from_float(float(y[p]))**2
            c = nearest_radical(y[p],N)
            rounded += c*c*N
            bound += N
            p += 1
        n0.append(raw)
        n1.append(F(rounded,1 << (2*BITS)))
        dr.append(F(bound,1 << (2*BITS+2)))
    q = tuple(F.from_float(float(v)) for v in y[-4:])
    source_s = Ball.stack([Ball.fraction(1-sum(n*x*x for n,x in zip(SIZES[1:],q))).sqrt(),
                           *[Ball.fraction(abs(x)) for x in q]])
    return np.array(groups),source_s,Ball.fractions(n0),Ball.fractions(n1),Ball.fractions(dr)


def drift(V,source,expected_hash):
    group,s0,n0,n1,e2 = exact_group_stats(source,expected_hash)
    s1 = Ball.fractions([V.s[start] for start in STARTS])
    expanded = np.repeat(np.arange(len(JS)),SIZES)
    projector_drift = upper(2*Ball((s1[expanded]-s0[expanded]).frob_upper()))
    g0,g1 = s0.sqrt().reciprocal(),s1.sqrt().reciprocal()
    prepared = [(V.residuals[e].reshape(-1)*V.w).frob_upper() for e in EDGES]
    maxima = [0.]*5
    ket_maxima = [0.]*5
    spin_maxima = [0.]*5
    for legs in subsets(tuple(EDGES)):
        u,v = Ball(1.),Ball(1.)
        repair = Ball.fraction(V.tau)
        for e in legs:
            u *= g0[group[:,e]]
            v *= g1[group[:,e]]
            repair *= prepared[e]
        q0,q1 = (n0*u*u).sum(),(n1*v*v).sum()
        gauge_round = upper_sqrt((n0*square(u-v)).sum())
        coefficient_round = upper_sqrt((e2*v*v).sum())
        A = Ball(gauge_round)+coefficient_round
        ket_maxima[len(legs)] = max(ket_maxima[len(legs)],upper(A))
        difference = A*(Ball(upper_sqrt(q0))+upper_sqrt(q1))
        attenuation = (1-V.a)*q0
        rel_projection = len(legs)*Ball(projector_drift)*q0
        maxima[len(legs)] = max(maxima[len(legs)],upper(difference+attenuation+repair+rel_projection))
        spin_maxima[len(legs)] = max(spin_maxima[len(legs)],
                                    upper((difference+attenuation+rel_projection)*F(1,2)))
    return projector_drift,ket_maxima,maxima,spin_maxima


class FrobeniusChecker:
    def __init__(self,local,cavity):
        self.V = local
        self.C = cavity
        self.density = [d.reshape(D,D)*local.w.reshape(D,D) for d in local.residuals]
        self.base_cache = {}

    def linear_action(self,A,kept):
        """Centered first variation with missing fields only outside kept."""
        V,C = self.V,self.C
        energy = Ball.fraction(V.h)
        gA = axis_operator(A,H0,0)*G
        repair = Ball(0.)
        for e in EDGES:
            if e in kept:
                continue
            f = V.boundary_field(C.u[e^2])
            gA += axis_operator(A,f,1+e)
            repair += (V.residuals[e]*f).sum()
            for j in EDGES:
                if (e,j) in C.msg:
                    f = V.boundary_field(C.msg[e,j])
                    observed = axis_operator(A,f,1+e)
                    gA += observed*ZOPS[j].reshape(16,1,1,1,1)
            energy += C.b[e]
        return gA-energy*A,repair-energy

    def gram_norm_sq(self,selected,kept=None):
        """Use the Gram of closed indices when at least three legs are open."""
        V = self.V
        A = V.gauged_ket(selected)
        if kept is None:
            B,repair = A,Ball(1.)
        else:
            B,repair = self.linear_action(A,kept)
        axes = [e+1 for e in selected]+[0]+[e+1 for e in EDGES if e not in selected]
        X = A.transpose(axes).reshape(D**len(selected),-1)
        Y = B.transpose(axes).reshape(D**len(selected),-1)
        if len(selected)<3:
            moment = Y@X.T
            density = Ball(1.)
            for e in selected:
                if density.m.ndim==0:
                    density = self.density[e]
                else:
                    density = (density[:,None,:,None]*self.density[e][None,:,None,:]).reshape(
                        density.m.shape[0]*D,density.m.shape[1]*D)
            return square(moment*V.a+repair*V.tau*density).sum()

        dense = A
        repair_norm_sq = Ball(1.)
        for e in selected:
            dense = axis_operator(dense,self.density[e],1+e)
            repair_norm_sq *= square(self.density[e]).sum()
        gram_A,gram_B = X.T@X,Y.T@Y
        pure = (gram_A*gram_B).sum()*V.a**2
        cross = (B*dense).sum()*repair*2*V.a*V.tau
        return pure+cross+repair_norm_sq*square(repair*V.tau)

    def projected_sq(self,kept,marked=False):
        result = Ball(0.)
        for selected in subsets(kept):
            sign = (-1)**(len(kept)-len(selected))
            if marked:
                value = self.gram_norm_sq(selected,kept)
            else:
                if selected not in self.base_cache:
                    self.base_cache[selected] = self.gram_norm_sq(selected)
                value = self.base_cache[selected]
            result += sign*value
        return result

    def independent_controls(self):
        kept = (0,1,2)
        for changed,T in ((False,self.V.value(kept)),(True,self.C.site_raw(kept))):
            raw = square(T).sum()
            for j in range(len(kept)):
                T = axis_operator(T,self.V.Q,j)
            direct = square(T).sum()
            gram = self.projected_sq(kept,changed)
            lo,hi = (direct-gram).endpoints()
            assert lo<=0<=hi
            lo,hi = (raw-gram).endpoints()
            assert lo>0, "deliberately missing Q was not detected"
        summary(stage="two direct rank-three checks passed",missing_projection_rejected=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source",default=SOURCE)
    p.add_argument("--source-sha256")
    p.add_argument("--bits",type=int,default=REPAIR_BITS)
    p.add_argument("--degree",type=int,choices=(2,3,4),default=4)
    p.add_argument("--include-marked",action="store_true")
    p.add_argument("--include-drift",action="store_true")
    p.add_argument("--controls",action="store_true")
    p.add_argument("--mask")
    args = p.parse_args()
    V = Local(args.bits,source=args.source,expected_hash=args.source_sha256)
    C = Cavity(V)
    C.solve()
    if args.include_drift:
        p0,ket,ordinary,spin = drift(V,args.source,args.source_sha256)
        summary(stage="local input perturbations by open degree",
                projector_change_upper=p0,gauged_ket_change_upper=ket,
                projected_ordinary_change_upper=ordinary,projected_z_change_upper=spin)
    grams = FrobeniusChecker(V,C)
    if args.controls:
        grams.independent_controls()
    for s in combinations(EDGES,args.degree):
        if args.mask is not None and s!=tuple(map(int,args.mask)):
            continue
        ordinary = grams.projected_sq(s)
        outputs = dict(stage="certified projected tensor norm",legs=s,
                       ordinary_frob_upper=upper_sqrt(ordinary))
        if args.include_marked:
            changed = grams.projected_sq(s,True)
            outputs["site_derivative_frob_upper"] = upper_sqrt(changed)
        summary(**outputs)


if __name__=="__main__":
    main()
