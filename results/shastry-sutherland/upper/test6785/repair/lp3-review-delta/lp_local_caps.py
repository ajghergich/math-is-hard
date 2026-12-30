"""Certified local array and adjacent-contraction perturbations for strip tables."""

import argparse
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

import numpy as np

from ball import Ball, reduction_error
from certified_bridges import spectral_upper
from exact_marginals import ExactGramLocal
from local_checker import EDGES, axis_operator, summary
from local_bounds import FrobeniusChecker, upper, upper_sqrt
from log_context import context


FAST = Path(__file__).resolve().parent/"fast-reference"
sys.path.insert(0,str(FAST))
from path import build


def project(T,Q):
    for axis in range(T.m.ndim):
        T = axis_operator(T,Q,axis)
    return T


def spectral(virtual,legs,input_sides):
    inside = tuple(k for k,i in enumerate(legs) if i in input_sides)
    outside = tuple(k for k,i in enumerate(legs) if i not in input_sides)
    out = virtual.transpose(*inside,*outside).reshape(121**len(inside),-1)
    if min(out.m.shape)==1:
        return out.frob_upper()
    if out.m.shape[0]<out.m.shape[1]:
        out = out.T
    return spectral_upper(out)


def raw_projected(v,legs):
    raw = np.array(v.value(legs),copy=True)
    for axis in range(raw.ndim):
        Z = np.moveaxis(raw,axis,0)
        collapsed = np.einsum("i,i...->...",v.edge,Z)
        Z -= np.einsum("i,...->i...",v.edge,collapsed)
    return raw


def four_degree(V,v):
    # Match the numerical K array used by ordinary and reflected sectors.
    dim = V.V.ket.m.shape[1]
    root = 1/np.sqrt(v.s)
    powers = ((1,dim,1,1,1),(1,1,dim,1,1),(1,1,1,dim,1),(1,1,1,1,dim))
    K = v.x.copy()
    for shape in powers:
        K *= root.reshape(shape)
    exact = V.V.gauged_ket(tuple(EDGES))
    raw = Ball(K)
    error = (exact-raw).frob_upper()
    raw_size = raw.frob_upper()
    exact_size = exact.frob_upper()
    d = Ball((V.V.edge-Ball(v.edge)).frob_upper())
    raw_vacuum_sq = sum(Fraction.from_float(float(x))**2 for x in v.edge)
    raw_vacuum = upper_sqrt(Ball.fraction(raw_vacuum_sq))
    assert raw_vacuum <= 1+2.0**-46
    projector_defect = d*(1+raw_vacuum)
    failed_weight = Ball(0.)
    for _ in EDGES:
        failed_weight = (1+projector_defect)*failed_weight+projector_defect
    repair = Ball.fraction(V.V.tau)
    for matrix in V.density:
        repair *= (V.V.Q@matrix.reshape(-1)).frob_upper()
    # The direct sector build uses a 16-term dot at each entry. A single
    # projector's dot, outer product and subtraction cost at most four
    # times the 121-term reduction bound in relative Frobenius norm.
    per_projection = Ball(4*reduction_error(121))
    error_growth = Ball(reduction_error(16))
    for _ in EDGES:
        error_growth = ((1+projector_defect+per_projection)*error_growth
                        + per_projection*(1+failed_weight))
    # At this ket norm, the absolute underflow terms for the full arrays
    # are much smaller than the spare part of 2^-38.
    assert upper(error_growth) < 2.0**-39 and raw_size>1
    reduction = Ball(2.0**-38)
    numerical = reduction*raw_size*raw_size
    # If R is the repaired projected tensor and X the dyadic raw
    # approximation, f bounds |R−alpha X|. Then alpha|R−X| is
    # at most f+(1−alpha)|R|, which avoids charging the unprojected norm.
    f = Ball(error)*(Ball(raw_size)+exact_size)+repair
    f += failed_weight*raw_size*raw_size+numerical
    norm = upper_sqrt(V.projected_sq(tuple(EDGES)))
    difference = (f+(1-V.V.a)*Ball(norm))/V.V.a
    return upper(difference), norm, dict(
        ket_frob_upper=exact_size,numerical_ket_frob_upper=raw_size,
        ket_difference_upper=error,projector_difference_upper=upper(projector_defect),
        numerical_vacuum_frob_upper=raw_vacuum,
        raw_roundoff_growth_upper=upper(error_growth),
        projected_repair_term_upper=upper(repair),
        raw_sector_roundoff_reserve=upper(numerical))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source",required=True)
    p.add_argument("--source-sha256",required=True)
    p.add_argument("--masks",type=int,nargs="+",default=list(range(16)))
    p.add_argument("--skip-spectral",action="store_true")
    args = p.parse_args()
    V = ExactGramLocal(bits=24,source=args.source,expected_hash=args.source_sha256)
    context("local_caps",V,masks=args.masks,operator_checks=not args.skip_spectral)
    v = build(args.source,"01110")
    # FrobeniusChecker uses only the ordinary component in this check.
    calculator = FrobeniusChecker(V,None)
    caps = {}
    for mask in args.masks:
        legs = tuple(i for i in EDGES if mask>>i&1)
        if len(legs)<2:
            continue
        if mask==15:
            delta,bound,details = four_degree(calculator,v)
            # Frobenius bounds the exact raw center as well by the same error.
            caps[mask] = delta,bound,upper(Ball(bound)+delta)
            summary(stage="certified local cap",mask=mask,legs=legs,delta_frob_upper=delta,
                    exact_frob_upper=bound,**details)
            continue
        first = project(V.value(legs),V.Q)
        second = Ball(raw_projected(v,legs))
        difference = (first-second).frob_upper()
        norm = first.frob_upper()
        raw = second.frob_upper()
        caps[mask] = difference,norm,raw
        details = {}
        if not args.skip_spectral:
            details["exact_ws_operator_upper"] = spectral(first,legs,(0,1))
            details["exact_wn_operator_upper"] = spectral(first,legs,(0,3))
        summary(stage="certified local cap",mask=mask,legs=legs,
                delta_frob_upper=difference,exact_frob_upper=norm,
                numerical_frob_upper=raw,**details)
    for axis in (0,1):
        im,jm = (1 << (axis+2)),(1 << axis)
        for i,j in product(caps,repeat=2):
            if not i&im or not j&jm:
                continue
            left,new_left,old_left = caps[i]
            right,new_right,old_right = caps[j]
            joint = min(upper(Ball(left)*new_right+Ball(old_left)*right),
                        upper(Ball(right)*new_left+Ball(old_right)*left))
            summary(stage="direct adjacent bound perturbation",axis=axis,masks=[i,j],
                    operator_difference_upper=joint)


if __name__=="__main__":
    main()
