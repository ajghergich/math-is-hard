"""Check the lp3 perturbation margin of the two stored sweep tables."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from allowance import ALPHA, COUPLING, SOURCE, R, load, require, select, unique


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--logs",type=Path,default=Path("logs"))
    p.add_argument("--tables",type=Path,default=Path("tables"))
    p.add_argument("--inflation",type=Q,default=Q(501,500))
    a = p.parse_args()
    caps = load(a.logs,"local-caps")
    local = load(a.logs,"local")
    cfg = unique(caps,"coverage configuration")
    assert cfg["role"]=="local_caps" and cfg["operator_checks"]
    assert cfg["source_sha256"]==SOURCE and cfg["a"]==ALPHA and cfg["coupling"]==COUPLING
    assert cfg["state_sha256"]==unique(local,"coverage configuration")["state_sha256"]
    degrees = {r["mask"]:r for r in select(caps,"certified local cap")}
    assert set(degrees)=={i for i in range(16) if bin(i).count("1")>=2}
    paired = {(r["axis"],*r["masks"]):r for r in
              select(caps,"direct adjacent bound perturbation")}
    support = {(axis,i,j) for axis in (0,1) for i in degrees for j in degrees
               if (i>>(axis+2))&1 and (j>>axis)&1}
    assert set(paired)==support
    for sweep in ("ws","wn"):
        with np.load(a.tables/f"lp3_{sweep}_tight.npz",allow_pickle=False) as raw:
            one,joined = raw["one"],(raw["horizontal"],raw["vertical"])
        assert one.shape==(16,) and all(x.shape==(16,16) for x in joined)
        assert one[0]==1 and all(one[i]==0 for i in (1,2,4,8))
        assert all({(i,j) for i,j in np.argwhere(X>0)}==
                   {(i,j) for ax,i,j in support if ax==axis}
                   for axis,X in enumerate(joined))
        known = {i:R(r[f"exact_{sweep}_operator_upper"])/R(one[i])
                 for i,r in degrees.items() if i<15}
        require(max(known.values())<a.inflation,"a certified degree-two or degree-three cap exceeds inflation")
        local4 = R(degrees[15]["delta_frob_upper"])/R(one[15])
        pair = {(axis,i,j): R(paired[axis,i,j]["operator_difference_upper"])/R(joined[axis][i,j])
                for axis,i,j in support}
        require(max([local4,*pair.values()])<a.inflation-1,"not enough perturbation allowance")
        result = dict(sweep=sweep,
                      max_certified_small_mask_ratio=str(max(known.values())),
                      max_ordinary_pair_relative_perturbation=str(max(pair.values())),
                      max_ordinary_pair_relative_perturbation_approx=float(max(pair.values())),
                      degree_four_relative_perturbation_approx=float(local4),
                      remaining_relative_padding_approx=float(a.inflation-1-max(local4,max(pair.values()))))
        print(json.dumps(result),flush=True)


if __name__=="__main__":
    main()
