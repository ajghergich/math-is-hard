"""Spin-resolved linear emission caps for long LP3 dumbbell lobes."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json

import numpy as np

from common import (A, Ball, ExactPaths, LAMBDA, RADIALDIM, STATE, ceil_float, iprod,
                    loop_path, moments, nuclear_upper, pin_model, q, require)
from certified_cycles import spin_basis
from certify_paths import spectral_upper
from certify_sparse import sqrt_upper
from dumbbells import linear, plus, rows
from frobenius import Triples, World, adjacent


def emission(C, tensor, loop_ports, output, spin_out):
    u,z=loop_ports
    j=output
    V=C.V
    if spin_out==0:
        out = (V.Q @ spin_basis(0)[j//2][0]).T
    else:
        out = spin_basis(1)[j//2][1].T
    X = tensor.axis(World.from_ball(out),2,F(1))
    caps=[]
    for s in range(3):
        left=spin_basis(s)[(u^2)//2]
        right=spin_basis(s)[z//2]
        S = sum(X.axis(World.from_ball((V.Q @ L).T),0,F(1))
                 .axis(World.from_ball((V.Q @ R).T),1,F(1)) for L,R in zip_balls(left,right))
        v = S.m.shape[-1]
        M = S.m.reshape(-1,v)
        B=Ball(M)
        gram=B.T @ B
        k=q(sqrt_upper(Ball(spectral_upper(Ball.stack([gram]))[0])))
        caps.append(ceil_float((k+S.r)*q(RADIALDIM[s])))
    return np.asarray(caps)


def zip_balls(L,R):
    for m in range(L.m.shape[0]):
        yield L[m],R[m]


def linear_caps(C,paths,T,u,z,j):
    V=C.V
    legs=(u,z,j)
    U=emission(C,T.get(legs),(u,z),j,0)
    D=emission(C,T.get(legs,'local'),(u,z),j,0)
    spin_bounds=[emission(C,T.get(legs,p),(u,z),j,1) for p in range(4)]
    W=np.asarray([sqrt_upper(sum(Ball(float(b[s]))*float(b[s]) for b in spin_bounds))
                  for s in range(3)])
    cycle=[q(nuclear_upper(M[z,u^2]))*(2*s+1) for s,(M,_,_) in enumerate(paths.B)]
    base_dual=q(C.u[j].frob_upper())
    base_spin=q(Ball.stack([C.z[j,i] for i in range(4)]).frob_upper())
    D=np.asarray([ceil_float(q(x)+base_dual*y) for x,y in zip(D,cycle)])
    W=np.asarray([ceil_float(q(x)+base_spin*y) for x,y in zip(W,cycle)])
    L,R={},{}
    for x in range(4):
        if x!=u^2:
            H=adjacent(T,legs,0,x)
            L[x]=emission(C,H,(x,z),j,0)
        if x!=z^2:
            H=adjacent(T,legs,1,x)
            R[x]=emission(C,H,(u,x),j,0)
    return U,D,W,L,R


def one(C,paths,T,j,u,z,minimum,cut,bridge):
    m,a,b,J,e,f=bridge
    U,D,W,L,R=linear_caps(C,paths,T,u,z,j)
    out=[F(0)]*5
    for k in range(minimum,cut+1,2):
        X,Y,P,Q=loop_path(paths,u,z,k)
        o=q(iprod(U,X))
        d=q(iprod(D,X))+q(iprod(U,Y))
        d+=sum(q(iprod(K,P[x])) for x,K in L.items())
        d+=sum(q(iprod(K,Q[x])) for x,K in R.items())
        w=q(iprod(W,X))
        force=f*w+e*m*o
        out=plus(out,[A**k*a for a in (o,k*o,d,w,force)])
    O,M,D0=moments(cut+1)
    o,k,d=linear(U,O),linear(U,M),linear(D,O)+linear(U,D0)
    d+=sum(linear(H,tuple(o/l for o,l in zip(O,LAMBDA))) for H in (*L.values(),*R.values()))
    w=linear(W,O)
    force=f*w+e*m*o
    out=plus(out,[A*a for a in (o,k+o,d,w,force)])
    return out


def main():
    p=argparse.ArgumentParser()
    p.add_argument('section',choices=('calculate','join'))
    p.add_argument('files',nargs='*')
    p.add_argument('--port',type=int,choices=range(4))
    p.add_argument('--pair',type=int,choices=range(3))
    p.add_argument('--minimum',type=int,default=10)
    p.add_argument('--cut',type=int,default=26)
    a=p.parse_intermixed_args()
    if a.section=='join':
        rows0=[[F(0)]*5 for _ in range(4)]
        keys=set()
        bridge=None
        for path in a.files:
            lines=open(path).read().splitlines()
            require(lines[-1].startswith('Light exit 0,'),'invalid lobe tail log')
            x,=[json.loads(t) for t in lines if t.startswith('{"stage": "lobe-tail-shard"')]
            require(x['state']==STATE and x['minimum']==a.minimum and x['cut']==a.cut,
                    'lobe tail input mismatch')
            key=(x['port'],x['pair'])
            require(key not in keys,'duplicate lobe tail shard')
            keys.add(key)
            if bridge is None:
                bridge=x['bridge']
            require(bridge==x['bridge'],'bridge constants conflict')
            rows0[key[0]]=plus(rows0[key[0]],list(map(q,x['bounds'])))
        require(keys=={(j,k) for j in range(4) for k in range(3)},'incomplete lobe tail')
        print(json.dumps(dict(family='dumbbell',section='far',minimum=a.minimum,cut=a.cut,
                              bridge=bridge,rows=[list(map(ceil_float,row)) for row in rows0])),flush=True)
        return
    require(a.minimum>=8 and a.minimum%2==0 and a.cut>=a.minimum and a.cut%2==0,
            'invalid lobe tail lengths')
    require(a.port is not None and a.pair is not None,'port and pair are required')
    C=pin_model()
    paths=ExactPaths(C,True,a.cut)
    T=Triples(C)
    bridge=tuple(map(ceil_float,rows(C)))
    u,z=list(combinations([x for x in range(4) if x!=a.port],2))[a.pair]
    vals=one(C,paths,T,a.port,u,z,a.minimum,a.cut,tuple(map(q,bridge)))
    print(json.dumps(dict(stage='lobe-tail-shard',state=STATE,port=a.port,pair=a.pair,
                          minimum=a.minimum,cut=a.cut,bridge=bridge,
                          bounds=list(map(ceil_float,vals)))),flush=True)


if __name__=='__main__':
    main()
