"""Checked spatial path primitive caps for the exact 24-bit repaired tensors."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys
from time import monotonic

import numpy as np

from geometry import DIR, add
REPAIR=Path(__file__).resolve().parents[1]/'repair'
sys.path.insert(0,str(REPAIR))
from ball import Ball, positive_add, positive_mul, up, upper_sum
from local_checker import Local, Cavity, require
from certified_cycles import reduced_blocks, spin_basis


P3=Path(__file__).resolve().parents[1]/'lead'/'p3.npy'
DIGEST='8e3cd08038bf805ef60ecd51eb51dd678c7f6ee7d145c7e58e4302d82adac618'
LP3_DIGEST='bd14bb7606b78eda2987fe97603159d143cd5000d530f482b30a4e911687fb47'


def frob_per_matrix(M):
    X=M.absolute_upper().reshape(*M.m.shape[:-2],-1)
    return up(np.sqrt(upper_sum(positive_mul(X,X),axis=-1)))


def spectral_upper(M):
    """Use arbitrary numerical SVD factors as the inputs of a checked norm bound."""
    U,sigma,V=np.linalg.svd(M.m,full_matrices=False)
    U=Ball(U)
    V=Ball(V)
    I=Ball(np.eye(M.m.shape[-1]))
    Udev=frob_per_matrix(U.transpose(0,2,1)@U-I)
    Vdev=frob_per_matrix(V@V.transpose(0,2,1)-I)
    f=up(np.sqrt(positive_add(1.,Udev)))
    g=up(np.sqrt(positive_add(1.,Vdev)))
    delta=frob_per_matrix(M-(U*sigma[:,None,:])@V)
    return positive_add(positive_mul(positive_mul(f,g),np.max(np.abs(sigma),axis=-1)),delta)


def conditioned_blocks(C):
    blocks=reduced_blocks(C)
    result=[]
    for s,(M,D) in enumerate(blocks):
        p=M.m.shape[-1]
        arms=spin_basis(s)
        a_m=np.zeros((4,4,p,p))
        a_r=np.zeros_like(a_m)
        for i,j in product(range(4),repeat=2):
            if i==j^2:continue
            H=C.site(i,j^2)
            L=arms[i//2].transpose(0,2,1)
            R=arms[j//2]
            A=(L@H@R).sum(axis=0)/(2*s+1)
            a_m[i,j],a_r[i,j]=A.m,A.r
        A=Ball(a_m,a_r)
        d_m=np.zeros((4,4,4,p,p))
        d_r=np.zeros_like(d_m)
        for (i,j,k),Y in D.items():
            B=Y-A[i,j]@M[j,k]
            d_m[i,j,k],d_r[i,j,k]=B.m,B.r
        result.append((M,A,Ball(d_m,d_r)))
    return result


def rows(steps):
    data=[[] for _ in range(steps+1)]
    def go(d,path,seen,x):
        if len(path)>steps+1:
            raise ValueError('word overflow')
        data[len(path)-1].append((path,x))
        if len(path)==steps+1:return
        for j in range(4):
            p=add(x,j)
            if p not in seen:
                go(j^2,path+(j^2,),seen|{p},p)
    for j in range(4):go(j,(j,),{(0,0),DIR[j]},(0,0))
    return data


def radial_words(B,data):
    M,A,C=B
    words=np.asarray([w for w,z in data],dtype=int)
    p=M.m.shape[-1]
    n=len(words)
    L=Ball(np.broadcast_to(np.eye(p),(n,p,p)))
    D=Ball(np.zeros_like(L.m))
    for i in range(words.shape[1]-1):
        a,b=words[:,i],words[:,i+1]
        X=M[a,b]
        N=D@X+L@A[a,b]
        if i:
            N+=prev@C[words[:,i-1],a,b]
        prev=L
        L=L@X
        D=N
    return L,D


def build(source=P3,digest=DIGEST):
    V=Local(source=source,expected_hash=digest)
    C=Cavity(V)
    eta,r,u=C.solve()
    print('verified cavity residual upper',eta,'enclosed u radius',r,flush=True)
    L=conditioned_blocks(C)
    data=rows(6)
    d=np.zeros((7,4,4,13,13,3))
    u=np.zeros_like(d)
    e=np.zeros((4,4,13,13,3))
    for s,B in enumerate(L):
        for t,items in enumerate(data):
            for start in range(0,len(items),128):
                block=items[start:start+128]
                X,D=radial_words(B,block)
                N= spectral_upper(X) if t else np.ones(len(block))
                H= spectral_upper(D) if t else np.zeros(len(block))
                E= None
                if t==2:
                    w=np.asarray([w for w,z in block],dtype=int)
                    E=spectral_upper(B[2][w[:,0],w[:,1],w[:,2]])
                for i,(w,(x,y)) in enumerate(block):
                    key=(w[0],w[-1],x+6,y+6,s)
                    u[t][key]=positive_add(u[t][key],N[i])
                    d[t][key]=positive_add(d[t][key],H[i])
                    if E is not None:e[key]=positive_add(e[key],E[i])
        print('validated spin path words',s,[len(w) for w in data],flush=True)
    return u,d,e


def row_sum(M):
    return np.max(upper_sum(M.reshape(4,-1,3),axis=1),axis=0)


def validate_caps(U,D,E,broken=False,model="p3"):
    # All comparisons of scalar caps use exact rationals.
    if model=='p3':
        l,c,m,h,corr=(183,547,51),(166,156,199),(172,75,182),(83,313,11),Q(54,100)
    else:
        l,c,m,h,corr=(170,507,43),(161,158,200),(177,80,229),(76,307,10),Q(49,100)
    lam=tuple(Q(x,1000) for x in l)
    if broken:lam=(lam[0],corr,lam[2])
    coefficient=tuple(Q(x,100) for x in c)
    mark=tuple(Q(x,100) for x in m)
    cross=tuple(Q(x,1000) for x in h)
    o=np.array([row_sum(M) for M in U])
    d=np.array([row_sum(M) for M in D])
    h=row_sum(E)
    for s in range(3):
        require(Q.from_float(o[6,s])<=lam[s]**6,'rate below validated row upper')
        for t in range(7):
            require(Q.from_float(o[t,s])<=coefficient[s]*lam[s]**t,'prefix row cap insufficient')
            if t:require(Q.from_float(d[t,s])<=mark[s]*t*lam[s]**t,'marked row cap insufficient')
        require(Q.from_float(h[s])<=cross[s],'crossing mark cap insufficient')
    print('certified ordinary row bounds',o.tolist(),flush=True)
    print('certified derivative row bounds',d.tolist(),flush=True)
    print('certified boundary crossing row bounds',h.tolist(),flush=True)
    print('exact caps for lambda,C,m,h',[[str(x) for x in f] for f in (lam,coefficient,mark,cross)],
          flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path)
    p.add_argument('--model',choices=('p3','lp3'),default='p3')
    a=p.parse_args()
    t=monotonic()
    source,digest=(P3,DIGEST) if a.model=='p3' else (P3.with_name('lp3.npy'),LP3_DIGEST)
    W=build(source,digest)
    validate_caps(*W,model=a.model)
    try:
        validate_caps(*W,broken=True,model=a.model)
    except ValueError as error:
        require('rate' in str(error),'unexpected broken-control failure')
        print('corrupted spin-1 rate rejected',flush=True)
    else:
        raise ValueError('broken rate passed')
    if a.output:
        np.savez_compressed(a.output,u=W[0],d=W[1],cross=W[2],source=np.array(digest))
        print('path-table sha256',sha256(a.output.read_bytes()).hexdigest(),flush=True)
    print('elapsed',monotonic()-t,flush=True)


if __name__=='__main__':
    main()
