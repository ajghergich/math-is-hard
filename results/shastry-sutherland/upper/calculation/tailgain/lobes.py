"""Calculate weighted loop emissions with a magnetic-zero connector."""
from context import *
from itertools import combinations
from functools import lru_cache
from pathlib import Path
from collections import Counter
import gc
cache=tables()
assert digest(T/'blocks.npz')=='69078543af44ea810709c2ff7a7155de6090bbf4df37997f797b97a166dd7173'
import mag
import bridge
from mag import GRID,MAG,norm,Mag,step,pieces,hypot_upper
from frobenius import World,UNDERFLOW
from local_checker import ZOPS,link_entries
from local_bounds import FrobeniusChecker
from certified_cycles import spin_basis
import dumbbells as dumb
from ball import enclosing_norm_radius
from certify_sparse import sqrt_upper
from common import q,ceil_float
W=World.from_ball
D=20
P=400
C=None
def begin():
    global C,V,paths
    C=c.pin_model()
    V=C.V
    assert C.V.a==F(state['a']) and C.V.h==F(state['onsite_exact']) and c.G==g
    V.gauged.clear()
    C.L=C.rhs=None
    paths=c.ExactPaths.__new__(c.ExactPaths)
    paths.C=C
    paths.B=[tuple(Ball(cache['p%d%d'%(s,j)],cache['r%d%d'%(s,j)]) for j in range(3)) for s in range(5)]
    memory('cavity and radial tables')
def signs(i):return 1 if i<2 else -1
def slices(legs,A):
    # Rows contain a ket pair and one connector index. Each product keeps
    # equal connector weights and equal signed pair weights at the two ends.
    u,z,j=legs
    sg=tuple(map(signs,legs))
    pair=(sg[0]*MAG[:,None]+sg[1]*MAG).ravel()
    row=(pair[:,None]+sg[2]*MAG).ravel()
    order=tuple(1+i for i in legs)+(0,1+(6-u-z-j))
    def view(X):return W(X.transpose(order).reshape(D**3,-1))
    X=view(A)
    columns={}
    seen=np.zeros(X.m.shape[1],bool)
    for r,idx in pieces(row).items():
        cols=np.flatnonzero(np.any(X.m[idx]!=0,axis=0))
        assert not np.any(seen[cols])
        seen[cols]=True
        columns[r]=cols
    blocks=[]
    ix=np.empty(D**3,np.int32)
    off=np.empty_like(ix)
    size=0
    for t,aa in pieces(pair).items():
        for h,bb in pieces(MAG).items():
            ids=(aa[:,None]*D+bb).ravel()
            cols=columns[t+sg[2]*h]
            ix[ids]=np.arange(len(ids))
            off[ids]=size+len(ids)*ix[ids]
            loc=np.ix_(ids,cols)
            blocks.append((size,len(ids),loc,X.m[loc]))
            size+=len(ids)**2
    assert size<1<<22
    where={}
    for t,I in GRID.items():
        v=-sg[0]*sg[1]*t
        J=GRID[v]
        a,b,d=[y.astype(np.int32) for y in np.ix_(I,J,GRID[0])]
        i=((a//D)*D+(b//D))*D+d//D
        k=((a%D)*D+(b%D))*D+d%D
        assert np.array_equal(row[i],row[k]) and np.array_equal(pair[i//D],pair[k//D])
        where[t,v,0]=off[i]+ix[k]
    assert sum(p.size for p in where.values())==size
    # Every product position goes to one paired double index.
    assert np.array_equal(np.sort(np.concatenate([p.ravel() for p in where.values()])),np.arange(size))
    print('connector',legs,'positions',size,'largest block',max(x[1] for x in blocks))
    def raw(B,repair):
        Y=X if B is A else view(B)
        residual=Y.m.copy()
        values=np.empty(size)
        for offset,length,loc,mat in blocks:
            values[offset:offset+length*length].reshape(length,length)[:] = Y.m[loc]@mat.T
            residual[loc]=0.
        f=norm(residual)
        assert f<F(1,10**5)
        radius=Y.cap()*X.r+(Y.r+f+step(320)*Y.N)*X.N+P**3*UNDERFLOW
        G=Mag({k:values[idx] for k,idx in where.items()},radius).scale(Ball.fraction(V.a))
        if repair is not None:
            # The product of the repair densities has zero-weight support.
            plain=Ball.fraction(V.tau)*repair
            for i,e in enumerate(legs):
                y=V.residuals[e].reshape(P)*V.w
                cut=y.m.copy()
                cut[GRID[0]]=0.
                assert not cut.any()
                plain=plain[...,None]*y[GRID[0]]
            # For an input loop leg a possible off-support error must also
            # be charged. Use the entire density radius in a product bound.
            z=W(Ball.fraction(V.tau)*repair)
            for i,e in enumerate(legs):
                qv=W(V.residuals[e].reshape(P)*V.w)
                m=z.m[...,None]*qv.m[GRID[0]]
                err=z.r*qv.cap()+z.N*(qv.r+step(1)*qv.N)+P**(i+1)*UNDERFLOW
                z=World(m,err)
            assert np.array_equal(plain.m,z.m)
            G=G+Mag({(0,0,0):z.m},z.r)
        return G
    return raw

@lru_cache(None)
def projection(j,r):
    B=spin_basis(r)[j//2][r]
    if r==0:B=V.Q@B
    cut=B.m.copy()
    cut[GRID[0]]=0.
    assert not cut.any()
    return B
@lru_cache(None)
def output_grid(n):return {0:np.arange(n)}
def projected(G,j,r):
    U=W(projection(j,r)[GRID[0]])
    data={k:v@U.m for k,v in G.data.items()}
    radius=G.r+(U.r+step(116)*U.N)*G.N+P**3*UNDERFLOW
    return Mag(data,radius,(GRID,GRID,output_grid(U.m.shape[1])))

@lru_cache(None)
def rotation(y):
    blocks=[spin_basis(s)[y//2][m] for s in range(5) for m in range(2*s+1)]
    A=Ball(np.concatenate([a.m for a in blocks],1),np.concatenate([a.r for a in blocks],1))
    return W((V.Q@A).T)

def fold(G,u,z):
    X=G.axis(rotation(u^2),0,F(1)).axis(rotation(z),1,F(1))
    rev=[]
    for g in X.grids[:2]:
        rev.append({int(v):(k,i) for k,arr in g.items() for i,v in enumerate(arr)})
    result=[]
    a=0
    for s,n in enumerate((26,49,31,9,1)):
        pieces0=[]
        for m in range(2*s+1):
            i,k=zip(*(rev[0][t] for t in range(a,a+n)))
            j,h=zip(*(rev[1][t] for t in range(a,a+n)))
            assert len(set(i))==len(set(j))==1
            tag=(i[0],j[0],0)
            assert tag in X.data
            pieces0.append(X.data[tag][np.ix_(k,h)])
            a+=n
        B=Ball(np.stack(pieces0)).sum(axis=0)
        result.append(World(B.m,q(enclosing_norm_radius(B))+hypot_upper([X.r]*(2*s+1))))
    assert a==P
    return result

@lru_cache(None)
def field(x,e):
    return c.field(C,(x,),e)
def neighbor(ordinary,ops,e,x,axis):
    sides=(e^2,x)
    Z=sum(ops[i].axis(W(V.value(sides,k).T),axis).scale(Ball.fraction(r))
          for i,k,r in link_entries(e))
    Z-=ordinary.axis(W(V.value(sides).T),axis).scale(C.b[e])
    Z-=ordinary.axis(W(c.outer(field(x,e^2),V.edge)),axis)
    return Z

def maps(legs,A,L,repair):
    u,z,j=legs
    raw=slices(legs,A)
    N=projected(raw(A,Ball(1.)),j,0)
    U=fold(N,u,z)
    D0=fold(projected(raw(L,repair),j,0),u,z)
    d={}
    for k in range(4):
        s=raw(A*ZOPS[k].reshape(16,1,1,1,1),None)
        d[k]=projected(s,j,0)
        yield ('spin',k),fold(projected(s,j,1),u,z)
        del s
    for axis,e in enumerate((u,z)):
        for x in range(4):
            if x==e^2:continue
            G=neighbor(N,d,e,x,axis)
            yield ('end',axis,x),fold(G,u if axis else x,x if axis else z)
    yield ('ordinary',),U
    yield ('site',),D0

def corrected(legs,source):
    u,z,j=legs
    scalar=projection(j,0)
    dual=(scalar.T@C.u[j]).reshape(26)
    spin=[(projection(j,1).T@C.z[j,k]).reshape(49) for k in range(4)]
    for r,M in enumerate(paths.B):
        cycle=M[0][z,u^2].T*(2*r+1)
        for key,op in [(('site',),dual)]+[(('spin',k),spin[k]) for k in range(4)]:
            source[key][r]=source[key][r]-W(cycle[:,:,None]*op)
    return source
def apply_map(matrices,radial,h=0):
    return sum(W(X[h]).reshape(-1)@M.reshape(-1,M.m.shape[2]) for X,M in zip(radial,matrices))
def act(S,word):
    full=paths.radial(word)
    U=apply_map(S['ordinary',],full)
    D0=apply_map(S['site',],full)+apply_map(S['ordinary',],full,1)
    D0+=apply_map(S['end',0,word[1]],paths.radial(word[1:]))
    D0+=apply_map(S['end',1,word[-2]^2],paths.radial(word[:-1]))
    W0=[apply_map(S['spin',k],full) for k in range(4)]
    return U,D0,W0

def compare(legs,S,word):
    u,z,j=legs
    U,H,Z=act(S,word)
    A,B,D0=dumb.one_lobe(C,paths,word,j)
    scalar=spin_basis(0)[j//2][0]
    vector=spin_basis(1)[j//2][1]
    exact=[scalar.T@A,scalar.T@B,*[vector.T@D0[k] for k in range(4)]]
    for got,want in zip([U,H,*Z],exact):
        diff=got-W(want.reshape(-1))
        assert diff.N<=diff.r
        assert got.N>2*diff.r
        print('connector control',word,float(got.N),float(diff.N),float(diff.r))
    for x in range(4):
        if x==j^2:continue
        got=force_value(j,U,Z,x)
        exact_force=spin_basis(0)[(x^2)//2][0].T@dumb.force(C,A,D0,j,x)
        diff=got-W(exact_force.reshape(-1))
        assert diff.N<=diff.r and got.N>diff.r
        print('force check',word,x,float(got.N),float(diff.N),float(diff.r))
    broke=H-apply_map(S['end',0,word[1]],paths.radial(word[1:]))-W(exact[1].reshape(-1))
    assert broke.N>broke.r
    print('rejected omitted left marked end',word)
def bounds(matrices):
    out=[]
    for M in matrices:
        y=Ball(M.m.reshape(-1,M.m.shape[-1]))
        gram=y.T@y
        cap=q(sqrt_upper(Ball(cp.spectral_upper(Ball.stack([gram]))[0])))+M.r
        out.append(ceil_float(cap))
    return out
def force_value(j,U,spin,x):
    Z,M,energy=forces[j,x]
    vec=World(np.concatenate([s.m for s in spin]),hypot_upper(s.r for s in spin))
    return vec@W(Z)-(U@W(M)).scale(energy)
def generate(legs,inputs,control,maximum):
    u,z,j=legs
    S=corrected(legs,dict(maps(legs,*inputs)))
    assert len(S)==12
    memory('built maps '+str(legs))
    words=[x for n in range(4,maximum+1,2) for x in c.rooted_polygons(n) if (x[0],x[-1]^2)==(u,z)]
    if control:
        for x in (next(w for w in words if len(w)==n) for n in (4,6)):
            compare(legs,S,x)
    short={}
    for w in words:
        U,H,S0=act(S,w)
        force=max(force_value(j,U,S0,x).cap() for x in range(4) if x!=j^2)
        short[''.join(map(str,w))]=[ceil_float(x) for x in (U.cap(),H.cap(),hypot_upper(z.cap() for z in S0),force)]
    return dict(legs=legs,state=c.STATE,g=str(g),cut=maximum,short=short,linear={str(k):bounds(v) for k,v in S.items()})
def main():
    print('source',digest(T/'lobes.py'),digest(T/'context.py'))
    begin()
    global forces
    assert len(sys.argv)==1
    dst=T/'lobes'
    dst.mkdir()
    print('bridge source',digest(T/'bridge.py'))
    constants,forces=bridge.compute(C,paths.B)
    dump(dst/'bridge.json',list(map(str,constants)))
    print('bridge constants',list(map(float,constants)),digest(dst/'bridge.json'))
    memory('validated bridge')
    n=10
    check=FrobeniusChecker(V,C)
    for mask in combinations(range(4),3):
        V.gauged.clear()
        A=V.gauged_ket(mask)
        L,rep=check.linear_action(A,mask)
        for j in sorted(mask,reverse=True):
            u,z=sorted(set(mask)-{j})
            data=generate((u,z,j),(A,L,rep),(u,z,j) in ((0,1,2),(1,2,3)),n)
            dump(dst/(''.join(map(str,(u,z,j)))+'.json'),data)
            paths.radial.cache_clear()
            gc.collect()
            memory('wrote emissions '+str((u,z,j))+' '+str(len(data['short'])))
            print('saved',digest(dst/(''.join(map(str,(u,z,j)))+'.json')))
        del A,L
    print('complete all twelve loop-to-connector maps')
if __name__=='__main__':main()
