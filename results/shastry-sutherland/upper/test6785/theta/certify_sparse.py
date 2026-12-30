"""Outward budget for p3 leafless networks with at least three junctions.

Each maximal degree-two path must have at least eight edges. This uses the
checked primitive tables made by certify_paths.py for the same exact state.
"""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,product
from math import comb
from pathlib import Path

import numpy as np

from geometry import DIR
from certify_paths import P3,DIGEST,LP3_DIGEST,require,spectral_upper
from ball import Ball, enclosing_norm_radius, reduction_error, positive_add, positive_mul, up, upper_sum
from local_checker import Local,Cavity,link_entries,ZOPS
from local_bounds import FrobeniusChecker


HERE=Path(__file__).resolve().parent
TABLE='4bcaf5af914fa0ffc3709326adc17020f895da5769b5e4d2068c4d4be18752e9'
A=Q(50,49)
BADGE=(Q(19,20),Q(5,4),Q(6,5))
TRI_OP=Q(1,4)
LAM=tuple(Q(x,1000) for x in (183,547,51))
COEFF=tuple(Q(x,100) for x in (166,156,199))
MARK=tuple(Q(x,100) for x in (172,75,182))
CROSS=tuple(Q(x,1000) for x in (83,313,11))
DIMS=tuple(up(np.sqrt(float(k))) for k in (13,63,45))


def to_upper(x):
    f=float(x)
    return up(f) if Q.from_float(f)<x else f


def to_q(x):
    return Q.from_float(float(x))


def sqrt_upper(ball):
    h = ball.endpoints()[1]
    require(h >= 0,'negative norm-square upper endpoint')
    return float(up(np.sqrt(h)))


class Primitive:
    def __init__(self,model='p3'):
        source,digest=(P3,DIGEST) if model=='p3' else (P3.with_name('lp3.npy'),LP3_DIGEST)
        V=Local(source=source,expected_hash=digest)
        C=Cavity(V)
        eta,_,_=C.solve()
        require(eta<1,'cavity solve failed')
        self.V,self.C=V,C
        self.F=FrobeniusChecker(V,C)
        self.zsq={}

    def z_norm_sq(self,legs,p):
        legs=tuple(sorted(legs))
        key=(legs,p)
        if key not in self.zsq:
            if len(legs)<3:
                Y=self.V.value(legs,p)
                self.zsq[key]=(Y*Y).sum()
            else:
                A=self.V.gauged_ket(legs)
                B=A*ZOPS[p].reshape(16,1,1,1,1)
                selected=tuple(1+e for e in legs)
                order=(*selected,0,*(e+1 for e in range(4) if e not in legs))
                d=11**len(legs)
                X=A.transpose(order).reshape(d,-1)
                Y=B.transpose(order).reshape(d,-1)
                self.zsq[key]=((X.T@X)*(Y.T@Y)).sum()*self.V.a**2
        return self.zsq[key]

    def projected_part(self,projection,unprojected,p=None):
        acc=Ball(0.)
        for m in range(len(projection)+1):
            for subset in combinations(projection,m):
                legs=tuple(sorted((*subset,*unprojected)))
                if p is None:
                    if legs not in self.F.base_cache:
                        self.F.base_cache[legs]=self.F.gram_norm_sq(legs)
                    M=self.F.base_cache[legs]
                else:
                    M=self.z_norm_sq(legs,p)
                acc += (-1)**(len(projection)-m)*M
        return sqrt_upper(acc)

    def field(self,legs,e):
        V,C=self.V,self.C
        ans=V.value(legs,fields={e:V.boundary_field(C.u[e^2])})
        for p in range(4):
            if (e,p) in C.msg:
                ans+=V.value(legs,p,{e:V.boundary_field(C.msg[e,p])})
        return ans-C.b[e]*V.value(legs)

    def degree2(self,marked,other):
        V,C=self.V,self.C
        i=marked^2
        raw=[V.value((i,other),p)@V.Q for p in range(4)]
        raw.append(V.value((i,other))@V.Q)
        B=Ball.stack(raw)
        z=spectral_upper(B)
        field=(V.Q@self.field((other,),i)).frob_upper()
        return z[:4],z[4],field

    def checked_tri_op(self):
        V=self.V
        worst=0.
        for legs in combinations(range(4),3):
            M=V.value(legs)
            p=len(V.edge.m)
            outside=V.edge.reshape(p,1)
            for j in range(3):
                X=M.moveaxis(j,0)
                Y=X.reshape(p,-1)
                E=Y-outside@(outside.T@Y)
                M=E.reshape(*X.m.shape).moveaxis(0,j)
            for j in range(3):
                X=M.moveaxis(j,0).reshape(p,-1)
                P=X.m @ X.m.T
                g=spectral_upper(Ball(P[None]))[0]
                F=Ball(X.m).frob_upper()
                R=enclosing_norm_radius(X)
                # Gram roundoff + perturbation, all outward.
                e=to_q(reduction_error(X.m.shape[1]))*to_q(F)**2
                e+=2*to_q(F)*to_q(R)+to_q(R)**2
                z=to_q(g)+e
                require(z<=TRI_OP**2,'trivalent one-leg operator cap insufficient')
                worst=max(worst,float(up(np.sqrt(to_upper(z)))))
        print('certified trivalent one-leg operator upper',worst,'candidate bound',str(TRI_OP),
              flush=True)

    def checked(self):
        V,C,F=self.V,self.C,self.F
        rows={}
        for e,x in product(range(4),repeat=2):
            if x!=e^2:
                rows[e,x]=self.degree2(e,x)
        M=H=W=0.
        for d in (3,4):
            for legs in combinations(range(4),d):
                M=max(M,sqrt_upper(F.projected_sq(legs)))
                H=max(H,sqrt_upper(F.projected_sq(legs,True)))
                for e in legs:
                    projection=tuple(i for i in legs if i!=e)
                    O=self.projected_part(projection,(e,))
                    O0=sqrt_upper(F.projected_sq(projection))
                    Z=[self.projected_part(projection,(e,),p) for p in range(4)]
                    for x in range(4):
                        if x==e^2:continue
                        S,U,Fx=rows[e,x]
                        terms=[to_q(Z[i])*to_q(S[j])*abs(J) for i,j,J in link_entries(e)]
                        terms.append(to_q(C.b[e].absolute_upper())*to_q(O)*to_q(U))
                        terms.append(to_q(O0)*to_q(Fx))
                        W=max(W,to_upper(sum(terms)))
        for m,cap in zip((M,H,W),BADGE):
            require(to_q(m)<=cap,'junction cap insufficient')
        print('checked local ordinary, derivative and adjacent caps',M,H,W,
              [str(x) for x in BADGE],flush=True)


def read_input(model,table_hash):
    f=HERE/('path-caps-'+model+'.npz')
    expected=(TABLE if model=='p3' else table_hash)
    require(sha256(f.read_bytes()).hexdigest()==expected,'path table hash mismatch')
    with np.load(f,allow_pickle=False) as data:
        digest=DIGEST if model=='p3' else LP3_DIGEST
        require(str(data['source'])==digest,'path table source mismatch')
        return data['u'],data['d'],data['cross']


def entries(table):
    return [(tuple(int(x) for x in k),table[tuple(k)])
            for k in np.argwhere(np.any(table>0,axis=-1))]


def apply(T,U,r):
    s=U.shape[-1]//2
    X=np.zeros((3,4,4,2*r+1,2*r+1))
    for (i,j,dx,dy),v in T:
        ox,oy=r-s+dx-6,r-s+dy-6
        block=(slice(None),i,slice(None),slice(ox,ox+2*s+1),slice(oy,oy+2*s+1))
        X[block]=positive_add(X[block],positive_mul(v[:,None,None,None],U[:,j]))
    return X


def path_tables(data,cut):
    u,d,h=data
    U=[]
    D=[]
    L6,L5,J6,E2=map(entries,(u[6],u[5],d[6],h))
    for t in range(cut):
        if t<=6:
            a=u[t,:,:,6-t:7+t,6-t:7+t].transpose(4,0,1,2,3)
            b=d[t,:,:,6-t:7+t,6-t:7+t].transpose(4,0,1,2,3)
        else:
            a=apply(L6,U[t-6],t)
            b=positive_add(apply(L6,D[t-6],t),apply(J6,U[t-6],t))
            b=positive_add(b,apply(L5,apply(E2,U[t-7],t-5),t))
        U.append(a);D.append(b)
    return U,D


def arm(U,n,mode):
    D=np.zeros((3,4,4,2*n+1,2*n+1))
    for i in range(4):
        if mode=='ordinary':
            x,y=DIR[i^2]
            D[:,i,:,1+x:2*n+x,1+y:2*n+y]=U[:,i]
            continue
        for j in range(4):
            if mode=='left' and i==j^2:continue
            x,y=(DIR[i^2][0]+DIR[j^2][0],DIR[i^2][1]+DIR[j^2][1])
            s=(slice(None),i,slice(None),slice(2+x,2*n-1+x),slice(2+y,2*n-1+y))
            if mode=='left':
                D[s]=positive_add(D[s],U[:,j])
            else:
                s=(slice(None),i,j,slice(2+x,2*n-1+x),slice(2+y,2*n-1+y))
                for k in range(4):
                    if k!=j^2:D[s]=positive_add(D[s],U[:,i,k])
    return D


def progressions(t,step=1):
    ans=[[],[],[]]
    for s in range(3):
        r=A*LAM[s]
        g=r**t/(1-r**step)
        tmean=t+step*r**step/(1-r**step)
        ans[0].append(COEFF[s]*g)
        ans[1].append(COEFF[s]*g*tmean)
        c=COEFF[s]**2*(MARK[s]+CROSS[s]/(6*LAM[s]**2))
        ans[2].append(c*g*tmean)
    return ans


def wider(data,cut,minimum,limit):
    U,D=path_tables(data,cut)
    w=np.zeros((5,4,2*cut+1,2*cut+1))
    for n in range(minimum,cut+1):
        a,b,c,d=(arm(U[n-1],n,'ordinary'),arm(D[n-1],n,'ordinary'),
                 arm(U[n-2],n,'left'),arm(U[n-2],n,'right'))
        base=[]
        for V in (a,b,c,d):
            X=upper_sum(upper_sum(V,axis=2),axis=0)
            extra=upper_sum(V[:,:,:,n,n],axis=2)
            extra=upper_sum(positive_mul(extra,np.array(DIMS)[:,None]),axis=0)
            X[:,n,n]=positive_add(X[:,n,n],extra)
            base.append(X)
        scale=to_upper(A**(n-1))
        part=(slice(None),slice(cut-n,cut+n+1),slice(cut-n,cut+n+1))
        for i,X in enumerate((base[0],positive_mul(n-1,base[0]),*base[1:])):
            w[i][part]=positive_add(w[i][part],positive_mul(scale,X))
    w=w.reshape(5,4,-1)
    bydir=upper_sum(w,axis=2)
    width=2*cut+1
    choose=np.arange(width**2)!=cut*width+cut
    openings=upper_sum(w[:,:,choose],axis=2).max(axis=1)
    order=np.sort(w,axis=2)[:,:,::-1]
    for i in range(1,limit):
        order[:,:,i]=positive_add(order[:,:,i-1],order[:,:,i])
    cap=order[:,:,:limit].max(axis=1).T
    def adj(M):return tuple((*M[:3],max(M[3],M[4])))
    extra=tuple(sum(to_q(c)*x for c,x in zip(DIMS,row)) for row in progressions(cut))
    ex=3*A*sum(to_q(c)*x for c,x in zip(DIMS,progressions(cut-1)[0]))
    tail=(*extra,ex)
    result=[tuple(to_q(x)+y for x,y in zip(adj(row),tail)) for row in cap]
    all_=tuple(to_q(x)+y for x,y in zip(adj(bydir.max(axis=1)),tail))
    open_tail=(*[sum(x) for x in progressions(cut)],3*A*sum(progressions(cut-1)[0]))
    open_=tuple(to_q(x)+y for x,y in zip(adj(openings),open_tail))
    return result,all_,open_


def bounds(data,minimum,cut,limit,broken=False,paired=False):
    K,H,W=BADGE
    T0=progressions(minimum-1)
    So,To,Do=map(sum,T0)
    Eo=3*A*sum(progressions(minimum-2)[0])
    close,(S,T,D,E),open_=wider(data,cut,minimum,limit)
    So,To,Do,Eo=tuple(min(x,y) for x,y in zip((So,To,Do,Eo),open_))
    n0=(Q(1,2) if minimum==7 else Q(1,4)) if not broken else Q(1,100)
    require(4*A*K<10 and 2*S<1,'majorant norm prerequisites fail')
    require(n0**2 >= (4*A*K)**2 * (2*S)**3,'junction tail rate too low')
    Norm,Deriv=Q(0),Q(0)
    for j in range(2 if paired else 3,limit+1):
        Sc,Tc,Dc,Ec=close[j-1]
        for k in range((3*j+1)//2,2*j+1):
            if j==2 and k!=4:continue
            a,b=j-1,k-j+1
            p=5*4**a*comb(k,a)*(A*K)**j*So**a*Sc**b
            # With three junctions and five arms there are two trivalent
            # vertices. Except for the separately counted triple bundle,
            # one remains ordinary at a single mark and can be paired along
            # a nonloop edge. Contract all shared arms of that pair together.
            # A trivalent vertex with a triple bundle must use all three
            # ports on its degree-four neighbor (the component has >2
            # junctions). Such neighbors are distinct. Thus at least
            # (number trivalent minus number four-valent) are eligible.
            eligible=7*j-4*k
            if paired and (j==3 and k==5 or eligible>=2):
                p*=TRI_OP/K
            Norm+=p*(j+a*To/So+b*Tc/Sc)/A
            Deriv+=p*(j*H/K+a*Do/So+b*Dc/Sc+2*W/K*(a*Eo/So+b*Ec/Sc))
    if paired:
        # Exceptional three-junction graph: one trivalent vertex uses
        # three parallel arms to the degree-four hub. The hub's fourth
        # arm reaches the other trivalent vertex, which has a self-return.
        # Anchor at the hub. Four choices for the bridge port and three
        # incidences at each arrival give at most 36 schedules.
        Sc,Tc,Dc,Ec=close[0]
        j,a,b=3,2,3
        p=36*(A*K)**j*So**a*Sc**b
        n=p*(j+a*To/So+b*Tc/Sc)/A
        d=p*(j*H/K+a*Do/So+b*Dc/Sc+2*W/K*(a*Eo/So+b*Ec/Sc))
        Norm+=n
        Deriv+=d
        print('three-junction triple-bundle case',to_upper(n),to_upper(d),flush=True)
    j=limit+1
    r=n0
    pol=r**j*((j*j+j)/(1-r)+(2*j+1)*r/(1-r)**2+r*(1+r)/(1-r)**3)
    Norm+=Q(5,4)*pol*(1+2*T/S)/A
    Deriv+=Q(5,4)*pol*(H/K+2*D/S+4*W/K*E/S)
    print('validated restricted sums upper',to_upper(Norm),to_upper(Deriv),
          'exact tail rate',str(n0),'unrestricted arm cap',to_upper(S),flush=True)
    caps=(Q(1,5000),Q(1,2000)) if paired else (Q(1,10000),Q(3,20000))
    require(Norm<caps[0] and Deriv<caps[1],'restricted budget cap fails')


def main():
    global LAM,COEFF,MARK,CROSS
    p=argparse.ArgumentParser()
    p.add_argument('--model',choices=('p3','lp3'),default='p3')
    p.add_argument('--table-sha256')
    p.add_argument('--part',choices=('all','local','sum'),default='all')
    p.add_argument('--cut',type=int,default=32)
    p.add_argument('--limit',type=int,default=36)
    p.add_argument('--allow-seven',action='store_true')
    a=p.parse_args()
    assert a.cut>=16 and a.limit>=8
    if a.model=='lp3':
        LAM=tuple(Q(x,1000) for x in (170,507,43))
        COEFF=tuple(Q(x,100) for x in (161,158,200))
        MARK=tuple(Q(x,100) for x in (177,80,229))
        CROSS=tuple(Q(x,1000) for x in (76,307,10))
    if a.part in ('all','local'):
        P=Primitive(a.model)
        P.checked()
        if a.allow_seven:P.checked_tri_op()
    if a.part in ('all','sum'):
        data=read_input(a.model,a.table_sha256)
        m=7 if a.allow_seven else 8
        bounds(data,m,a.cut,a.limit,paired=a.allow_seven)
        try:
            bounds(data,m,a.cut,a.limit,broken=True,paired=a.allow_seven)
        except ValueError as error:
            require('rate' in str(error),'unrelated negative control failure')
            print('corrupted branching rate rejected',flush=True)
        else:
            raise ValueError('broken negative control passed')


if __name__=='__main__':
    main()
