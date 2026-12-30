"""Bound the family of two disjoint unit squares joined by a simple path."""

import argparse
from fractions import Fraction as F
from itertools import product

import numpy as np

from ball import Ball, up
from certified_branches import BranchChecks, dot
from certified_cycles import DIR, powers, reduced_blocks, spin_basis
from exact_tensor import SOURCE
from local_checker import Cavity, EDGES, Local, REPAIR_BITS, link_entries, minimum_gershgorin
from local_checker import require, scalar_interval, summary
from log_context import context


def spectral_upper(A):
    """Prove an operator-norm bound from a candidate singular value."""
    x = float(up(np.linalg.norm(A.m,2)+1.e-6))
    test = Ball(np.eye(A.m.shape[-1]))*x*x-A.T@A
    dyadic = Ball(np.linalg.inv(np.linalg.cholesky((test.m+test.m.T)*.5)))
    safety = minimum_gershgorin(dyadic@test@dyadic.T)
    require(safety>0, "operator bound is too low")
    return x


def overlap(a,b):
    lo,hi = (a-b).endpoints()
    require(lo <= 0 <= hi, "reduced bridge formula differs from full subtraction")


class SquareBridges:
    def __init__(self,C,blocks):
        self.C = C
        self.V = C.V
        self.B = BranchChecks(C,blocks)
        # The magnetic-zero subspaces are the same for paired orientations.
        # Spin 0 has equal bases and spin 1 has opposite bases.
        self.scalar = spin_basis(0)[0][0]
        self.vector = spin_basis(1)[0][1]
        for k,U in ((0,self.scalar),(1,self.vector)):
            difference = U-(-1)**k*spin_basis(k)[1][k]
            low,high = difference.endpoints()
            require(np.all((low<=0)&(high>=0)), "bridge magnetic basis mismatch")
        self.scalar_projected = self.V.Q@self.scalar
        w,self.d_square = self.B.cycle((3,0,1,2))
        self.c_square = 1+w
        self.sides = {}
        self.jumps = {}
        self.bounds = []

    def setup(self):
        C,V = self.C,self.V
        q0,s1 = self.scalar_projected,self.vector
        u,v,f = 0.,0.,0.
        for j,sense in product(EDGES,(-1,1)):
            a,b = (j+sense)%4,j^2
            seq = (a,b,a^2,b^2)
            x,y = DIR[a]
            p,q = DIR[b]
            occupied = frozenset(((x,y),(p,q),(x+p,y+q)))
            N,D,Z = self.B.lobe(j,seq)
            overlap(dot(N,V.edge),self.c_square)
            U = (q0.T@(N-self.c_square*V.edge)).reshape(-1)
            H = (q0.T@(D-self.c_square*C.u[j]-self.d_square*V.edge)).reshape(-1)
            W = [(s1.T@(z-self.c_square*C.z[j,k])).reshape(-1) for k,z in enumerate(Z)]
            self.sides[j,sense] = (U,H,W,occupied,(N,D,Z))
            u = max(u,U.frob_upper())
            v = max(v,H.frob_upper())

        m,A,B = 0.,0.,0.
        for a,b in product(EDGES,repeat=2):
            if a==b:
                continue
            X = self.scalar.T@C.transfer(a,b)@self.scalar
            Y = self.scalar.T@C.site(a,b)@self.scalar
            m = max(m,spectral_upper(X))
            A = max(A,spectral_upper(Y))
            left = [s1.T@V.value((a,b),k)@q0 for k in EDGES]
            right = [q0.T@V.value((a,b),k)@s1 for k in EDGES]
            self.jumps[a,b] = X,Y,left,right
            for d in EDGES:
                if d!=b^2:
                    bond = self.scalar.T@C.bond(a,b,d)@self.scalar
                    B = max(B,spectral_upper(bond))
            for sense in (-1,1):
                U,_,W,_,_ = self.sides[a^2,sense]
                force = sum((W[i] @ left[k]).reshape(-1)*coeff for i,k,coeff in link_entries(a^2))
                force -= (U@X).reshape(-1)*C.b[a^2]
                f = max(f,force.frob_upper())
        self.bounds = [u,v,f,m,A,B]
        return dict(zip(("ordinary_lobe","derivative_lobe","marked_end",
                         "ordinary_transfer","derivative_site","derivative_bond"),self.bounds))

    def raw_check(self,j,left,right,w,d):
        C = self.C
        N,E,Z = left
        M,H,Y = right
        norm = dot(N,M)
        full_d = dot(N,H)+dot(E,M)-C.b[j]*norm
        full_d += sum(dot(Z[a],Y[b])*c for a,b,c in link_entries(j))
        overlap(w,norm-self.c_square*self.c_square)
        overlap(d,full_d-2*self.c_square*self.d_square)

    def direct(self,cut):
        C = self.C
        accum = {k:[0,Ball(0.),Ball(0.),Ball(0.),Ball(0.)] for k in range(1,cut+1)}

        def visit(j,xy,used,N,D,S,k,initial):
            if xy in used:
                return
            used = used|{xy}
            p,q = xy
            for terminal in (-1,1):
                M,H,Y,occupied,raw = self.sides[j^2,terminal]
                if any((p+x,q+y) in used for x,y in occupied):
                    continue
                w = dot(N,M)
                e = dot(D,M)+dot(N,H)-C.b[j]*w
                e += sum(dot(S[a],Y[b])*c for a,b,c in link_entries(j))
                if k==1:
                    self.raw_check(j,initial,raw,w,e)
                row = accum[k]
                row[0] += 1
                row[1] += Ball(w.absolute_upper())
                row[2] += Ball(e.absolute_upper())
                row[3] += w
                row[4] += e
            if k==cut:
                return
            for out,(dx,dy) in enumerate(DIR):
                yx = p+dx,q+dy
                if out==j^2 or yx in used:
                    continue
                X,A,L,R = self.jumps[j^2,out]
                NN = (N@X).reshape(-1)
                DD = (D@X+N@A).reshape(-1)-C.b[j]*NN
                DD += sum((S[a]@L[b]).reshape(-1)*c for a,b,c in link_entries(j))
                SS = [(N@M).reshape(-1) for M in R]
                visit(out,yx,used,NN,DD,SS,k+1,initial)

        for (j,sense),(N,D,S,occupied,raw) in self.sides.items():
            visit(j,DIR[j],occupied|{(0,0)},N,D,S,1,raw)
        require(accum[1][0]==16,"direct-square bridge count differs")
        for n,row in accum.items():
            require(row[0]%2==0,"bridge orientation count is not even")
            yield n,row[0]//2,*(x/2 for x in row[1:])

    def geometric(self,q_down,k):
        u,v,Fside,m,A,B = (Ball(a) for a in self.bounds)
        a = Ball.fraction(1/(1-q_down))
        r = 3*a*m
        require(r.endpoints()[1]<1, "unit-square bridge tail does not converge")
        a_p = powers(a,8)
        c0 = powers(r,k)[k]/(1-r)
        c1 = c0*(k+r/(1-r))
        w = 8*a_p[7]*u*u*(8*c0+c1)
        d = 8*a_p[8]*(2*u*v*c0+(2*u*Fside*c0+u*u*A*c1)/m+u*u*B*(c1-c0)/(m*m))
        return w,d,r


def main():
    opt = argparse.ArgumentParser()
    opt.add_argument("--source",default=SOURCE)
    opt.add_argument("--source-sha256")
    opt.add_argument("--bits",type=int,default=REPAIR_BITS)
    opt.add_argument("--cut",type=int,default=5)
    opt.add_argument("--q-down",type=F,default=F(1,50))
    args = opt.parse_args()
    assert 1 <= args.cut <= 9 and 0 < args.q_down < 1
    local = Local(args.bits,source=args.source,expected_hash=args.source_sha256)
    context("bridges",local,q_down=str(args.q_down),first_explicit_link_length=1,
            last_explicit_link_length=args.cut,first_tail_internal_vertices=args.cut,
            one_edge_already_counted=True)
    C = Cavity(local)
    C.solve()
    bridges = SquareBridges(C,reduced_blocks(C))
    values = bridges.setup()
    summary(stage="certified square bridge constants",q_down=str(args.q_down),**values)
    mass,energy = Ball(0.),Ball(0.)
    a = powers(Ball.fraction(1/(1-args.q_down)),args.cut+7)
    for length,placements,w,d,s,e in bridges.direct(args.cut):
        n = length+7
        summary(stage="certified square bridges of fixed length",length=length,placements=placements,
                norm_sum_upper=float(w.endpoints()[1]),derivative_sum_upper=float(d.endpoints()[1]),
                signed_norm=scalar_interval(s),signed_derivative=scalar_interval(e))
        if length>1:
            mass += n*a[n-1]*w
            energy += a[n]*d
    far,err,r = bridges.geometric(args.q_down,args.cut)
    summary(stage="certified square bridges excluding length one",
            explicit_length_max=args.cut,future_norm_upper=float(far.endpoints()[1]),
            future_energy_upper=float(err.endpoints()[1]),rate_upper=float(r.endpoints()[1]),
            rooted_absolute_upper=float((mass+far).endpoints()[1]),
            absolute_energy_upper=float((energy+err).endpoints()[1]))


if __name__ == "__main__":
    main()
