"""Certify the tree11 mixed local state and the first-order leaf identities."""

import argparse
from fractions import Fraction
from itertools import combinations
import json

import numpy as np

from ball import Ball, diagonals, down, enclosing_norm_radius, positive_add, up, upper_sum
from exact_tensor import BINS, BITS, CROSS, D, G, H4, SOURCE, Z, build, check_geometry
from log_context import context, state_id


P = D*D
EDGES = range(4)
H0 = Ball(H4*0.25)
ZOPS = tuple(Ball(row) for row in Z)
REPAIR_BITS = 24


def require(condition, message):
    if not condition:
        raise ValueError(message)


def scalar_interval(value):
    return tuple(float(bound) for bound in value.endpoints())


def summary(**values):
    print(json.dumps(values), flush=True)


def outer(first, second):
    return first.reshape(-1, 1) * second.reshape(1, -1)


def trace_product(first, second):
    return (first * second.T).sum()


def axis_operator(array, matrix, axis):
    head = array.moveaxis(axis, 0)
    acted = (matrix @ head.reshape(head.m.shape[0], -1)).reshape(head.m.shape)
    return acted.moveaxis(0, axis)


def paired_operator(array, matrix, e1, e2):
    head = Ball(np.moveaxis(array.m, (e1+1,e2+1), (0,1)),
                np.moveaxis(array.r, (e1+1,e2+1), (0,1)))
    tied = (matrix @ head.reshape(D*D,-1)).reshape(*head.m.shape)
    return Ball(np.moveaxis(tied.m, (0,1), (e1+1,e2+1)),
                np.moveaxis(tied.r, (0,1), (e1+1,e2+1)))


def minimum_gershgorin(matrix):
    low, _ = matrix.endpoints()
    radius = matrix.absolute_upper().copy()
    np.fill_diagonal(radius, 0.)
    return float(down(np.diag(low)-upper_sum(radius, axis=1)).min())


def link_entries(edge):
    for j, (a, b) in enumerate(CROSS[edge % 2]):
        if edge < 2:
            a, b = b, a
        yield a, b, 3*G if j < 2 else Fraction(3)


class Local:
    def __init__(self, repair_bits=REPAIR_BITS, broken=False, announce=True,
                 source=SOURCE, expected_hash=None):
        dense, s, self.raw_norm, self.raw_internal, rounding, self.digest = build(
            broken, source=source, expected_hash=expected_hash)
        self.a = 1-Fraction(1, 1 << repair_bits)
        self.state_sha256 = state_id(dense,s,self.a)
        self.tau = 1-self.a*self.raw_norm
        self.h = self.a*G*self.raw_internal
        self.s = s
        self.edge = diagonals(Ball.fractions(s)).reshape(-1)
        self.ee = outer(self.edge, self.edge)
        self.Q = Ball(np.eye(P))-self.ee
        self.gauge = Ball.fractions(s).sqrt().reciprocal()
        self.w = outer(self.gauge, self.gauge).reshape(-1)
        self.ket = Ball.dyadics(dense, BITS)
        root_b = Ball(BINS).sqrt()
        for index in EDGES:
            shape = (1,)*(1+index)+(D,)+(1,)*(3-index)
            self.ket = self.ket * root_b.reshape(shape)
        require(self.tau > 0, "nonpositive repair mass")
        self.rb = diagonals(Ball.fractions([x*x for x in s]))
        self.residuals = []
        self.positivity = []
        self.cache = {}
        self.gauged = {}
        for e in EDGES:
            flat = self.ket.moveaxis(1+e, 0).reshape(D, -1)
            residual = self.rb-self.a*(flat@flat.T)
            margin = minimum_gershgorin(residual)
            require(margin > 0, f"repair residual fails at leg {e}: {margin:.8g}")
            self.positivity.append(margin)
            self.residuals.append(residual / self.tau)
        if announce:
            summary(stage="exact positive local state", source_sha256=self.digest,
                    a=str(self.a), tau=float(self.tau),
                    pre_repair_norm=float(self.raw_norm),
                    min_s=float(min(self.s)),
                    rounded_ket_frob_distance_upper=float(up(np.sqrt(float(rounding)))),
                    gershgorin_lower=self.positivity, onsite_exact=str(self.h),
                    onsite_interval=scalar_interval(Ball.fraction(self.h)))

    def gauged_ket(self, legs):
        selected = tuple(sorted(legs))
        if selected not in self.gauged:
            A = self.ket
            for e in selected:
                shape = (1,)*(1+e)+(D,)+(1,)*(3-e)
                A = A*self.gauge.reshape(shape)
            self.gauged[selected] = A
        return self.gauged[selected]

    def value(self, legs=(), operator=None, fields=None):
        """Contract all closed legs, using bare inserted matrices for fields."""
        legs = tuple(legs)
        fields = {} if fields is None else fields
        key = (legs, operator)
        if not fields and key in self.cache:
            return self.cache[key]
        assert len(legs) <= 3 and len(set(legs)) == len(legs)
        tied_legs = [leg for e in fields for leg in ((e,) if isinstance(e,int) else e)]
        assert len(set(tied_legs))==len(tied_legs) and not set(legs)&set(tied_legs)

        A = self.gauged_ket(legs)
        if operator is None:
            B = A
        elif operator == "H":
            B = axis_operator(A, H0, 0)
        else:
            B = A * ZOPS[operator].reshape(16, 1, 1, 1, 1)
        for e, f in fields.items():
            B = axis_operator(B,f,1+e) if isinstance(e,int) else paired_operator(B,f,*e)

        axes = [1+e for e in legs]+[0]+[1+e for e in EDGES if e not in legs]
        x = A.transpose(axes).reshape(D**len(legs), -1)
        y = B.transpose(axes).reshape(D**len(legs), -1)
        matrix = y @ x.T
        if legs:
            interleave = [axis for i in range(len(legs)) for axis in (i,i+len(legs))]
            matrix = matrix.reshape((D,)*(2*len(legs))).transpose(interleave)
        value = self.a * matrix.reshape((P,)*len(legs))
        # All supported physical observables except identity are traceless.
        if operator is None:
            repair = Ball.fraction(self.tau)
            for e, f in fields.items():
                if isinstance(e,int):
                    density = self.residuals[e]
                else:
                    x,y = (self.residuals[j] for j in e)
                    density = (x[:,None,:,None]*y[None,:,None,:]).reshape(P,P)
                repair *= (density*f).sum()
            for i, e in enumerate(legs):
                leg = self.residuals[e].reshape(P)*self.w
                repair *= leg.reshape((1,)*i+(P,)+(1,)*(len(legs)-i-1))
            value += repair
        if not fields and len(legs)<=2:
            self.cache[key] = value
        return value

    def check_canonical(self):
        largest = 0.
        for e in EDGES:
            diff = self.value((e,))-self.edge
            lo, hi = diff.endpoints()
            require(np.all(lo <= 0) and np.all(0 <= hi), "canonical identity missed")
            largest = max(largest, diff.inf_upper())
        for i, j in combinations(EDGES, 2):
            test = self.value((i,j))@self.edge
            diff = test.reshape(P)-self.edge
            lo, hi = diff.endpoints()
            require(np.all(lo <= 0) and np.all(0 <= hi), "two-leg closure missed")
            largest = max(largest, diff.inf_upper())
        return largest

    def boundary_field(self, v):
        return (v*self.w).reshape(D,D)


class Cavity:
    def __init__(self, local):
        self.V = local
        self.msg = {}
        self.b = {}
        self.z = {(e,a):local.value((e,), a) for e in EDGES for a in range(4)}
        for e in EDGES:
            terms = list(link_entries(e))
            for a in sorted({a for a, _, _ in terms}):
                self.msg[e,a] = sum(c*self.z[e^2,b] for r,b,c in terms if r == a)
            self.b[e] = sum((self.z[e,a]*self.z[e^2,b]).sum()*c for a,b,c in terms)
        self.base = Ball.fraction(local.h) + self.b[2] + self.b[3]
        self.raw_base = (Ball.fraction(G*local.raw_internal)
                         + (self.b[2]+self.b[3])/(local.a**2))
        self.repair_bound = (abs(G*local.raw_internal)*(1-local.a)
                             + Ball.fraction(1/(local.a**2)-1)
                             *up(self.b[2].absolute_upper()+self.b[3].absolute_upper()))
        self._response_system()

    def transfer(self, i, j):
        return self.V.value((i,j))-self.V.ee

    def _response_system(self):
        V = self.V
        size = 4*P
        m, r = np.eye(size), np.zeros((size, size))
        sources = []
        for i in EDGES:
            rhs = V.value((i,), "H")*G
            for j in EDGES:
                if j != i:
                    for k,b,c in link_entries(j):
                        rhs += (V.value((i,j),k)@self.z[j^2,b]).reshape(P)*c
                    row, col = slice(i*P,(i+1)*P), slice((j^2)*P,((j^2)+1)*P)
                    # This can be diagonal as a block, through the opposite leg.
                    entry = Ball(m[row,col])-self.transfer(i,j)
                    m[row,col], r[row,col] = entry.m, entry.r
            sources.append((V.Q@rhs).reshape(P))
        self.L = Ball(m,r)
        self.rhs = Ball.stack(sources).reshape(size,1)

    def solve(self, broken=False):
        """Check the full inverse residual and enclose the exact solution."""
        L, rhs = self.L, self.rhs
        eye = np.eye(L.m.shape[0])
        approx = np.linalg.solve(L.m, eye)
        if broken:
            approx[0,:] = 0.
        K = Ball(approx)
        residual = Ball(eye)-K@L
        eta = residual.inf_upper()
        require(eta < 1, f"inverse residual is not a contraction: {eta:.8g}")

        approximate_u = Ball(np.linalg.solve(L.m, rhs.m))
        correction = K@(rhs-L@approximate_u)
        remaining = float(up(up(eta * correction.inf_upper())/down(1-eta)))
        enclosed = approximate_u+correction
        self.u = Ball(enclosed.m, positive_add(enclosed.r, remaining)).reshape(4,P)
        return eta, float(self.u.r.max()), self.u.frob_upper()

    def boundary_allowance(self):
        """A bound on the excess contribution of each artificial half-edge."""
        c = []
        for e in EDGES:
            U = self.V.boundary_field(self.u[e^2]).frob_upper()
            for k in range(4):
                if (e,k) in self.msg:
                    U = float(up(U+0.5*self.V.boundary_field(self.msg[e,k]).frob_upper()))
            c.append(float(up(U+self.b[e].absolute_upper())))
        tile = Ball.fraction(Fraction(3, 2)*(1+2*G))
        all_bound = (Ball(c).sum() + self.b[2].absolute_upper()
                     + self.b[3].absolute_upper() + tile)
        return c, float(all_bound.endpoints()[1])

    def check_leaf(self, broken=False):
        """Check the unprojected outgoing derivative of a leaf at each side."""
        largest = 0.
        for i in EDGES:
            response = -self.u[i] if broken and i == 0 else self.u[i]
            err = self.site_raw((i,))-response
            low,high = err.endpoints()
            require(np.all((low<=0)&(high>=0)), "unprojected leaf identity failed")
            largest = max(largest,err.inf_upper())
        err = self.site_raw(())
        low,high = err.endpoints()
        require(low<=0<=high, "isolated centered insertion failed")
        return max(largest,err.inf_upper())

    def site_raw(self, legs, fields=None):
        """Centered first-order insertion, without projecting its open legs."""
        V = self.V
        fields = {} if fields is None else fields
        result = V.value(legs,"H",fields)*G
        center = Ball.fraction(V.h)
        occupied = set(legs)|{leg for e in fields for leg in ((e,) if isinstance(e,int) else e)}
        for e in EDGES:
            if e not in occupied:
                result += V.value(legs,fields={**fields,e:V.boundary_field(self.u[e^2])})
                for k in range(4):
                    if (e,k) in self.msg:
                        result += V.value(legs,k,{**fields,e:V.boundary_field(self.msg[e,k])})
                center += self.b[e]
        result -= center*V.value(legs,fields=fields)
        return result

    def site(self, i, j):
        """Centered first-order insertion with two projected open legs."""
        V = self.V
        result = self.site_raw((i,j))
        return V.Q@result@V.Q

    def bond(self, i, j, k):
        """Centered link insertion with its full inner bond."""
        V = self.V
        o = j^2
        result = sum((V.value((i,j),a) @ V.value((o,k),b))*c
                     for a,b,c in link_entries(j))
        result -= self.b[j] * (V.value((i,j)) @ V.value((o,k)))
        return V.Q@result@V.Q

    def cycle(self, legs):
        n = len(legs)
        X = [self.transfer(i,j) for i,j in legs]
        A = [self.site(i,j) for i,j in legs]
        B = [self.bond(i,j,legs[(r+1)%n][1]) for r,(i,j) in enumerate(legs)]
        weight = Ball(np.eye(P))
        for matrix in X:
            weight = weight@matrix
        changed = Ball(0.)
        for r in range(n):
            marked = A[r]@X[(r+1)%n] + B[r]
            for k in range(2,n):
                marked = marked@X[(r+k)%n]
            changed += marked.trace()
        return weight.trace(), changed


def expect_bad(function, phrase):
    try:
        function()
    except (ValueError, AssertionError) as error:
        require(phrase in str(error), f"unexpected bad control failure {error!r}")
        return str(error)
    raise AssertionError("bad control passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bits", type=int, default=REPAIR_BITS)
    parser.add_argument("--source", default=SOURCE)
    parser.add_argument("--source-sha256")
    parser.add_argument("--square", action="store_true")
    parser.add_argument("--no-controls", action="store_true")
    args = parser.parse_args()
    check_geometry()
    require(1 <= args.bits <= 50, "repair scale is outside checker domain")
    source_args = dict(source=args.source, expected_hash=args.source_sha256)
    local = Local(args.bits, **source_args)
    context("local",local,square_requested=args.square,controls=not args.no_controls)
    canonical = local.check_canonical()
    C = Cavity(local)
    eta, response_r, U = C.solve()
    leaf = C.check_leaf()
    summary(stage="verified local reference and responses",
            g=str(G), canonical_check_inf_upper=canonical,
            internal=scalar_interval(Ball.fraction(local.h)),
            horizontal=scalar_interval(C.b[2]), vertical=scalar_interval(C.b[3]),
            tree_energy=scalar_interval(C.base),
            tree_energy_plus_3_over_2=scalar_interval(C.base+1.5),
            base_rounding_radius=float(C.base.r),
            unrepaired_same_ket=scalar_interval(C.raw_base),
            base_repair_shift_upper=float(C.repair_bound.endpoints()[1]),
            left_inverse_inf_upper=eta, response_radius_upper=response_r,
            unprojected_leaf_check_inf_upper=leaf,
            response_frob_upper=U)
    boundary, tile = C.boundary_allowance()
    summary(stage="boundary operator bounds",
            artificial_bounds_W_S_E_N=boundary,
            full_boundary_coefficient_per_tile_side_upper=tile)
    if args.square:
        w, d = C.cycle(((3,2),(0,3),(1,0),(2,1)))
        summary(stage="validated projected square",
                ordinary=scalar_interval(w), derivative=scalar_interval(d),
                ordinary_radius=float(w.r), derivative_radius=float(d.r))
    if not args.no_controls:
        geometry = expect_bad(lambda: check_geometry(True), "cell edges differ")
        repair = expect_bad(lambda: Local(args.bits, broken=True, announce=False, **source_args),
                            "repair residual fails")
        bad_inverse = expect_bad(lambda: C.solve(broken=True), "not a contraction")
        bad_leaf = expect_bad(lambda: C.check_leaf(broken=True), "leaf identity failed")
        summary(stage="bad controls rejected", geometry=geometry,
                repair=repair, inverse=bad_inverse, leaf=bad_leaf)


if __name__ == "__main__":
    main()
