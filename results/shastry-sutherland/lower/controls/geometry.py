"""Check archived site and exchange coefficients by a different translation quotient."""
from collections import Counter
from itertools import combinations, product


def need(condition, message):
    if not condition:
        raise ValueError(message)


# STAR dimers as physical bonds. Preserve the order of endpoints in the source data.
SITES=((0,1),(1,2),(-1,1),(0,0),(-1,3),(0,2),(1,1),(2,0),(1,3),(2,2),
       (-2,1),(-1,2),(0,-1),(1,0),(0,3),(1,4),(2,1),(3,2))


def point_orbit(seq):
    for pts in [seq,tuple((y-1,x+1) for x,y in seq)]:
        yield pts
        yield tuple((1-y,x) for x,y in pts)
        yield tuple((1-x,1-y) for x,y in pts)
        yield tuple((y,1-x) for x,y in pts)


def normalized(edges):
    # Anchor at each endpoint in turn. Pick the least image among all these choices.
    reps=[]
    for e in edges:
        for x,y in e:
            dx=x-(x%2)
            dy=y-(y%2)
            reps.append(tuple(sorted(tuple(sorted((a-dx,b-dy) for a,b in pair)) for pair in edges)))
    return min(reps)


def stabilizer():
    for image in point_orbit(SITES):
        x,y=image[0]
        for a,b in SITES:
            if (a-x)%2 or (b-y)%2:
                continue
            match=tuple((u+a-x,v+b-y) for u,v in image)
            if set(match)==set(SITES):
                yield tuple(SITES.index(pt) for pt in match)


def transformed(key,perm):
    return tuple(sorted(tuple(sorted((perm[i],perm[j]))) for i,j in key))


def coefficients(sites,weights):
    need(len(sites)==9 and len(weights) in (0,108),'coefficient count')
    need(max(map(abs,sites+weights))<=10**9 and sum(sites)==sum(weights)==0, 'coefficient sum or range')
    keys=[((2*i,2*i+1),) for i in range(9)]
    if weights:
        # Fix the left vertex. Each possible partner fixes the remaining pair.
        for i,j in combinations(range(9),2):
            others=[2*i+1,2*j,2*j+1]
            for a in others:
                key=((2*i,a),tuple(v for v in others if v!=a))
                swap=list(range(18))
                for u,v in key:
                    swap[u],swap[v]=swap[v],swap[u]
                need(all(swap[z]//2==swap[z+1]//2 for z in range(0,18,2)) and
                     sum(swap[z]%2 for z in range(0,18,2))%2==0, 'singlet phase')
                keys.append(key)
    terms=dict(zip(keys,sites+weights))
    perms=set(stabilizer())
    need(len(terms)==len(keys) and len(perms)==4,'patch symmetry')
    need(all(terms[transformed(key,p)]==value for p in perms for key,value in terms.items()),
         'broken patch symmetry')
    return terms


def cancel(terms):
    sizes=[]
    for patch in (SITES,tuple((1-y,x) for x,y in SITES)):
        out=Counter()
        for image in point_orbit(patch):
            for swaps,value in terms.items():
                out[normalized(transformed(swaps,image))]+=value
        need(out and not any(out.values()),'nonzero signed exchange coefficient')
        sizes.append(len(out))
    return sizes


def check(sites, weights):
    terms = coefficients(sites, weights)
    need(cancel(terms) == [74, 74], 'wrong number of classes')
    print('74 zero sums on each placement, 9 single exchanges, 108 double exchanges')
    negative=sites.copy()
    negative[1]+=1
    negative[2]-=1
    try:
        coefficients(negative,weights)
    except ValueError:
        print('Rejected balanced asymmetric position change')
    else:
        raise ValueError('unexpected symmetry')
    if weights:
        bad=weights.copy()
        for j in [0,3,6,9]:
            bad[j]+=2
            bad[j+1]-=1
            bad[j+2]-=1
        try:
            cancel(coefficients(sites,bad))
        except ValueError as e:
            need('nonzero signed' in str(e),'control failed before placement sum')
            print('Rejected symmetric, balanced but uncancelled double swaps')
        else:
            raise ValueError('unexpected cancellation')
