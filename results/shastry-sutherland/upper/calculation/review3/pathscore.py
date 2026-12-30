"""Use measured path prices on the finite census. Check all prior alternatives first."""
from score import R,A,S,H,G,F,U,sha,data,base,floor,score,convert,cs
from compare import check_item
import sys,json,argparse
Q=H/'frontier'
sys.path.insert(0,str(Q))
import read as front
assert __debug__ and front.F==Q and cs is front.s
def path_gains(factor):
    # The chain-only calculation does not use the optional open-port estimates.
    old=data(H/'cfinal1.json')
    medium=data(Q/'full17.json')
    small=data(Q/'short-paths.json')
    assert sha(Q/'chain6.jsonl')==front.CHAIN
    assert sha(Q/'full17.json')==front.BASIC and sha(Q/'short-paths.json')==front.SMALL['paths']
    assert sha(H/'cfinal1.json')==front.b0.NEW
    front.check(old,medium,small,'paths',None)
    geometry,_,direct,upper=cs.sign.data()
    assert len(geometry)==len(old['small'])==len(small['items'])==513
    assert len(direct)==42 and len(upper)==38
    b=F(500,499)
    def cap(i,n):
        choices=[F(1)]
        if str(i) in direct:choices.append(F(direct[str(i)][1]))
        if i in upper:
            count,y=upper[i]
            assert count==n
            choices.append(max(F(0),y)*b**n)
        return min(choices)
    small_gain=F(0)
    for i,(prev,next_) in enumerate(zip(old['small'],small['items'],strict=True)):
        n=prev[0]
        assert 8<=n<=11 and n==next_[0]==len(cs.verts(geometry[i]))
        prev_cost=F(prev[-1],2**66)*b**n
        new_cost=F(next_[-1],2**66)*b**n
        assert 0<new_cost<=prev_cost<1
        # Remove from the raw decrease just the part above the old direct and clipping cap.
        refund=max(F(0),min(prev_cost,cap(i,n))-new_cost)
        assert refund==min(prev_cost,cap(i,n))-min(new_cost,cap(i,n))
        small_gain+=refund*factor(n)
    per_size={}
    assert set(old['parts'])=={str(w) for w in range(2,8)}==set(medium['parts'])
    for n in range(12,18):
        def mass(d):
            return tuple(sum(t[n-12][j] for t in d['parts'].values()) for j in [0,2])
        k,x=mass(old)
        l,y=mass(medium)
        assert k==l>0 and x>=y>0
        per_size[n]=F(x-y,2**66)*b**n*factor(n)
    x,y=U*small_gain,U*sum(per_size.values())
    assert floor(x,10**9)==F('7.554969641') and floor(y,10**9)==F('37.380994525')
    assert floor(x+y,10**9)==F('44.935964167')
    print('Path returns in millionths by size 12 through 17',[(n,float(U*v)) for n,v in per_size.items()])
    print('Finite incremental small and medium',float(x),float(y))
    return {'small_paths':floor(x),'medium_paths':floor(y)}

def whole():
    old=score(True)
    assert old==data(S/'full8.json')
    b,i,g,prev,factor=base()
    level=floor(prev)
    assert level==F(old['prior_floor'])
    lower={k:F(v) for k,v in old['lower_gains'].items()}
    assert set(lower)==set(old['cases']['all']['keys'])
    assert F(old['cases']['all']['endpoint'])==F(677649,U)
    delta=path_gains(factor)
    assert not set(delta)&set(lower)
    lower.update(delta)
    cases={}
    for label,drop in [('without_eight',['theta8']),('without_small_paths',['small_paths']),
                       ('without_lobes',['dumbbell']),('without_broad',['band16..22','width23+']),
                       ('all',[])]:
        keys=sorted(set(lower)-set(drop))
        assert 'finite_and_signed' in keys
        total=level+sum(lower[k] for k in keys)
        print(label,'paid µ/cell',float(total))
        z=convert(g,total)
        cases[label]=dict(keys=keys,**z)
        check_item(level,lower,cases[label])
    final=cases['all']
    assert F(final['millionths'])==F(old['cases']['all']['millionths'])+sum(delta.values())
    assert F(final['millionths'])==F('389.51947923') and F(final['endpoint'])==F(67763,100000)
    assert F(final['spin_slack'])>F('0.49206429')
    # Fallback using only the universal dimer bound D <= 1/8 per spin.
    total=F(final['millionths'])
    q=g*2/(2+total/U)
    t=F(1+int(q*U),U)
    gap=U*(F(-3,8)-(t/g)*(-F(3,8)-total/(4*U))-(1-t/g)*F(1,8))
    assert t-F(1,U)<=q<t<g and gap>0
    print('Without dimer refinement',float(q),float(t),float(gap))
    print('PASS complete comparison',float(F(final['endpoint'])),float(F(final['spin_slack'])))
    return dict(parent=sha(S/'full8.json'),state=old['state'],prior_floor=str(level),
                lower_gains={k:str(v) for k,v in lower.items()},cases=cases,
                universal=dict(dimer='1/8',threshold=str(q),endpoint=str(t),spin_slack=str(gap)))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--save',action='store_true')
    o=p.parse_args()
    rec=whole()
    dst=S/'paths.json'
    if o.save:
        with dst.open('x') as out:json.dump(rec,out,indent=2)
    assert rec==data(dst)
