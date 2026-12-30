"""Tighter deletion ratios after completing all ordinary charges for K12."""
from subtotal import *
from math import prod
def ceil9(x):return Q(-((-x*10**9)//1),10**9)
def one(z,kind):return next(v for v in z if v['stage']==kind)
def rows(p):
    data=p.read_text().splitlines()
    assert data[-1].startswith('Completed ')
    rows=[json.loads(x) for x in data if x.startswith('{')]
    cfg=one(rows,'coverage configuration')
    assert cfg['state_sha256']==S and Q(cfg['coupling'])==g
    return rows
def square():
    a=R/'allow'/'first-g20'
    raw=one(rows(a/'local.log'),'validated projected square')
    cycles=[v for v in rows(a/'cycles-explicit16.log') if v['stage']=='certified explicit simple cycles']
    assert [v['perimeter'] for v in cycles]==list(range(4,18,2))
    mark=Q(read(a/'allowance.json')['component_costs']['cycles-explicit16']['rational'])
    assert mark==sum(Q(v['energy_upper']) for v in cycles)
    sq=cycles[0]
    s=Q(raw['ordinary'][0])
    d=Q(raw['derivative'][1])
    assert sq['count']==1 and Q(sq['rooted_positive_upper'])>=4*s*b**3>0
    assert Q(raw['derivative'][0])<=d<0 and abs(Q(raw['derivative'][0]))*b**4<Q(1,100)
    return s,d,Q(sq['energy_upper'])
def counts(points):
    seen=set()
    for x,y in points:
        coords={(x-i,y-j) for i in (0,1) for j in (0,1)}
        yield len(coords-seen)
        seen.update(coords)
def update(infile,save):
    z=read(infile)
    assert z['state']==S and Q(z['g'])==g and Q(z['b'])==b
    assert z['L']==length and z['signed_base_only'] is True
    assert all(sha(R/f)==v for f,v in z['inputs'].items())
    initial,side=base()
    assert list(map(Q,z['start']))==initial
    costs={k:list(map(Q,v)) for k,v in z['charges'].items()}
    tail={'8..11':(8,7),'12..17':(12,8),'narrow':(18,10),'band16..22':(34,33),'width23+':(41,40)}
    assert set(costs)==set(tail)|{'boundary plus reserve'}
    assert costs['boundary plus reserve']==[0,(side+1)*M/length]
    assert all(min(v)>0 for k,v in costs.items() if k in tail)
    x,y=add(costs.values())
    remain=[initial[0]-x,initial[1]-x,initial[2]-y]
    assert remain==list(map(Q,z['remaining'])) and min(remain[:2])>0
    p0=Q(3,250);m0=Q(1,500)
    p=ceil9(p0-remain[0]/M)
    m=ceil9(m0-remain[1]/M)
    s,d,old=square()
    assert 0<=4*s*b**3<=p<=p0 and 0<=m<=m0
    lo=[1-m+k*s/(1+p)**3 for k in range(5)]
    hi=[1+p-(4-k)*s*b**3 for k in range(5)]
    assert all(0<lo[i]<=hi[i] for i in range(5))
    cells=sorted([(x,y) for x in (0,1) for y in (0,1)],key=lambda v:(sum(v),v))
    sq=list(counts(cells))
    assert sq==[4,2,2,1]
    new=d/prod(hi[k] for k in sq)
    assert new<=old<0
    lam=1/(b*lo[1]);eta=lo[3]/lo[4]
    assert 0<lam<1 and 0<eta<1
    assert all(lo[i]/lo[i+1]<=eta for i in range(1,4))
    square_bonus=M*(old-new)
    bonuses={k:costs[k][1]*(1-lam**n*eta**u) for k,(n,u) in tail.items()}
    # All receipts use gross marked bills, including the wide estimate.
    # At most 10 L missing or side-touching square placements, at most
    # 4 L side-touching translates for any other fitting pattern.
    assert 20*b**4*Q(1,100)+4*sum(costs[k][1] for k in tail)/M<1
    final=remain[2]+square_bonus+sum(bonuses.values())-M*Q(1,length)
    lim=g/(1+final/(2*M));endpoint=Q(1+int(lim*M),M)
    slack=(final*endpoint/g-2*M*(1-endpoint/g))/4
    if final<=0:
        print('insufficient final energy',float(final),'base',float(remain[2]),'square',float(square_bonus),'other',float(sum(bonuses.values())))
        print('No sufficient endpoint.')
        return
    assert slack>0 and lim<endpoint<=g
    print('input',infile.name,sha(infile),'price offers rechecked',z['rechecked_prices'])
    print('p and m',p,m,'base energy',float(remain[2]))
    print('square gain',float(square_bonus),'other gains',[(k,round(float(v),8)) for k,v in bonuses.items()])
    print('conditional room cell, spin',float(final),float(final/4))
    print('sufficient t strictly above',float(lim),'test',str(endpoint),float(endpoint),'spin slack',float(slack))
    if save:
        out=dict(comparison=sha(infile),p=str(p),m=str(m),lambda_=str(lam),eta=str(eta),
                 square_gain=str(square_bonus),other={k:str(v) for k,v in bonuses.items()},
                 remaining=str(final),endpoint=str(endpoint),spin_slack=str(slack))
        assert not save.exists()
        save.write_text(json.dumps(out,indent=2)+'\n')
        assert read(save)==out
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('ledger',type=Path)
    parser.add_argument('--save',type=Path)
    o=parser.parse_args()
    update(o.ledger,o.save)
