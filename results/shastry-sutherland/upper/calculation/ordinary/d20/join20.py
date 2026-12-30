"""Check the signed worker records and assemble exact 2^-60 ordinary prices."""
import re
from fractions import Fraction
from pathlib import Path
from worker20 import *

def records(root,B,m,phase,t,logs):
    key=phase,('both' if phase=='low' else str(t))
    path=logs.get(key,g.HERE/('%s-%s-%s.log'%(phase,root.name,key[1])))
    text=path.read_text()
    assert text.count('\nexit 0\n')==1 and 'Traceback (most recent call last)' not in text,path
    assert ' checked state '+m['state_sha256']+' coupling '+m['g']+' ' in text
    assert ' checked gauge '+m['coeff_sha256']+' '+m['gauge_sha256']+'\n' in text
    marker='None' if phase=='low' else str(t)
    assert ' worker source '+code()+' '+phase+' '+marker+'\n' in text
    path=file(root,phase,t)
    table={}
    for key,v in re.findall(r'^time [\d.]+ rss \d+ price '+phase+' '+str(t)+r' ([.0-9]+) (\S+)$',text,re.M):
        assert key not in table
        table[key]=float(v)
    assert set(table)=={idkey(k) for k in keys(phase,t)}
    prices={k:table[idkey(k)] for k in keys(phase,t)}
    stamp=' PASS piece %s %d %d rejected reduced and missing %s %s\n'%(phase,t,len(prices),path.name,g.sha(path))
    assert text.count(stamp)==1
    fact=gram=None
    if phase in PART:
        s=PART[phase]
        shifts={}
        for J,k,x in re.findall(r'^time [\d.]+ rss \d+ factor '+str(t)+' '+str(s)+r' (\d+) (\d+) (\S+)$',text,re.M):
            j=int(J)
            assert j not in shifts and int(k)==(f.RANKS[j] if j<len(f.RANKS) else 0)
            shifts[j]=float(x)
        with np.load(path,allow_pickle=False) as rec:
            gram={k:{x:rec[tag(k,x)] for x in B.labels} for k in bends(t)}
            fact=shifts,tuple({j:rec['factor_%d_%d'%(side,j)] for j in range(len(f.RANKS))} for side in range(2))
    verify(path,payload(B,m,phase,t,prices,gram,fact))
    g.note('selected piece',phase,t,g.sha(path))
    return prices,gram,fact

def assemble(root,B,m,t,logs,products):
    V=records(root,B,m,'low',t,logs)[0]
    both={}
    cores=({}, {})
    grams={}
    p0=0.
    for phase,s in PART.items():
        X,grams[s],(shifts,F)=records(root,B,m,phase,t,logs)
        p0=max(p0,max(shifts.values()))
        for side,Y in enumerate(F):cores[side][s]=Y
        for k,v in X.items():both[k]=max(v,both.get(k,0.))
    assert len(both)==13
    sets=[both,finish_bends(grams)]+[records(root,B,m,p,t,logs)[0] for p in ('side0','side1')]
    for Z in sets:
        assert not set(Z)&set(V)
        V.update(Z)
    assert set(V)==c.expected()-{(0,15,15),(1,15,15)}
    for ax in (0,1):
        V[ax,15,15]=1. if products else f.price(B,cores,p0,g.ORD[t],ax)
    assert set(V)==c.expected()
    for k in sorted(V,key=str):
        v=V[k]
        if type(k)==tuple:
            _,i,j=k
            x=float(np.nextafter(V[i]*V[j],np.inf))
            assert Fraction(x)>=Fraction(V[i])*Fraction(V[j])
            V[k]=min(v,x)
        g.note('selected',t,idkey(k),V[k],'direct',v)
    return V

def run(a):
    root=frozen.folder(a.label)
    Z,s,W,m=frozen.load(root)
    B=Signed(r.Frame(g.space(),s,W))
    logs={}
    for item in a.log:
        phase,x,path=item.split(':',2)
        assert phase in PHASES and (phase,x) not in logs
        assert (x=='both') if phase=='low' else (x in ('0','1'))
        logs[phase,x]=Path(path)
    g.note('aggregator',g.sha(Path(__file__)),code())
    tab=c.arrs()
    for t in (0,1):
        V=assemble(root,B,m,t,logs,a.products)
        for k,v in V.items():
            name,ix=c.loc(k)
            tab[name][(t,)+ix]=v
    c.check_arrays(tab,[0,1])
    for key in (5,(0,15,7),(1,15,15)):
        name,ix=c.loc(key)
        bad={k:v.copy() for k,v in tab.items()}
        bad[name][(0,)+ix]*=.999
        c.wrong(lambda:c.check_claim(tab,bad,[0,1]))
    c.save(tab,root,m,'caps' if a.products else 'caps44')
    g.note('PASS 218 signed angular prices, rejected reduced site, three-four and four-four controls')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label')
    p.add_argument('--products',action='store_true')
    p.add_argument('--log',action='append',default=[])
    run(p.parse_args())
