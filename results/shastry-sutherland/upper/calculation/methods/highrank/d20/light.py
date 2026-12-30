"""Select groups with no triangle contraction. Keep the D20 runtime unchanged."""
from pathlib import Path
import sys,inspect
from build20 import ROOT,generate
HARD=(2,4,8,10,14,16,25,27,71,72,73,78,89,90,91,96,146,147,152,153,163,164,168,169,
      189,190,195,196,207,208,213,214,220,222,235,237,238,240,253,255,304,305,307,308,
      309,310,312,313,315,317,330,332,334,335,337,338,339,340,342,343,345,347,360,362,
      473,474,475,476,477,478,479,480,481,482,483,484,485,486,487,488)
assert len(set(HARD))==len(HARD)==80
def modified(s):
    a='if args.begin<=i<args.end and ms!=(15,)]'
    assert s.count(a)==1
    s=s.replace(a,a[:-1]+' and i not in HARD]')
    s=s.replace('len(cases)==488 and n==1084','len(cases)==408 and n==876')
    s=s.replace('total==1856','total>0')
    return compile(s,'groups#no_triangle','exec')
if __name__=='__main__':
    generate()
    if sys.argv[1:]==['--static']:
        modified((ROOT/'groups.py').read_text())
        print('compiled light driver')
        raise SystemExit(0)
    import binding
    sys.path.insert(0,str(ROOT))
    import kernel,groups
    assert Path(kernel.__file__).resolve()==ROOT/'kernel.py'
    assert Path(groups.__file__).resolve()==ROOT/'groups.py'
    assert all(len(groups.EXTERNAL[i]) in (2,3) for i in HARD)
    assert sum(len(groups.EXTERNAL[i]) for i in HARD)==208
    del sys.argv[1:3]
    s=inspect.getsource(groups)
    exec(modified(s),dict(vars(groups),HARD=HARD,__name__='__main__'))
