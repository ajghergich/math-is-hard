"""Use the charge refinement for all 17 small grid orientations."""
import charged as c
from gridcuts import choose,GIDS
from pathlib import Path
import inspect

def meta(label):
    r=c.meta(label)
    r['program']['allgrids.py']=c.sha(Path(__file__))
    r['program']['gridcuts.py']=c.sha(c.HERE/'gridcuts.py')
    return r

def main():
    s=c.adapt.fix(inspect.getsource(c.driver.main),'if i in (3,39):','if i in GIDS:')
    s=c.adapt.fix(s,'    group=build(label,ranks)','''    for i in ids:
        if i in GIDS:
            center,ring=choose(keys[i])
            print('grid partition',i,center,ring,flush=True)
    group=build(label,ranks)''')
    ctx=dict(vars(c.driver),source=c.source,meta=meta,build=c.build,GIDS=GIDS,choose=choose)
    exec(compile(s,'<all-grid-worker>','exec'),ctx)
    ctx['main']()
if __name__=='__main__':main()
