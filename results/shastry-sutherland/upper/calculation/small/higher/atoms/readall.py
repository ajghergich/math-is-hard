"""Check all orientations and their exact absolute charges."""
import inspect
import allgrids,readcharges as ac
from readcharges import pay20
from pay20 import adapt,pay
from gridcuts import choose,GIDS
def context(label,full,folder):
    return (allgrids.meta(label),*pay20.context(label,full,folder)[1:])

def reader():
    chk=adapt.fix(inspect.getsource(pay.check),'maxrank=12','maxrank=24')
    chk=adapt.fix(chk,'i in {3,39}','i in GIDS')
    chk=adapt.fix(chk,"        if kinds[i]=='grid':guards(row['guards'],dim)","""        if kinds[i]=='grid':
            choose(keys[i])
            guards(row['guards'],dim)""")
    ctl=adapt.fix(inspect.getsource(pay.controls),'set(good)&{3,39}','set(good)&set(GIDS)')
    env=dict(vars(pay),GIDS=GIDS,choose=choose)
    exec(chk+'\n'+ctl,env)
    return env['check'],env['controls']
if __name__=='__main__':
    ctx=dict(vars(pay20),reader=reader,context=context)
    exec(compile(inspect.getsource(pay20.main),'<read all>','exec'),ctx)
    ctx['main']()
