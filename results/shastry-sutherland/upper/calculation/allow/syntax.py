"""Check each source substitution statically. Do not import the calculation."""
import ast
from pathlib import Path
from textwrap import dedent

here=Path(__file__).resolve().parent
case=here.parents[1]
modules={'gen':case/'group6785/two/theta_generic.py','bow':case/'group6785/two/bowties.py'}
data={name:path.read_text() for name,path in modules.items()}
for fn in sorted(here.glob('*.py')):
    src=fn.read_text()
    tree=ast.parse(src)
    compile(tree,str(fn),'exec')
    for call in ast.walk(tree):
        if isinstance(call,ast.Call) and getattr(call.func,'id',None)=='patch':
            name,proc,orig,replace=call.args
            key=name.id
            old=ast.literal_eval(orig)
            new=ast.literal_eval(replace) if isinstance(replace,ast.Constant) else "txt[-1]=='safe'"
            assert data[key].count(old)==1
            data[key]=data[key].replace(old,new)
            print(key,proc.value,old)
for mod,src in data.items():
    compile(src,str(modules[mod]),'exec')
source=(case/'test6785/theta/certify_sparse.py').read_text()
tree=ast.parse(source)
node,=[f for f in ast.walk(tree) if getattr(f,'name',None)=='checked']
raw=dedent(ast.get_source_segment(source,node,padded=True))
pos=raw.index('    for m,cap in zip((M,H,W),BADGE):')
compile(raw[:pos]+'    return tuple(map(to_q,(M,H,W)))','sparse','exec')
print('Substitutions compile')
