"""Run phases for one signed charged candidate."""
import sys,importlib,inspect
from build import ROOT,generate
generate()
import binding
sys.path.insert(0,str(ROOT))
from binding import og,DIM,HERE
del sys.argv[1:3]
task=sys.argv.pop(1)
assert task in ('groups','special','pack','pairs')
if DIM==15:
    import j15
    j15.install()
mod=importlib.import_module(task)
assert mod.og is og and mod.HERE==HERE
for name in ('kernel','runtime','groups','special','pairs'):
    if name in sys.modules:assert ROOT/(name+'.py')==binding.Path(sys.modules[name].__file__).resolve()
src=inspect.getsource(mod)
exec(compile(src[src.index("if __name__=='__main__':"):],task+'#cli','exec'),dict(vars(mod),__name__='__main__'))
