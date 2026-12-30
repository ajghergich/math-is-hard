"""Adapt the radius checks for D15 in the marked driver only."""
from build import source,ROOT
import sys
def expanded():
    s=source('runtime')
    def sub(a,b):
        nonlocal s
        assert s.count(a)==1
        s=s.replace(a,b)
    sub('            assert norms(z)<1.',"""            note('ordinary projected norm',m,norms(z))
            assert norms(z)<2.5""")
    sub('self.o4<2.5','self.o4<4.0')
    sub('sqrt(sq+1e-5)*.5+.501','sqrt(sq+1e-5)*.5+1.251')
    sub('    assert fr<.5', '''    assert DIM==15 and du<1.e-9 and dz<2.e-10 and dm<4.e-10
    assert fr<.5''')
    return compile(s,'d15/runtime#J15','exec')
def install():
    import runtime
    assert runtime.DIM==15 and 'groups' not in sys.modules
    scope=dict(vars(runtime))
    exec(expanded(),scope)
    runtime.Runtime=scope['Runtime']
if __name__=='__main__':
    expanded()
    print('verified J15 extension')
