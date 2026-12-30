"""Check the integer coverage identities for a signed decomposition and each schedule."""
from pathlib import Path
from types import FunctionType
import closed_check as reader
from closed_check import S
assert reader.sha(Path(reader.__file__))=='be4ff9d86d6e93585467a5f3dad093c0d13dcad3d8e06b3a68df7cd066320e4a'
class Inspector(reader.Inspector):
    def check(self,rec):
        u=self.walk(rec['regular'])
        assert type(rec['ordinary'])==int and rec['ordinary']==u
        d=rec['denominator']
        assert type(d)==int and d>0
        marked=0
        sites={i:0 for i in self.vertex}
        arrows={e:0 for e in self.links}
        for m,h,order in rec['inside']:
            assert type(h)==int and h
            vertices=self.unit(m)[0]
            for x in vertices:sites[x]+=h
            for x,y in arrows:
                if x in vertices and y in vertices:arrows[x,y]+=h
            marked+=abs(h)*S*self.walk(order,inside=m)
        for a,b,h,body in rec['links']:
            assert type(h)==int and h
            arrows[a,b]+=h
            t=self.links[a,b]
            kind,data=body
            if kind=='pair':
                marked+=abs(h)*S*self.walk(data,link=(1<<a)|(1<<b))
            else:
                assert kind=='ports' and len(data)==5
                marked+=abs(h)*self.center[t]*u
                for (x,y,q),(left,right,order) in zip([(2,0,S),(0,2,S),*self.terms[t]],data):
                    assert left!=right
                    roles={left:((a,t),x),right:((b,t-2),y)}
                    marked+=abs(h)*q*self.walk(order,ports=roles)
        assert set(sites.values())==set(arrows.values())=={d}
        assert type(rec['marked'])==int and (marked+d-1)//d==rec['marked']
        return u,rec['marked']
if __name__=='__main__':
    old=reader.main
    call=FunctionType(old.__code__,dict(old.__globals__,Inspector=Inspector))
    call()
