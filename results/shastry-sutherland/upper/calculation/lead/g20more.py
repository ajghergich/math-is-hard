"""Check all five double-wire irreps for the 20-dimensional tensor.
The graph counts, path displacement axes and number of theta arms are unchanged.
"""
from g20base import mods
from g20base import A,B,C,D,L,R,T,install,sizes,radial,os,sys
from itertools import accumulate
import linecache
full=tuple(n*(2*s+1) for s,n in enumerate(sizes))
assert full==(26,147,155,63,9)
offsets=tuple(accumulate((0,)+full))
assert offsets==(0,26,173,328,391,400)
assert offsets[1]+sizes[1]==75 and 75+sizes[1]==124
slices=('(slice(0,13),slice(13,76),slice(76,121))',
        '(slice(0,26),slice(26,173),slice(173,328),slice(328,391),slice(391,400))')
prod=('product(range(3),repeat=3)','product(range(5),repeat=3)')
spins=('for s in range(3)','for s in range(5)')
mods.update({
 A/'joint.py':[('(121,121,121)','(400,400,400)'),('slice(34,55)','slice(75,124)'),('slice(0,13)','slice(0,26)'),
    ('((0,13),(13,21),(76,9))','((0,26),(26,49),(173,31),(328,9),(391,1))'),
    (*spins,1),('out = np.zeros((3,)*d)','out = np.zeros((5,)*d)',2)],
 A/'supplement.py':[('range(3)','range(5)',4),('fused.T=frob.Triples(C,cache_size=16)','fused.T=frob.Triples(C,cache_size=6)')],
 R/'common.py':[('[13., 63., 45.]','[26., 147., 155., 63., 9.]'),
    ('[13., 21., 9.]','[26., 49., 31., 9., 1.]'),('[1, 3, 5]','[1, 3, 5, 7, 9]'),
    spins,('np.zeros(3)','np.zeros(5)'),('np.zeros((2, 3))','np.zeros((2, 5))'),('13, 13, 3)','13, 13, 5)',2)],
 R/'theta_compact.py':[slices,('reshape(121,-1)','reshape(400,-1)'),('else 121 for','else 400 for'),
    ('tuple(121 if','tuple(400 if'),radial,prod,(*spins,2),('out=[None]*3','out=[None]*5')],
 R/'theta_generic.py':[slices,prod,spins,('np.zeros((3,)*d)','np.zeros((5,)*d)'),
    ('product(range(3),repeat=d)','product(range(5),repeat=d)'),('((3,3))','((5,5))',2),
    ('(3,16,','(5,16,',2)],
 R/'theta_matched.py':[('range(3)','range(5)',3),('[F(0)]*3','[F(0)]*5',4)],
 R/'dumbbells.py':[('np.zeros((21,13))','np.zeros((49,26))'),('reshape(-1,13)','reshape(-1,26)')],
 R/'lobe_tail.py':[(*spins,2)],
 T/'certify_paths.py':[('13,13,3)','13,13,5)',2),('M.reshape(4,-1,3)','M.reshape(4,-1,5)')],
 T/'certify_sparse.py':[('(13,63,45)','(26,147,155,63,9)'),('d=11**len(legs)','d=20**len(legs)'),
     ('np.zeros((3,4,4,','np.zeros((5,4,4,',2)],
})

# The reconstruction controls the error even for an arbitrary proposed basis.
mods[R/'theta_compact.py'].append(('''        G=R.T @ R
        vals, V=np.linalg.eigh(G)
        keep=vals>max(1.e-23,vals[-1]*1.e-13)
        if not np.any(keep):
            errors+=n
            continue
        W=np.ascontiguousarray(V[:,keep])''','''        if n<F(1,10**11):
            errors+=n
            continue
        if R.shape[0]<R.shape[1]//2:
            _,sigma,vt=np.linalg.svd(R,full_matrices=False)
            keep=sigma>max(1.e-12,sigma[0]*2.e-7)
            V=vt.T
        else:
            G=R.T @ R
            vals, V=np.linalg.eigh(G)
            keep=vals>max(1.e-23,vals[-1]*1.e-13)
        if not np.any(keep):
            errors+=n
            continue
        W=np.ascontiguousarray(V[:,keep])'''))

def main():
    install(mods)
    os.chdir(A)
    if sys.argv[1]=='--syntax':return
    import supplement
    supplement.main()
if __name__=='__main__':main()

