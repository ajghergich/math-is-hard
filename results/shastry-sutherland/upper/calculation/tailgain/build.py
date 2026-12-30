"""Keep both spectral and Frobenius bounds for radial products of up to six transfers."""
from context import *
report('builder',digest(T/'build.py'),digest(T/'context.py'))
C=c.pin_model()
assert C.V.a==F(state['a']) and C.V.h==F(state['onsite_exact']) and c.G==g
memory('verified cavity')
L=cp.conditioned_blocks(C)
memory('verified conditioned radial operators')
store={}
for i,B in enumerate(L):
    for j,z in enumerate(B):
        store['p%d%d'%(i,j)]=z.m
        store['r%d%d'%(i,j)]=z.r.copy()
assert len(L)==5
words=cp.rows(6)
assert list(map(len,words))==[4,12,36,100,284,780,2172]
u,d0,f,h=(np.zeros((7,4,4,13,13,5)) for _ in range(4))
e=np.zeros((4,4,13,13,5))
worddata=np.zeros((sum(map(len,words)),5,5))
for s,B in enumerate(L):
    at=0
    for t,items in enumerate(words):
        for start in range(0,len(items),128):
            block=items[start:start+128]
            X,D=cp.radial_words(B,block)
            N=cp.spectral_upper(X) if t else np.ones(len(block))
            H=cp.spectral_upper(D) if t else np.zeros(len(block))
            FN,FD=map(cp.frob_per_matrix,(X,D))
            if t==2:
                w=np.asarray([w for w,z in block],dtype=int)
                E=cp.spectral_upper(B[2][w[:,0],w[:,1],w[:,2]])
            for i,(w,(x,y)) in enumerate(block):
                key=(w[0],w[-1],x+6,y+6,s)
                for U,K in zip((u,d0,f,h),(N,H,FN,FD)):
                    U[t][key]=pa(U[t][key],K[i])
                if t==2:e[key]=pa(e[key],E[i])
                worddata[at,s]=(N[i],H[i],FN[i],FD[i],E[i] if t==2 else 0.)
                at+=1
    assert at==len(worddata)
    memory('validated spin '+str(s))
assert np.isfinite(worddata).all() and np.min(worddata)>=0
supp.row_caps(cp,(u,d0,e),b)
print('Frobenius row caps',cp.row_sum(f[6]),cp.row_sum(h[6]))
with (T/'blocks.npz').open('xb') as file:
    np.savez_compressed(file,state=c.STATE,u=u,d=d0,cross=e,f=f,h=h,words=worddata,**store)
sha=digest(T/'blocks.npz')
with (T/'blocks.sha256').open('x') as file:print(sha,file=file)
memory('checked radial products '+sha)
