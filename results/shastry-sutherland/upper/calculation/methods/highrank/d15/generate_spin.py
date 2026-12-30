from build import *
s=source('spin')
def sub(a,b,n=1):
    global s
    assert s.count(a)==n,(a,s.count(a))
    s=s.replace(a,b)
sub('for a in range(3):','for a in range(QMAX+1):')
sub('abs(q+h)<=2','abs(q+h)<=QMAX')
sub('if len(L)==3:U-=np.moveaxis(dev.T[m^(1<<k)][...,None]*(R@dev.iz[k,a]),-1,j)','''if len(L)==3:
        H=dev.raw(m^(1<<k),np.eye(16))
        for u in range(2):project(H,dev.e,u)
        U-=np.moveaxis(H[...,None]*(R@dev.iz[k,a]),-1,j)''')
sub('ctrl=t==1','ctrl=t==1 and (len(D)==2 or DIM==12)')
sub('aug+5.1*err','aug+(10.6 if QMAX==4 else 5.1)*err')
sub('2.e-10)+1.e-9','6.e-10)+1.e-9')
p=ROOT/'spin.py'
if not p.exists():p.write_text(s)
assert p.read_text()==s
ast.parse(s)
