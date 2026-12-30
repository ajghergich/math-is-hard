"""Use the wide and band receipts only. All gains are from marked interiors."""
from invoices import *
def band():
    lines=log('band16.log')
    assert sha(HERE/'sides.py')=='6402a8683f287ec6c994650c170b2d94abae3a30d7224a63988dd251fc06b868'
    assert line(lines,'interval ')=='X 16 22 height 16'
    assert line(lines,'weighted k ')=='1100 scalar 739729/6250000 band code f3cb84c1c1d96fce0e6bc4fa4dc0a72faa6fe3fc5a0081b353391dc9b69253ba'
    assert line(lines,'PASS ')=='158 block budgets, 24592 contacts, zero rejected, price ranges'
    x,y,tag,big=line(lines,'fourth trace and radius ').split()
    rho=F(line(lines,'enclosed row norm '))
    assert tag=='absolute' and 0<F(big)<100 and 0<F(x)+F(y)+F(1,10**8)<rho**4 and rho<F(65,100)
    partial=[]
    for step in range(2,14):
        a,p0,b,e,c,z=line(lines,f'step {step} ').split()
        assert (a,b,c)==('partial','residual','norm') and 0<F(e)<F(1,10**4) and 0<F(z)<1
        partial.append(F(p0))
    assert partial[:6]==[0]*6 and partial[6]>0
    reported=F(line(lines,'nano '))
    assert reported>(partial[-1]+10**9*rho*(F(e)+F(z))**2/(1-rho))*F('1.000009')
    k,q,u,displayed=map(F,line(lines,'k, tilted band, marked interior per million ').split())
    assert k==1100 and u==displayed==M*C*k*q
    assert q==(ceil(reported*10**5)+1)/F(10**14)==F(8533,2500000000000)
    return original('band16..22',34,32),u*h[1]**-34*eta**33,u
def check():
    a,b,u=band()
    x,y,v,q=wide()
    print('undiscounted band',u,'wide <=',up(v,10**9),'wide contraction <=',up(q,10**9))
    print('wide controls PASS invalid entry, uncovered width, noncontraction')
    total=display('band16..22',a,b)+display('width23+',x,y)
    print('both strips save at least',total,'= %.8f'%float(total))
    return total
if __name__=='__main__':check()
