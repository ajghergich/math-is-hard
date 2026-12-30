"""J15 calibration of follow-up calls after the currently scheduled measurements."""
from hybrid import *
import argparse
EXTRA=(196,89,14,164)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--limit',type=int,choices=range(12,16),default=14)
    o=parser.parse_args()
    c.note('follow-up through',o.limit)
    raw,coarse,_=inputs()
    e=c.environment()
    cases=[(n,m,tr) for t in (11,o.limit) for w in range(2,(t-2)//2+1) for n,m in e['fin_graphs'](w,t) for tr in range(1+(w!=m.shape[1]))]
    ref=read(J/'fin1.json')
    paid=read(PUSH/'small/higher/j-pay125.json')
    price=splice(raw,coarse,HARD,'OR')
    lead=splice(raw,price,LEAD+SECOND,'ORDS')
    assert lead==read(HERE/'hybrid-j15/lead12_all_O_R.json')
    for label,rows in [
        ('OR plus first three',splice(raw,price,SECOND,'ORDS')),
        ('OR plus first seven',splice(raw,price,SECOND+LEAD[:4],'ORDS')),
        ('OR plus eleven',lead),
        ('OR plus eleven and next four D',splice(raw,lead,EXTRA,'D')),
        ('OR plus eleven and next four S',splice(raw,lead,EXTRA,'S')),
        ('OR plus eleven and next four',splice(raw,lead,EXTRA,'ORDS')),
        ('previous plus four more',splice(raw,lead,EXTRA+(25,71,163,189),'ORDS')),
        ('all direct',raw)]:
        evaluate(rows,e,cases,ref,paid,o.limit,label)
    c.note('finished')
