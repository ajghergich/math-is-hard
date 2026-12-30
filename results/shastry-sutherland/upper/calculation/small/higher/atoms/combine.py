"""Combine fused and earlier receipts with the same orientation checks."""
import inspect
import mixed,readfused,readall
s=inspect.getsource(mixed.accepted)
assert s.count("        if 'fast.py' in prog:")==1
s=s.replace("        if 'fast.py' in prog:","""        if 'fused.py' in prog:
            import readall
            ctx=readfused.context(label,full,None)
            checkall,controls=readall.reader()
            found=checkall(rows,ctx)
            controls(rows,ctx)
        elif 'fast.py' in prog:""")
env=dict(vars(mixed),readfused=readfused)
exec(s+'\n'+inspect.getsource(mixed.main),env)
if __name__=='__main__':env['main']()
