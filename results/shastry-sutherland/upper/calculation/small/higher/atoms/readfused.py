"""Use the charge and orientation reader with the fused source digest."""
import inspect
import fused,readall,pay20
def context(label,full,folder):
    return (fused.meta(label),*pay20.context(label,full,folder)[1:])
if __name__=='__main__':
    env=dict(vars(pay20),context=context,reader=readall.reader)
    exec(compile(inspect.getsource(pay20.main),'<fused-receipt>','exec'),env)
    env['main']()
