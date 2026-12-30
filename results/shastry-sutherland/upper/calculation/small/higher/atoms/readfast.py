"""Accept only receipts from the trailing-product worker."""
import inspect
import fast,readall,pay20
def context(label,full,folder):
    return (fast.meta(label),*pay20.context(label,full,folder)[1:])
if __name__=='__main__':
    env=dict(vars(pay20),context=context,reader=readall.reader)
    exec(compile(inspect.getsource(pay20.main),'<fast-receipt>','exec'),env)
    env['main']()
