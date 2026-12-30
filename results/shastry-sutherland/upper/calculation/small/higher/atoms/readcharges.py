"""Read completed runs with charge-by-charge residuals."""
import inspect
import charged,pay20
def context(label,full,folder):
    return (charged.meta(label),*pay20.context(label,full,folder)[1:])
if __name__=='__main__':
    env=dict(vars(pay20),context=context)
    exec(compile(inspect.getsource(pay20.main),'<read charged>','exec'),env)
    env['main']()
