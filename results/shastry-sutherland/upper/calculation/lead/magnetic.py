"""Use the magnetic-center trivalent contraction in the five-sector comparison."""
import os, sys
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
root=Path(__file__).resolve().parent

def setup():
    label=sys.argv.pop(1)
    assert label in ('f17','g20')
    if label=='g20':
        from g20more import mods,A,R,install
    else:
        from f17more import mods,A,R,install
    # Keep a dense array only during the final partition into spin blocks.
    mods[A/'supplement.py']+=[
        ("    report('local and path caps passed')","    import mag\n    mag.enable()\n    report('local and path caps passed')"),
        ("        fused.pack=lru_cache(maxsize=160)","        fused.pack=lru_cache(maxsize=84)")]
    mods[R/'theta_generic.py']+=[
        ("    d = X.m.ndim","    d = 3 if hasattr(X,'dense') else X.m.ndim"),
        ("    out = np.zeros((5,)*d)","    import mag\n    X = mag.expand(X)\n    out = np.zeros((5,)*d)")]
    mods[R/'theta_compact.py']+=[
        ("    errors=X.r","    import mag\n    X=mag.expand(X)\n    errors=X.r"),
        ("V=World.from_ball(raw.reshape(qdims)*C.V.edge.reshape(edims))",
        "import mag\n            V=mag.pair(raw,C.V.edge,marked)")]
    install(mods)
    os.chdir(A)
    print('magnetic source',sha256((root/'mag.py').read_bytes()).hexdigest())
    return label

if __name__=='__main__':
    label=setup()
    if sys.argv[1]=='--syntax':sys.exit(0)
    assert sys.argv[1]=='first-'+label
    import supplement
    supplement.main()
