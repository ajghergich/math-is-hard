"""Inspect the existing J15 demo table without creating files."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import hybrid as h
assert Path(h.__file__).resolve()==ROOT/'hybrid.py'
assert h.digest(ROOT/'oriented-j15/minimum-fit.json')=='1a7cf75b2bc61d6341eb0ebe0dfe748ae6f798dc999b7e81b75ac9fc6a25a2d2'
src=(ROOT/'oriented.py').read_text()
segment=src[src.index('    base,coarse,_=h.inputs()'):src.index("if __name__=='__main__':")]
exec(compile('def compare():\n'+segment+'\ncompare()\n','oriented_eval#comparison','exec'),globals())
