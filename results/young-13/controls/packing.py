"""Hand-built groups test the new proof word on a 5 by 5 box."""
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

reader = Path(sys.argv[1]).resolve()
good = [65533, 1, 3, 2, 1, 5, 2, 2, 6, 2, 3, 7]
def run(path, name, words, status):
    path.write_bytes(struct.pack("<" + "H" * len(words), *words))
    result = subprocess.run([reader, "5", "5", "5", "255", "1", path],
                            text=True, capture_output=True)
    print(name, result.returncode, (result.stdout + result.stderr).strip())
    if result.returncode != status:
        raise RuntimeError(name)

with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)/"fixture"
    run(path, "full corner groups", good, 0)
    run(path, "missing member", good[:-3]+[1,3], 1)
    run(path, "wrong pair", good[:5]+[6]+good[6:8]+[5]+good[9:], 1)
    run(path, "duplicate", good[:-1]+[3], 1)
    run(path, "insufficient bound", [65533,1,4], 1)
    run(path, "truncated", good[:-1], 1)
    run(path, "trailing", good+[0], 1)
