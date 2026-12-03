"""Compare corner searches with literal permutations for each 4- and 5-rook shard."""
from itertools import combinations, permutations
from pathlib import Path
from subprocess import run
import sys

binary = str(Path(sys.argv[1]).resolve())
tested = 0
for n in (4, 5):
    width = n - 2
    spectra = [[] for _ in range(width**2)]
    for middle in permutations(range(1, n-1)):
        board = (0, *middle, n-1)
        scores = {(i-j)**2 + (board[i]-board[j])**2 for i,j in combinations(range(n),2)}
        spectra[(board[1]-1)*width + board[-2]-1].append(len(scores))
    for shard, scores in enumerate(spectra):
        cap_values = (0, 8) if not scores else (min(scores)-1,min(scores))
        for cap in cap_values:
            result = run([binary,str(n),str(cap),str(shard),str(shard+1),"3","0"],capture_output=True,text=True)
            exists = any(score <= cap for score in scores)
            assert result.returncode == (10 if exists else 0), (n,cap,shard,result.stdout,result.stderr)
            if exists:
                board = list(map(int,result.stdout.strip().split(" p=")[1].split()))
                assert sorted(board)==list(range(n)) and board[0]==0 and board[-1]==n-1
                assert (board[1]-1)*width + board[-2]-1 == shard
                assert len({(i-j)**2+(board[i]-board[j])**2 for i,j in combinations(range(n),2)}) <= cap
            tested += 1
print(f"PASS {tested} small corner shard/cap decisions, literal witness recounts, every four- and five-rook corner board.")
