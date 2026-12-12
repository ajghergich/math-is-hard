"""Reproduce the separate exhaustive 19-leaf calculation on a POSIX host."""
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import os

HERE = Path(__file__).resolve().parent
DIGEST = '1093074f0213bd5b003d5a7facf929e16ecb760aebd59338076a337690f74202'
COUNT = 12100


def require(ok, why):
    if not ok:
        raise RuntimeError(why)


def orient(source, dest):
    data = source.read_bytes()
    require(sha256(data).hexdigest() == DIGEST, 'different screen output')
    seen = set()
    values = []
    with dest.open('w', encoding='ascii') as output:
        for row in data.decode('ascii').splitlines():
            a, b, p, q = row.split()
            d, e = int(p), int(q)
            key = tuple(sorted((a, b)))
            require(key not in seen and a.count('x') == b.count('x') == 19, 'shape pair')
            seen.add(key)
            require(0 <= min(d,e) <= max(d,e) <= 35*2**19, 'mean')
            if d < e:
                a, b, d, e = b, a, e, d
            print(a, b, d, e, file=output)
            values.append(d)
    require(len(seen) == COUNT, 'pair count')
    return values


def audit(lines, values):
    require(len(lines) == 3*COUNT+1, 'incomplete check')
    for i, d in enumerate(values, 1):
        report, status, duration = lines[3*i-3:3*i]
        require(d%2 == 0 and report == f'pair {i} n=19 cap=35 mean_min={d//2}/262144', 'mean mismatch')
        require(status.startswith(f'EXCLUDED pair={i} '), 'an unexcluded pair')
        require(duration.startswith(f'elapsed pair={i} seconds='), 'row mismatch')
    require(lines[-1] == f'checked_pairs={COUNT} survivors=0', 'final check failed')


def main():
    with TemporaryDirectory() as folder:
        work = Path(folder)
        compiler = os.environ.get('CXX', 'c++')
        for name in ('screen35', 'check'):
            run([compiler, '-std=c++20', '-O3', HERE/(name+'.cpp'), '-o', work/name], check=True)
        witness = run([work/'check','--witness',HERE/'witness-19.txt'], text=True, capture_output=True, check=True)
        print(witness.stdout, end='', flush=True)
        require(witness.stdout.startswith('matching n=19 crossings=67 '), 'lower example')
        run([work/'screen35','35',work/'pairs.txt','0'], check=True)
        values = orient(work/'pairs.txt', work/'ordered.txt')
        print(f'Checking {COUNT} pairs. This is the longest step.', flush=True)
        result = run([work/'check',work/'ordered.txt','35'], text=True, stdout=-1, check=True)
        audit(result.stdout.splitlines(), values)
        print(f'Excluded all {COUNT} pairs at signed agreement 35. Maximum at 19 leaves = 67.')


if __name__ == '__main__':
    main()
