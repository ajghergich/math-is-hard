"""Rebuild the frozen statement with definitions read from the pinned catalog file."""
import hashlib
import sys
import subprocess
import tempfile
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen

REV = '5133ef903f662bbe0f5b54061abb1dd6665d20f1'
URL = f'https://raw.githubusercontent.com/lefttosolve2/open-math-agents/{REV}/statements/oeis-a363381.lean'
REPO = 'https://github.com/lefttosolve2/open-math-agents.git'
CATALOG_BLOB = '5cbb46fe85fcb0a088fd2add5553eb72433e8fbd'
CATALOG_HASH = '6881736f5c43e59998974b748566ce6249d564c0cf6a5c5e63d725d59fe55d65'
STATEMENT_HASH = 'c115a5ea26c6e1df732b2f4be1afd14ed82742b97e2207bbba611028f13c8728'


def verify(data, expected, name):
    if hashlib.sha256(data).hexdigest() != expected:
        sys.exit(f'Hash check failed for {name}')


def fetch_catalog():
    try:
        with urlopen(URL, timeout=30) as response:
            return response.read()
    except (URLError, TimeoutError):
        # GitHub also serves the same pinned bytes through Git.
        with tempfile.TemporaryDirectory() as tmp:
            git = ['git', '-C', tmp]
            subprocess.run(git + ['init', '--bare', '--quiet'], check=True)
            subprocess.run(git + ['fetch', '--quiet', '--no-tags', '--no-write-fetch-head',
                                  REPO, CATALOG_BLOB], check=True, timeout=150)
            return subprocess.check_output(git + ['cat-file', 'blob', CATALOG_BLOB])


def main():
    root = Path(__file__).resolve().parent
    archive = root / '.lake' / 'catalog-statement.lean'
    if not archive.exists():
        source = fetch_catalog()
        verify(source, CATALOG_HASH, 'catalog statement')
        archive.write_bytes(source)
    source = archive.read_bytes()
    verify(source, CATALOG_HASH, 'catalog statement')
    # The catalog file places the grid and tiling definitions on lines 32–69.
    definitions = b''.join(source.splitlines(keepends=True)[31:69])
    template = (root / 'YoungStatement.lean.in').read_bytes()
    result = template.replace(b'@@CATALOG_DEFINITIONS@@\n', definitions)
    verify(result, STATEMENT_HASH, 'YoungStatement.lean')
    Path(sys.argv[1]).write_bytes(result)


if __name__ == '__main__':
    main()
