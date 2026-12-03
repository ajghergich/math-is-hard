"""Download the side-13 proof data, or unpack a copy you already have."""
import argparse
import hashlib
from pathlib import Path, PurePosixPath
import shutil
import tarfile
import tempfile
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
NAME = "young-13-certificates.tar"
URL = "https://github.com/ajghergich/math-is-hard/releases/download/young-13-proof-v1/" + NAME


def verify_archive(path):
    expected, name = (HERE / "certificate-archive.sha256").read_text().split()
    if name != NAME:
        raise ValueError("Unexpected archive name in checksum file")
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError("The archive does not match the published SHA-256 checksum")


def unpack(archive, folder):
    with tarfile.open(archive, "r:") as package:
        for entry in package:
            relative = PurePosixPath(entry.name)
            if (not entry.isfile() or not relative.parts or relative.parts[0] != "certificates"
                    or relative.is_absolute() or ".." in relative.parts):
                raise ValueError("Unexpected archive member: " + entry.name)
            output = folder.joinpath(*relative.parts)
            output.parent.mkdir(parents=True, exist_ok=True)
            with package.extractfile(entry) as source, output.open("xb") as dest:
                shutil.copyfileobj(source, dest, length=1 << 20)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path, help="an existing copy of " + NAME)
    args = parser.parse_args()
    dest = HERE / "certificates"
    if dest.exists():
        print("The certificates directory already exists. Run the proof checker to verify its contents.")
        return
    with tempfile.TemporaryDirectory(dir=HERE) as scratch:
        work = Path(scratch)
        archive = args.archive
        if archive is None:
            archive = work / NAME
            print("Downloading " + NAME, flush=True)
            req = Request(URL, headers={"User-Agent": "Math-is-Hard-proof-check/1.0"})
            with urlopen(req, timeout=120) as source, archive.open("xb") as copy:
                shutil.copyfileobj(source, copy, length=1 << 20)
        verify_archive(archive)
        unpack(archive, work)
        (work / "certificates").rename(dest)
    print("Archive checksum verified. The proof data are in certificates/.")


if __name__ == "__main__":
    main()
