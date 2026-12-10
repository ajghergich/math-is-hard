"""Read the three immutable public proof indexes and exact DIMACS inputs."""

from hashlib import sha256
from io import BytesIO
from pathlib import Path
import json

from geometry import require


DATA = Path(__file__).resolve().parent / "data"
MANIFESTS = {
    "historical-balanced": "01ab29c9b19106f69cf5e9eec3c75c288debcf0247c59e9f641f89b8583d56be",
    "selected-3445-3535": "9f8eb514203078e5a3ec9db1a8d56e86b87c350cecc076428e8d504ee41c7c38",
    "other-pairs": "4db93466ad5d4afd90d1c21865c865a502bd3a46d5d0cdf114100d733af3cd2a",
}


def load_data(name):
    return json.loads((DATA / name).read_bytes())


def reject(action, message):
    try:
        action()
    except ValueError:
        print(f"CONTROL rejected {message}")
    else:
        raise ValueError(f"control accepted {message}")


class Inputs:
    def __init__(self, directory, archive):
        self.archive = archive
        self.manifests = {}
        self.cases = {}
        self.matched = set()
        for key, digest in MANIFESTS.items():
            raw = (directory / (key + ".json")).read_bytes()
            require(sha256(raw).hexdigest() == digest, f"{key}: public commitment file differs")
            document = json.loads(raw)
            self.manifests[key] = document
            groups = document["groups"].values() if key == "other-pairs" else [document["cases"]]
            for rows in groups:
                for row in rows:
                    label = row["label"]
                    require(label not in self.cases, f"{label}: repeated case")
                    self.cases[label] = row
        require(len(self.cases) == 102, "expected 102 committed CNFs")
        names = [entry.filename for entry in archive.infolist()]
        require(len(names) == len(set(names)), "repeated input ZIP member")

    def read(self, label):
        row = self.cases[label]
        digest = row["cnf_sha256"]
        data = self.archive.read("cnf/" + digest + ".cnf")
        require(sha256(data).hexdigest() == digest, f"{label}: CNF SHA-256 differs")
        return data

    @staticmethod
    def same(label, regenerated, original):
        if regenerated != original:
            for i, (expected, observed) in enumerate(zip(BytesIO(regenerated), BytesIO(original)), 1):
                if expected != observed:
                    raise ValueError(f"{label}: DIMACS line {i} differs ({expected[:70]!r}, {observed[:70]!r})")
            raise ValueError(f"{label}: DIMACS length or final newline differs")

    def match(self, label, formula):
        if hasattr(formula, "dimacs"):
            formula = formula.dimacs()
        self.same(label, formula, self.read(label))
        self.matched.add(label)

    def complete(self):
        missing = sorted(self.cases.keys() - self.matched)
        require(not missing, f"unchecked CNFs: {missing}")
        print(f"PASS {len(self.matched)} regenerated CNFs match the published proof inputs byte for byte")
