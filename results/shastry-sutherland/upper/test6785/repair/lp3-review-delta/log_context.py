"""Exact state identifiers and proof-coverage metadata."""

import hashlib
import json
import numpy as np

from exact_tensor import G


def state_id(dense,s,alpha):
    digest = hashlib.sha256(np.ascontiguousarray(dense,dtype="<i8").tobytes())
    record = json.dumps([str(alpha),[str(x) for x in s]],separators=(",",":"))
    digest.update(record.encode("ascii"))
    return digest.hexdigest()


def context(role,local,**scope):
    record = dict(stage="coverage configuration", role=role,
                  source_sha256=local.digest,state_sha256=local.state_sha256,
                  a=str(local.a),coupling=str(G),**scope)
    print(json.dumps(record),flush=True)
