"""Record the exact rational chart used for the original lp3 calculation."""

import json
import sys
from pathlib import Path

from exact_tensor import rational_edges, read_source


if __name__=="__main__":
    alpha = "16777215/16777216"
    digest = "bd14bb7606b78eda2987fe97603159d143cd5000d530f482b30a4e911687fb47"
    y,seen = read_source(Path(sys.argv[1]),digest)
    print(json.dumps(dict(source_sha256=seen,a=alpha,s=[str(x) for x in rational_edges(y[-4:])]),
                     indent=2))
