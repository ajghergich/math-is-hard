# Replay the V-pentomino 44 certificates

The catalogue identifies 102 refutations used to exclude 384 tiles. Each refutation applies to one exact Boolean formula. The upper-bound argument explains how the formulas cover the geometric cases. [Upper-bound argument](README.md) · [Historical balanced cases](historical-balanced.json) · [Selected 3445 and 3535 cases](selected-3445-3535.json) · [Other cases](other-pairs.json)

## Run a check

Use Python 3.9 or later and a native 64-bit C compiler. Keep `replay.py` beside the three catalogue files and the `corner-floor` directory. Use `--catalogue-dir` if those files are in another directory.

List the catalogue offline and replay the small corner proof. `--fetch` lets the runner download the pinned checker source. For an offline check, replace `--fetch` with `--checker-source /path/to/drat-trim.c`. [Pinned DRAT-trim revision](https://github.com/marijnheule/drat-trim/commit/2e3b2dc0ecf938addbd779d42877b6ed69d9a985)

```sh
python3 -B replay.py list
python3 -B replay.py verify cc-9-1 --fetch
```

For another case, get its proof assets from the release that supplies `proof-assets.json`. Save the assets with their published filenames. Use the exact label from `list`. This command shows a local replay with the input ZIP, proof directory and pinned source specified explicitly.

```sh
python3 -B replay.py verify 384-c2222 \
  --assets /path/to/proof-assets.json \
  --proof-dir /path/to/proof-assets \
  --inputs /path/to/v-pentomino-44-cnf-inputs-v1.zip \
  --checker-source /path/to/drat-trim.c
```

The [reader kit](https://github.com/ajghergich/math-is-hard/releases/download/v-pentomino-44-certificates-v1/v-pentomino-44-replay-v1.zip) includes `proof-assets.json` beside the runner. You can also [download the manifest separately](https://github.com/ajghergich/math-is-hard/releases/download/v-pentomino-44-certificates-v1/proof-assets.json). From the kit's `upper-bound` directory, run this command to stream one short proof and check it.

```sh
base=https://github.com/ajghergich/math-is-hard/releases/download/v-pentomino-44-certificates-v1
python3 -B replay.py verify '3535/elbow-5x5-negation' --fetch --base-url "$base"
```

The runner uses an input ZIP beside it or at the path given with `--inputs`. Otherwise `--fetch` allows it to download that ZIP from the base URL. It fetches the selected proof's missing parts and the checker source when needed. Give multiple case labels or use `verify --all --fetch --base-url "$base"` for a complete replay.

The runner verifies one proof at a time. Its temporary directory holds the complete decoded proof and a checker log. The largest proof in the catalogue is 4,196,739,830 bytes. Use `--scratch-dir` to point at a volume with sufficient space. The checker needs additional memory to parse and verify a large trace. `--time-limit` sets DRAT-trim's limit in seconds per invocation.

`list` shows `bundled` for the corner trace, `local` when all named proof parts are on disk, `listed` when some manifest parts need to be obtained, and `unavailable` when there is no listed or local trace. The runner checks each selected asset's availability when it runs. It prints `VERIFIED` for a successful check. The process exits 0 when every requested check passes, 2 when any required file is unavailable and the other checks pass, and 1 when an integrity check or replay fails.

## Formats and checks

The input ZIP is `v-pentomino-44-cnf-inputs-v1.zip`. Its SHA-256 is `e04f884df3b498bc54add557ead4431d4706317efcbeb91e61f81262c6d2aad6`. A CNF is stored at `cnf/<cnf_sha256>.cnf`. The binary prefix shared by six of the cases is stored at `prefix/<prefix_sha256>.drat`. The runner matches the selected members to the frozen catalogue by SHA-256 and checks any recorded input size.

`proof-assets.json` has schema `vpent44-proof-assets-v1`. Its `proofs` object maps each available raw proof SHA-256 to an ordered array of parts. Each part has `name`, `bytes` and `sha256` fields for the compressed asset, plus an optional public HTTPS `url`. Name a single file `<proof_raw_sha256>.drat.gz`. For a split proof, use `<proof_raw_sha256>.drat.gz.part001`, `.part002` and so on, with the same base name. The runner checks the compressed bytes of each part in order. The concatenation can be one gzip stream split at byte boundaries or consecutive gzip members that each hold a slice of the original raw proof. An unlisted local single-file gzip can also be supplied under its standard name. The runner checks the full raw length and SHA-256 from the frozen catalogue in every case.

The runner builds DRAT-trim from source with SHA-256 `d834b649f437e091597f5347f259b9f681087f89ca0844d0cee250a1a1a0c2ee`. `cc-9-1`, `quadrant2-patterns`, `backbone-certificate-0,0_2,0` and `backbone-certificate-2,3_3,0` use ASCII DRAT (`-I`). The other proofs use binary DRAT with warning messages suppressed (`-i -w`). For each of the six prefixed cases, the runner first checks the prefix against the plain CNF in forward mode with `-f -i -U -w`, which expects `s DERIVATION` and exit 1. It then verifies the prefix followed by the raw trace against the same plain CNF. A full replay requires exit 0 and exactly one status line, `s VERIFIED`. For binary proofs it also requires the checker to report the complete input proof length, including any prefix.
