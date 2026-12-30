# Reproduce the G20 comparison

Use a clean copy of this directory on a POSIX system with a 64-bit Python. Run the commands here. Keep Python assertions enabled. Do not use `-O` or set `PYTHONOPTIMIZE`. The entry points set the integer conversion limit and request one thread from the numerical libraries.

## Check the archived result

```sh
python3 -B check.py --quick
```

This standard-library check verifies [SHA256SUMS](SHA256SUMS), compares linked copies of the inputs, reconstructs the sum of eleven rational gains and checks the strict endpoint and its predecessor. It must reject a changed endpoint, dimer bound and deficit. The result includes

```text
PASS 0.677630, deficit in millionths per spin 13340847106249/27112000000000 and 3 rejection controls
```

Use the following command to check the underlying saved results. Set the two Python names to the executables of your installations. The modern installation needs NumPy for this check. Install SciPy in the legacy environment.

```sh
current=python3.14
legacy=python3.9
"$current" -B check.py --legacy "$legacy"
```

The command runs [the saved-result checks](check.py) including the ordinary audit, exact graph and charge readers, damaged controls, both perimeter sums, direction checks, finite and infinite comparisons, the final combination and a [separate rational computation](calculation/independent/ledger.py). It should finish with

```text
PASS G20 saved numerical results and rational comparisons through 0.677630
```

This takes tens of seconds on the reference machine. It reads previously computed prices. To regenerate the numerical work, use the longer procedure below.

### Additional independent checks

Run the following command with both environments available. It uses the same archived numerical hypotheses. It runs six supplementary checks in place of the ordinary saved-result procedure.

```sh
"$current" -B check.py --legacy "$legacy" --independent
```

The [ledger](calculation/independent/ledger.py) checks the rational comparisons. [Geometry](calculation/independent/geometry.py) checks the walks and profiles. [Norms](calculation/independent/norms.py) reconstructs weighted transfer inputs. [The radial calculation](calculation/independent/audit.py) checks two sums. [The finite calculation](calculation/independent/finite.py) checks both prices for 513 small and 37,485 medium keys through size 14. [The theta calculation](calculation/independent/theta.py) is a floating-point diagnostic without directed rounding. These checks reuse archived inputs. They do not regenerate the full transfers or every path price through size 17.

The finite check uses the distribution manifest for its read-only file guard. Its mathematical code from the first insertion of the frontier module directory through the end is byte-identical to the earlier calculation. The quick check verifies the SHA-256 digest of that code. The five other supplementary scripts have their original bytes.

## Environments

The reference calculations used macOS on Apple silicon and Accelerate. The two ordinary calculations use different versions of the numerical libraries on the same backend. These versions are part of the comparison.

| Environment | Python | NumPy | SciPy | Use |
|---|---|---|---|---|
| Legacy | 3.9.6 | 2.0.2 | 1.13.1 | First ordinary table, tensor expansion, rank two and selected transfers |
| Current | 3.14.0 | 2.5.5 | None required | Marked bounds, remaining transfers, audits and rational totals |
| Repeat | 3.14.0 | 2.5.5 | 1.18.1 | Second ordinary evaluation only |

For example, with the two Python versions installed, create separate environments outside this directory.

```sh
work="$HOME/g20-replay"
mkdir -p "$work"
python3.9 -m venv "$work/legacy"
python3.14 -m venv "$work/current"
legacy="$work/legacy/bin/python"
current="$work/current/bin/python"
"$legacy" -m pip install 'numpy==2.0.2' 'scipy==1.13.1'
"$current" -m pip install 'numpy==2.5.5'
"$current" -m pip install --no-deps --target "$work/repeat" 'scipy==1.18.1'
```

For the exact macOS arm64 repeat build, use the following command **instead of the last installation command**. The URL fragment checks the recorded wheel digest.

```sh
"$current" -m pip install --no-deps --target "$work/repeat" \
  'https://files.pythonhosted.org/packages/70/e8/6b0c288c50942d78193696c9f15f9a0874f5178aa0ddf40f83d9924b3e8d/scipy-1.18.1-cp314-cp314-macosx_14_0_arm64.whl#sha256=011413b7426b75012840e35649e00fe0a2c3bae89fed433876e3a99251572efc'
```

The wheels are external dependencies. The preflight checks the Python major and minor versions and the exact package versions. It reports the Python patch version, system and architecture. A different BLAS, CPU, library build or patch version can change a charge or fail a residual test. A passing preflight does not guarantee equal arithmetic. The archived warning and underflow qualifications still apply.

## Recompute the numerical stages

Use the variables above. If SciPy 1.18.1 is already in the current environment, omit `--scipy-dir "$work/repeat"` throughout. The runner clears inherited `PYTHONPATH` and uses that directory only for the repeat stages.

```sh
"$current" -B cold.py --list
"$current" -B cold.py --legacy "$legacy" --scipy-dir "$work/repeat" --work "$work/run" --preflight
"$current" -B cold.py --legacy "$legacy" --scipy-dir "$work/repeat" --work "$work/run"
```

The [plan](stages.json) has 90 stages. The argument vectors are relative to `calculation/`. The [runner](cold.py) resolves the base worker's input before that worker changes directory. For the `gross` stage it resolves `--finite` and `--short` from the root of the calculation before the worker looks in `g20/`. It uses a separate working copy for each stage, removes the stage's expected products and its original run record from that copy, and regenerates them with the archived prerequisites. This design compares each stage directly with its reference. It does not propagate a newly generated price into a different stage. A complete match links the checks through the same recorded inputs. Optimization of the input tensor and preliminary searches are outside this replay.

The recorded stage times total about **5.3 hours** when added serially. The perimeter-four time is the last completed checkpoint. The longest recorded stage, `perimeter8`, took about 3,488 seconds. The largest recorded resident size was 3.80 GB and peak footprint was 4.67 GB. These are measurements from the original jobs, not limits on a new run. Allow several hours, at least 6 GB of available memory and space for the two environments, a working copy and logs. The runner uses a 10,800-second timeout per stage. Set `--timeout SECONDS` to change it. Some original workers also have their own time or memory checks. Slow or resource-limited runs can stop before producing all rows. No partial result counts as a successful stage.

On macOS the runner sets `MallocLargeCache=0`, `MallocSpaceEfficient=1` and `MallocAggressiveMadvise=1` for the `chain-price` process only. These settings reduce retention of freed memory on the test machine. The worker still requires peak resident memory below 1,350,000,000 bytes and a byte-for-byte match for `chain6.jsonl`. If the worker stops at the memory check, inspect its log before retrying.

### Progress, isolated checks and restart

```sh
"$current" -B cold.py --work "$work/run" --status
"$current" -B cold.py --legacy "$legacy" --work "$work/run" --stage state --stage freeze
"$current" -B cold.py --legacy "$legacy" --work "$work/run" --stage state --repeat
```

For a repeat-table stage also specify the separate SciPy directory if necessary. A selected stage can run alone because its prerequisites come from the archive. To resume all pending stages, run the original full command again with the same work directory. A completed stage has a log name, digest and elapsed time in `progress.json`. The runner checks the distribution digest and log digests before skipping completed stages. It writes progress atomically. Use one writer per work directory. Status can run concurrently. Use a fresh work directory after a distribution change or damaged log.

A failed stage leaves its log and no completion entry. On a file mismatch the runner saves the first mismatched product if present. Inspect these before retrying. The temporary copy normally goes away when the stage exits. A forced interruption can leave an unused directory named `stage-*`. The next run creates a fresh one. A completed run also checks the archived comparison and ends with

```text
PASS all G20 stages and the archived comparison
```

### What constitutes a match

* The default test is byte equality for each declared output, including numerical archives. The base step compares the structured records of its internal logs, checks their completion markers and verifies each branch's link to its own local record. It ignores timing and resource fields. The direct and dimer steps compare structured numerical records, with additional dimer diagnostics.
* The two early rank-two runs originally stopped after partial progress. The first reached a nine-versus-25 shape error. Its eleven completed files are [pinned here](calculation/lead/g20-partial.json). The restart reached a memory limit after [seventeen files](calculation/lead/pin4.json). [checkpoint.py](calculation/checkpoint.py) stops each worker just after writing its last accepted file. The comparison also checks the junction caps. [upper20.py](calculation/lead/upper20.py) then checks the seventeen-file input and recomputes the perimeter-six and perimeter-eight replacements. The runner compares all 562 exact summands and the saved tables.
* For the large transfers the test compares the sweeps, band calculations and independent replay outputs identified by [the record selectors](cold.py). It checks the dimer sum in exact units. Logs can differ in elapsed time, paths, memory use and warnings. A child error, missing product or comparison failure stops the run. A different price requires new analysis of all dependent estimates. Do not substitute it into the old comparison.
* The `repeat-*` stages re-evaluate the second ordinary table with the archived proposals. The final check compares the two tables with [drift.py](calculation/review2/drift.py). Agreement of the two tables with each other is not expected. Retain the original table in the energy calculation.

## Provenance and file integrity

Only the top-level [SHA256SUMS](SHA256SUMS) inventories this distribution. For a second integrity check run `shasum -a 256 -c SHA256SUMS`. Nested checksum lists serve as lookup tables for the original loaders. They can mention historical files outside this selection. The directories beside `calculation/` contain earlier source code, fixed inputs and method notes that the G20 argument reuses.

Numerical records have portable command paths. They omit machine-specific launch details. [relocated.json](relocated.json) gives the original and distributed SHA-256 digests of each affected numerical record, data file or program, in that order. The check reverses the substitutions of dependent digest literals in every affected source and data file and verifies its original digest. The numerical operations remain unchanged. The new entry points and checkpoint adapter are release tooling. The mathematical notes select the relevant derivations and use local links. Refer to the [numerical conditions](calculation/review2/NUMERICS.md) and [G20 corrections](calculation/review3/NUMERICS.md) for the limits of this evidence.
