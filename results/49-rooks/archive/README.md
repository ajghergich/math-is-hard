# Archived 49-rook runs

The searches ran on December 2, 2026 with a maximum of 25 distances. The timing pilot closed 117 noncorner ranks. The final search closed the other 1,563. Its wall time was 10 minutes 45 seconds including controls and the final audit. The earlier corner search ran 47 blocks in series. It reported 2,209 completed shards, 19,373,689 search nodes and 779,596,962 placement trials. The reported block times add up to 17.020870 seconds.

- [Noncorner records](noncorner.jsonl) contain one recorded launch per rank. Each line keeps its command arguments, exit status, stdout, elapsed time and stop flags. The executable path is now relative. The `pilot` flag identifies cases completed in the timing pilot.
- [Corner launches](corner-launches.jsonl) keep the command and exit status for every block. The [corner log](corner.log) joins the original stdout files in ascending order of their first shard number. Every block has 47 `CLOSED` lines and one `COMPLETE` line. Every nonempty shard was checked directly.
- [Build identities](builds.json) record the SHA-256 hashes of the exact source and historical arm64 executables. The two source files here match those used to build the executables. A fresh build from this directory produced different executable hashes. The historical executables are outside this release.

From the parent directory, run `python3 -B search/audit_runs.py archive`. The script checks the included source hashes, the recorded arguments and exits, and the expected ranges and completion output. It reports the complete coverage below. To check the computation itself, read the [coverage and pruning arguments and rerun the two programs](../SEARCH.md).

```text
Noncorner ranks: 1680 (117 pilot, 1563 later)
Corner shards: 2209 closed (2162 nonempty, 47 empty)
Corner search: 19,373,689 nodes, 779,596,962 placement trials
Coverage: 1704/1704 ranks (24 opposite-corner ranks)
```

A fresh build also reran the full corner search in one process. It matched the recorded node and placement trial counts.
