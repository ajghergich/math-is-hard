# Four generators, twice over: two questions of Gábor Czédli

Take a set of points and split it into groups. Mathematicians call that a
*partition*, and the groups *blocks*. All the partitions of one set, taken
together, form a structure called a lattice: given any two partitions you can
ask for the finest one that is coarser than both, and the coarsest one that is
finer than both. Gábor Czédli has spent years asking how few partitions you need
to start from before those two operations, applied over and over, give you
*every* partition of the set.

Two of the questions he put in print were, as far as we can find, still open.

**Both answers are yes, and both come with a witness anyone can check.**

- **Seven points.** Czédli proved that for six points, and for eight or more,
  you can choose four starting partitions whose block counts are four
  consecutive numbers. Seven points he left open, and he guessed the answer was
  no. [He wrote it down here, Remark 2.2](https://arxiv.org/pdf/2410.15328v1#page=5).
  It is yes. We give four partitions of a seven-point set with 3, 4, 5 and 6
  blocks that reach all 877 partitions. This extends his theorem to the one
  size it did not cover.
- **Four points.** The same question can be asked about *quasiorders* — a
  looser notion where "`x` comes before `y`" need not work both ways. Czédli
  recorded that he did not know whether four quasiorders suffice on a
  four-point set. [He wrote it down here, just after Lemma 1.1](https://arxiv.org/pdf/2302.13911v4#page=2).
  They do. We give four that reach all 355. He had already shown three are
  never enough, so four is exactly the minimum.

[Read the research note.](NOTE.md) It opens in plain words, defines every term
it uses, and gives both witnesses in full.

Each result also comes with a derivation a reader can follow with a pencil — 16
lines for the first, 24 for the second — instead of only a program's word.

## What is proved, and how

| Claim | Where | Checked by program | Hand derivation |
| --- | --- | --- | --- |
| Four partitions with block counts 3, 4, 5, 6 generate all 877 | Theorem A | **Yes** — closed from scratch three times, plus a certificate replay | **Yes**, 16 lines |
| Four quasiorders generate all 355 | Theorem B | **Yes** — same four checks | **Yes**, 24 lines |
| Four is the minimum for the quasiorder case | Corollary 2 | **Yes**, exhaustive | Upper half only |
| 3, 4, 5, 6 is the only window of four consecutive block counts that works on seven points | Proposition, §2.6 | **Yes**, exhaustive | Partly — the Extremes Lemma covers two of the four windows |
| No seven-point witness of this shape shortens Czédli's own induction | Corollary 1 | **Yes**, for one window | Partly — §2.7 excludes 3, 4, 5, 6 by hand; §2.6 excludes 2, 3, 4, 5 by computation |
| Every four-element generating set of the quasiorder lattice on four points is an antichain | §3.2, §3.4 | **Yes**, exhaustive | No |

The five checks are not five independent closures. Three of them close the
generators from scratch and count what they reach: checker A, checker C — which
borrows checker A's join routine, so it is not independent of it — and the note
checker, which shares code with none of them. Checker B replays A's certificate
rather than closing anything. The display checker only recomputes the two hand
derivations. §4 of the note spells this out.

The note is careful about which of these are ours and which are Czédli's, and
§5 lists what has *not* been checked.

## Check it in one sitting

Start every step in this folder — the one holding `NOTE.md`. Each command below
is self-contained, so you never have to remember where the last one left you;
the ones that work inside `search/` say so with `cd search` in parentheses, which
returns you here when they finish. You need Python 3.9 or later. Steps 4, 5 and 6
need a C compiler. Nothing needs an outside library.

**1. The two witnesses (about 30 seconds).** This closes each witness under the
two operations and counts what it reaches. The argument is a folder to write the
certificates into; `/tmp/czedli` keeps them out of the way.

```sh
mkdir -p /tmp/czedli && python3 -I checkers/verify_a.py /tmp/czedli
```

It prints the closure sizes: 355 for the quasiorder lattice on four points, 877
for the partition lattice on seven, and writes the step-by-step certificates.
Those come out identical to the ones published here, byte for byte, which you
can confirm with `shasum -a 256 /tmp/czedli/*.json` against
[SHA256SUMS](SHA256SUMS).

The other two checkers read those certificates. Checker B replays them in a
different representation:

```sh
python3 -I checkers/verify_b.py /tmp/czedli
```

Checker C rebuilds the operation tables and reproduces Czédli's own published
counts — 50 four-element generating sets of `Equ(4)` and 5,305 of `Equ(5)` —
along with the sampling figures quoted in §4 of the note. Its sampler is seeded,
so it reproduces them exactly, including 976 hits in 60,000 draws. It takes about
40 seconds; the two numbers are the sample sizes.

```sh
python3 -I checkers/verify_c.py checkers 60000 100000
```

**2. The hand derivations, read out of the note itself (about 30 seconds).**

```sh
NOTE_PATH=NOTE.md python3 -I checkers/verify_displayed.py
```

This parses the 16-line and 24-line derivations out of `NOTE.md`, resolves every
back-reference, and recomputes each line. Each printed answer is compared to the
computed one exactly as printed, with no tidying up: a line with an extra
operand, a malformed arrow, a repeated point or a wrong margin label is
rejected rather than quietly repaired. Among its named checks: each printed
answer is transitive or is a partition, the line numbering has no gaps, the
starred lines give exactly the atoms of the stated cycle, and every margin label
names the atom its line computes. If any check fails it names the ones that did
and exits with a nonzero status. What it checks is
the text a reader reads, not a separate transcription — though §4 of the note
states its limits.

The companion check replays the same two derivations from a transcription
instead, and also closes each witness from scratch:

```sh
python3 -I checkers/verify_note.py
```

It closes both witnesses from scratch, replays both derivations, and exits
nonzero if any of its checks fails or its input is missing.

**3. Build the tables the C programs read (about 5 seconds).**

```sh
(cd search && python3 -I make_tables.py .)
```

**4. The controls, and the two cheap windows (about 1 second).**

```sh
(cd search && cc -O3 -o windows windows.c && ./windows control && ./windows 1 && ./windows 4)
```

The controls must print `gens4 = 1` for the note's own witness and `gens4 = 0`
for each degenerate input — without that, the zero counts below would mean
nothing. The two windows print `"generating": 0`.

**5. No three elements are ever enough (seconds for the small cases, a few
minutes for seven points).**

```sh
(cd search && cc -O3 -o three_gen three_gen.c && for n in 4 5 6 7; do ./three_gen equ${n}_tables.txt; done)
```

Each line ends `"generating": 0`. This is the assumption the Extremes Lemma of
§2.5 needs — the lemma holds it as a hypothesis, and in general it is a theorem
of Strietz's that we did not read, so at our own sizes this run is what stands
in for it. Given it, the lemma rules out two of the four windows, 1, 2, 3, 4 and
4, 5, 6, 7, without searching any candidates. It says nothing about the other
two. The 2, 3, 4, 5 window needs the exhaustive count in step 6; the 3, 4, 5, 6
window needs no argument at all, since Theorem A exhibits a witness inside it.

The matching check for quasiorders, which is the lower half of Corollary 2, takes
about 40 seconds:

```sh
python3 -I search/quo4_lower.py
```


It closes all 7,393,585 three-element subsets of the quasiorder lattice on four
points and prints `"generating": 0` with `"largest_closure": 62`.

**6. The two expensive counts (27 minutes and 4 minutes, optional).** Nothing in
Theorem A or Theorem B depends on these. The timings are what they took here, on
an Apple-silicon Mac, measured with `/usr/bin/time -p`.

```sh
(cd search && ./windows 2)
```

```sh
(cd search && cc -O3 -o count4 count4.c && ./count4)
```

The first prints `929187000` tested and `0` generating. That is the one window
the Extremes Lemma leaves open where no witness exists, so it is the one the
count settles. The second prints `1372` of `650635480`. Both outputs, with their
timings, are in `out/win2_timed.out` and `out/count4_timed.out`.

**Already run.** `out/` holds the output of each step above, so you can compare
without re-running anything — with two gaps worth naming. Step 5 is stored only
for seven points, the one case that takes real time; the smaller sizes print in
seconds. And the operation tables that step 3 builds are generated rather than
stored, so they are not in the repository.

`search/consistency.py` cross-checks the numbers printed in the note against
those output files:

```sh
python3 -I search/consistency.py
```

It reports 65 checks and exits nonzero if any fails, printing what the note says
beside what the evidence says. Each check locates its number in a named sentence
or table row, so changing a figure in one place is caught even when the same
digits occur elsewhere in the note.

## Machine-checked in Lean

Both generating results are proved in Lean 4 and checked by its kernel. The
files are in [lean/](lean/). They are core Lean 4 with **no external imports** —
no Mathlib, no Std, nothing but the modules in this folder importing each other —
so nothing here depends on a library you would have to pin or trust.

The two statements are:

- `quo4_generated : ∀ x, Gen meet joinQ G4 x ↔ IsQuasiorder 4 x`
- `equ7_generated : ∀ x, Gen meet joinE G7 x ↔ IsEquivalence 7 x`

In words: a relation can be built from the four generators using binary meet and
binary join exactly when it is a quasiorder on 4 points, or an equivalence on 7.
Companion theorems `quo4_closure_card` and `equ7_closure_card` give the sizes,
355 and 877.

Read those two alongside `joinQ_lub`, `joinE_lub`, `meet_quo_glb` and
`meet_equ_glb`, which is what makes them results about *the lattice* rather than
about a table-defined operation. Those four prove that the meet and join used are
the greatest lower bound and least upper bound **among all quasiorders and all
equivalences**, not merely among the elements listed in the file.

To reproduce, with Lean 4.33.1 installed:

```
cd lean && python3 -B check.py && ./replay.sh
```

The scripts look for the toolchain at `~/.elan/toolchains/leanprover--lean4---v4.33.1/bin`.
If yours is elsewhere, set `LEAN` for `check.py` and `LEANBIN` for `replay.sh`;
having `lean` on `PATH` is not enough. Both call `/usr/bin/time -l`, which is
macOS and BSD only, so on Linux you will need to replace that call.

`check.py` builds every module and prints one line confirming that the 47
theorems listed in `Axioms.lean` — the headline results, the generator facts,
the drop-one closures and the controls — use no axioms beyond the three below.
It takes about 2 minutes 40 seconds and peaks near 900 MB. `replay.sh` then runs
`leanchecker`, which re-checks every declaration from the compiled files, taking
a further 3 minutes or so. That is the same kernel a second time, not an
independent one.

**What the kernel actually recomputed**, rather than took on faith: the quasiorder
test on all 65,536 codes; every one of the 355 and 877 certificate steps, replayed
twice, once with join as the lattice least upper bound and once as a Warshall
transitive closure; and, for the 7-point case, all 5,040 label codes. Completeness
for Equ(7) is *proved* rather than searched — every equivalence is the "same label"
relation of its least-element labelling — so no enumeration of 2^49 relations was
needed.

`Controls.lean` holds 16 kernel facts in the other direction. Fourteen show a
checker returning false on input that should fail: a non-transitive relation, a
relation with bits outside the square, block lists that miss or repeat a point, a
wrong block count, the certificate replayed with only three generators, a join step
turned into a meet, an element deleted from the lattice list, and a closure with its
bottom removed. The other two show that the join is not a plain union and does agree
with the Warshall transitive closure on a worked pair. A checker that only ever says
yes proves nothing.

**What is not in Lean.** Theorems A and B are, with the lattice sizes, the
generators' own properties, the 3, 4, 5, 6 block counts (`mu_blockCounts`) and the
eight drop-one closures. Nothing else is. In particular:

- **Corollary 2** says the smallest generating sets of `Quo(4)` have exactly four
  elements, which is a statement about all 7,393,585 three-element subsets. The Lean
  proves only that the four subsets obtained by dropping one generator fail, each
  with its exact closure size. The general claim rests on Czédli's result and on the
  separate search reported in §2.5, neither of which is formalized.
- **Corollary 1, Corollary 3, the Extremes Lemma and the rank bound** are not
  formalized, nor is the §2.6 Proposition that 3, 4, 5, 6 is the only window, nor its
  counts, nor the search showing no three equivalences generate `Equ(7)`.
- **The displayed derivations**, including the 16-line one in §2.3, are not
  formalized; the Lean replays the machine certificates instead.
- **The Warshall join is checked, not characterised.** `quo4_reached_TC` and
  `equ7_reached_TC` show every lattice element is reached when join is the transitive
  closure of the union. That this join always coincides with the lattice join is not
  proved here, though `joinQ_lub` and `joinE_lub` do prove the lattice join is the
  least upper bound among all quasiorders and all equivalences.
- **The encoding.** Relations are bit masks, and the match between that encoding and
  the mathematics is part of the definitions rather than a theorem.

The 47 theorems listed in `Axioms.lean` depend only on `propext`,
`Classical.choice` and `Quot.sound`, and a review that swept every constant in these
modules, rather than trusting that list, found the same three and nothing else. There
is no `sorry`, no `native_decide` and no `ofReduceBool` anywhere.

## Who did what

AI systems did this work under my direction. Anthropic's Claude models found
both witnesses by computer search, wrote every checking program, found the two
hand derivations, and drafted the note. I have not personally verified the
mathematics. Anyone can rerun the verification with the steps above, and the
hand derivations can be checked with a pencil and no computer at all.

The mathematics these results sit inside is Czédli's. Both derivations finish by
invoking a lemma we did not prove — one Czédli calls standard, and one of Júlia
Kulin's. The counts 355 and 877 are long-published. §2.4 and §5 of the note say
exactly which rows of the general picture are ours, and which we only cite.

## Review status

Two independent AI reviews have read this work, and both confirmed the
mathematics.

The first, of [revision 043456e](https://github.com/ajghergich/math-is-hard/tree/043456e6a64170032ce5545094c9205a987ed338/results/czedli-four-generators),
reconstructed both generating sets, checked all 40 displayed steps and
reproduced the finite counts with programs of its own. The second, of
[revision c2dd9ec](https://github.com/ajghergich/math-is-hard/tree/c2dd9ec3572dcf779733cc6eb451d307244b7f8d/results/czedli-four-generators),
attacked the corrected text: it confirmed both theorems and both corollaries
again, found no mathematical error, and found eleven faults in the prose and the
scripts — among them missing credit to Czédli for a point of his own, checkers
that still accepted corrupted input, and steps that failed as printed. Every
correction from both reviews is applied here.

A third AI review read the Lean development with the note and this README withheld:
it was given five files — the definitions and the two theorem files — and asked to
say in plain English what the statements claim, without being told what they were
meant to say. It stripped the comments before reading, though the file headers it
kept do name the results. It reported no vacuity, and confirmed that the generation
relation admits only the four generators under binary meet and binary join, adding no
top, bottom or reflexivity for free. It re-implemented the definitions independently
and reproduced 355, 877 and all eight drop-one sizes. Its two findings are fixed
here: a comment claimed a greatest lower bound where only closure was proved, which is
now proved as `meet_quo_glb` and `meet_equ_glb`, and a theorem was cited under the
wrong name.

A fourth AI review then attacked this release as published. It could not break the
Lean, and confirmed the axiom claim by sweeping every constant rather than trusting
the build script. It found this section overstating what was formalized in several
places; those corrections are applied above.

So Theorems A and B are machine-checked, and the rest of the note is not. **No human
peer review has taken place.** No mathematician has read this, and no journal has
reviewed it. Corrections and earlier references are welcome.

[SHA256SUMS](SHA256SUMS) lists a checksum for every other file here.
