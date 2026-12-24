# Two questions of Gábor Czédli, answered

**AJ Ghergich** · December 24, 2026

---

## What this note reports

Take seven objects and sort them into piles. Each way of sorting them is called a
*partition*, and each pile is a *block*. There are 877 ways to do it, counting
the one big pile and the seven single objects. Mathematicians usually say
*points* rather than objects, and this note does too from §1 on.

Any two partitions can be combined in two ways.

- Their **meet** keeps two objects in the same block only when *both* partitions
  had them together.
- Their **join** puts two objects in the same block when you can walk from one to
  the other in steps, where each step moves between two objects that share a
  block in *either* partition.

For example, take `{1,3,7} | {2,6} | {4,5}` and `{1,4} | {2} | {3} | {5} | {6} | {7}`.
Their join is `{1,3,4,5,7} | {2,6}`: the second partition ties 1 to 4, which
drags in 3 and 7 from the first, and 5 along with 4. Their meet is seven single
objects, because no two objects are together in both.

Now pick a handful of partitions and keep combining them. Take the meet and the
join of any two you have, add whatever is new to your collection, and repeat
until nothing new appears. If you end up holding all 877, the partitions you
started with **generate** the lattice — the name for all 877 together with these
two ways of combining.

Gábor Czédli has spent years asking how few starting pieces are enough. Two
cases he left open in print are, as far as we can find, still open. He raised one
as an explicit question and the other as a guess; this note settles both.

1. **Seven points.** Czédli asked for four partitions that generate, whose block
   counts are four numbers in a row. He proved they exist for six points, and for
   eight or more. Seven he left open, and guessed the answer was no. It is yes.
   We give four partitions of seven objects, with 3, 4, 5 and 6 blocks, that
   generate all 877. This extends his theorem to the one size he left open.

2. **Four points.** His second question is about *quasiorders*. Draw arrows
   between four points. The drawing is a quasiorder when two things hold: every
   point has an arrow to itself, and every two-step trip has a shortcut. The
   second means that whenever arrows run from `x` to `y` and from `y` to `z`, one
   also runs straight from `x` to `z`. There are 355 such drawings on four
   points, and they combine in the same two ways: the meet of two drawings keeps
   only the arrows both have, and the join takes every arrow from either one and
   then adds shortcuts until the shortcut rule holds again. Czédli wrote that he did not know whether four of them can
   generate all 355. They can, and we give four that do. He had already proved
   that three are never enough, so the smallest number is exactly four.

Each answer is a *witness*: a specific short list, written out in full, so that
anyone can check it rather than take our word for it. Both were found by computer
search and then verified by doing exactly what the paragraphs above describe —
combining, collecting, and seeing whether everything turns up.

### Four smaller things that came out of checking them

- On seven objects there are four possible runs of four consecutive block
  counts: 1 to 4, 2 to 5, 3 to 6 and 4 to 7. We call such a run a *window* from
  here on. Only one of the four works at all, 3, 4, 5, 6. Counting two sets as
  the same when relabeling the objects turns one into the other, that window
  holds exactly fourteen witnesses, and ours is one of them (§2.6).
- Two of the three failing windows, 1 to 4 and 4 to 7, need no search over
  candidates. Each forces one of the four partitions to be an extreme — the
  single big pile, or the seven separate objects — and once there are four or
  more objects an extreme never helps. That last step does rest on a known
  theorem of Strietz's, which we did not read and instead rechecked by machine,
  so the argument is short rather than search-free. The third window, 2 to 5, is
  the one the computer had to settle outright (§2.5, §2.6).
- Czédli's proof for odd sizes climbs two points at a time, starting from a
  nine-point case whose proof fills his paper's appendix. Could our seven-point
  answer serve as a lower first rung? No. The climb needs a starting set that
  satisfies extra conditions beyond generating, and no seven-point set meets
  them while also having consecutive block counts. So the climb cannot start
  from seven, and his odd sizes still need a nine-point starting case. That says
  nothing about whether the appendix proving it could be shortened. Half of this
  is by hand and half by machine: the hand argument of §2.7 rules out block
  counts 3, 4, 5, 6, and the exhaustive count of §2.6 is what rules out
  2, 3, 4, 5 (§2.6, §2.7).
- Four quasiorders that generate all 355 are rare: 1,372 of the 650,635,480 ways
  to choose four. Counting two as the same when relabeling points or reversing
  every arrow turns one into the other, there are 42. In every one of them, no
  generator contains another (§3.2, §3.4).

Besides the computer check, each answer comes with a short proof you can follow
by hand: 16 lines for the first, 24 for the second (§2.3, §3.3). Each of those
hand proofs ends by calling on known results — *lemmas*, smaller results used as
stepping stones — that we cite rather than prove again. The first proof uses one,
which Czédli calls standard; the second uses that one and a lemma of Júlia
Kulin's. The computer checks need neither.

The framing of both questions is Czédli's, and so is almost everything these
results are built on.

*Status: both main results are checked by five programs written here. They do
different jobs and are not independent of one another; §4 says what each one
actually checks and which of them share code. Both main results are also proved in Lean 4 and
checked by its kernel, a program that verifies a proof step by step; the README section
"Machine-checked in Lean" says what that covers. §5 lists everything that is
unchecked.*

<!-- REVIEW STATUS: swap this one block when the review status changes. -->

> **Review status, as of December 24, 2026, 1:10 PM Central.** Two independent
> AI reviews have now read this work, and both confirmed the mathematics.
>
> The first, of revision `043456e`, reconstructed both generating sets, checked
> all 40 displayed steps and independently reproduced the finite counts with
> programs of its own. It confirmed both main answers and asked for corrections
> to the discussion of the four-point antichain and to the verification
> procedures.
>
> The second, of revision `c2dd9ec`, attacked the corrected text. It confirmed
> both theorems, both corollaries and the four-point antichain claim again, and
> found no mathematical error. But it found eleven faults in the surrounding
> prose and scripts: missing credit to Czédli for a point of his own, checkers
> that still accepted deliberately corrupted input, instructions that failed as
> printed, and wrong citation titles. All of them are fixed in this version.
>
> Neither review included human peer review or proof-assistant verification. No
> mathematician has read this, and no journal has reviewed it.

<!-- END REVIEW STATUS -->

---

## 1. The words we need

Fix a finite set `A`. Everything below lives on `A`.

**Partition and block.** A *partition* of `A` splits it into non-overlapping
groups that together cover `A`. Each group is a *block*. The *block count* of a
partition, written `blnum`, is how many blocks it has. A partition of seven
points into `{1,3,7}`, `{2,6}`, `{4,5}` has block count 3.

**Relations.** A *relation* on `A` is a set of ordered pairs of points. Think of
each pair `(x, y)` as an arrow from `x` to `y`. Three words describe the arrows:

- *Reflexive.* Every point has an arrow to itself.
- *Symmetric.* Whenever `x` has an arrow to `y`, `y` has one back to `x`.
- *Transitive.* Whenever `x` has an arrow to `y`, and `y` has one to `z`, then
  `x` has one straight to `z`.

**Equivalence.** An *equivalence* on `A` is a relation that is reflexive,
symmetric, and transitive. Equivalences and partitions are two views of the same
thing: two points get arrows both ways exactly when they sit in the same block.
`Equ(A)` is the set of all equivalences on `A`. We write `|A|` for the number of
points in `A`, and `Equ(7)` for the case `|A| = 7`. There are 877 of them.

**Quasiorder.** A *quasiorder* on `A` is a relation that is reflexive and
**transitive**. Symmetry is not required, and that is the whole point: a
quasiorder may have an arrow from `x` to `y` and none coming back. `Quo(A)` is
the set of all quasiorders on `A`, and `Quo(4)` is the case `|A| = 4`. There are
355 of them. Neither count is new. Table 1 on page 2 of Ahmed and Czédli's arXiv
2104.14653v1 lists `|Equ(n)|` and `|Quo(n)|` for `n` up to 7. Page 3 of that
paper says the table "has been taken from Sloane", the editor of the On-Line
Encyclopedia of Integer Sequences. It adds that these numbers were also computed
by Chajda and Czédli about twenty-five years ago.

**Order, meet, join, lattice.** Say one relation is *below* another when every
arrow of the first is also an arrow of the second. Mathematicians say such
relations are *ordered by inclusion*, because one is a subset of the other.

The **meet** of `μ` and `ν`, written `μ ∧ ν`, keeps exactly the arrows that both
of them have. It is the largest relation below both, which is what *greatest
lower bound* means.

The **join**, written `μ ∨ ν`, starts from all the arrows that either one has,
then adds shortcuts until none is missing. The rule for a shortcut: whenever
arrows run from `x` to `y` and from `y` to `z`, add the arrow from `x` to `z`.
Repeat until nothing is left to add. This is called taking the *transitive
closure*.

Why not just take the arrows of both and stop? That *union* — every arrow either
one has, and nothing more — does contain both, and it is never larger than the
join. But it often breaks the shortcut rule, and then it is not a member of the
lattice at all. So the join is the smallest *transitive* relation above both, and
that is what *least upper bound* means here.

A set carrying an order in which every two elements have both a meet and a join
is a *lattice*. `Equ(A)` and `Quo(A)` are both lattices, under these same two
recipes.

In partition language the recipes read:

- Two points share a block of `μ ∧ ν` exactly when they share a block in `μ` and
  also share one in `ν`. Each block of `μ ∧ ν` is a non-empty overlap `B ∩ C` of
  a block `B` of `μ` with a block `C` of `ν`.
- For `μ ∨ ν`, merge any two blocks that have a point in common, and keep merging
  until no two do. The worked example in the opening does exactly this.

The smallest element of either lattice is written `0_A`. It relates each point
only to itself, so as a partition it is all *singletons*, meaning blocks of one
point each. The largest is written `1_A`; it relates every point to every point,
so as a partition it is one block.

**Sublattice, atom.** A *sublattice* of `L` is a non-empty subset closed under
meet and join: combine two of its members either way and you stay inside it. An
*atom* is an element sitting directly above `0_A`, with nothing in between.

In `Equ(A)` the atoms are the partitions with exactly one two-element block and
all other blocks singletons. We write `at(x, y)` for the atom whose two-element
block is `{x, y}`. Note that the two lattices have different atoms: in `Quo(A)`
the atoms are the single arrows, since one arrow on its own is already
transitive, and `at(x, y)` — which is two arrows — is not an atom there. Where
this note calls `at(x, y)` an atom, it always means an atom of `Equ(A)`.

**Generating set, closure.** A lattice is *k-generated* when some set of at most
`k` of its elements generates it. A set `G` *generates* a lattice `L` if no
proper sublattice contains `G` — that is, no sublattice smaller than `L`
itself.
Concretely: start with `G`, repeatedly add the meet and the join of any two
elements you already have, and you must reach all of `L`. The set you end up
with, whether or not it is all of `L`, is the *closure* of `G`.

Two things are worth saying plainly, because they make our claims the strong
ones rather than the weak ones.

- We combine two elements at a time, which is what **binary** meet and join
  means. We never add a bottom or a top element by hand. Both closures reach
  their lattice's bottom and top on their own.
- Czédli usually speaks of generating a *complete* lattice, one in which
  infinitely many elements may be combined at once. For a finite lattice the two
  notions agree, and he says so. His words: "For a finite lattice, this concept
  is equivalent to the existence of an at most n-element generating set in the
  usual sense" (2302.13911v4, page 1). Both of our lattices are finite. So our
  results answer his questions as he asked them.

> **A misprint to watch for.** Page 1 of arXiv 2410.15328v1 says "Quasiorders are
> reflexive and symmetric relations." That is a slip. The correct definition,
> reflexive and transitive, is the one Czédli gives on page 1 of arXiv
> 2302.13911v4: "Reflexive and transitive relations of a set X are called
> quasiorders or (in a significant portion of the literature) preorders (of X)."
> The count settles it. Reflexive and symmetric relations on four points number
> 2⁶ = 64. Reflexive and transitive ones number 355 — the published figure, and
> the figure our checkers produce.

---

## 2. Result A: four generators of `Equ(7)` with consecutive block counts

### 2.1 The question

In plain words: take four partitions that generate, and ask that their block
counts run consecutively, like 3, 4, 5, 6. Czédli proved such a set exists when
`A` has six points, and when it has eight or more. For fewer than six points he
states, without giving a proof, that no such set exists. Seven he could not
settle, and he guessed it was impossible.

Here is how he puts it. He defines the property this way
(arXiv 2410.15328v1, page 5):

> We say that `X = {μ₁, μ₂, μ₃, μ₄}` is a four-element generating set of
> `Equ(A)` with consecutive block counts if `X` generates `Equ(A)` and
> `blnum(μ₁₊ᵢ) = blnum(μ₁) + i` for `i ∈ {1, 2, 3}`.

His theorem, on the same page, is:

> **Theorem 2.1.** If the number of elements of a finite set `A` is six or it is
> at least eight, then `Equ(A)` has a four-element generating set with
> consecutive block counts.

Seven is the gap. He addresses it a little further down the same page:

> **Remark 2.2.** We know that if `|A| < 6`, then `Equ(A)` has no four-element
> generating set with consecutive block counts; we guess the same for `|A| = 7`.

### 2.2 The answer

**Theorem A.** Let `A = {1, 2, …, 7}`. The four equivalences

| | partition | block count |
|---|---|---|
| `μ₁` | `{1,3,7} ∣ {2,6} ∣ {4,5}` | 3 |
| `μ₂` | `{1,2} ∣ {3,6} ∣ {4} ∣ {5,7}` | 4 |
| `μ₃` | `{1} ∣ {2,5} ∣ {3,4} ∣ {6} ∣ {7}` | 5 |
| `μ₄` | `{1,4} ∣ {2} ∣ {3} ∣ {5} ∣ {6} ∣ {7}` | 6 |

form a four-element generating set of `Equ(A)` with consecutive block counts.

The block counts are 3, 4, 5, 6, so the consecutive condition holds. The closure
of `{μ₁, μ₂, μ₃, μ₄}` under binary meet and join has 877 elements, which is all
of `Equ(7)`.

So the guess in Remark 2.2 is not correct for `|A| = 7`, and the conclusion of
Theorem 2.1 extends to seven points.

Czédli uses a compact notation for partitions: `eq(137;26;45)` names
`{1,3,7} ∣ {2,6} ∣ {4,5}`. In that notation the four generators are

```
μ₁ = eq(137;26;45)        μ₂ = eq(12;36;4;57)
μ₃ = eq(1;25;34;6;7)      μ₄ = eq(14;2;3;5;6;7)
```

Note that `μ₄` has six blocks on seven points, so it has exactly one
two-element block — and any such partition is an atom of `Equ(7)`. The 6-block
member of a set like this has no choice but to be an atom.

### 2.3 A derivation you can check by hand

Czédli is explicit about preferring a proof to a program. Writing about his own
verification package (2410.15328v1, page 8), he says it

> can also "prove" that `Φ` generates `Equ(A)`, but verifying the programs is
> much more difficult than verifying the proofs of Lemmas 2.5 and (the next) 2.6.

Our machine *certificate* for Theorem A — the program's full list of steps, each
naming two earlier elements and one operation — runs to 873 lines, which is no
help to a reader. The 16 lines below are.

They lean on a lemma Czédli states and uses for exactly this purpose
(2410.15328v1, page 3):

> **Lemma 1.3.** If `3 ≤ n ∈ N+ = {1, 2, 3, …}`, `A = {a₀, a₁, …, a₍ₙ₋₁₎}`, and
> `|A| = n`, then `{at(aᵢ₋₁, aᵢ) : i ∈ {1, …, n−1}} ∪ {at(a₍ₙ₋₁₎, a₀)}`
> generates `Equ(A)`.

He describes it as standard rather than new: "In some form, this easy lemma
occurs in several papers," he writes, citing two of his own among them. We take
it as given and do not reprove it.

In words: pick a *cycle* — a loop that visits every one of the `n` points once
and returns to where it started. The atoms along that cycle generate
everything. So it is enough to reach seven atoms forming one cycle.
We aim at the cycle

```
1 — 3 — 4 — 6 — 2 — 5 — 7 — 1
```

The recurring move is: **join two things to make something coarse — few, large
blocks — then cut it back down with a meet.**

Each line below is a meet (`∧`) or a join (`∨`) of two things already in hand:
one of the four generators, or the result of an earlier line, which we write as
that line's number in brackets. So `(1) ∧ μ₂` means "the result of line 1, met
with `μ₂`". The seven lines that produce a cycle atom are marked **★**.

**Step 1 — join `μ₁` with `μ₄`, then cut it twice.**

```
 1.  eq(13457;26)       = μ₁ ∨ μ₄
 2.  eq(1;2;3;4;57;6)   = (1) ∧ μ₂            ★  at(5,7)
 3.  eq(1;2;34;5;6;7)   = (1) ∧ μ₃            ★  at(3,4)
```

The first two lines done slowly, as a model for the rest. `μ₄` holds only 1 and
4 together. In `μ₁`, point 1 sits in the block `{1,3,7}` and point 4 sits in
`{4,5}`, so joining glues those two blocks into `{1,3,4,5,7}` and leaves `{2,6}`
alone — that is line 1. For line 2, compare line 1 with `μ₂ = eq(12;36;4;57)`.
The pairs `μ₂` keeps together are 1 with 2, 3 with 6, and 5 with 7; of these
only 5 and 7 are also together in line 1. So the meet keeps just that one pair,
which is the atom `at(5,7)`.

**Step 2 — join `μ₂` with `μ₃`, and work down to two more atoms.**

```
 4.  eq(1257;346)       = μ₂ ∨ μ₃
 5.  eq(17;2;3;4;5;6)   = (4) ∧ μ₁            ★  at(1,7)
 6.  eq(1257;36;4)      = (5) ∨ μ₂
 7.  eq(1;25;3;4;6;7)   = (6) ∧ μ₃            ★  at(2,5)
```

**Step 3 — join `μ₃` with `μ₄` for one more.**

```
 8.  eq(134;25;6;7)     = μ₃ ∨ μ₄
 9.  eq(13;2;4;5;6;7)   = (8) ∧ μ₁            ★  at(1,3)
```

**Step 4 — build one large element and cut two atoms out of it.**

```
10.  eq(137;2456)       = (7) ∨ μ₁
11.  eq(12;346;57)      = (3) ∨ μ₂
12.  eq(1;2;3;46;5;7)   = (10) ∧ (11)         ★  at(4,6)
13.  eq(124;36;57)      = μ₂ ∨ μ₄
14.  eq(1;24;3;5;6;7)   = (10) ∧ (13)            at(2,4)
```

**Step 5 — the last atom.**

```
15.  eq(1;246;3;5;7)    = (12) ∨ (14)
16.  eq(1;26;3;4;5;7)   = (15) ∧ μ₁           ★  at(2,6)
```

The seven starred lines give `at(1,3)`, `at(3,4)`, `at(4,6)`, `at(2,6)`,
`at(2,5)`, `at(5,7)`, `at(1,7)`. Those are exactly the edges of the cycle
`1 — 3 — 4 — 6 — 2 — 5 — 7 — 1`. By Lemma 1.3 they generate `Equ(A)`, so
`{μ₁, μ₂, μ₃, μ₄}` does too. ∎ (That mark means the proof is finished.)

Six of the seven cycle atoms are cut out by meeting a coarse element with one of
the four generators — lines 2, 3, 5, 7, 9 and 16. The exception is `at(4,6)` on
line 12, which is the meet of two coarse elements, `(10) ∧ (11)`. Line 14 is a
helper atom that is not on the cycle; it exists only to feed line 15, and it too
is a meet of two coarse elements.

For comparison, Czédli's own hand proof of the six-point case (his Lemma 2.5)
runs to 19 displayed lines, so seven points costs no more than six did.

### 2.4 Where this leaves the general picture

| size of `A` | does such a set exist? | whose result |
|---|---|---|
| 3 points or fewer | no — impossible, see below | elementary |
| 4 or 5 points | no | stated by Czédli, Remark 2.2, without proof; proved below |
| 6 points | yes | Czédli, Theorem 2.1 and Lemma 2.5 (we re-checked his witness) |
| 7 points | yes | **this note, Theorem A** |
| 8 points or more | yes | Czédli, Theorem 2.1 |

On three points or fewer, block counts run only from 1 up to the size of `A`.
There is no room for four consecutive values at all, so the property fails for
want of candidates.

For four and five points we first checked every candidate. Here a *window* means
four consecutive block counts, and a *candidate* is a choice of one partition for
each count in the window. On four points the only possible window is 1, 2, 3, 4,
giving 42 candidates; none generates. On five points the windows are 1, 2, 3, 4
and 2, 3, 4, 5, giving 3,750 candidates each; none generates. The negative
conclusion for four and five points is Czédli's: he asserts it in the first half
of Remark 2.2 without giving a proof. The candidate counts 42 and 3,750 are
ours. He does not give them there.

Then we found the reason, which needs no search and settles two of the four
windows on seven points as well.

### 2.5 Why the top and the bottom cannot help

Two partitions sit at the extremes: `1_A`, the single big block, and `0_A`, the
one with every point on its own. Once `A` has four or more points, neither can be
one of four generators. (On three points both can: `Equ(3)` has exactly two
four-element generating sets, and each contains an extreme. The Lemma below
excludes that case through its assumption, since `Equ(3)` *is* three-generated.)

**Extremes Lemma.** Suppose `Equ(A)` has no three-element generating set. Then no
four-element subset of `Equ(A)` containing `0_A` or `1_A` generates `Equ(A)`.

*Proof.* Take a four-element set `G` one of whose members is `1_A`, and let `H`
be the other three. Combining `1_A` with any element `x` gives nothing new: the
meet `1_A ∧ x` is `x` itself, and the join `1_A ∨ x` is `1_A`. So everything `G`
builds is either `1_A` or something `H` builds on its own.

Now suppose `G` generates `Equ(A)`. Then `H` builds every partition except
possibly `1_A`. But when `A` has three or more points, the two partitions
`{1,…,n−1}|{n}` and `{1}|{2,…,n}` are both different from `1_A`, so `H` builds
them — and their join is `1_A`. So `H` builds everything, which makes it a
three-element generating set, and we assumed there is none. The argument for
`0_A` is the same with meets in place of joins, using two atoms whose meet is
`0_A`. ∎

The Extremes Lemma's assumption — that no three elements generate — holds
everywhere we need it. For our own sizes we checked every case directly: no
three elements generate `Equ(n)` for `n = 4, 5, 6` or `7`, the largest closures
being 8, 12, 16 and 27 out of 15, 52, 203 and 877. For `n = 7` that is all
112,036,750 ways to pick three.

In general the result is Strietz's, from his 1975 and 1977 papers, which we did
not read. Czédli states it with the correct range — four points and up — on
pages 1 to 2 of *Atoms* (arXiv:2410.19650). Kulin's thesis reports it in §3.2.1
(printed page 33, PDF page 34) as "for `3 ≤ |A| ∈ N`, `Equ(A)` is not
three-generated", and as printed that range starts one too low: `Equ(3)` has
five elements and its three atoms generate all of them, so three elements *do*
suffice on three points. Four points and up is every size this note uses.

Half of the Extremes Lemma is not new either. On those same two pages of *Atoms*,
just before his Theorem 2.1, Czédli already notes that `0_A` cannot sit in a
small generating set. What we add here is the matching argument for `1_A` and the
consequence for windows below.

The consequences read off directly. A window containing block count 1 contains `1_A`;
one containing block count `|A|` contains `0_A`. On four points the only window,
1, 2, 3, 4, contains both. On five points the two windows are 1, 2, 3, 4 and
2, 3, 4, 5, and they contain `1_A` and `0_A` respectively. On seven points the
same applies to 1, 2, 3, 4 and 4, 5, 6, 7. The Extremes Lemma excludes every one
of them, with no search.

That settles the four- and five-point row of the table: on those sizes every
window is excluded, so no such generating set exists. Our exhaustive checks of
the 42 and 3,750 candidates now serve as a *control* — a test whose right answer
is known in advance — on the Extremes Lemma, rather than as the reason to
believe the row.

### 2.6 Seven points: only 3, 4, 5, 6 works

That leaves one window unaccounted for on seven points, 2, 3, 4, 5, and it is
the only one where an exhaustive count earns its keep. We ran all four anyway:

| Window | Candidates | Generating |
| --- | ---: | ---: |
| 1, 2, 3, 4 | 6,637,050 | 0 |
| 2, 3, 4, 5 | 929,187,000 | 0 |
| 3, 4, 5, 6 | 309,729,000 | 70,560 |
| 4, 5, 6, 7 | 1,029,000 | 0 |

**Proposition.** On a seven-element set, 3, 4, 5, 6 is the only window of four
consecutive block counts that contains a four-element generating set of the
partition lattice.

Every row is an exhaustive count, not a sample: 1,246,582,050 candidates tested
in all. The first and last rows only confirm what the Extremes Lemma already gives; the
2, 3, 4, 5 row is the one that needed the machine.

The 70,560 are fewer than they look. Relabeling the seven points sends one
generating set to another, and under that action the 70,560 fall into exactly 14
classes, each of the full size 5040. So up to relabeling points there are only
fourteen witnesses for Theorem A, and ours is one of them.

Even in the one window that works, the generating sets are scarce: one candidate
in 4,390. Our witness is therefore not a lone accident, but it is not easy to
stumble on either. Drawing 100,000 candidates at random from that window had
earlier turned up 26 of them, consistent with the exact rate, which predicts
about 23; three are recorded in the evidence files.

**What we are not claiming.** Lining up the rows of the size table in §2.4 would
give a clean statement:
such a set exists exactly when `A` has at least six points. We are not asserting
that as a result of ours. The last row is Czédli's Theorem 2.1, and we have not
reproduced his induction; we checked only his six-point base case. What this note
establishes on its own is the seven-point row. It also supplies a proof of the
four- and five-point row, which Czédli stated without one.

### 2.7 Why our witness does not shorten Czédli's proof

There is a natural hope here. Feed our seven-point witness into Czédli's own
induction and save him some work.

The induction — a step-up argument, proving each size from a smaller one — is
his Lemma 2.4. It takes an *eligible system* on `A` to one on a set with two more
elements, and it carries the property we care about up with it. His words, same
lemma: "Furthermore, if `Φ := {α, β, γ, δ}` is of consecutive block counts, then
so is `Φ′ := {α′, β′, γ′, δ′}`." So one eligible system with consecutive block
counts on seven points would deliver one on every odd size from 9 up. His Lemma
2.6 is a nine-point starting case whose proof fills the paper's appendix, and it
would no longer be needed.

That is why the question below is about eligible systems rather than about
generating sets in general: the step-up needs its input to be one.

The hope fails, for a reason that rules out more than just our witness.

An eligible system (his Definition 2.3) is a package `(A; α, β, γ, δ; u, v)`
made of the set `A`, four partitions of it, and two *distinct* points `u` and
`v` of it. They have to be distinct, or `at(u,v)` would not be an atom.
The four partitions must generate `Equ(A)`, and these three pairs must be
*complementary*:

```
(α, δ)        (β, γ ∨ at(u,v))        (β ∨ at(u,v), γ)
```

That is, each pair must have join `1_A` and meet `0_A` — as far apart as the
lattice allows. Giving the four partitions the names `α`, `β`, `γ`, `δ` is what
we mean below by assigning *roles*: the conditions are not symmetric, so which
partition plays which part matters. The rank argument below uses only the first
two pairs; the last remark of this section uses the third.

Set `rank(μ) = |A| − blnum(μ)`. This counts the merges needed to build `μ`
starting from single points: each merge drops the block count by one.

**Observation** (Grätzer, *Finite Partition Lattices. II*, Lemma 2.2). For
partitions `θ₁, …, θᵣ` of a set, `rank(θ₁ ∨ ⋯ ∨ θᵣ) ≤ rank(θ₁) + ⋯ + rank(θᵣ)`.
We need only the case of two, `rank(μ ∨ ν) ≤ rank(μ) + rank(ν)`. He calls `rank`
the *height*, and defines it the same way. The proof below is his argument — pick
a spanning tree inside each block and count edges — written in terms of atoms.

*Proof.* A partition with `b` blocks is the join of `|A| − b` atoms. To see
this, link up the points inside each block in a chain: a block of `s` points
needs `s − 1` links, and the links across all blocks number `|A| − b`. Each link
is an atom, and joining them rebuilds the partition. So `μ` is a join of
`rank(μ)` atoms, `ν` is a join of `rank(ν)` atoms, and `μ ∨ ν` is a join of
`rank(μ) + rank(ν)` atoms. A join of `k` atoms has at least `|A| − k` blocks,
because each atom lowers the block count by at most one. ∎

We call the consequence drawn below the **rank bound**. Grätzer uses the same
lemma the same way in Proposition 11.1 of that paper, to bound eligible
quadruples whose four partitions share one block count. The question here is the
other one — four *consecutive* block counts — so the result below is not his, but
the method of getting it is.

Now take `|A| = 7`. Then `1_A` has rank 6, and `at(u,v)` has rank 1.

- The first pair gives `α ∨ δ = 1_A`. By the observation,
  `rank(α) + rank(δ) ≥ 6`, which is `blnum(α) + blnum(δ) ≤ 8`.
- The second pair gives `β ∨ γ ∨ at(u,v) = 1_A`. By the observation twice,
  `rank(β) + rank(γ) + 1 ≥ 6`, which is `blnum(β) + blnum(γ) ≤ 9`.

Add the two: the four block counts sum to at most 17. But 3 + 4 + 5 + 6 = 18. So
**no** four-element generating set of `Equ(7)` with block counts 3, 4, 5, 6 is an
eligible system, whatever roles its members are given.

A direct search agrees: over all 24 ways of assigning the roles and all 21
choices of `{u, v}`, none works. Applying the same conditions to Czédli's
six-point system of Lemma 2.5 gives 44 role-and-pair combinations that do work,
his own among them.

Be careful how much that control is worth. `eligible.py` contains two separate
implementations of the conditions, one applied to our witness and one to his
six-point system. So the control exercises the second encoding and leaves the
first untested. And a control that comes out right on one input shows only that
the program handles that input; it does not establish that the program is
correct on every input. The argument above, not the search, is what settles the
matter; the search is corroboration.

That disposes of our own witness. But the hope was that *some* seven-point
witness would do the job, and the rank bound alone does not rule that out: block
counts 2, 3, 4, 5 sum to 14, comfortably under 17. It takes the bound together
with the Proposition of §2.6 to settle it.

An eligible system is in particular a generating set. By the Proposition, the
only window on seven points containing a generating set at all is 3, 4, 5, 6.
And 3 + 4 + 5 + 6 = 18 exceeds 17, so the rank bound excludes that window. The
two statements leave nothing:

**Corollary 1.** On a seven-element set there is no eligible system whose four
partitions have four consecutive block counts.

So no seven-point witness of this shape can shorten Czédli's proof, ours
included. The climb goes up in steps of two and preserves consecutive block
counts, so an odd chain reaching every size from 9 up must start at 7 or at 9.
Corollary 1 rules out 7. Put plainly: his Lemma 2.4 cannot start from a
seven-point eligible system with consecutive block counts, so his odd sizes still
need a nine-point starting case. Nothing here says that the appendix supplying
that case is itself necessary, or that no shorter proof of it exists.

Note which half of Corollary 1 is which. The rank bound settles the 3, 4, 5, 6
window by hand, and the role argument and the Extremes Lemma settle 1, 2, 3, 4
and 4, 5, 6, 7. The 2, 3, 4, 5 window is ruled out by the exhaustive count of
§2.6 and by nothing else here, so Corollary 1 as stated depends on that
computation.

Two of the windows can be dealt with more cheaply still, which is worth
recording because it makes the argument less dependent on the big count. The
rank bound alone is enough for the 4, 5, 6, 7 window, which sums to 22. And the
1, 2, 3, 4 window can be excluded in two independent ways: by the Extremes
Lemma, and directly, because `1_A` cannot take any of the four roles.

- If `α = 1_A`, the first pair gives `α ∧ δ = δ`, so `δ = 0_A`. Its block count
  is 7, outside the window. The same argument rules out `δ = 1_A`.
- If `β = 1_A`, the second pair gives `β ∧ (γ ∨ at(u,v)) = γ ∨ at(u,v)`, which
  must then be `0_A`. But it contains `at(u,v)`, so it is not.
- If `γ = 1_A`, the third pair gives `γ ∧ (β ∨ at(u,v)) = β ∨ at(u,v)`, and the
  same contradiction follows.

---

## 3. Result B: `Quo(4)` is four-generated, and four is best possible

### 3.1 The question

In plain words, this was the state of knowledge. For a finite set of two or more
points, other than a set of exactly four, four quasiorders are enough to generate
all of them. Three are never enough once there are three or more points. For four
points, five were known to be enough, and whether four would do was open.

Czédli states this as Lemma 1.1 of arXiv 2302.13911v4, page 2. His other paper
has a Lemma 1.1 too, the one quoted in §3.3, so we call this one the **survey
lemma** throughout. In it `X` is the set the quasiorders live on, not a
generating set. "Accessible" is a restriction from set theory defined on page 1
of that paper; every finite set satisfies it, which is all this note needs.

> **Lemma 1.1** [the survey lemma] (Czédli [6], Czédli and Kulin [10]). If `X` is an at least
> two-element set of an accessible cardinality and this cardinality is different
> from 4, then the complete lattice `Quo(X)` is 4-generated as a complete
> lattice. For `|X| ≥ 3`, `Quo(X)`, as a complete lattice, is not 3-generated.
> For `|X| = 4`, `Quo(X)` is 5-generated.

The sentence immediately after that lemma, on the same page, is the question:

> For `|X| = 4`, we do not know whether `Quo(X)` is 4-generated or not.

The question is not new. Ahmed and Czédli put it plainly in 2021
(arXiv:2104.14653v1, page 3):

> We do not know whether `Quo(A)` has a four-element generating set if
> `|A| = 4`. (Based on our experience with computer programs for equivalence
> lattices, see Czédli and Oluoch [9], we guess that this question could be
> solved by a computer program that would require days of computer time if the
> same personal computer was used as in case of [9]. Developing such a computer
> program was not pursued at the time of writing.)

Kulin's 2024 PhD thesis leaves the case out in the same way. The first item of
her Theorem 3.4.9 (printed page 53, PDF page 54) reads "If `|A| ≠ 4` and `|A|`
is an accessible cardinal, then the complete lattice `Quo(A)` is
four-generated." Four points is the one size excluded.

### 3.2 The answer

**Theorem B.** Let `A = {1, 2, 3, 4}`. Define four quasiorders by listing their
arrows between *different* points — their off-diagonal pairs. Each one also
contains the arrow from every point to itself, which we do not list.

| | off-diagonal pairs | symmetric? |
|---|---|---|
| `R₁` | `(2,1) (2,4) (3,1) (4,1) (4,2)` | no |
| `R₂` | `(1,2) (2,1) (3,4) (4,3)` | yes |
| `R₃` | `(1,3) (1,4) (2,3) (4,1) (4,3)` | no |
| `R₄` | `(1,2) (1,3) (1,4) (3,2) (3,4)` | no |

Then `{R₁, R₂, R₃, R₄}` generates `Quo(A)`.

Each `Rᵢ` really is a quasiorder, and a reader can confirm it in a few seconds.
Reflexivity is given. For transitivity, take `R₁`: the only pairs of
*off-diagonal* arrows that chain end to start
are `(2,4)(4,1) → (2,1)` ✓, `(4,2)(2,1) → (4,1)` ✓, `(2,4)(4,2) → (2,2)` ✓ and
`(4,2)(2,4) → (4,4)` ✓, and all four results are present. A pair that uses a
self-arrow chains to an arrow already in the list, so those need no checking.
The other three generators go the same way.

The closure of `{R₁, R₂, R₃, R₄}` under binary meet and join has 355 elements,
which is all of `Quo(4)`. It contains the bottom `0_A` (only the self-arrows) and
the top `1_A` (every arrow) without either being added by hand. §3.3 derives the result instead
of asserting it, in 24 lines.

The survey lemma also says that `Quo(X)` is not 3-generated for `|X| ≥ 3`. Put
the two together and the answer is pinned down:

**Corollary 2.** The smallest generating sets of `Quo(4)` have exactly four
elements.

Four are enough by Theorem B. That three are not is Czédli's result, stated in
the survey lemma for complete generation — which, as §1 explains, is the same
thing here because `Quo(4)` is finite. It is small enough to re-run, so we did:
we closed all 7,393,585 three-element subsets of `Quo(4)`. None generates, and
the largest closure any of them reaches has 62 elements.

While we were counting, we counted the four-element ones too.

**Census.** Of the 650,635,480 four-element subsets of `Quo(4)`, exactly 1,372
generate it — about one in 474,000. Relabeling the four points and reversing
every arrow both send generating sets to generating sets, and under those
operations the 1,372 fall into 42 classes. In every one of the 1,372, no
generator contains another; that is, all of them are antichains.

The last clause is what §3.4 uses, and it is the part of the census that bears on
the published papers rather than merely describing our own search. It also
settles a case the literature lists as open. Ahmed and Czédli close their
(1+1+2) paper with Remark 3.4, which at (3.21) lists the sizes
`n ∈ {4, 5, 7, 8, 9, 10, 12}` and says "we do not know whether `Quo(n)` is
(1 + 1 + 2)-generated". Being (1+1+2)-generated means having a four-element
generating set in which exactly two of the four are comparable. Every one of our
1,372 is an antichain, so the answer at `n = 4` is no, and four can be struck
from that list.

Theorem B also removes the exception from the first sentence of the survey
lemma:

**Corollary 3.** If `X` is a set of at least two elements whose cardinality is
accessible, then `Quo(X)` is 4-generated as a complete lattice — with no
exception for `|X| = 4`.

Corollary 3 is the survey lemma with our one case added to it. Everything in it
except the four-point case is due to Czédli and to Czédli and Kulin, whom that
lemma credits.

### 3.3 A derivation you can check by hand

The machine certificate here runs to 351 lines. A shorter route exists if we
lean on two results Czédli already uses: Kulin's Lemma, quoted next, and Lemma
1.3 from §2.3.

> **Kulin's Lemma** (quoted as Lemma 1.1 in Czédli 2410.15328v1, page 2).
> If `A` is an arbitrary set with at least three elements and `S` is a complete
> sublattice of `Quo(A)` such that `Equ(A)` is a proper subset of `S`, then
> `S = Quo(A)`.

In words, for a set of three or more points: take any family of quasiorders that
is closed under meet and join. If it holds every equivalence, and holds at least
one quasiorder that is *not* an equivalence, then it holds every quasiorder
there is. One extra non-symmetric member is enough to force the whole lattice.

Let `S` be the sublattice of `Quo(4)` generated by `{R₁, R₂, R₃, R₄}`. It is
enough to show two things:

(a) `S` contains every one of the 15 equivalences on four points.

(b) `S` contains something that is not an equivalence, so `S` is strictly bigger
    than `Equ(4)`.

Claim (a) follows from Lemma 1.3 again, this time on four points: it is enough to
reach four of the six atoms of `Equ(4)` — `at(1,2)`, `at(2,3)`, `at(3,4)` and
`at(1,4)`, the ones along the cycle. Their closure
inside `Quo(4)` is exactly `Equ(4)`, because `Equ(A)` is itself a sublattice of
`Quo(A)` and the two lattices' meets and joins agree on equivalences.

Claim (b) is free: `R₁` contains the arrow from 2 to 1 but not the one from 1 to
2, so `R₁` is not symmetric, and it is a member of `S` that is not an
equivalence.

Those two claims are also what let the lemma apply. Because `Quo(4)` is finite,
closing under the two binary operations already closes `S` under meets and joins
of any number of elements at once, so long as the collection is not empty. The
empty meet and join are the top and the bottom, and some authors require a
complete sublattice to contain them. Once (a) holds, `S` does, because `0_A` and
`1_A` are themselves equivalences — no computer output is needed for that step.
So `S` is a complete sublattice on either convention, and by (b) it contains
`Equ(4)` and more, which is what Kulin's Lemma asks for.

In this section we write a quasiorder by listing its arrows, and we write `xy`
for the arrow from `x` to `y`. Every quasiorder also contains the four loops
`11`, `22`, `33`, `44`, which we never write. So `{21,24,31}` is the quasiorder
whose arrows are `2 → 1`, `2 → 4`, `3 → 1`, plus the loops. An equivalence shows
up as a set of arrows closed under reversal: `{12,21}` is the equivalence
`at(1,2)`.

In this notation the four generators of Theorem B read:

```
R₁ = {21,24,31,41,42}        R₃ = {13,14,23,41,43}
R₂ = {12,21,34,43}           R₄ = {12,13,14,32,34}
```

Each line below is a meet (`∧`) or a join (`∨`) of two things already in hand:
a generator, or an earlier line, named by its number. The four lines marked **★**
produce the four atoms of `Equ(4)` that lie along the cycle `1 — 2 — 3 — 4 — 1`.
(`Equ(4)` has six atoms in all; these are the four on the cycle.)

Line 1 slowly: the only arrows `R₂` and `R₄` both have are 1 to 2 and 3 to 4, so
their meet is `{12,34}`. Line 2 joins that with `R₁`. Together they have seven arrows: 12, 21, 24, 31,
34, 41 and 42. Adding shortcuts brings in two more, 14 from 12 and 24, and 32
from 31 and 12 — the nine arrows shown.

```
 1.  {12,34}                      = R₂   ∧ R₄
 2.  {12,14,21,24,31,32,34,41,42} = (1)  ∨ R₁
 3.  {14,41}                      = (2)  ∧ R₃     ★ at(1,4)
 4.  {21}                         = R₂   ∧ R₁
 5.  {12,13,14,21,23,24,31,32,34} = (4)  ∨ R₄
 6.  {21,24,31}                   = (5)  ∧ R₁
 7.  {13,14,21,23,24,31,34,41,43} = (6)  ∨ R₃
 8.  {43}                         = R₃   ∧ R₂
 9.  {12,34,43}                   = (8)  ∨ (1)
10.  {34,43}                      = (7)  ∧ (9)    ★ at(3,4)
11.  {12,13,14,32,34,42,43}       = (8)  ∨ R₄
12.  {42}                         = (11) ∧ R₁
13.  {14,21,24,41}                = (3)  ∨ (4)
14.  {12,14,21,24,41,42}          = (12) ∨ (13)
15.  {12,21}                      = (14) ∧ R₂     ★ at(1,2)
16.  {32,34,42,43}                = (10) ∨ (12)
17.  {12,14,31,32,34,41,42}       = (3)  ∨ (1)
18.  {31}                         = (17) ∧ (6)
19.  {12,21,31,32}                = (15) ∨ (18)
20.  {32}                         = (16) ∧ (19)
21.  {13,14,23}                   = (5)  ∧ R₃
22.  {21,23,24,31,41,42,43}       = (8)  ∨ R₁
23.  {23}                         = (21) ∧ (22)
24.  {23,32}                      = (20) ∨ (23)   ★ at(2,3)
```

Lines 3, 10, 15 and 24 give the four atoms of `Equ(4)` along the cycle
`1 — 2 — 3 — 4 — 1`. By
Lemma 1.3 they generate `Equ(4)`, so every equivalence is in `S`, which is claim
(a). With claim (b), `S` is strictly bigger than `Equ(4)`, and Kulin's Lemma
gives `S = Quo(4)`. ∎

Notice how the one-arrow quasiorders do the work. Lines 4, 8, 12, 18, 20 and 23
produce `{21}`, `{43}`, `{42}`, `{31}`, `{32}` and `{23}` — single arrows with
nothing else attached. These have no counterpart in `Equ(4)`, where every arrow
comes with its reverse. These single arrows are the atoms of `Quo(4)` itself,
which is why they are available here and not in `Equ(4)`. Only one of the four
`Equ(4)` atoms, `at(2,3)` on line 24, is
built the obvious way, by joining two opposite single arrows. The other three
come out as meets, on lines 3, 10 and 15.

These 24 lines should not be read as a saving over the 351-line machine
certificate. That certificate names every element of `Quo(4)` and leans on no
lemma. These 24
lines stop at the four `Equ(4)` atoms and then call on two lemmas we did not
prove. What they
buy is that each line can be checked by intersecting or closing two small sets
of arrows.

### 3.4 What this changes in Czédli's survey paper

This subsection is for readers of arXiv 2302.13911v4. The first point is one
Czédli had already made himself, and Theorem B supplies the number he was
missing. We settle the second. The third is a wording slip in that version,
which his own later version has already dropped.

Some terms first. Two elements of an ordered set are *comparable* when one is
contained in the other. A *poset* is a set with an order on it, in which some
pairs are comparable and others need not be. A *chain* is a poset where every
two elements are comparable, and an *antichain* one where no two are. A
*component* of a poset is one of the separate pieces it falls into, where two
points are in the same piece when a path of comparabilities joins them. A bound
is *sharp* when some case actually attains it, so it cannot be lowered.

That paper attaches two numbers to a poset `P`, and they are easy to mix up.
`cmp(P)` is the *number* of components. `csize(P)` is the *size of the largest*
component — Definition 2.3(A) on page 4 calls it the component size. For an
antichain every point is a component of its own, so `cmp(P)` is the number of
points and `csize(P)` is 1.

Definition 2.2 of that paper (page 3) sets `f₄(4) := 5`. Here `f₄(k)` is the
number of generators the paper assumes it needs for the quasiorder lattice on
`k` points, and `:=` means the value is being defined rather than derived. The
only reason for the value 5 is that the survey lemma gave no better.

Czédli says himself that the definition can be loosened. His later version of
this paper, *Generating some large filters of quasiorder lattices*, carries a
footnote to that very definition (page 5, footnote 3):

> The results of the paper would remain true if `f4(4)` was defined as the
> minimal number of generators of `Quo(4)`. All we know at present is that this
> minimal number is 4 or 5.

So the substitution is his, not ours. He had already checked that his results
survive it, and the one thing he was missing was the number. Theorem B supplies
it: the minimum is 4, not 5. The paragraphs that follow only work out how much
the bound improves once that number is in hand.

Theorem 2.4 of that paper gives an upper bound on how many elements are needed
to generate `Quoe(P)` — not every quasiorder on the points of `P`, but every
quasiorder that *extends the order of* `P`. The theorem does not apply to all
posets. It assumes `P` is of *finite component size*: there must be one number
`k` that bounds the size of every component at once, not merely each component
being finite on its own. It also assumes `|P|` is an accessible cardinal. With
four components both assumptions are automatic as long as the components are
finite.

The bound is built from the quantity `cp(P)` at (2.6) on page 5:

```
cp(P) := min { f₄(cmp(P)) · thn(P, M₁, M₂) + spp(M₁) + spp(M₂) }
```

the minimum being over all choices of two different components `M₁` and `M₂`.
We need only two facts about the other quantities. The first is that
`thn(P, M₁, M₂)` — the *thread number* — is always a positive whole number. The
second is that it equals 1 when `P` is an antichain, by (2.3). So replacing
`f₄(4)` by a smaller value lowers every term in the minimum, each by at least its
own thread number. That lowers the minimum itself.

The bound itself is `cp(P) + ce(P)` at (2.7), where `ce(P)` is the largest
number of covering edges in any one component. Only `cp(P)` involves `f₄`, so
only that part moves.

Inside the proof, `f₄` is used once, at (3.22) on page 11: "Lemma 1.1 and
Definition 2.2 allow us to pick an `f4(cmp(P))`-element generating set `H^(0)_D`
of `Quo(D)`", where `|D| = cmp(P)`. Here `D` is a *thread* — a set with one point
in each component. All that step needs is that a generating set of that size
exists, so when `cmp(P) = 4`, Theorem B supplies a four-element one and the step
goes through with 4 in place of 5. When `P` is an antichain the theorem instead
appeals to the survey lemma directly, and there too 4 replaces 5.

So for posets in the scope of Theorem 2.4 with four components, the *stated upper
bound* improves. It does not follow that 4 is the true minimum for such posets in
general; the theorem gives an upper bound, not a minimum. We read the relevant
passages and checked every one of the eleven places `f₄` appears in the paper.
We did not reprove Theorem 2.4 or audit its proof, so we report this rather than
claim it.

The second point follows from the count. Page 2 of the same paper carries a
result of Czédli and Kulin and of Ahmed and Czédli. It says that when `|X|` is
accessible and **not** in `{0, 1, 2, 4, 5, 7, 8, 9, 10, 12}`, then `Quo(X)` "has
a 4-element generating set that is not an antichain" — one in which two of the
four generators are comparable. Size 4 is on the excluded list.

It has to be. By the Census of §3.2, all 1,372 four-element generating sets of
`Quo(4)` are antichains. So `Quo(4)`
has no four-element generating set that is not an antichain, and 4 can never be
removed from that list. It also means `Quo(4)` is not (1+1+2)-generated in the
sense of Ahmed and Czédli's title, since that asks for exactly two of the four
generators to be comparable. So the answer at four points is no. That is the case
they list as unknown at (3.21) of their Remark 3.4.

The third point is about sharpness. Remark 4.4 of the same paper (page 16) says
the theorem "is sharp for every antichain of size csize(P) ≠ 4, see Lemma 1.1,
and for every finite chain". Taken at face value that exception never bites: as
noted above, an antichain has `csize(P) = 1` whatever its size, so `csize(P) ≠ 4`
holds for every antichain there is. The number meant is almost certainly the
number of points, which for an antichain is `cmp(P)`. We read this as a slip in
the wording rather than a mathematical error. His Definition 2.3 defines `csize`
correctly; the slip is only in the remark that uses it. And the sentence is no
longer his current text: the later version carries no sharpness claim at all,
and its Remark 4.4 is about accessibility instead. So this point is about
arXiv v4 alone.

Read as intended, the exception at four was there because the four-point case
was open, and Corollary 2 closes it. Take `P` to be the four-point antichain.
Its order is just equality, so extending it is no restriction and `Quoe(P)` is
exactly `Quo(4)`. There are no covering edges, so `ce(P) = 0`; both `spp` terms
are 0 because every component is a single point; and the thread number is 1 by
(2.3). The bound `cp(P) + ce(P)` therefore comes to `f₄(4)` exactly: 5 as v4
stands, and 4 under Czédli's own footnote once Theorem B supplies the number. By
Corollary 2 the true minimum really is 4, so at four points the bound is
attained.


---

## 4. How the witnesses were found and how they were checked

**Found.** Both came out of random search over small subsets, not out of theory.
For `Equ(7)` the search drew four-element sets with block counts 3, 4, 5, 6 and
tested each for generation. For `Quo(4)` it drew four-element subsets of the 355
quasiorders. The programs that did this are listed in §6; they are not the same
programs as the checkers.

**Checked.** Five programs check this work, and they do different jobs. Three of
them close the four generators from scratch and count what they reach: checkers
A and C, and the note checker. One, checker B, replays A's certificate instead
of closing anything. The last one only recomputes the two hand derivations. They
are not all independent of one another, so here is exactly what each does and
what it shares.

- *Checker A* stores a relation as a string of bits, one per ordered pair. It
  closes the four generators under binary meet and join, and writes out a
  step-by-step certificate.
- *Checker B* replays that certificate in a completely different
  representation. A partition is a set of blocks, and a join is taken by merging
  the blocks that share a point. A quasiorder is a set of arrows, and a join is
  taken by composing the relation with itself until it stops growing. Neither
  route closes bits the way A does, and B also builds the list of all 877
  partitions by a different method. Its code shares nothing with A's. But it
  checks A's certificate rather than redoing A's closure, so it confirms that
  A's steps are right, not that A found all of them.
- *Checker C* precomputes the full meet and join tables for the lattice and
  closes over table positions. It closes both witnesses from scratch this way,
  reaching 355 and 877, and it is what reproduces Czédli's counts below. But it
  imports Checker A and calls A's transitive-closure routine, so it does **not**
  give an independent check of the join operation.
- *The note checker* does two things. It closes both witnesses from scratch in
  a representation of its own, using nothing but the Python standard library,
  and reaches 355 and 877 — this is the one full closure that borrows no code
  from any of the three above. It then replays the two hand derivations of §2.3
  and §3.3 from a transcription of them.
- *The display checker* reads the derivation lines out of this note's own text
  rather than a transcription, resolves each `(n)` back to the line it names, and
  recomputes every meet and join. It takes each printed answer exactly as
  printed, with no tidying up, and demands that it equal what the operation
  actually yields; it also checks separately that each printed answer really is
  transitive, or really is a partition. It then runs four more checks. The lines
  must be numbered 1 to 24 and 1 to 16 with none missing. Each line must cite
  only earlier lines. The starred lines must give exactly the atoms of the stated
  cycle. And every `at(x,y)` label in the right-hand margin must name the atom
  that line actually computes.

  Two limits are worth naming. The eight generators and the two cycles are
  written into the checker rather than read from the note, so a typo in a
  generator table or in a sentence naming a cycle would slip past. And both of
  the last two checkers test only the derivations of §2.3 and §3.3 — derivations
  that still end by invoking the cited lemmas, which no program here proves.

The `lat.py` toolkit used by our derivation searches also computes transitive
closure the same way Checker A does; it is convenience code, not a further
independent check.

Closure sizes: 355 for `Quo(4)` and 877 for `Equ(7)`, matching Table 1 of
Ahmed and Czédli (arXiv 2104.14653v1, page 2), which that paper attributes to
Sloane's encyclopedia.

**Controls that had to come out a particular way, and did.**

- Czédli's own counts are reproduced exactly: 50 four-element generating sets of
  `Equ(4)` and 5,305 of `Equ(5)`. These two figures are not stated in either
  arXiv paper. They come from the output files `n4-g4-exact.txt` and
  `n5--g4-exact.txt` in the `equgen` results directory on his website, both
  dated May 20, 2020.
- Random four-element subsets of `Equ(7)` generate about 1.6% of the time: 976
  of 60,000 samples, which is 1.627%. The same directory holds 18 runs of his own on the same
  quantity, between 100,000 and 1,000,000 samples each, and they range from
  1.548% to 1.618%. Those 18 files are his and are not reproduced here; they are
  in the `equgen` results directory on his website. With 60,000 samples
  a run of that size pins the rate down to about 0.1 percentage points either
  way, so our figure agrees with his. (In the usual statistical terms, one
  standard error is 0.05 points and the customary 95% margin is twice that.) Note that this is the rate for *unrestricted* four-element
  subsets. Inside the 3, 4, 5, 6 window of §2.6 the rate is about
  71 times smaller.
- Every three-element subset of each witness fails to generate. For `Quo(4)` the
  four sub-closures have sizes 22, 13, 10, 17; for `Equ(7)`, 25, 9, 10, 8.
- Flipping a single operation in the `Equ(7)` certificate makes the replay fail.
  That matters: it shows the replay can detect a wrong step, rather than passing
  no matter what it is fed.
- Czédli's six-point witness from Lemma 2.5 closes to all 203 equivalences, with
  block counts 2, 3, 4, 5.
- Both hand derivations were replayed line by line, by the note checker and
  again by the display checker reading this note's own text. For §2.3 all 16
  lines are correct. The seven starred atoms form the stated cycle, and those
  seven alone close to all 877 equivalences; drop any one of the seven and the
  closure stops at 64. For §3.3 all 24 lines are correct, the four starred atoms
  are `{12,21}`, `{23,32}`, `{34,43}` and `{14,41}` as claimed, and those four
  alone close to exactly the 15 equivalences on four points.

### 4.1 Novelty

Czédli's published verification package `equ2024p` was downloaded
and read, though not run. It decides whether a given four-set generates, and
searches for generating sets whose members all share one block count. It has no
search over consecutive block counts and no quasiorder code at all, and the
program catalogue on his website lists no program that searches for generating
sets of a quasiorder lattice. Searches of arXiv, his publication
list (last updated December 12, 2026), GitHub and Zenodo found nothing later
that answers either question.

Czédli's problems are being worked on. George Grätzer has a public collection of
nine papers answering problems of his, at
`https://github.com/mertnem/Czedliproblems-`, with a copy on his site at
`https://mertnem.github.io/`. During the independent review of December 24, 2026
all nine were matched to their GitHub copies, their texts searched, and the
sections on partitions read.

Two of those papers come closest to Result A: *Four Horizontal Generators* in the
collection, and *Finite Partition Lattices. II* on the site. Both study four
generators, but they tie the block counts together in a different way — by common
height rather than by being consecutive — so neither answers the question here. As
§2.7 records, the second contains the rank inequality we use. On the quasiorder
side the collection discusses compatible quasiorders and their density, which is
a different topic from generating sets, and we found no answer to the `Quo(4)`
question in it.

All of this is a search for a prior answer, not a claim of exhaustive coverage of
the literature. Priority remains unverified.

---

## 5. What has not been checked

- **The proof-assistant check covers the two main results only.** Theorem A and
  Theorem B are proved in Lean 4 and checked by its kernel, together with the
  lattice sizes, the generators' own properties, the 3, 4, 5, 6 block counts and
  the eight drop-one closure sizes. The files are in `lean/`. Nothing else in this
  note is formalized: not Corollary 1, Corollary 2 in its general form, Corollary
  3, the Extremes Lemma, the rank bound, the §2.6 Proposition on windows, the
  census counts, the searches over three-element subsets, or the derivations
  displayed in §2.3 and §3. The README's "Machine-checked in Lean" section lists
  this in full.

- **No human expert review.** See the review-status box at the top. Two
  independent AI reviews have now read this work — one reconstructing both
  results from the published sources and reproducing every count with its own
  programs, the other attacking the corrected text — and both confirmed the
  mathematics. But no mathematician has read either result, and no journal has
  reviewed them. The second review found eleven faults outside the mathematics,
  which is the better guide to how much of this to trust on first reading.

- **Lemma 1.3 and Kulin's Lemma are used, not proved.** Both hand derivations
  end by invoking one or both. We did check each lemma by computer at the size
  we need it. The seven cycle atoms do generate `Equ(7)`. The four cycle atoms
  do generate `Equ(4)`. And adding any one of the 340 non-equivalences to
  `Equ(4)` does give all of `Quo(4)`. But we proved neither lemma in general, so
  a reader who wants these derivations to stand alone still needs the original
  proofs.

- **The eight-points-or-more row of §2.4 is cited, not re-proved.** That is
  Czédli's Theorem 2.1, and we have not reproduced his induction.

- **The counting claims each rest on one program.** The window counts of §2.6,
  the Extremes Lemma's assumption, the 1,372 and 42 of §3.2, the fourteen classes, and
  the antichain claim of §3.4 are each produced by one program *in this
  release*, reading tables built by `make_tables.py`, which in turn uses
  `lat.py`. §6 names them. To recount, rebuild the tables with `make_tables.py`
  and rerun the counts; the controls in `windows control` check that the
  counting routine answers correctly on cases whose answer is known. The
  independent review of December 24, 2026 recomputed all of these numbers and
  got the same answers. It used its own program, written from the definitions
  and sharing no code with ours. But that program is not part of this release,
  so what ships here still rests on one chain of code.

- **The significance is modest, and should be described that way.** Theorem A
  closes one case of one theorem and corrects a guess in a remark. Theorem B
  fills the last gap in a lemma, and Corollary 2 pins the minimum at four. The
  census of §3.2 settles one further case that Ahmed and Czédli list as unknown,
  and §3.4 notes a wording slip in one remark of arXiv v4. The other findings of
  §2.4 to §2.7
  and §3.4 bear on questions his papers raise, though we are not claiming that
  every count we ran was itself a question asked in print. Nothing here opens
  new ground; it closes small holes in a line of research that is his.

---

## 6. Evidence files

The table below names the files as they sit in the private working folder they
were written in, `scouting/hunts/2026-12-24-quiet/`. In this published release
they are rearranged into four folders. A reader looking for one of them should
map the names like this:

| table says | in this release |
|---|---|
| `deep/czedli/verify_a.py` and the other checkers | `checkers/` |
| `deep/czedli/out/*_cert.json` | `certificates/` |
| `deep/czedli/out/verify_*.txt` and the other outputs that ship | `out/` |
| `scratch/Q2/pilot/*` and `scratch/czedli-writeup/*` | `search/`, except the five checkers, `lat.py` and `quo4_lines.json`, which are in `checkers/` |

`out/` holds selected outputs, not every output a program can produce: the three
checkers, the two derivation checkers, the four window counts, the window
controls, the `Quo(4)` four-subset count, the `Quo(4)` three-subset count behind
Corollary 2, the eligibility counts of §2.7, the orbit count, and the
seven-point line of step 5 of the README.
The smaller sizes of that step, and the operation tables, are not stored;
rerunning the step prints them in seconds.

One claim in this note has no stored output and no script here: the check in §5
that adding any one of the 340 non-equivalences to `Equ(4)` gives all of
`Quo(4)`. An independent reviewer recomputed 340 of 340 on December 24, 2026,
but nothing in this release does. Czédli's own 18 sampling files are likewise
his, not ours, and are on his website.

Several entries in the table are not published, and each says so in its own row.
The source PDFs are the authors' and are linked instead; the Sources list at the
end of this note gives a SHA-256 checksum for each paper, so a reader can
confirm they read the same copy we did. Czédli's own programs and result files
are his, and are on his website. `source_hashes.txt` records absolute paths on
the machine it was written on. The two search-time confirmations and the
operation tables are left out because the release supersedes them: the five
checkers replace the first, and `make_tables.py` rebuilds the second in about
five seconds.

| file | what it is |
|---|---|
| `deep/czedli/verify_a.py` | checker A: bit-mask closure, writes the certificates |
| `deep/czedli/verify_b.py` | checker B: certificate replay in a second representation |
| `deep/czedli/verify_c.py` | checker C: operation-table closure, Czédli's counts, re-search |
| `deep/czedli/out/quo4_cert.json` | 351-step certificate for Theorem B |
| `deep/czedli/out/equ7_cert.json` | 873-step certificate for Theorem A |
| `deep/czedli/out/verify_*.txt` | checker outputs |
| `deep/czedli/out/source_hashes.txt` | **Not published.** SHA-256 of the source PDFs, of Czédli's own programs and result files, and of checkers A to C. It does **not** cover the search programs or the note checkers: the search programs predate it and were not added; the note checkers were written after it. It is withheld because it records absolute paths on the machine it was written on. The Sources list below carries a checksum for each paper, which is the part of it a reader can use. |
| `scratch/Q2/pilot/quo4.c`, `equ.c` | the original search programs that found the two witnesses |
| `scratch/Q2/pilot/check_quo4.py`, `check_equ7.py` | **Not published.** The confirmations run at search time, before checkers A to C existed. They are not among the five, and checkers A to C supersede them. |
| `scratch/czedli-writeup/lat.py` | relation/partition toolkit used by the searches below; its transitive closure matches checker A's |
| `scratch/czedli-writeup/derive.py` | search for the 16-line derivation in §2.3 |
| `scratch/czedli-writeup/derive_quo.py` | search for the 24-line derivation in §3.3 |
| `scratch/czedli-writeup/verify_note.py` | independent replay of §2.3 and §3.3 |
| `scratch/czedli-writeup/quo4_lines.json` | the 24 lines of §3.3, written out in full for that replay |
| `scratch/czedli-writeup/verify_displayed.py` | the display checker: parses both derivations out of `NOTE.md` itself and recomputes every line |
| `scratch/czedli-writeup/quo4_lower.py` | the exhaustive three-subset check behind Corollary 2 |
| `scratch/czedli-writeup/eligible.py` | the eligible-system search of §2.7, with Czédli's six-point system as control. Output in `out/eligible.out`. |
| `scratch/czedli-writeup/rank_lemma.py` | numeric check of the rank observation in §2.7 |
| `scratch/czedli-writeup/windows.c` | the window counts of §2.6, and `windows control` runs the controls below |
| `scratch/czedli-writeup/make_tables.py` | writes the meet and join tables the C programs read, using `lat.py` |
| `scratch/czedli-writeup/count4.c` | the count of generating four-subsets of `Quo(4)` |
| `scratch/czedli-writeup/three_gen.c` | the exhaustive check that no three elements generate `Equ(n)`, `n = 4` to `7` |
| `scratch/czedli-writeup/lemma_check.py` | direct check of the Extremes Lemma and of the two facts its proof uses |
| `scratch/czedli-writeup/dump_gens.c`, `orbits.py` | dumps the generating sets and counts them up to relabeling. `orbits.py` reads two dumps, neither of which is published, because together they run to about 1.2 MB of index quadruples. Build `dump_gens.c` in the `search` folder and write them there first: `./dump_gens equ7_tables.txt equ7_w3456.txt 3 4 5 6` for the 70,560 window sets, then `./dump_gens quo4_tables4.txt quo4_all.txt all` for the 1,372. Note the `4` in `quo4_tables4.txt`: this program needs the four-section table file, the one carrying block counts, not the three-section file `count4.c` reads. The first run takes a few minutes and the second a few more. `orbits.py` then prints the 14 and the 42. |
| `scratch/czedli-writeup/equ7_tables.txt`, `quo4_tables.txt` | **Not published.** The meet and join tables the C programs read. They are generated, not source: run `make_tables.py` in the `search` folder to write them, as README step 3 does. |
| `scratch/czedli-writeup/control_idx.txt` | the witness, as positions in those tables, for the controls |
| `scratch/czedli-writeup/consistency.py` | cross-checks the numbers printed in this note against the output files in `out/`. Each check pulls a number out of a named sentence or table row and compares it with a computed value, so a figure altered in one place is caught even when the same digits appear elsewhere in the note. |

**A caution about the C programs.** Each of them reads tables built by one
chain of code — `make_tables.py` on top of `lat.py` — so the counting claims of
§2.6, §3.2 and §3.4 all rest on that one chain; §5 says which claims those are and how to recount them. Theorems A
and B and the two hand derivations do *not* depend on the C programs at all.

The certificates use the labels `0, …, 6` for `Equ(7)`; this note uses
`1, …, 7`. Add one to each certificate label.

### Sources

- G. Czédli, *Large filters of quasiorder lattices can be generated by few
  elements*, arXiv:2302.13911v4, February 23, 2024. This is the version §3.4
  addresses, and every page and item number in §3.4 refers to it.
  SHA-256 `685b6a74aa04a28d52771b48a976be5126ff078df5f387cd7a3dbd9236fd92e5`.
- G. Czédli, *Generating some large filters of quasiorder lattices*, the same
  work under its published title, Acta Sci. Math. (Szeged) 91 (2025),
  doi:10.1007/s44146-024-00139-5. We read the author's own copy at
  `https://www.math.u-szeged.hu/~czedli/m/publ.pdf/czg_genFiltersQuo.pdf`,
  dated April 24, 2024. Page 5, footnote 3 is quoted in §3.4; page 2 still
  states the `Quo(4)` question as open.
  SHA-256 `c8052c47cca0771bf64a018e7d09eff3044ae9a22ac1735aef8f20b99ba3898c`.
- G. Czédli, *Four generators of an equivalence lattice with consecutive block
  counts*, arXiv:2410.15328v1, October 20, 2024.
  SHA-256 `5bcbc34eb8374a0d2701cefda5ac83cf85fe8ad8716dfab4b41001d99d35d17b`.
- G. Czédli, *Atoms in four-element generating sets of partition lattices*,
  arXiv:2410.19650. Pages 1 to 2 state Strietz's theorem with its correct range,
  and the paragraph before Theorem 2.1 observes the obstruction at the bottom
  (§2.5). This paper writes `PLat(n)` where we write `Equ(A)`.
  SHA-256 `f748be9a3d06f9de89898587e70f163ed563ce7d7040634d12f74c3b64ded72f`.
- D. Ahmed and G. Czédli, *(1+1+2)-generated lattices of quasiorders*,
  arXiv:2104.14653v1, April 29, 2021. Page 3 states the `Quo(4)` question, and
  Remark 3.4 on page 13 lists the sizes left unknown (§3.2, §3.4).
  SHA-256 `3169604352233296085017676d3369ef64f27fbaee799af3a63d26f280bdff21`.
- J. Kulin, *Counting and generating in some classes of lattices*, PhD thesis,
  University of Szeged, 2024. Theorem 3.4.9, printed page 53.
  SHA-256 `61719e19631213101c19414d5ebdc2da0ac619167226e537c95c8c57458153ea`.
- G. Grätzer, *Finite Partition Lattices. II*, from
  `https://mertnem.github.io/Papers/Partition_Lattices_II.pdf`. Lemma 2.2 is the
  rank inequality of §2.7; Proposition 11.1 applies it to eligible quadruples of
  one common height (§2.7, §4.1).
  SHA-256 `ad9cc42c037abda5935878ea1d7d6e370bef2b3cf91c170e44c636252c77d78a`.
- G. Czédli, program package `equgen` (2020) and `equ2024p`, from
  `http://tinyurl.com/g-czedli/`. Output files cited in §4. These are his and are
  not reproduced here.
