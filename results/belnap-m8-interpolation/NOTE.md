# Deductive interpolation fails for the constant-free logic of Belnap's eight-element matrix

**AJ Ghergich** — December 24, 2026, 1:51 AM Central

*Published to GitHub on December 24, 2026 to put the result on record with a date.
Not submitted to any journal. Wesley Fussner and Andrew Tedder were emailed on the same
day and had not replied when this version was finished. A separate AI model checked the
argument independently and found no gap; see Section 9.*

---

## 1. What this note shows

Wesley Fussner and Andrew Tedder end their paper *Revisiting Interpolation in Relevant
Logics* with an open question. Their last sentence is:

> In particular, it remains open whether M has the DIP.

Two things in that sentence need unpacking before an answer can mean anything.

**M is a logic**, that is, a fixed set of rules saying which formulas it proves and which
arguments count as valid. This one is pinned down by a table of eight truth values, first
written down by Nuel Belnap. A table of values like that, together with a list of which of
those values count as true, is called a **matrix**. To read a formula in a matrix you give
each of its variables one of the values, work the formula through the table, and see
whether the answer is one of the values that count as true.

Before the property itself, one more word. A conclusion **follows from** a premise when
every way of reading the variables that makes the premise count as true makes the
conclusion count as true as well. The logic also has a stricter test of its own, set out
in Section 4. Anything passing the strict test passes this one. The theorem below is
proved so that it holds on either test.

**DIP** is short for the *deductive interpolation property*. A logic has it when every
valid argument can be split in half through its shared vocabulary. Suppose a conclusion
follows from a premise, and the two share at least one variable. The property demands a
go-between formula built only from the vocabulary the two sides share. The go-between has
two jobs: it must follow from the premise, and it must be enough on its own to give the
conclusion. A formula that does both is called an **interpolant**. Everything the
premise really contributes to the conclusion has to pass through it, and it may mention
nothing private to either side. Section 2 states the property formally, and the appendix
has a glossary of the main terms.

**This note answers the question. The answer is no.** For this logic, some valid arguments
cannot be split that way.

The argument is two short proofs by hand, each confirmed by a computer check of every
case. First the notation, then the outline.

Formulas are built from variables using four operations: ¬ for *not*, ∨ for *or*, ∧ for
*and*, and → for *if-then*. Each of the matrix's eight values is one possible reading a
variable can take, and each value has a name. Four of the eight count as true. Two of the
names look like formulas but are not: `a∧b` and `¬a∨¬b` are the printed names of single
values, and there is nothing in them left to compute.

We give a premise and a conclusion that share exactly one variable, called y. The premise
can count as true only when y takes one of four values: a, ¬a, b or ¬b. The conclusion can
fail only when y is one of two others: the top value 1, or ¬a∨¬b just below it. Those two
lists do not overlap, so the conclusion does follow from the premise. The property then
asks for an interpolant, and since y is the only shared vocabulary, it would have to be a
formula in y alone. Such a formula would have to count all four values on the first list
as true, and not count 1 as true. No formula in y can do that. The reason is that the
language cannot tell a and 1 apart. The pair {a, ¬a} is a two-element world that the four
operations never lead out of, and so is the pair {0, 1}. The two worlds match up value for
value, with a and 1 in the same position and both counting as true. Any formula written in
y alone treats them alike.

The example depends on the language having no **constants**, that is, no symbol with a
fixed value built in, the way t stands for plain truth and f for plain falsehood in some
versions of the logic. Fussner and Tedder work without them, and so does this note. Adding
t and f kills this example, and Section 7 shows that no example sharing exactly one
variable replaces it either, when "follows from" is read as the plain test above. That
rules out one route to an answer and settles nothing else: **this note makes no claim
either way about the property once constants are allowed.**

Fussner and Tedder treat the question as open: they say in print that what was already
known is "not sufficient to determine" whether the property holds. Section 9 sets out what this
note does and does not claim.

One caveat belongs here. Fussner and Tedder never print the table. The answer above is for
the matrix printed by Świrydowicz, which Section 3 argues is the one they mean.

---

## 2. The question

**Relevant logics** try to rule out arguments where premise and conclusion have nothing to
do with each other. **R** is the best known of them. An **extension** of R is a logic
with all of R's theorems and possibly more. An extension has the **variable-sharing
property** when it never proves A → B unless A and B share a variable. Exactly two
extensions of R have that property and are as strong as possible. One is the logic of
the *crystal lattice*, a six-element table. The other is the logic of *Belnap's matrix*,
the eight-element table this note is about. Fussner and Tedder call the second one M.

Section 1 gave the deductive interpolation property in words. Formally:

> Suppose the premises Γ and the conclusion α share at least one variable, and suppose α
> follows from Γ. Then there is a formula δ, built only from variables that appear in both
> Γ and α, such that δ follows from Γ and α follows from δ.

Fussner and Tedder prove that the crystal lattice logic has a stronger property, which
has the DIP as a special case. For the logic of Belnap's matrix they show that stronger
property fails. But they point out that this settles nothing about the DIP, and they
leave the DIP open.

To refute the DIP, one premise and one conclusion are enough: they must share a
variable, the conclusion must follow, and no interpolant may exist. Section 5 gives such
a pair.

---

## 3. The matrix

Fussner and Tedder never define the matrix, and never give its size. They write only
"Belnap's [2] model **M**", citing Belnap's 1959 Yale dissertation. The tables below are
the ones printed by Kazimierz Świrydowicz in a 1995 research report, and the last part of
this section is the argument that his table is the one they mean. That report is a scan
with no searchable text, so every table it gives is reproduced here and the reader does
not have to
chase it.

### The elements and the order

The eight elements are

> 0,  a,  ¬a,  b,  ¬b,  a∧b,  ¬a∨¬b,  1.

The eight values are ordered, from 0 at the bottom to 1 at the top. The picture below
shows that order. A line means the lower value is below the upper one, and one value is
below another exactly when you can get from the first to the second by going upward along
the lines.

```text
                    1
                  / | \
                /   |   \
              /     |     \
            /       |       \
          a       ¬a∨¬b       b
          | \     /   \     / |
          |   \ /       \ /   |
          |   / \       / \   |
          | /     \   /     \ |
          ¬a       a∧b        ¬b
            \       |       /
              \     |     /
                \   |   /
                  \ | /
                    0
```

The lines cross twice in the middle of the picture. A crossing is not a join: ¬a∨¬b and
a∧b are drawn one above the other but no line connects them, and neither is below the
other. Going upward from a∧b you reach a, b and 1, and those three together with a∧b are
exactly the four values that count as true.

In words: 0 is at the bottom and 1 at the top; the three elements directly above 0 are
¬a, a∧b and ¬b; the three directly below 1 are a, ¬a∨¬b and b; a sits above ¬a and a∧b, b
sits above a∧b and ¬b, and ¬a∨¬b sits above ¬a and ¬b.

That order fixes two of the four operations. **x ∧ y** is the highest value that is at or
below both x and y; **x ∨ y** is the lowest value that is at or above both. The other two,
¬ and →, are given by the tables below.

### Negation

Negation is printed for half the elements. The rest follow from ¬¬x = x:

| x   | 0 | a  | b  | a∧b   | ¬a | ¬b | ¬a∨¬b | 1 |
|-----|---|----|----|-------|----|----|-------|---|
| ¬x  | 1 | ¬a | ¬b | ¬a∨¬b | a  | b  | a∧b   | 0 |

### Implication

Rows give the if-part, columns the then-part:

| →         | 0 | a  | ¬a | b | ¬b | a∧b | ¬a∨¬b | 1 |
|-----------|---|----|----|---|----|-----|-------|---|
| **0**     | 1 | 1  | 1  | 1 | 1  | 1   | 1     | 1 |
| **a**     | 0 | a  | ¬a | 0 | 0  | 0   | ¬a    | 1 |
| **¬a**    | 0 | a  | a  | 0 | 0  | 0   | a     | 1 |
| **b**     | 0 | 0  | 0  | b | ¬b | 0   | ¬b    | 1 |
| **¬b**    | 0 | 0  | 0  | b | b  | 0   | b     | 1 |
| **a∧b**   | 0 | a  | ¬a | b | ¬b | a∧b | ¬a∨¬b | 1 |
| **¬a∨¬b** | 0 | 0  | 0  | 0 | 0  | 0   | a∧b   | 1 |
| **1**     | 0 | 0  | 0  | 0 | 0  | 0   | 0     | 1 |

### Designated values

Świrydowicz defines the matrix with designated set **{a, b, a∧b, 1}**. **Designated** is
the formal word for "counts as true"; the two mean the same thing throughout this note.
These are exactly the elements at or above a∧b. They are also exactly the elements x with
(x→x) ≤ x. That second description matters because the language has no constant naming
truth, so the designated set cannot be picked out by a symbol. Świrydowicz fixes it from
the values x → x instead, and the appendix gives that argument.

One fact about the table is used throughout: **u → v is designated exactly when u is at
or below v**, written u ≤ v.
That is part of Świrydowicz's Theorem 2, which he credits to Dziobiak and Maksimova. It
was checked on all 64 entries.

### Fusion

One abbreviation is needed. **Fusion**, written p·q, is short for ¬(p → ¬q). It behaves
like multiplication, with a∧b as its unit and 0 absorbing everything. Call an element
**idempotent** when it is its own square, x·x = x. The single fact that carries Section 6
is:

> **¬a∨¬b is the only element of the matrix that is not idempotent.** Its square is 1.

### Why this is the right table

For the fact that there are exactly two strongest logics of this kind,
Fussner and Tedder send the reader to a 1999 paper by Świrydowicz. The source used here is
the preprint of that paper: Świrydowicz, *There exist exactly two maximal strictly
relevant extensions of the relevant logic R*, ILLC Research Report LP-95-03, University of
Amsterdam, March 1995.

Five points support the identification. The first two carry the weight. The third is a
consistency check, the fourth comes from the computations rather than from the paper, and
the fifth from the independent review.

- Its Section 2 is headed **"The Belnap matrix M₈"**. It prints the implication table in
  full, negation for four of the eight elements (the rest follow from ¬¬x = x), and the
  order as a diagram. Of that matrix the text says: "it is just the matrix presented by
  N. Belnap in [60]".
- Its Theorem 16 reads: "Let L be an extension of the relevant logic R. Then the relevance
  principle holds for L if and only if L is either a sublogic of the logic determined by
  M₆ or a sublogic of the logic determined by M₈." That is the fact about exactly two
  strongest extensions that Fussner and Tedder cite this paper for, and M₈ is the
  eight-element half of it.
- Fussner and Tedder also say that the variety generated by their matrix lacks the
  congruence extension property. M₈ does lack it: M₈ itself has only the two trivial
  congruences, but its four-element subalgebra {0, a, ¬a, 1} has a third, which collapses
  a with ¬a. A congruence on a subalgebra that cannot extend to the whole is exactly what
  that failure means.
- Rebuilt independently as an algebra of relations on the rational numbers, the matrix
  has exactly two isomorphisms onto the printed table. Section 8 gives that check and the
  other rebuilds.
- The independent reviewer of Section 9 went one step further than anything done here. It
  rebuilt the algebra from Kramer and Maddux's relational representation and compared it
  with the tables Belnap himself printed in 1960, on page 145 of that paper. Every
  operation and every designated value agreed. The 1960 paper was not obtained here, so
  that comparison rests on the reviewer's reading, not on ours.

The two papers cite **different** works of Belnap's. Fussner and Tedder cite the 1959
dissertation. The only work by Belnap alone in Świrydowicz's reference list is
*Entailment and Relevance*, Journal of Symbolic Logic 25 (1960), 144–146. That is his
"[60]". The list also carries Anderson and Belnap's *Entailment*, vol. 1, 1975. None of
those three was obtained here, though the independent reviewer of Section 9 did read the
1960 one. There is a second gap. Fussner and Tedder cite the 1999 journal version of
Świrydowicz's paper, and only the 1995 preprint was read here, so the identification
assumes the two print the same matrix.

---

## 4. What "follows from" means here

A **valuation** gives each variable one of the eight values; the tables then give the
whole formula a value. There are two tests for "α follows from σ", and this section sets
out both. The plain one is the table test of Section 1: every valuation making σ count as
true makes α count as true. The strict one is the logic's own: α can be derived from σ by
the logic's rules.
The strict test is the harder to pass, so a proof that uses it also settles the plain one.
Section 6.1 passes the strict test. Section 6.2 rules out every candidate interpolant
using only what the plain test gives, so it rules them out on either test.

Formulas are built from variables using ∧, ∨, ¬ and →. The language has no constants, so
every formula contains at least one variable. A formula is **valid** when it counts as
true under every valuation.

Świrydowicz sets out R with thirteen axiom schemes, A1 to A13, and exactly two rules:

- **modus ponens**: from A and A→B, infer B;
- **adjunction**: from A and B, infer A∧B.

The logic of the matrix is the extension of R whose theorems are the valid formulas.
Write Γ ⊢ α for "α can be derived by those two rules from the premises in Γ together with
the theorems of the logic, that is, the valid formulas". The proof below uses only three
facts about ⊢:

1. every valid formula is a theorem;
2. modus ponens and adjunction are available as rules;
3. if Γ ⊢ α, then every valuation making all of Γ count as true makes α count as true.

On the definition just given, fact 1 holds because that is what the logic is. Fact 3 holds
because every axiom is valid and neither rule can lead from values that count as true to
one that does not. Both halves of fact 3 were checked. A1 to A13 count as true under all
512 valuations of their three letters, and the two rules were checked across all 64 pairs
of values.

Fussner and Tedder come at the same logic from the algebra side rather than from axioms
and rules, and the two descriptions give the same theorems, so nothing in Sections 5 and 6
depends on the choice. The appendix gives the reason for that, and also shows why the four
values that count as true are not a free choice.

---

## 5. The theorem

Let p·q abbreviate ¬(p → ¬q), as in Section 3. Take as the **premise**

> **σ  =  x · (y ∧ ¬y)**

and as the **conclusion**

> **α  =  ((y ∧ z) · (y ∧ z)) → (y ∧ z)**

The variable y appears in both. The variable x appears only in σ, and z only in α. So an
interpolant would have to be a formula in y alone.

### The idea, in terms of the table

σ can count as true only when y ∧ ¬y is something other than 0. That happens for exactly
four of the eight values: a, ¬a, b and ¬b.

α says that the square of y ∧ z implies y ∧ z back. When y ∧ z is one of the seven
idempotent elements, squaring changes nothing and α counts as true. The one exception is
¬a∨¬b, whose square is 1: there α becomes 1 → (¬a∨¬b), which is 0. So α fails exactly
when y ∧ z = ¬a∨¬b. For that, y itself has to be ¬a∨¬b or 1.

Those two sets of values share no member, which is why α follows from σ. An interpolant
would have to count all four of a, ¬a, b and ¬b as true, and not count 1 as true. It
cannot, because a and 1 look alike from inside the language. Each of the pairs {a, ¬a},
{b, ¬b} and {0, 1} is closed under all four operations. All three are copies of the same
two-element matrix, with a, b and 1 in matching positions and all three counting as true.
A formula in y alone cannot tell them apart.

### The statement

> **Theorem.** σ and α share exactly the variable y. In the constant-free language
> σ ⊢ α, yet no formula δ built from y alone satisfies both σ ⊢ δ and δ ⊢ α. So the logic
> of Belnap's eight-element matrix, in the constant-free language, does not have the
> deductive interpolation property.

In plain words: α really does follow from σ, the only vocabulary the two share is the
single variable y, and yet nothing you can write using y alone sits in the middle.

**Constant-free** means the language has no fixed symbols t and f for truth and
falsehood, only variables. Add those two symbols and this example stops working, for the
reason Section 7 gives.

---

## 6. The proof

Section 5 showed that the values making σ count as true and the values making α fail do
not overlap. That is the idea behind the proof, but it is not yet the proof. The logic's
own test for "α follows from σ" is a derivation by its two rules, modus ponens and
adjunction, from σ together with the theorems of the logic. Section 6.1 supplies that
derivation. Section 6.2 then rules out every candidate interpolant.

### 6.1 α follows from σ

Write **w** for y ∧ z. Consider the single formula

> **φ  =  [ σ ∧ (w → w) ] → α.**

**Claim: φ is valid.** Fix a valuation and split on the value of w.

*Case 1: w is not ¬a∨¬b.* Then w is its own square, w·w = w, so α is just w → w. The
if-part of φ is an "and" of two parts, one of them w → w, so the if-part is at or below
w → w, which here is α. An implication counts as true when its if-part is at or below its
then-part. So φ counts as true.

*Case 2: w = ¬a∨¬b.* Then ¬a∨¬b ≤ y, so y is ¬a∨¬b or 1. Either way y ∧ ¬y = 0. Fusion
with 0 gives 0, so σ = 0. The if-part of φ is then 0, which is below everything, so again
φ counts as true. ∎

A computer check of every case agrees: φ counts as true under all 8³ = 512 valuations,
with zero exceptions.

**Why φ has that extra conjunct.** The obvious thing to try is σ → α, and it does not
work: it fails at 92 of the 512 valuations. In this logic "α follows from σ" does not
reduce to "σ → α is a theorem". The standard way round it is to hang one harmless extra
premise, of the form A → A, on the front, and here a single one, taken at w, is enough.
Hanging y → y and z → z on instead also works, but then both are needed:

| formula tested | valuations where it is not designated, out of 512 |
|---|---|
| σ → α | 92 |
| [σ ∧ (y→y)] → α | 28 |
| [σ ∧ (z→z)] → α | 24 |
| [σ ∧ (y→y) ∧ (z→z)] → α | **0** |
| [σ ∧ ((y∧z)→(y∧z))] → α | **0** |

Since φ is valid, fact 1 makes it a theorem, and the derivation runs:

| | |
|---|---|
| 1. | σ — premise |
| 2. | (y ∧ z) → (y ∧ z) — axiom A1, which is A → A |
| 3. | σ ∧ ((y ∧ z) → (y ∧ z)) — from 1 and 2, adjunction |
| 4. | φ — theorem |
| 5. | α — from 3 and 4, modus ponens |

So σ ⊢ α.

σ counts as true under 128 of the 512 valuations. Every one of those makes α count as
true too.

### 6.2 No interpolant exists

Suppose δ is a formula with y as its only variable, and suppose σ ⊢ δ. Since y is δ's
only variable, write **δ(a)** for the value δ takes when y is given the value a, and
likewise δ(1) for its value when y is given the value 1.

**Step 1. δ must count a as true.** Take the valuation x = b, y = a. Then
y ∧ ¬y = a ∧ ¬a = ¬a, and σ = b · ¬a = 1, which counts as true. By fact 3, δ(a) counts as
true.

**Step 2. Then δ must count 1 as true too.** The smallest set containing a that the four
operations never lead out of is {a, ¬a}; the smallest such set containing 1 is {0, 1}. The
map

> **h(a) = 1,  h(¬a) = 0**

matches them up. It respects ∧, ∨, ¬, → and fusion. It also sends values that count as
true to values that count as true, and the others to the others, since a and 1 count as
true while ¬a and 0 do not. And δ is built only from the four operations, so
h(δ(a)) = δ(h(a)) = δ(1). That makes δ(1) count as true.

**Step 3. That kills δ ⊢ α.** Take the valuation y = 1, z = ¬a∨¬b. Then y ∧ z = ¬a∨¬b,
whose square is 1, so α = 1 → (¬a∨¬b) = 0, which does not count as true. But δ(1) counts
as true by Step 2. By fact 3, δ ⊢ α is impossible.

So no δ in y alone can do both jobs, and the DIP fails. ∎

### 6.3 The same conclusion, checked for every formula in y

Step 2 turns on a single map, so it is worth confirming that nothing was missed. There
are infinitely many formulas in the one variable y, but only finitely many *functions*
they define on an eight-element table, and those can be listed in full.

Enumerate by depth: start with y, then close under ¬, ∧, ∨ and →. The count of distinct
functions goes 1, 3, 14, 40, 64 at depths 0 through 4, and depth 5 adds nothing. A round
that applies every operation to every pair and adds nothing has closed the set. So
**there are exactly 64 one-variable term functions**. They fall into **16 distinct
designated sets**, that is, 16 possible answers to "which values of y does this formula
count as true at?".

Now compare the two sets that matter:

- **S** = the values of y at which σ can count as true = {a, ¬a, b, ¬b}.
- **T** = the values of y at which α counts as true for *every* z = everything except
{¬a∨¬b, 1}.

If σ ⊢ δ then S is inside δ's designated set, and if δ ⊢ α then δ's designated set is
inside T; both follow from fact 3. So an interpolant needs a designated set D with S ⊆ D
⊆ T. Among the 16 available sets, the smallest one containing S is S ∪ {0, 1}, and it
contains 1, which T excludes. **No set lies in between.** This is a complete check over
all formulas in y, not a sample, and it matches the hand argument exactly: counting a as
true forces counting 1 as true.

(S is inside T, as it must be, since α follows from σ. The same enumeration was also run
over the smaller tables built from this one by taking a part and then merging values.
There are twenty of them, and most are far too small to carry 64 anything: the two-value
ones manage four term functions each. Run over all twenty at once, as a single domain of
53 values, the enumeration gives the same 64 and the same 16. Those smaller tables are
where the algebraic
reading of Section 4 locates the building blocks of this logic, so the check speaks to
that reading too. The main argument does not rely on it.)

---

## 7. Why "constant-free" is in the theorem

Add fixed symbols t and f to the language and the example of Section 5 stops being one: an
interpolant for it exists. More than that, when "follows from" is read as the plain table
test, no premise and conclusion sharing exactly one variable can refute the DIP there at
all. That rules out one route to a refutation, and nothing more.

**What constants change.** A constant is a symbol with a fixed value built into the
language, so a formula can name a particular value outright instead of having to reach it
through a variable. That is what breaks Step 2 of Section 6.2. The force of Step 2 was
that a and 1 look alike from inside the language. The only way to say anything about y
was through the four operations, and the pair {a, ¬a} is a world those operations never
lead out of. But t, whose value in this matrix is a∧b, is not in that pair. Once t is
part of the language, {a, ¬a} is no longer closed under everything the language can
write. The matching h(a) = 1, h(¬a) = 0 no longer turns the value of a formula at a into
the value of the same formula at 1, which is the one thing Step 2 needed from it.

**But isn't y ∨ ¬y always true?** It is: whatever value y takes, y ∨ ¬y counts as true.
That invites the thought that a constant could be built out of variables after all, so
the restriction would be empty. It cannot, and the reason is that a constant has to name
**one fixed value**, not merely a value that always counts as true. The value of y ∨ ¬y
moves: it is 1 at some readings of y, a at others and b at others. So it is not t, whose
value is always a∧b. Nor is anything else: in this matrix no formula built from variables
alone is constant. There are exactly 64 things a formula in y can compute, as Section 6.3
found, and not one of them gives the same value at all eight inputs. Substituting a single
variable for all the variables of a constant formula would turn it into a constant
one-variable formula, so there are none in any number of variables either.

**The interpolant that appears.** Add the constants **t** and **f**, with t = a∧b and f
= ¬t = ¬a∨¬b. Those are not the top and bottom of the order, which may be a surprise. t
has to be the unit for fusion, the value that leaves the others alone when it is
multiplied in, and in this matrix that value is a∧b. It is the least of the four values
that count as true. f is then whatever t negates to, which is ¬a∨¬b. And f is the one
element that is not its own square, so **f · f = 1**. Put **δ = (f · f) · (y ∧ ¬y)**.
Fusion by 1 gives 1 unless the other side is 0, so this δ counts as true at exactly a,
¬a, b and ¬b, which is exactly the set S of Section 6.3. So δ follows from σ and α
follows from δ: δ is an interpolant. That was checked on the table, with no
counterexample to either half, and also in every quotient of every subalgebra containing
t, which covers the algebraic side as well.

**The wider claim, step by step.** Read "follows from" as the plain test of Section 1.

With t and f in the language, you can write a formula that is worth 1 when its input
counts as true and 0 when it does not. From that one comes a second, worth 1 when two
inputs are equal and 0 when they differ. Together they let you ask, inside a formula,
whether a value is one particular value.

Next, how much the language can distinguish. There are exactly two ways of relabelling
the matrix that keep every operation the same: leaving it alone, and swapping a with b
and ¬a with ¬b at the same time. So the eight values fall into six groups that those two
relabellings never carry outside. Call a set of values **even-handed** when it holds b
exactly if it holds a, and ¬b exactly if it holds ¬a. There are 64 such sets, and the two
formulas above build, for each one, a formula in y that counts exactly that set as true.

Now take any premise and conclusion sharing exactly one variable, y, with the conclusion
following from the premise. Let S be the set of values of y at which the premise can
count as true. S is even-handed, because a relabelling that fixes the language carries
each way of making the premise true to another. So some formula in y counts exactly S as
true, and that formula is an interpolant: it follows from the premise because S is
where the premise lives, and it gives the conclusion because the conclusion holds
everywhere in S.

So in the language with t and f, with "follows from" read as the plain test, **no premise
and conclusion sharing exactly one variable can refute the DIP for this matrix.** Both
qualifiers matter: exactly one shared variable, and the plain test rather than the
logic's stricter one. That claim was checked here on the table, and only on the table.
Pairs sharing two or more variables were not examined at all, and nothing here was
checked against the strict test.

So this note makes no claim either way about the DIP for the language with constants.
Showing that this example dies, and that no one-variable example replaces it, is not the
same as showing the property holds there.

Fussner and Tedder are explicit that they work without constants. Their main argument
starts from the fact that R "(without constants)" has the variety of relevant algebras
as its algebraic semantics, on printed page 4 of their paper. The subalgebras of the
crystal lattice they list include ones with no t in them at all. Świrydowicz likewise
builds formulas from "→ (implication), ∧ (conjunction), ∨ (disjunction) and ¬ (negation)"
and nothing else. Constant-free is their language, so the question answered here is their
question.

There is a second, quieter way the restriction matters. The DIP lets the interpolant use
*at most* the shared variables. With constants it could use none at all. Without them,
every formula contains a variable, so an interpolant really must be a formula in y, which
is what Section 6.3 searched.

---

## 8. What was computed, and the controls

This section is a record for anyone checking the work. The result does not depend on
reading it.

The finite claims above were checked by exact computation on the eight-element tables.
No floating-point arithmetic, no search heuristics. Those claims are the tables
themselves, the fact that the conclusion follows from the premise, the enumeration of
one-variable formulas, the constants argument and the congruence fact. Two things here
are not computations. One is the identification of the matrix in Section 3. The other is
the bridge between the two readings, which the appendix gives.

Several independent builds of the matrix were compared.

- One agent built it as the complex algebra of the point algebra, following Maddux.
- A second built it as the eight unions of the relations <, = and > on the rational
numbers, following Kramer and Maddux, with implication as the residual of relational
composition. These two agree on all 264 table entries, covering negation, meet, join,
fusion and implication, and on the designated set and the unit. That comparison ran
against a hand transcription of the first build's definitions, not against its code. The
transcription sits at the top of that comparison script, which is in the private working
folder named in Section 10, not in the public release.
- A third build came from the Routley–Meyer ternary frame on three worlds (Maddux,
Table 6), taking all eight subsets of the frame as values. In it, implication read off
the frame agrees with ¬(X·¬Y) in all 64 cells. That check is an assertion inside the
function `belnap_RM()` of `scratch/interp/code/dipcheck.py`, which is again in the
private working folder, not in the public release.
- The relations build was then compared with the tables printed in LP-95-03: there are
exactly two isomorphisms onto the rebuilt matrix, and zero mismatches among the 64
implication entries. Every De Morgan monoid axiom holds on all 512 triples.
- A further pass was written for this note directly from the printed tables. It imports no
code from the earlier builds. But it was written with them in view, and its helper
routines resemble theirs. It redid the source quotation, both halves of the proof, the
one-variable enumeration, the fact that no formula in one variable is constant, the
constants argument of Section 7 and the congruence fact of Section 3. It did not redo the
264-entry comparison or the isomorphism count.

As a sanity check on the search method, the same interpolation test was run on three
other tables. Z₃ and Z₄ are the three- and four-element Sugihara chains. Premises and
conclusions ranged over all two-variable formulas up to depth 2 and depth 3. The count
below is of distinct *pairs of designated regions* that entail without an interpolant,
not of raw formula pairs. For each pair counted, the interpolant search covers every
case, so the count is exact. Only the supply of pairs is bounded.

| table | status | failures at depth 2 | at depth 3 |
|---|---|---|---|
| crystal lattice | DIP holds — Fussner and Tedder's theorem | 0 | 0 |
| Z₃ | expected to hold | 0 | 0 |
| Z₄ | expected to fail | 18 | 163 |
| Belnap's matrix | at issue | 13 | 8095 |

The method gives the expected answer on all three controls. Three cautions. The zero
counts come from bounded searches, not proofs: they say "nothing found this far down",
not "nothing exists". Of the three, only the crystal lattice has its status settled here,
by Fussner and Tedder's theorem; the Z₃ and Z₄ labels are expectations recorded in the
supporting report and were not re-derived. And nothing in the theorem depends on this
table at all: the result rests on one explicit example, checked by hand and then over
every formula in one variable.

One error caught along the way is recorded in the fixed set of files given to the
reviewer. An agent's first table for the crystal lattice had a wrong entry. Its own
consistency check rejected that table before any control number was written down.

---

## 9. Status, and what is not claimed

**Who did the work.** The proofs here were produced and verified by AI agents working in
the Math is Hard project, under human direction. That covers the example, both halves of
the argument, the enumeration, the controls and the independent rebuilds of the matrix.

**No Lean proof.** There is no machine-checked formalization. The finite facts are
decidable and would formalize easily on their own. What is missing is the surrounding
theory. On the algebraic reading that theory is the algebraic semantics of constant-free
R, which is not in Mathlib. On the proof-theoretic reading it is R's axioms and rules,
which are not there either. A full formal proof would mean building one of them first.
Not attempted.

**The independent review passed.** A separate reasoning model, GPT-6.3 Astra at maximum
effort, reconstructed the argument from a fixed packet of the evidence files and reported
no mathematical gap. It checked all 51 evidence files by checksum before and after. It
also supplied the shorter padding used in Section 6.1, in place of a longer one found
first, and it read Belnap's 1960 tables, which were not obtained here. The chat is kept
as the record of that review. It is private to the author and opens only in the tool that
made it, so the identifier below is given for the record and is not a link a reader can
follow: `codex://threads/01a2a6aa-32e3-7971-a439-0d381201afa5`.

**Priority not fully established.** The check for prior work is incomplete. Searched:
three later arXiv papers by Fussner, downloaded and keyword-searched, with nothing later
found by Tedder; the math.LO and cs.LO monthly listings for October, November and
December 2026; Zenodo; GitHub; and this project's own records. The independent reviewer
added an OpenAlex lookup, which shows a single citation of the paper, and that one is
about Craig interpolation in a different logic. Not searched: Semantic Scholar, which was
rate-limited throughout, and the arXiv listings between the November 2025 preprint and
the September 2026 publication. The authors were emailed on December 24, 2026, asking
whether the answer is already known and whether the matrix used here is the one they
meant; they had not replied when this version was finished, and a follow-up is planned if
there is no reply. That is the one check that could settle the question, and it is
outstanding rather than unattempted. **We found no prior record of an answer**, which is
not the same as establishing that there is none.

**Two limits on the claim.** The theorem is about the language without constants. With t
and f allowed, this note says nothing either way, as Section 7 explains. And the theorem
is about the table Świrydowicz printed; Section 3 argues at length that it is the one
Fussner and Tedder mean, but they never print a table themselves.

**The size of the claim.** This is a short argument by standard methods plus one explicit
example. It is not a deep result, and the methods are not new. As far as the incomplete
search above shows, the example and the answer are. A short answer is still an answer to
a question that was asked in print.

---

## 10. Sources

1. W. Fussner and A. Tedder, *Revisiting Interpolation in Relevant Logics*, Bulletin of the
Section of Logic, Early View, 10 pp., DOI 10.18778/0138-0680.2026.21. Received December
17, 2025; revised June 19, 2026; accepted August 30, 2026; published online September 9,
2026. Preprint: arXiv 2511.22495. The Maehara interpolation property, of which the DIP is
the Σ = ∅ case, is stated on printed page 3. Constant-free R is specified on printed page
4. The open question is the last sentence of Section 4, "Closing Remarks", on printed
page 8.
2. K. Świrydowicz, *There exist exactly two maximal strictly relevant extensions of the
relevant logic R*, ILLC Research Report LP-95-03, Institute for Logic, Language and
Computation, University of Amsterdam, March 1995. Section 1 gives the language, the
axioms A1 to A13, Lemma 1, Theorem 2 and Lemma 4; Section 2, "The Belnap matrix M₈", gives
the tables reproduced in Section 3 above, on printed page 4; Theorem 16 is on printed page
21. Published version: Journal of Symbolic Logic 64(3) (1999), 1125–1154.
3. N. D. Belnap, Jr., *Entailment and Relevance*, Journal of Symbolic Logic 25 (1960),
144–146. Świrydowicz's "[60]", the source he names for the matrix; the tables are on page
145. Not obtained here. Read by the independent reviewer of Section 9.
4. N. D. Belnap, Jr., *The Formalization of Entailment*, Ph.D. thesis, Yale University,
1959. The work Fussner and Tedder cite. Not consulted directly.
5. J. M. Font and G. Rodríguez, *Note on algebraic models for relevance logic*, Zeitschrift
für mathematische Logik und Grundlagen der Mathematik 36 (1990), 535–540. The algebraic
bridge for constant-free R, cited by both papers above. Not consulted directly.
6. R. L. Kramer and R. D. Maddux, *Relation algebras of Sugihara, Belnap, Meyer, and
Church*, arXiv:1901.01555; Journal of Logical and Algebraic Methods in Programming 117
(2020), art. 100604. Presents Belnap's matrix as an algebra of binary relations on the
rationals; used for one of the independent rebuilds.
7. R. D. Maddux, *Tarski's relevance logic*, arXiv:1901.06567. Used for the complex-algebra
rebuild and for the Routley–Meyer frame.

Supporting files. Two sets of scripts are public, in the GitHub release at

<https://github.com/ajghergich/math-is-hard/tree/main/results/belnap-m8-interpolation>

which also holds this note and the instructions for rerunning both checks. The rest stay
in a private working folder. All the names below are that folder's or the release's; none
of them is a link.

Public, in the release:

- `verify/verify*.py` — the nine-script pass written from the printed tables for this
note. In the working folder these are `scratch/interp-writeup/verify*.py`.
- `review/verify.py` — the independent reviewer's own verifier, written separately from
ours.

Not public, and named here so the record is complete:

- `deep/interp/REPORT.md` — the first route to the result
- `deep/interp-check/` — raw output of the verification runs
- `scratch/interp-check/` — the verification code
- `scratch/interp/code/` — the earlier builds, including the Routley–Meyer frame in
`dipcheck.py`, which Section 8 cites by that path
- `review-interp/PACKET.md` — the fixed set of files given to the reviewer
- `deep/interp/sources/LP-1995-03.pdf` — the primary source. This one is not ours to
republish: it is Świrydowicz's research report. Every table it supplies is reproduced in
Section 3 above, so a reader does not need the scan to check the work.

---

## 11. Appendix

This section holds the technical backing, for readers who want it: a glossary, and the
two arguments that Sections 3 and 4 summarise in a sentence each.

### Glossary

Each entry gives the sense used in this note.

- **logic**: a fixed set of rules saying which formulas are proved outright and which
  arguments count as valid.
- **matrix**: a table of values with its operations, together with a list of which of
  those values count as true.
- **designated**: the formal word for "counts as true"; here the designated values are
  {a, b, a∧b, 1}.
- **valuation**: an assignment of one matrix value to each variable; the tables then give
  every formula a value.
- **interpolant**: the go-between formula the DIP asks for, built only from shared
  variables, following from the premises and giving the conclusion.
- **constant**: a symbol with a fixed value built into the language, such as t or f. The
  language here has none.
- **theorem** (of a logic): a formula the logic proves outright, from no premises.
- **algebra**: a set of values with operations on them. The eight-element table is one.
- **subalgebra**: a part of an algebra closed under its operations, so applying them to
  members never takes you outside the part.
- **congruence**: a way of sorting the elements into groups that the operations respect.
- **quotient**: the smaller algebra you get by treating each such group as one element.
- **unit**: an element that leaves every other one alone, as 1 does in multiplication.
- **absorbing**: an element that swallows every other one, as 0 does in multiplication.
- **term**: a formula read as a recipe for computing a value from its variables.

### Why the four values that count as true are not a free choice

Świrydowicz's Lemma 4(i), on printed page 3 and
credited to Dziobiak (1983), says that for a matrix of this kind the designated set is
fixed by the values x → x. It is the smallest set that holds all of them, is closed under
∧, and holds everything above any of its members. In this matrix the largest value lying
below every x → x is a∧b. The set that grows from a∧b under those rules is exactly the
printed {a, b, a∧b, 1}.

### Why the algebraic reading gives the same logic

Fussner and Tedder approach the same logic from the algebraic side. For them it is the
extension of R matching the *variety* of algebras the matrix generates. That is the
smallest class containing the matrix and closed under subalgebras, products and
quotients. The two descriptions give the same theorems. Both are extensions of R by extra
axioms, with the same two rules, and such an extension is fixed by its theorems. So they
are the same logic, with the same ⊢. On their reading a formula is a theorem when its
algebraic translation holds throughout the variety. And an equation holds throughout the
variety a single algebra generates exactly when it holds in that algebra. The translation
itself is the standard bridge for constant-free R, due to Font and Rodríguez (1990),
which Fussner and Tedder rely on too. That paper was not consulted directly here.
Świrydowicz states on his printed page 3 that R is algebraizable, citing Blok and Pigozzi
(1989), and points to Font and Rodríguez for an equational description of the same
variety. So facts 1 to 3 hold on both readings. Nothing in Sections 5 and 6 depends on
choosing one.
