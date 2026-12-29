# Seven or nine truth values for Angell’s AC

This is a Lean 4.33.1 supplement to [the Angell paper](../paper/paper.pdf). It addresses the question at the end of [Richard Zach’s §6](https://arxiv.org/pdf/2105.15160v3#page=13). Appendix B introduces the four tests used here to prove both lower bounds.

## Scope

Each matrix has a finite set of values, ordinary deterministic truth tables for negation, conjunction and disjunction, and a fixed set of designated values. A formula passes when its value is designated. An argument is valid if every assignment that makes every premise pass also makes the conclusion pass. The reference relation is the one specified by Ferguson’s nine-valued NC matrix.

| Required agreement with NC | Minimum | Construction | Lower bound |
|---|---:|---|---|
| All arguments with one premise | 7 | claimS_upper | claimS_lower |
| All finite lists of premises | 9 | claimM_upper | claimM_lower |
| All sets of premises, including infinite sets | 9 | claimM_upperP | claimM_lowerP |

[Defs.lean](AngellAC/Defs.lean) gives the tables and semantics. [Statements.lean](AngellAC/Statements.lean) gives the exact propositions. [Upper.lean](AngellAC/Upper.lean) proves that the examples work. [Separation.lean](AngellAC/Separation.lean) checks the two-premise inference that separates them. [Lower.lean](AngellAC/Lower.lean) proves minimality. These results cover the two minima. They make no claim of uniqueness or priority.

## How to see why the lower bounds work

Two formulas can have different values even if they both pass. To tell them apart, put them into the same larger formula. If the results differ on whether they pass, the original values must differ.

Fix the value of a formula x. For each formula a, record the answers to four questions.

1. Does x ∧ (x ∨ a) pass?
2. Does x ∧ (x ∨ ¬a) pass?
3. Does a pass?
4. Does ¬a pass?

The proof finds a single assignment that makes x pass and x ∨ ¬x fail, and makes d pass and e fail. The two examples use separate variables, so their assignments can be combined. Each example must exist because the corresponding argument fails in NC.

In the table, 1 means yes and 0 means no. The first two tests sort the values into groups. The last two tests distinguish values within a group.

| First two answers | With one premise | With adjunction |
|---|---|---|
| 11 | One or four | Four |
| 10 | One | Two |
| 01 | One | Two |
| 00 | Four or one | One |

The counts are guaranteed witnesses. In the one-premise column, d, e, d ∧ e and d ∨ e all land in the same group, either 11 or 00. Their last two answers are 11, 00, 01 and 10 respectively. The proof finds an additional value in each of the other three groups. This gives seven.

Adjunction means that if two formulas pass then their conjunction passes. It forces x ∧ d to pass, while x ∧ e fails. These two values belong to group 10. Their negations give two different values in group 01. The four values above belong to 11, and x ∧ ¬x belongs to 00. This gives nine. Agreement on arbitrary premise sets implies agreement on all finite lists by taking membership in the list as the premise predicate.

The proof checks small table facts in NC. It transfers valid one-premise arguments to any candidate matrix. It does not assume the candidate obeys NC’s algebraic identities or search through all possible candidate tables.

## Reproduce the check

Use Python 3.9 or later and Lean 4.33.1. There is no Mathlib dependency. With Elan, install the pinned version if necessary.

```sh
elan toolchain install leanprover/lean4:v4.33.1
python3 -B check.py
shasum -a 256 -c SHA256SUMS
```

Run these commands in this folder. The script replaces the generated build directory and AXIOMS.txt. It compiles the sources, checks the exact theorem types and reports the axioms with [Axioms.lean](Axioms.lean). It also reconstructs the truth tables and compares them with the Lean definitions. Check for these last three lines.

```text
== axioms: 49 declarations, 49 with only standard axioms, 0 sorry
TABLES PASS
PASS
```

The permitted axioms are propext, Classical.choice and Quot.sound. The checksum list covers the Lean files, toolchain pin, scripts and reference axiom report. The report checks the formal statements. The choice of definitions and their correspondence to the source need separate review.

AI systems developed the proofs and code under AJ Ghergich’s direction. Section 8 of the paper gives the details.
