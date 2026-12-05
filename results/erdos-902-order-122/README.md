# Five players can dominate every 122-player tournament

AJ Ghergich · Math is Hard · December 5, 2026

**Every tournament on 122 players has a set of five whose members, between them, beat every player outside the set.** Equivalently, there is no 122-player tournament in which every five players have an outside opponent who beats all five. Let $f(5)$ be the least order of a tournament with at least five players and this outside-opponent property. We prove the lower bound in

$$
123\le f(5)\le331.
$$

The exact value of $f(5)$ remains open. Erdős asked for the least tournament order with this property for each choice of the set size $k$. This result concerns $k=5$. [Erdős, 1963, printed p. 221](https://www.renyi.hu/~p_erdos/1963-08.pdf#page=2)

Vittal Mukunda's November 2026 manuscript establishes $f(5)\ge121$, the strongest public five-player lower bound we found. Our proof adapts the fixed-player count and both minimum-degree arguments from his four-player proof. Counting through each of 29 common winners of a pair forces every one of them to lose at least 61 games. That rules out both possible minimum degrees at order 122. We welcome references to earlier proofs of the 123 bound. [Mukunda, Theorem 1.4](https://github.com/Vittal-Mukunda/erdos-902-schutte/blob/1eed1fd1454d2174bf79e482df0078008db5bcc4/paper/schutte_lower_bounds.tex#L112-L117) · [Mukunda, §6, Lemmas 6.1–6.3](https://github.com/Vittal-Mukunda/erdos-902-schutte/blob/1eed1fd1454d2174bf79e482df0078008db5bcc4/paper/schutte_lower_bounds.tex#L453-L497)

## How many players must beat a triple?

The six-winner bound for four-sets is due to Szekeres and Szekeres. Mukunda's cross-level lemma gives the count below that rules out 13 winners for a triple. At order 122, his finite recursion already gives 14 common winners per triple, 29 per pair and 59 losses per player. We include the counts because the proof uses the exact thresholds. [Szekeres and Szekeres, 1965](https://doi.org/10.2307/3612854) · [Mukunda, Lemmas 2.2–2.3 and 3.1](https://github.com/Vittal-Mukunda/erdos-902-schutte/blob/1eed1fd1454d2174bf79e482df0078008db5bcc4/paper/schutte_lower_bounds.tex#L194-L244) · [Finite recursion](https://github.com/Vittal-Mukunda/erdos-902-schutte/blob/1eed1fd1454d2174bf79e482df0078008db5bcc4/paper/schutte_lower_bounds.tex#L340-L355)

Suppose that a tournament on 122 players has the stated common-opponent property, usually called $S_5$. Each pair plays once and exactly one player wins. Write $x\to y$ when $x$ beats $y$, $d^-(y)$ for the number of players who beat $y$, and $D(A)$ for the players who beat every member of $A$. Any set of at most five players has a common winner, since it can be extended to a five-set.

Every four-set $A$ has at least six common winners. Otherwise its nonempty set $D(A)$ has size at most five, so some $z$ beats all of $D(A)$. The player $z$ lies outside $A$ because each member of $A$ loses to all of $D(A)$. A winner against $A\cup\{z\}$ would then belong to $D(A)$ and beat $z$, a contradiction.

For $y\notin A$, the members of $D(A)$ who beat $y$ are exactly $D(A\cup\{y\})$. Apply this first to a triple $A$. Everyone in $D(A)$ loses to at least six others in $D(A)$. In a tournament on $m$ players the mean number of losses is $(m-1)/2$, since each game contributes one loss. It follows that $|D(A)|\ge13$.

If equality held, everyone in $D(A)$ would have exactly six wins there. Each of the three players in $A$ beats none of the 13. Each of the other 106 outsiders loses to at least six of the 13 and so beats at most seven. Count pairs consisting of a four-set among the 13 and a player who beats all four. The first count requires $6\binom{13}{4}=4290$ pairs. Counting by winner gives at most $13\binom{6}{4}+106\binom{7}{4}=3905$. Thus **every triple has at least 14 common winners**.

Applying the same internal mean-degree argument to a pair and then to a single player gives at least 29 common winners per pair and at least 59 losses per player. The tournament mean is $60.5$, so the minimum number of losses is 59 or 60. If every pair had at least 30 common winners, every player would have at least 61 losses. Thus some pair has exactly 29 common winners. We call any pair with exactly 29 common winners *tight*.

## A player who beats a tight pair loses at least 61 games

Let $P$ be any tight pair, put $R=D(P)$ and fix $r\in R$. Each member of $R$ loses to at least 14 members of $R$ by the triple bound. The mean within $R$ is 14, so each member has exactly 14 wins and 14 losses there. Each player outside $P\cup R$ loses to at least 14 members of $R$ and therefore beats at most 15.

There are $\binom{28}{2}$ triples in $R$ containing $r$. Each needs at least 14 winners. Count a triple once for each of its winners. Both members of $P$ lose to $r$ and contribute zero. Exactly 14 players in $R$ beat $r$. Each beats 13 other members of $R$, giving $\binom{13}{2}$ triples through $r$. Each remaining winner must beat $r$ from outside $P\cup R$. It can beat at most 14 other members of $R$ and hence wins against at most $\binom{14}{2}$ such triples. There are $d^-(r)-14$ such outside players. Consequently

$$
5292=14\binom{28}{2}
\ \le\ 14\binom{13}{2}+\bigl(d^-(r)-14\bigr)\binom{14}{2}
=1092+91\bigl(d^-(r)-14\bigr).
$$

At 60 losses the right side is 5278, short by 14. The integer degree must be at least 61. At 61 losses the capacity is 5369.

## Minimum of 59 losses

Choose $v$ with 59 losses and let $B$ be the 59 players who beat it. Every $a\in B$ loses to at least 29 members of $B$, the common winners of $\{v,a\}$. Their mean number of losses within $B$ is 29, so each has exactly 29 wins and 29 losses there. Every $x\in B$ therefore beats some $a\in B$, making $x$ a common winner of the tight pair $\{v,a\}$. The fixed-player count gives at least 61 global losses for all 59 members of $B$.

Count their total losses in excess of 59 each. The lower bound is $59(61-59)=118$. There are $\binom{59}{2}$ internal losses. The player $v$ causes none. Each of the 62 other outsiders loses to at least 29 members of $B$, since the pair consisting of that outsider and $v$ has at least 29 common winners. Each therefore causes at most 30 losses in $B$. The excess is at most

$$
\binom{59}{2}+62\cdot30-59^2=90.
$$

This contradicts 118.

## Minimum of 60 losses

Let $L$ be the set of players with exactly 60 global losses. There are only $\binom{122}{2}-122\cdot60=61$ global losses above that minimum. Each of the $122-|L|$ players outside $L$ accounts for at least one, so $|L|\ge61$.

Fix any $v\in L$ and let $B$ be the 60 players who beat it. Every $x\in B$ loses to at least 29 others within $B$. There are $\binom{60}{2}-60\cdot29=30$ internal losses above that floor. Let $A$ consist of the players with exactly 29 losses within $B$ and write $a=|A|$. At most 30 players use any excess, so $a\ge30$.

Each $x\in A$ forms a tight pair with $v$. Every $w\in B\cap L$ distinct from $x$ must lose to $x$, since $w\to x$ would put a player with 60 global losses among the winners of a tight pair. Two members of $A$ that belonged to $L$ would have to beat each other. Thus at most one member of $A$ belongs to $L$.

Let $Q=(B\cap L)\setminus A$ and $q=|Q|$. Give one of the 30 excess losses to each of the $60-a$ players outside $A$ in $B$, bringing their individual counts to 30. This leaves $a-30$ excess losses to distribute. Each member of $Q$ loses to all $a$ members of $A$, in addition to its losses within $Q$. Of those losses, only 30 per player have been accounted for. Across $Q$, at least $q(a-30)$ more losses come from $A$, plus one for each of the $\binom q2$ games within $Q$. Thus

$$
q(a-30)+\binom q2\le a-30.
$$

For $q\ge2$ the left side exceeds the right, since $a\ge30$. Therefore $q\le1$. Together with the bound within $A$, at most two players in $L$ beat $v$. Summing over $v\in L$ now gives $\binom{|L|}{2}\le2|L|$, hence $|L|\le5$. This contradicts $|L|\ge61$.

## Scope and verification

The argument also gives a stronger statement at this order. **In every 122-player tournament, some triple has at most 13 common winners.** Indeed, assuming 14 winners for every triple already makes the common-winner set of each pair nonempty, since each pair extends to a triple. The internal mean-degree argument then gives the pair and singleton floors, and the fixed-player count and both minimum-degree contradictions apply. The five-player hypothesis was needed only to reach the triple threshold.

The two cases exhaust the possible minima. Failure of $S_5$ gives a five-set for which every outsider loses to at least one member. Also, any $S_5$ tournament with at least five entrants can be extended by adding a player who loses to everyone. A five-set containing the newcomer has four old members. An old common winner of those four also beats the newcomer. Repeated extension carries any smaller example to order 122, so the exclusion proves $f(5)\ge123$.

The known 331-player upper bound comes from the Paley tournament. We independently checked all 5,881,204 five-sets through the directed edge $0\to1$. In these labels, $x\to y$ when $y-x$ is a nonzero square modulo 331. Every directed edge $x\to y$ maps to $0\to1$ under $z\mapsto(z-x)/(y-x)$, which preserves square differences. Every five-set therefore has a representative among the tested sets. The minimum was one common winner. The five-set $\{68,69,71,81,146\}$ has 0 as its sole winner, and deleting 0 leaves it uncovered. [Fisher's result reported by Reid et al., p. 166](https://ajc.maths.uq.edu.au/pdf/29/ajc_v29_p157.pdf#page=10)

## Replay the counts

Run the following command from the directory containing the two release files. Use Python 3.8 or later. The script uses only the standard library. [Download the replay script](check_122.py)

```sh
python3 -B check_122.py
```

The script checks the arithmetic in the hand proof, tests the 331-player example, and checks the effect of deleting its labeled winner. It also constructs a 122-player tournament in which 121 players have 60 losses and one has 121 losses. Two of those players have no common winner. This example shows why the counts of common winners matter in addition to the mean number of losses.

AJ Ghergich's Math is Hard project developed the order-122 proof with GPT-6.2 Astra and Sol. Fable 5.2 High independently reviewed the proof and checked the replay.
