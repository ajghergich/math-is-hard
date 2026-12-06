# How many values determine a cyclic 3-cocycle class?

Yarden Sheffer asked how many entries of a cocycle table one must read to identify its cohomology class. For a cyclic group of order $n$ in degree three, the answer grows logarithmically with $n$. These bounds leave the exact minimum open in general. At order five it is exactly three. [Original MathOverflow question](https://mathoverflow.net/questions/478508/how-many-values-of-a-group-cocycle-are-required-to-know-its-cohomology-class)

## Statement

Choose the input triples before seeing the table. A set works if any two cocycles agreeing on those entries belong to the same class. Each distinct entry costs one read, however many times it is used in a calculation.

Let $K(n)$ be the minimum size of a fixed set of input triples whose values determine the class of every degree-three $U(1)$ cocycle on $C_n=\mathbb Z/n$ with trivial action. Allow identity inputs and arbitrary unnormalized cocycles. For every integer $n\ge2$, set $D=\lfloor\log_2(n+1)\rfloor$ and let $P$ be the number of ones in the binary expansion of $n+1$. Then

$$
\lceil\log_2 n\rceil\ \le K(n)\ \le 3D+P-3\ \le 4D-2.
$$

The upper bound gives a way to choose the entries. To do this, build $n+1$ by doubling and adding one, then turn those additions into a weighted sum of table entries that identifies the class.

## Bar chains and the class

Use $T=\mathbb R/\mathbb Z$ as additive $U(1)$ and write $\bar x$ for the representative of $x\bmod n$ between $0$ and $n-1$. Whenever a residue occurs in an integer expression, use that representative. A bar chain is an integer combination of tuples, and a cycle is a chain with zero boundary. The unnormalized bar boundaries after taking trivial integral coefficients are

$$
\partial[x,y]=[y]-[\overline{x+y}]+[x],
\qquad
\partial[a,b,c]=[b,c]-[\overline{a+b},c]+[a,\overline{b+c}]-[a,b].
$$

The carry cocycle $\omega$ has numerator $W(a,b,c)=a\lfloor(b+c)/n\rfloor$, so $\omega=W/n\bmod\mathbb Z$. It generates $H^3(C_n;T)\cong \mathbb Z/n$. To see why, the carry $\gamma(b,c)=\lfloor(b+c)/n\rfloor$ satisfies $\gamma(b,c)+\gamma(\overline{b+c},d)=\gamma(c,d)+\gamma(b,\overline{c+d})$ by associativity of addition. Substitution gives $\delta W=0\pmod n$. The periodic resolution of the cyclic group, with trivial coefficients in $T$, gives $H^3(C_n;T)=T[n]$, the $n$ elements killed by multiplication by $n$. The boundary of $\sum_{j=0}^{n-1}[1,j,1]$ telescopes to zero, and its evaluation under $\omega$ is $1/n$. Thus $[\omega]$ has order $n$. A coboundary evaluates to zero on every cycle. If the carry numerator of a cycle is coprime to $n$, its evaluation takes distinct values on all $n$ classes. Reading its distinct triples therefore identifies the class. [Cyclic group cohomology](https://kskedlaya.org/cft/sec_cohom-cyclic.html) · [Explicit cocycle formulas, Huang, Wan and Ye](https://arxiv.org/abs/1703.03266)

## Exact order-five minimum

The general lower bound below gives $K(5)\ge 3$. The 3-chain

$$
[1,1,1]+[1,2,1]+[3,3,3]
$$

is a cycle in $C_5$. The first two boundaries sum to $[1,3]-[3,1]$, which cancels the third. The three carry weights are $0,0,3$. Evaluation on this cycle therefore identifies which of the five classes the cocycle represents. Its support gives $K(5)\le 3$.

An independent finite check constructs a collision with the zero cocycle for each of the $\binom{125}{2}=7{,}750$ unordered pairs. It solves two linear equations over $\mathbb F_5$ for a 2-cochain $\nu$, then verifies directly that the 3-cocycle $\omega-\delta(\nu/5)$ vanishes at the two entries. This cocycle still represents class $[\omega]\ne0$. The same checker verifies the signed cycle and rejects a modified triple in its place.

## General lower bound

Each sampled triple gives one addition relation. We use these relations to construct a cocycle that vanishes at every sampled entry, then bound its class using an integer determinant.

Fix a set $S$ of $k$ sample triples. Present a finitely generated abelian group $A$ on $X_x$ for residues $x\ne0$, with $X_0=0$. For each $(a,b,c)\in S$, impose only the relation $X_b+X_c=X_{\overline{b+c}}$. There is a homomorphism $f:A\to C_n$ sending $X_x$ to $x$. Let $e$ be the exponent of the torsion subgroup of $A$, with $e=1$ for trivial torsion. The homomorphism $ef$ kills the torsion subgroup. Lift it to a homomorphism $A\to\mathbb Z$ by choosing integer lifts of the images of a basis of the free quotient. If $y_x$ is the image of $X_x$ under this lift, there is an integer $q_x$ with $y_x=e x-nq_x$.

In particular $q_0=0$. For each sampled triple the presentation relation gives

$$
q_b+q_c-q_{\overline{b+c}}
=e\lfloor(b+c)/n\rfloor.
$$

The 2-cochain with integer numerator $V(x,y)=-xq_y$ satisfies

$$
(\delta V)(a,b,c)\equiv a(q_b+q_c-q_{\overline{b+c}})\equiv eW(a,b,c)\pmod n
$$

on these triples. The first congruence uses $\overline{a+b}-b\equiv a\pmod n$. Thus $e\omega-\delta(V/n)$ represents $e[\omega]$ and has zero values on all of $S$. If $S$ determines the class, $e[\omega]=0$, so $n\mid e$.

Let $r$ be the rank of the integer matrix of the presentation relations. The product of its nonzero Smith invariant factors is $|\operatorname{Tor} A|$, and it divides every nonzero $r$-rowed square minor. Each relation row is a sum of two directed incidence rows, $(E_b-E_{\overline{b+c}})+(E_c-E_0)$, where $E_x$ is a coordinate row and $E_0=0$. A square matrix with such incidence rows restricted to any set of columns has determinant $0$ or $\pm 1$. To see this, expand a row with at most one nonzero entry and use induction. If all rows have two nonzero entries, all row sums vanish and the matrix is singular. Multilinearity now bounds the absolute value of each $r$-rowed square minor of the relation matrix by $2^r$. This includes rank zero with empty determinant $1$. Therefore

$$
n\le e\le |\operatorname{Tor} A|\le 2^r\le 2^k
$$

whenever $S$ determines the class.

## General upper bound

An addition chain starts at $1$ and appends sums of two previously reached integers. Use one that reaches $n+1$. Assign a 2-chain $Y_j$ to each reached integer, as follows.

$$
Y_1=0,\qquad Y_{u+v}=Y_u+Y_v+[\bar u,\bar v].
$$

The 2-chain boundary formula gives $\partial Y_j=j[1]-[\bar j]$ inductively. In particular $\partial Y_{n+1}=n[1]$. Define maps on the basis in dimensions one and two by

$$
s_1[x]=[1,x]-[x,1],\qquad
s_2[x,y]=[1,x,y]-[x,1,y]+[x,y,1].
$$

Substitution into the bar boundary gives $\partial s_2=-s_1\partial$. With $L([x])=x$, the carry numerator satisfies

$$
W(s_2[x,y])=\lfloor(x+y)/n\rfloor=L(\partial[x,y])/n.
$$

The two carry terms with coefficient $x$ cancel because swapping the last two carry inputs preserves their sum. For $Y=Y_{n+1}$ this gives $\partial s_2Y=-s_1(n[1])=0$ and $W(s_2Y)=L(n[1])/n=1$. The unit carry weight shows that the triples in the support of $s_2Y$ determine the class.

The binary addition chain uses $D$ doublings and $P-1$ increments by one. Each doubling contributes at most three triples. The first doubling contributes only one because the three signed terms for $s_2[1,1]$ coincide. Each increment contributes only one because $s_2[1,x]=[1,x,1]$. Combining equal triples can only decrease the support. The total support bound is $3D-2+(P-1)$, as claimed.

## Check the calculations

Run these commands from this directory with Python 3.9.6 or later. All three scripts use the standard library.

```sh
python3 check_order5.py
python3 check_addition_chain.py
python3 check_independent.py
```

The first checker constructs a collision for all 7,750 order-five pairs. The second checks the construction for orders 2 through 256. Pass a group order as an argument to print its triples and their coefficients. At order 1,000,000 the construction uses 62 distinct entries, while the lower bound requires at least 20. The third script independently checks the small-order minima, the construction and the algebra used in the lower bound. The argument above proves the bounds for all orders.

## Credits and related work

Yarden Sheffer posed the question and singled out degree three for cyclic groups. On Left to Solve, `@t1c1` is credited with the order-three statement and its proof. AJ Ghergich’s Math is Hard project developed this note with OpenAI Codex, using GPT-6.2 Sol for the order-five investigation and GPT-6.2 Astra at Max for an independent review of the proof. [Left to Solve order-three statement](https://github.com/lefttosolve2/open-math-agents/blob/bb555953540c33070225f9cdb7f6e241029faed7/statements/mo-478508.lean) · [Order-three proof](https://github.com/lefttosolve2/open-math-agents/blob/664330aaff0/proofs/mo-478508.lean)

Pervova and Petronio bounded presentation complexity using torsion and determinants. Babenko, Balacheff and Bulteau obtained logarithmic bounds for the number of triangles in a complex presenting a cyclic group. Arhancet studied how many products of cocycle entries separate classes and how many factors occur in those products. Here the cost is the number of distinct entries that must be read. [Pervova and Petronio, Theorem 2.2](https://arxiv.org/pdf/math/0412187) · [Babenko, Balacheff and Bulteau, Theorem 4.1](https://arxiv.org/pdf/1501.01173#page=20) · [Arhancet, §5](https://hexagonmath.org/pdf/2611.00592v1#page=27)
