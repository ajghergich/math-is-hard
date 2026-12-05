# Almost every prime has many representations in OEIS A337121

Can you make every prime from 7 onward by adding two smaller odd primes and subtracting the largest odd prime factor of their difference? Lei Zhou posed this question in 2020. For example, $31=23+13-5$. The difference $23-13=10$ has largest odd prime factor 5. If the difference is a power of two, the rule says to subtract 1. [Zhou’s conjecture and sequence A337121](https://oeis.org/A337121)

**Result.** Among the first $N$ primes, the fraction with at least ten different representations tends to 100% as $N$ grows. The same holds for any fixed number in place of ten. The estimate still allows infinitely many primes with none. Zhou’s conjecture remains open.

## How small is the exceptional set?

Let $p_n$ be the $n$-th prime and $a(n)$ the number of pairs counted by A337121, starting at $n=4$. Each pair consists of odd primes $q\lt P\lt p_n$. Write $M(P-q)$ for the factor specified above. The pair counts if $P+q=p_n+M(P-q)$.

There is a constant $b\gt 0$ such that for every fixed $A\gt 0$ and all sufficiently large $Y$,

```math
\#\left\{n\ge 4 : p_n\le Y,\quad a(n)<\frac{b\,p_n}{(\log p_n)^3}\right\}
\ \le\ C_A\,\frac{Y}{(\log Y)^{A+1}}.
```

The left side counts primes $p_n$ from 7 through $Y$ with fewer than $b p_n/(\log p_n)^3$ representations. Here $\log$ is the natural logarithm. The constant $C_A$ and the starting value of $Y$ can depend on $A$. The same $b$ works for every $A$.

## Choose a difference with a known prime factor

Look for a pair whose difference is twice an odd prime $m$. Then the factor to subtract is exactly $m$. For a target prime $p$ and a smaller prime $q$, solving $P-q=2m$ and $P+q=p+m$ gives

```math
m=p-2q,\qquad P=2p-3q=q+2m.
```

Thus we can count pairs by asking how often $q$, $p-2q$ and $2p-3q$ are all prime. Different values of $q$ give different pairs. To keep all three numbers in range, take $X\gt 24$ and use the intervals

```math
I=(X,6X/5],\qquad J=(5X/12,11X/24].
```

For $p\in I$ and $q\in J$ we have $p/3\lt q\lt p/2$ and $m\gt X/12\gt 2$. Consequently $m\lt q\lt P\lt p$. Every prime triple counted in this box gives a representation of $p$.

## Count the pairs for individual primes

A large total number of pairs could come from a small number of primes. To bound how often the count falls short, we also count two pairs with the same target prime.

Give each prime $v$ weight $\lambda(v)=\log v$ and give every other integer weight zero. For each integer $p\in I$, the weighted count is

```math
R(p)=\sum_{q\in J\cap\mathbb Z}\lambda(q)\lambda(p-2q)\lambda(2p-3q).
```

For $j=0,1,2$ we sum $\lambda(p)R(p)^j$ over $p$. At $j=0$ the summand is simply $\lambda(p)$. At $j=2$, expanding the square introduces two choices $q_1,q_2$, each paired with the same $p$.

We use James Leng’s count for systems of linear forms in primes. In $d$ variables it gives the volume of the box where the forms are positive, times a product of factors for the individual primes, with error $O_A(X^d/(\log X)^A)$. This holds for our fixed forms when their coefficient vectors are pairwise nonproportional. For real $A\gt 0$, use the theorem with integer exponent $\lceil A\rceil$. [Leng, Theorem 5, equation (1.1)](https://arxiv.org/pdf/2312.10772v5#page=6)

Here the variables are $p,q_1,\ldots,q_j$. The forms are $p$ and, for each $i$, the three expressions $q_i,p-2q_i,2p-3q_i$. Their coefficient vectors in coordinates $(p,q_i)$ are $(0,1),(1,-2),(2,-3)$. These point in different directions, and only the $i$-th triple involves $q_i$. None is proportional to the vector for $p$. The forms are positive on the box $I\times J^j$, which lies in $[-N,N]^{j+1}$ for $N=\lceil2X\rceil$.

Leng’s weights also count powers of primes. Removing higher powers costs $O(X^{d-1/2}(\log X)^{t+1})$ for $t=1+3j$ forms in $d=1+j$ variables. Indeed, there are $O(\sqrt X\log X)$ such powers up to a constant times $X$. For each power, fixing all but one variable with nonzero coefficient leaves at most one choice for the last. Each product of weights is $O((\log X)^t)$. Changing which faces of the box are included costs $O(X^{d-1}(\log X)^t)$. Both changes fit within the stated error for each fixed $A$.

For a prime $\ell$, its factor in Leng’s formula is the fraction of residue tuples on which every form is nonzero modulo $\ell$, divided by $(1-1/\ell)^t$. First require $p\ne0$ modulo $\ell$. For each $i$ put $z=q_i/p$ modulo $\ell$. The three expressions to keep nonzero are $z$, $1-2z$ and $2-3z$. The allowed fraction $h_\ell$ is $1/2$ at $\ell=2$ and $1/3$ at $\ell=3$. At every prime $\ell\ge5$ the excluded residues $0,1/2,2/3$ are distinct, so $h_\ell=1-3/\ell$.

For each nonzero $p$ modulo $\ell$, the choices of $q_i$ are independent. Across all residue tuples, the surviving fraction is therefore $(1-1/\ell)h_\ell^j$. After normalization, the product over primes is $\mathfrak S^j$, where

```math
\mathfrak S=\prod_{\ell\ \mathrm{prime}}\frac{h_\ell}{(1-1/\ell)^3}>0.
```

Each factor is positive, and the factors for $\ell\ge5$ are $1+O(\ell^{-2})$, so the product converges to a positive number. Write $\mu=\mathfrak S|J|=\mathfrak SX/24$, where $|J|$ denotes interval length. The three counts now give

```math
\sum_{p\in I\cap\mathbb Z}\lambda(p)R(p)^j
=|I|\mu^j+O_A\!\left(\frac{X^{j+1}}{(\log X)^A}\right).
```

Expand $(R(p)-\mu)^2$ and insert these three estimates. The main terms cancel, leaving

```math
\sum_{p\in I\cap\mathbb Z}\lambda(p)(R(p)-\mu)^2
=O_A\!\left(\frac{X^3}{(\log X)^A}\right).
```

Every prime with $R(p)\lt \mu/2$ contributes at least $(\log X)(\mu/2)^2$ to this last sum. There are therefore $O_A(X/(\log X)^{A+1})$ such primes in $I$. For every other prime, each pair has weight at most $(\log p)^3$. Dividing $R(p)\ge\mathfrak SX/48$ by that weight and using $X\ge5p/6$ gives the claimed lower bound with $b=5\mathfrak S/288$.

To count up to $Y$, take consecutive intervals of the form $(X,6X/5]$ downwards from $Y$ while $X\ge\sqrt Y$. Their lower endpoints sum to $O(Y)$, and $\log X\ge(\log Y)/2$ on all of them. The remaining primes lie below $(6/5)\sqrt Y$ and fit within the same bound. The prime number theorem gives about $Y/\log Y$ primes up to $Y$. Thus the exceptional fraction tends to zero. Taking $Y=p_N$ gives the claim for the first $N$ primes, since $b p/(\log p)^3$ grows without bound.

Tao and Teräväinen’s earlier count also gives density one, with a weaker error involving $\log\log Y$. Ford, Green, Konyagin and Tao used a similar squared-deviation argument for a different prime pattern. The application here comes from the choice $P-q=2m$ in Zhou’s representation. [Tao and Teräväinen, Theorem 1.6](https://arxiv.org/pdf/2107.02158#page=5) · [Ford, Green, Konyagin and Tao, Section 7](https://annals.math.princeton.edu/wp-content/uploads/annals-v183-n3-p04-p.pdf#page=28)
