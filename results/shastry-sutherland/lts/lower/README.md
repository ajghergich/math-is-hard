# A redistributed triplet-count certificate for the Shastry–Sutherland dimer phase

The claimed enclosure is **$32753/50000 \le g_d \le 1$**. The new calculation concerns only the lower endpoint. It allows degeneracy of the dimer state and leaves the exact transition open. The normalization is spin $1/2$, dimer exchange one, and nearest-neighbor exchange $g$.

Run `python -I run.py` in the standard Physics sandbox with Python 3.12 and the pinned NumPy. No file, network access or saved factor is needed. The three data strings contain signed integers. The program proposes the low modes, changes of basis and matrix factors afresh on one thread. A proposal can cause failure. Acceptance requires exact identities and positive residual margins for the full spaces below. The last line is the rational interval. The optional `--audit-only` stops after the exact operator checks and gives no interval.

## 1. What the finite test implies

On $N$ sites write $P_{ij}=3I/4+\mathbf S_i\cdot\mathbf S_j$ for the projector onto the triplet of a dimer. Let $D$ be their sum and $S$ the sum of the $2N$ nearest-neighbor spin products. Then $D+gS=H(g)+3NI/8$. There are $N/2$ dimers. A square plaquette with a diagonal contributes its four edges exactly once. Their sum is the total spin of the dimer dotted with the sum of the two other spins, so the product of singlets is annihilated by both $D$ and $S$.

Use the exact parameters

$$
 b=6523/10000,\qquad t=138/32753,\qquad \delta=2t=276/32753,\qquad h=1/20.
$$

Take two nine-dimer patches $A,B$ related by a quarter turn. Six dimers coincide. Write $N_i$ for the sum of triplet projectors on patch $i$. Section 4 redistributes two local operators while preserving their sum over the lattice. For those modified operators we check

$$
 K^\prime_A+K^\prime_B \succeq (t/9)(N_A+N_B).
 \tag{1}
$$

This counts shared dimers twice. One exterior triplet gives the uniform consequence $\delta/18$ on the complement of the common vacuum. The proof uses the whole count in (1).

Sum (1) over even translations and the eight point actions in Section 2. Each dimer occurs 36 times per patch, hence 72 times in the pair. The check with 48 occurrences in `verify_pair_geometry` is for the **distinct** dimers of the union only. The left side sums to $8(D+bS)$. Therefore $8(D+bS)\succeq8tD$ and

$$
 D+\frac{b}{1-t} S \succeq 0,\qquad \frac{b}{1-t}=\frac{32753}{50000}.
$$

The pair has coordinate spans six, so this argument applies on every even periodic rectangle with both periods at least eight. Periodizing a box or adjusting its sides to even length changes only a boundary strip. Each missing or added exchange has norm at most $3/4$ times its coupling and the degree is bounded. Extra sites can first be added with zero interactions. The energy difference per site vanishes, giving $e_0(32753/50000)=-3/8$ in the thermodynamic limit. Equality also holds at zero. Concavity and the singlet trial energy give equality in between. For $g>1$ the Néel product gives $1/8-g/2<-3/8$, because each diagonal joins equal spins and each edge joins opposite spins. This gives the allowed one-sided upper endpoint 1.

## 2. Exact patch and cancellation

Use the nine anchors `STAR` in code order. A plaquette with $x+y$ odd joins $(x,y)$ to $(x+1,y+1)$ for even $x$, and $(x,y+1)$ to $(x+1,y)$ for odd $x$. The two endpoints in this order are consecutive bits. Use $R(x,y)=(1-y,x)$ and $G(x,y)=(y-1,x+1)$. The eight actions are $R^k,R^kG$ for $0\le k<4$ modulo even translations. They preserve the bond pattern, and precomposition by $R$ permutes the action classes. The second patch is $R A$.

The real word $X^x Z^z$ uses bit masks, with $Z$ acting first. On two sites the spin product is $(XX+ZZ-(XZ)(XZ))/4$. Decode 627 integer seeds, apply the four spatial stabilizers of the ordered site set as permutations and permute the three Cartesian axes. All three nonidentity tag counts are even. The sign for changing the number of $XZ$ tags from $d$ to $d'$ is $(-1)^{(d+d')/2}$, since $XZ=-iY$. Divide by 15,728,640,000. All collisions must agree. Call the resulting 11,296-term polynomial $P$. The checker computes its commutators with total $X,Z$, verifies Hermiticity and spatial symmetry, and applies the words to the product of singlets in a Bell basis. It sums the translated word classes exactly. The result per patch is $4(D+bS)$, with one constant and three tags on each of two dimer and eight edge classes.

Let $L$ list, in increasing bit order, the indices $i$ such that $R A_i\in A$. Let $L'$ list their rotated indices in $A$ in the **same order**. Both contain six intact dimers. For the operator $O$ below define

$$
 K=P+\frac14\sum_{\pi\in\mathcal H}\pi\bigl(O_L-O_{L'}\bigr)\pi^{-1},
$$

where $\mathcal H$ is the four-element spatial stabilizer. The signed multiset of **ordered** supports in the eight actions of these four terms is zero modulo even translations. This is checked before using $O$. Thus the auxiliary terms cancel, including in the rotated patch. Conjugating by $\pi$ multiplies a character ket by its sign. In a diagonal character block the two signs cancel, so `overlap_block` uses the unaveraged difference there. The average kills the off-character blocks. Global bit complement is also a symmetry, as a spin rotation up to a phase.

## 3. Compact integer operator

The streams in `run.py` use Base85 over LZMA bytes. Unpack bits most significant first within each byte, low bit plane first across the list, and invert the signed zigzag map. The checker verifies lengths, hashes, zero padding and complete consumption. Hashes check data integrity only.

The overlap is defined by its own integer coefficients. In `reflection_paths`, couple the exchanged dimer pairs first in bit order $(2,3,6,7,8,9,11,10)$, then $(4,5)$ and $(0,1)$. The reflection swaps bits $(0,1),(2,6),(3,7),(8,11),(9,10)$. Each exchanged pair uses singlet-singlet, the two signed combinations of singlet-triplet and triplet-singlet, and triplet-triplet of spins $s=0,1,2$ and parity $(-1)^s$. A flipped singlet changes sign. In divided powers $F^k/k!$ of the lowering operator, a highest vector of spin $a+b-r$ has coefficients for the $(k,r-k)$ products satisfying

$$
 c_{k+1}/c_k=-(2b-r+k+1)/(2a-k).
$$

This cancels raising. Clear denominators and divide by the common integer gcd. Omit the all-singlet path and use spins 0 through 4, setting other blocks to zero. The five matrices $A_s$ of highest columns have 131, 297, 275, 154 and 54 columns. The program checks raising, reflection, orthogonality and nonzero norms. Write $n_i$ for a squared column norm.

For same-parity upper triangles in row order take the 52,383 integers $z_{ij}$. With $Q=62\,914\,560\,000$, set
$M_{ij}=\operatorname{nearest}(z_{ij}(Q/2^{15})/\sqrt{n_i n_j})$,
with ties away from zero. Use integer square roots, reflect the triangle, and set opposite-parity entries to zero. If $A_{s,k}=F^k A_s/k!$, the contribution at magnetization $s-k$ is

$$
 \frac{A_{s,k}M_s A_{s,k}^{T}}{Q\binom{2s}{k}}.
$$

The binomial is the squared ladder normalization. The common denominator is $840Q$. The checker verifies symmetry, commutation with every raising map on all 13 magnetic levels, and annihilation of the six-dimer vacuum. Hermiticity supplies lowering. These tests make $K$ spin invariant and give its exact singlet kernel vector. There is no approximation allowance for changing the coefficients of an earlier operator. All tests concern this particular integer operator.

## 4. Full local lower estimate

All 18-spin multiplets have integer spin, so each occurs at magnetization zero. There the two generators of $\mathcal H$ and bit complement give eight real characters. For each orbit, keep one signed ket for every character trivial on its stabilizer. The matrix $U$ has these unnormalized kets as columns. Their squared norms are the orbit sizes, from 1 to 8. The checker counts dimensions by traces, verifies disjoint supports and signs within each block, pairwise orthogonality across blocks, and total dimension $\binom{18}{9}=48\,620$. For $P$, symmetry allows one input representative times its orbit size. For the overlap, sum both signed kets explicitly at fixed exterior bits. The resulting exact matrix is $U^TKU$.

Inverse iteration, spin splitting and small eigenproblems only propose a frame $W$. To save work, the trial Casimir acts on signed orbits. Each later spin residual uses the full magnetic-zero basis. We orient each proposed column by its first largest absolute entry. Early inverse applications use single precision. The last iterations and angular decomposition use binary64. These choices and the sign convention affect proposals only. All acceptance tests use integer, rational or binary64 arithmetic. After rounding to dyadics of denominator $2^{44}$ and exact vacuum removal, the program checks the following congruence on **every** orbit block, with $Q_0$ the normalized vacuum projector and $\mu=2^{-21}$.

$$
 U^T\big[K+Q_0+WW^T-(h+\mu)I\big]U .
$$

The residual test in Section 6 adds back a cushion $\mu\min_i (U^TU)_{ii}$, no larger than the subtracted diagonal. Each block also checks the exact kernel and $Q_0 W=0$. Thus $K\succeq h(I-Q_0)-WW^T$ at magnetization zero. This includes the full complement of the proposed modes.

For each column $w_i$ labeled $s$, project to the true spin-$s$ subspace. The residual of $S^-S^+-s(s+1)I$ is computed with integers, since the Casimir is $S^-S^+$ at magnetization zero. Divide its norm by the least $|r(r+1)-s(s+1)|$ over $r\ne s$, $0\le r\le9$. The root sum of squared bounds encloses the operator error $E$ of the frame. Within each fixed character and spin, orthogonal projection contracts the frame, and different projected groups are orthogonal. If $d$ is the largest absolute Gram row sum bound of the unprojected groups, the projected frame $X$ has norm at most $\sqrt d$. Consequently

$$
 \|WW^T-XX^T\|\le E(2\sqrt d+E), \qquad h'=h-E(2\sqrt d+E)
$$

with upward roots for the loss. The projected columns remain orthogonal to the vacuum. Spin invariance repeats each resulting multiplicity matrix at every magnetic level, using normalized ladders. Include one vacuum column with squared weight $h'$ and call the extended frame $A_i$. This proves $K_i\succeq h'I-A_iA_i^T$. Work first in common coordinates on $A$, and write $A_*$ for the extended frame there.

### Redistribution of the two lower estimates

All matrices in this paragraph act within a given spin and in the same way at every magnetic level. Let $M_0,M_1$ have identity on the vacuum and on the unselected multiplicities, with no mixing of these with the selected indices. Their remaining blocks are dyadic. Put

$$
 H_i=M_iM_i^T,\qquad E_*=\operatorname{blockdiag}_{\chi}(H_0+H_1-2I).
$$

Here $\chi$ denotes the **two spatial signs**. Bit complement has a constant sign at fixed spin and magnetic number zero, as the checker also verifies on each selected set. The program checks $E_*\succeq0$ by exact diagonal dominance with nonnegative diagonal. Define

$$
 \Delta_0=A_*(I-H_0+E_*)A_*^T,\qquad
 \Delta_1=A_*(I-H_1)A_*^T .
$$

Use $K^\prime_A=K+\Delta_0$ and let $K^\prime_B$ be the rotated copy of $K+\Delta_1$. Both changes annihilate the vacuum. Their total contribution in the orbit sum is zero. Indeed, `transport` verifies equality of the multisets of ordered supports after precomposition with each stabilizer element on either patch. We may average each change over these elements before summing. The stabilizer acts on the frame columns by their spatial characters, since it commutes with spin projection and spin raising. Averaging a matrix element multiplies it by the mean product of the two characters, zero unless they agree. The surviving coefficient sum is $2I-\operatorname{blockdiag}_{\chi}(H_0+H_1)+E_*=0$.

Since $A_*E_*A_*^T\succeq0$, each modified lower estimate is $h'I-F_iF_i^T$, with $F_A=A_* M_0$ and $F_B$ the rotated copy of $A_* M_1$. We extend the estimates and their frames by the identity on the three spectator dimers.

### How the program obtains and checks the transfer

Within a spin, take the specified prefix of each character in `takes`, excluding the vacuum. On this ordered selection decode `MIX_DATA` by signed bit planes like the overlap. Its 21,332 integers have scale $2^{-15}$. In row order of the upper triangle, read the first proposed symmetric correction where the first spatial signs match. Read the second where only the first sign differs. For matching characters the second is the negative of the first. Other entries are zero. Add $(1+2^{-18})I$ to each correction. Propose its lower Cholesky factor and round it to multiples of $2^{-26}$.

The proof uses the **actual rounded matrices** as $M_i$, regardless of the quality of these proposals. It tests reflection commutation exactly and checks $E_*$ from the two exact integer Grams. With $n\le160$ selected columns, each scaled entry below $2^{27}$ in absolute value, even $2n\,2^{54}+2^{53}<2^{63}$. This covers all dot products, both Grams and the subtraction. Row sums and diagonal tests use Python integers. Neither the input corrections nor a proposed Cholesky identity need be trusted.

## 5. The pair metric and cross comparison

In a product of dimer eigenbases let $n,p,r$ count triplets on the shared six, left three and right three dimers. Put

$$
 B=2h'I-(t/9)(N_A+N_B),\qquad B(n,p,r)=2h'-t(2n+p+r)/9.
$$

The checker verifies $h'>t$ and every inverse weight exactly. The two vacuum times spectator-vacuum columns together saturate $B$ on the joint vacuum. All other exact columns are orthogonal to it, and $B$ preserves its complement. Remove just those two columns, one from each side. On the complement, (1) follows if the matrix below is positive, by applying the singular norm criterion to $B^{-1/2}[F_A\ F_B]$.

$$
 I-[F_A\ F_B]^T B^{-1}[F_A\ F_B]
 =\begin{pmatrix}D_A&-C\\-C^T&D_B\end{pmatrix}.
$$

Here $D_i=I-F_i^TB^{-1}F_i$ and $C=F_A^TB^{-1}F_B$. Compute the diagonal blocks separately in local spin, local reflection sign and spectator count. Repeated spectator channels give identities. For each small block, propose a square matrix $T_i$ and verify $T_i^TD_iT_i\succ I$ as described below. This implies invertibility. It now suffices that $\|T_A^T C T_B\|<1$ by Cauchy–Schwarz.

For clarity, the spin reduction of this comparison works as follows.

1. Match the shared sites in physical order, preserving endpoint signs. Split each wing and the shared sites into ordered dimer singlet/triplet trees. Couple the next dimer along all allowed spin paths, including their multiplicities. Keep the triplet count on each path. The normalized coefficients come from rational divided-power coordinates with squared norm $\binom{2j}{j-m}$ at magnetic level $m$ of spin $j$. The functions for these coordinates use doubled labels. `spin_coupling` solves the highest-weight recurrence in increasing magnetic order and lowers to the requested level.
2. Write $j,e,f$ for the shared, left and right spins. A left mode couples $(j,e)$ to $s$ and then adds spectator $f$. A right mode couples $(j,f)$ to $v$ and then adds $e$. Contract the shared multiplicity in the same order, multiply by $B(n,p,r)^{-1}$ and the overlap of $((j,e)s,f)J$ with $((j,f)v,e)J$. `spin_recoupling` computes this scalar at magnetic level $J$ by summing products of normalized coefficients. It is independent of the magnetic level by spin invariance. The transpose in `parity_matrix` places the internal left multiplicity on the right spectator axis and conversely. Same-side contractions have identical trees and need no recoupling.
3. The two involutions checked by `reflection_data` agree on all shared sites. Thus they define one reflection on the union. Each permutes complete dimers. The reflection commutes with triplet counts, both modified operators and the Gram comparison. Its local signs follow from the character basis and the checked commutation of each $M_i$ with those signs. The two vacuum signs are $+1,-1$. Each wing exchanges its first two dimers without endpoint reversal. The left wing also reverses the last dimer, with a minus sign there only on a singlet.
4. For one triplet in the exchanged pair take normalized sums and differences of the two paths. For two triplets the sign is $(-1)^{j_{12}}$, since the antisymmetric part of $1\otimes1$ has spin one and the spin-zero and spin-two parts are symmetric. Two singlets are symmetric. The product of a local sign and the other wing's sign gives the union sign. The exact comparison has zero blocks between opposite total signs. Only rectangular blocks of matching signs need a cross test. Each diagonal block acts identically over spectator paths of one count. A missing side gives cross norm zero.
5. In the reference run the multiplicities including the vacuum were $(265,562,467,219,58,7,1)$ for local spins zero through 6. The spectator multiplicities are $(5,9,5,1)$. Each pair of spins $s,f$ contributes once per copy to every $J$ from $|s-f|$ through $s+f$. After one vacuum deletion per side there are 80,593 columns per side, counted once per magnetic multiplet. The program verifies the partition and tests all 19 nonempty cross blocks up to $J=9$. Higher physical spins have no deficit columns. It derives the dimensions from the actual proposals in every run.

## 6. Error enclosures

Use IEEE binary64 round to nearest, $u=2^{-53}$ and $\gamma_k=ku/(1-ku)$. The arithmetic assumption for a length-$k$ dot product is absolute error at most $\gamma_{2k+2}\sum_i |x_i y_i|$, including ordinary reordering and fused products. No accuracy assumption is used for a proposed eigenvector, inverse or factor. Scalar budgets use `Fraction`, exact values of stored floats and upward integer square roots. Norms without subscripts are operator norms. Frobenius norms bound operator norms. A measured sum of $k$ squares is divided by $1-\gamma_{2k+2}$ to get an upper bound. Dot bounds follow by Cauchy–Schwarz. Decimal estimates in the trace are diagnostic. The final comparisons use rational bounds, including the comparison to one.

**Integer range.** The raising and lowering maps bound partial sums by the number of spins times the largest input. In the path generator there are at most five products, each below $2^{20+10+16}$ in magnitude. The norm and orthogonality checks use at most 924 terms of magnitude below $2^{32}$. For $AMA^T$ the maximum absolute row sum $R$ of $A$ gives the checked bound $R^2\max|M|<2^{62}$. Recombine spin contributions in Python integers. A signed orbit entry receives at most $2\cdot8^2$ overlap terms and at most eight times the absolute Pauli sum. The program checks both bounds and rescaling before addition. Each integer block and denominator must fit exactly below $2^{53}$ for conversion. A raw vacuum has 512 nonzeros. Its orbit overlap vector has one-norm at most 512, and its orbit coordinates have magnitude at most one. In `freeze_modes` each term before subtraction is below $2^{52}$ since the rounded integers are below $2^{43}$. The program checks the later vacuum products, scaling and integer Casimir operations separately.

**Residual test.** The local and change-of-basis checks use the following formula. The final cross test uses the two-part residual described under panel storage. Given a symmetric stored center $M$, an entry error $a$, a proposed lower factor $L$ and a diagonal cushion $c$, truncate factor entries below $2^{-400}$. Check every lower tile, including diagonal tiles. Let $v$ bound the maximum squared factor row norm and $r$ be the largest observed absolute residual of $LL^T-M$ after truncation. The lower bound on the true target with cushion restored is

$$
 c-n\left[a+\gamma_{2n+2}v+
            (r+2^{-1075})/(1-u)\right]>0.
$$

The last term covers the final subtraction. An entry bound times order $n$ bounds the full operator norm. This is a verification of the actual truncated product and uses only $LL^T\succeq0$. Panel or dense factorization may supply $L$.

For the local center let $a_0$ bound the exact divided integer block, $v_0$ the vacuum entries, $w$ the maximum orbit size, $d_0$ the largest squared row norm bound of $U^TW$, and $k$ the frame width. For $\sigma=h+\mu$ and its rounded value $\hat\sigma$, the bounds are

$$
 e=u a_0+\gamma_{2k+2}d_0+w(|\hat\sigma-\sigma|+u|\hat\sigma|),\qquad
 a=e+\gamma_4(a_0+d_0+v_0+w\sigma+e).
$$

The vacuum fraction has a power-of-two denominator. `gram_dominators` adds the dot bound to every absolute Gram entry before summing.

**Spin coordinates.** Nine orthogonal dimer stages each have at most four nonzeros per row and column. Individual signed roots are rounded on the $2^{-52}$ grid, so coefficient error has norm at most $8u$. The absolute stage matrix has norm at most two by its row and column sums. Arithmetic adds at most $\gamma_5(2+8u)$. For the final coupling at fixed local spin, each row combines at most seven entries with disjoint supports. The corresponding bounds are $2\sqrt7 u$ and $\gamma_8(1+2\sqrt7 u)$. Each stage fits $\gamma_{32}$. The extra sum and difference on disjoint exchanged paths is orthogonal. Each two-entry row uses a rounded root and one sum and product. Its operator error fits $\gamma_{32}$ by the same bounds. The product of these stage bounds is covered by $\gamma_{1536}$. For the stored magnetic-zero frame $Z$ the checker charges $\gamma_{1536}\|Z\|_F+2^{-290}$ including cutoffs. It adds the spin projection error and the vacuum square-root radius times $\sqrt{512}$. At magnetic number zero the final coupling to each declared spin is a contraction, even on imperfect input columns. The multiplicity error extends with the same operator norm over all magnetic levels and spectator identities.

**Multiplying by the transfer.** The mode index within a fixed spin is independent of the angular transform. The program multiplies this index by $M_i$ after obtaining the components, or by $M_i^T$ when modes index rows. Let $\lambda$ be an upward square root of the largest absolute row sum of $H_i$, including an identity bound. Multiply the exact frame norm and preceding operator error by $\lambda$. For a transformed channel $a$, let $k_a$ be its number of selected rows, $f_a$ a Frobenius bound before multiplying and $d_a$ the exact squared Frobenius norm of the selected factor. The dot-product bound gives an additional frame error at most

$$
 \left(\sum_a\gamma_{2k_a+2}^2 d_a f_a^2\right)^{1/2}+2^{-300}.
$$

Indeed each block is bounded using the product of two absolute Frobenius norms and the blocks are disjoint. The program recomputes post-transfer Frobenius bounds for subsequent contractions.

**Metric products.** Let $e_i$ be these frame errors, $U_i$ exact frame norm bounds, and $m=\max B^{-1}$. The frame contributions to the same-side and cross errors are respectively $m e_i(2U_i+e_i)$ and $m[e_A(U_B+e_B)+U_Ae_B]$. For the same side, a channel matrix $Y$ contributes a weighted Gram with exact weight $w$, rounded weight $\hat w$, inner length $k$ and at most $q$ summed channels. Include
$(\gamma_{2k+2q+12}w+2|\hat w-w|)\|Y\|_F^2$
per channel, plus $\gamma_{2q+12}\sqrt n$ for the starting identity. Double this sum to cover symmetric copying. These bounds follow by applying the dot bound, scalar rounding and summation bounds to absolute products.

For a cross subblock, sum the products of the two channel Frobenius bounds over all shared classes, even for a rounded zero coupling. Let $d$ bound the dot lengths and $q$ bound the number of shared classes. Each recoupling is enclosed with absolute radius below $2^{-50}$ by summing signed upward roots on the $2^{-80}$ grid and accounting for the final dyadic rounding. The reciprocal and product rounding together with this error cost less than $2^{-49}$ times the inverse weight. Multiply each measured nonnegative sum by

$$
 m\,[\gamma_{2d+4(q+1)+14}+2^{-48}]/(1-\gamma_{2q+4}).
$$

The denominator covers rounding in the bound itself. The numerator covers the dot, weight and accumulation with room for their products. Take the root sum of squares over disjoint subblocks.

**Directed change of basis.** If $D_0$ is a symmetric same-side center and $a$ bounds its operator error, zero entries smaller than $T=2^{-280}$ in magnitude. Round $a+nT$ up and subtract it from each diagonal with downward rounding. This gives $D_-\preceq D_i$. For each proposed $T_i$ clip at the same threshold, enclose the two multiplications in $T_i^TD_-T_i$ by
$2\gamma_{4n+6}\|T_i\|_F^2\|D_-\|_F$
including symmetric copying, and subtract this radius, one and a cushion $2^{-22}$. Include conversion and subtraction error in the residual test. A pass proves $T_i^TD_iT_i\succ I$. An upper bound for $\|T_i\|^2$ comes from the maximum absolute Gram row sum divided by $1-\gamma_{n+2}$ plus $n\gamma_{2n+2}\|T_i\|_F^2$.

Multiply the raw cross error, including its cutoff cost $\sqrt{\#C}\,T$ for the number of entries $\#C$, by the two change-of-basis norm bounds. Add the root sum of squared arithmetic bounds
$\gamma_{2a+2b+4}\|T_A\|_F\|T_B\|_F\|C_{\rm sub}\|_F$
over subblocks with mode orders $a,b$, and a final cutoff cost $\sqrt{\#C}\,2^{-400}$. Call the resulting radius $\eta$ and the stored transformed cross matrix $Y$. With $\rho=1-\eta>0$, check $\rho^2I-Y^TY$ by the residual test with cushion $2^{-20}$, using the smaller side for the Gram order. Dot errors use the largest column square bound. The rounded diagonal shift and final addition have separate conversion and relative error allowances. With verified reserve $v>0$ the true norm is at most $\sqrt{\rho^2-v}+\eta$, checked strictly below one with upward roots.

**Panel storage.** In `panel_schur`, $Y$ has $m\ge n$ after transposition if needed. The center for column panel $[i,j)$ and rows $[i,n)$ uses only unconsumed columns of $Y$. Before overwriting them, compute the lower tile, mirror its diagonal block and keep the result. The checker bounds column norms before any writes and checks strides to prevent overlap. The first $n$ rows of retired columns now hold the proposed triangular factor. Future entries above the diagonal are zero. For a lower entry in this panel, write $P,Q$ for the exact dot products of the clipped rows in columns before $i$ and in $[i,j)$ respectively. The completed row has zero entries from $j$ onward. With hats for computed products and $M$ the stored center, form

$$
 b_0=\mathrm{fl}(M-\widehat P),\qquad r_0=\mathrm{fl}(\widehat Q-b_0).
$$

Store $b_0$ before making the proposal. Use its actual value in both the proposal and the second subtraction. Let $B_0,R_0$ be the largest magnitudes of these two computed arrays and let $v$ bound the largest squared completed row norm. Since $\gamma_{2i+2}+\gamma_{2(j-i)+2}\le\gamma_{2n+4}$, the total dot error is at most $\gamma_{2n+4}v$. Reversing the two rounded subtractions gives

$$
 |P+Q-M|\le \gamma_{2n+4}v+
      (R_0+u B_0+2^{-1074})/(1-u).
$$

This uses $2^{-1075}$ twice for possible subnormal subtraction. The checker tests every lower-triangular entry, and later writes preserve those entries even when they set storage above the diagonal to zero. The verified reserve is the cushion minus $n$ times the sum of the center entry error and this bound.

**Range of the arithmetic.** A stored nonzero frame input lies on a grid no finer than $2^{-212}$, including the vacuum root. Ten spin stages give at worst $2^{-732}$. The parity transform on clipped entries uses the $2^{-504}$ grid. The transfer product after clipping uses the $2^{-478}$ grid. Each discarded Frobenius tail is bounded by $\sqrt{48620\cdot 2^{15}}\,2^{-400}<2^{-300}$. With the $2^{-400}$ cutoff, factors and dot operands have grid $2^{-452}$, so products have grid $2^{-904}$. A nonzero cross weight has magnitude at least $2^{-53}$, from the recoupling grid and $B<2$. Its grid is at worst $2^{-105}$. Weighted dot terms therefore remain on a $2^{-1009}$ grid. The two kinds of change-of-basis triple products use three $2^{-332}$ grids and stay on $2^{-996}$. These grids keep nonzero products and partial sums normal. Bounds on frame norm ($2^{16}$), inverse weights ($2^{30}$), change-of-basis entries ($2^{20}$), factors ($2^{32}$) and dimensions leave ample exponent range. The subtraction in the residual test explicitly allows subnormal rounding. All proposal errors must pass the same independent tests.

## Sources and scope

The [problem and normalization](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary) define the thermodynamic target. The nine-dimer patch follows Lauri Lehtinen's [STAR_9](https://github.com/lefttosolve2/open-math-agents/pull/228728). Earlier work by ajghergich supplied [additional directions](https://github.com/lefttosolve2/open-math-agents/pull/232306), the [whole overlap](https://github.com/lefttosolve2/open-math-agents/pull/240507) and an [earlier pair calculation](https://github.com/lefttosolve2/open-math-agents/pull/262576). The two-copy geometry and sparse spin tree follow [enjoymoon-busdriver](https://github.com/lefttosolve2/open-math-agents/pull/258009). A [separate compact calculation](https://github.com/lefttosolve2/open-math-agents/pull/324850) illustrates path symmetries and compressed integer data. Here the reflection basis defines a new overlap. A count-dependent metric, a redistribution between placements, a reflection split and an in-place Schur check handle the pair. GPT-6.3 Astra assisted with the construction and checks. The enclosure depends on the mathematical reduction and arithmetic bounds above as well as the successful execution.
