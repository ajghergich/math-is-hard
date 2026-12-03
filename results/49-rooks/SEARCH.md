# Exhaustive search at a limit of 25 distances

Let $p(r)$ be the column of the rook in row $r$. A board is a permutation of the column numbers 0 through 48. For rows $r\ne s$, use the squared Euclidean distance $(r-s)^2+(p(r)-p(s))^2$. Each distance is positive, and squaring preserves equality of distances. The search asks whether any such permutation has at most 25 different squared distances. The search tests below use exact integers.

## Why the case split covers all boards

Use $N=49$ and $L=N-1=48$. Reflect the columns if needed so the rook in row $L$ has a larger column than the rook in row 0. Subtract the first rook’s column from every column. The endpoints now have relative columns 0 and $g$, with $1\le g\le L$. Let $t$ be the column in the middle row. The span of all columns must be $L$, so $g-L\le t\le L$, with $t\ne 0,g$. The transformation $(r,y)\mapsto(L-r,g-y)$ preserves the endpoints and every distance. It sends $t$ to $g-t$. Thus some form of every board has $2t\le g$.

Before the half-turn condition, there are $95-g$ allowed values of $t$ for each $g$. The map $t\mapsto g-t$ pairs them. It fixes one value when $g$ is even. The count retained is $\lfloor(96-g)/2\rfloor$, or $48-\lceil g/2\rceil$. Number these cases from 0, in increasing order of $g$ and then $t$. The code calls each number a *rank*. There are $2(47+46+\cdots+24)=1{,}704$ ranks. The first 1,680 have $g\le47$. In the last 24, $g=48$, so the endpoint rooks occupy opposite corners and $t$ runs from 1 to 24. [Ranked search source](search/checker.cpp)

After the reflection, the opposite-corner boards have $p(0)=0$ and $p(48)=48$. The corner program fixes $p(1)=a$ and $p(47)=b$, for $1\le a,b\le47$. It uses one case, or *shard*, per ordered pair. Shard $47(a-1)+(b-1)$ is empty if $a=b$. Each of the other $47\cdot46=2{,}162$ shards has $45!$ possible completions before pruning. Together they cover all $47!$ boards with those corners, including all 24 opposite-corner ranks. [Corner search source](search/corner_replay.cpp)

## How the ranked search rules out a case

Pin the rooks in rows 0, 48 and 24 from $(g,t)$. Try rows 1 and 47 next. At later steps, select an unfilled row or an unfilled column between the current extreme columns. These lines are compulsory. A final placement uses $N$ different integer columns in an interval of span at most $N-1$, so every column between its extremes is used. If the current extreme columns are $y_{\min},y_{\max}$, a new column belongs to $[y_{\max}-L,y_{\min}+L]$. For the selected line, the search tries the unoccupied coordinates in range, subject to the tests below. The line-selection rule only sets the order. Each possible full board specifies a unique choice for each line the program selects.

The program adds the distances from the new rook to the placed rooks. If the set of different distances grows beyond 25, the branch cannot succeed. It removes each newly added distance when it leaves that branch. The following tests give additional necessary conditions.

1. **A short partner for each row gap.** For each row gap $d$, some pair with row gap $d$ has column gap $e\le\max(d,\lfloor N/2\rfloor)$. For $d\le\lfloor N/2\rfloor$, take the rook in the middle column and a row at gap $d$ from it. One of the two directions fits on the board, and any column is within $\lfloor N/2\rfloor$ of the middle. For larger $d$, the $N-d$ pairs of rows at gap $d$ are disjoint. If every column gap were greater than $d$, the smaller endpoint in each pair would belong to a set of only $N-d-1$ columns. Their columns must all differ. To check the rule, the program allows a squared distance to count for any gap for which it has a short-partner representation $d^2+e^2$.
2. **Paths for a single partner.** The rows linked by gap $d$ form $d$ paths, each with $\lfloor N/d\rfloor$ or $\lceil N/d\rceil$ vertices. If a single squared distance $d^2+e^2$ serves every such edge, the images of the paths are disjoint consecutive segments of the column paths at gap $e$. An injective walk on a path cannot reverse direction. Their lengths must therefore pack into the target path lengths. For each target path the program tries every possible number of long source paths and checks that the remaining room fits short paths. It checks whether the total number of long paths can reach $N\bmod d$. The total number of vertices then fixes the number of short paths. A squared distance gives one credit for each gap it can represent, and another for a gap whose single-partner packing test passes. Every gap needs at least two credits. If only one observed value serves the gap on the completed board, it must pass the packing test.
3. **Bounded contributions.** The program proposes groups of gaps and checks the maximum contribution from any one squared distance. For short partners, the tested group limits are one or two per distance. For path credits the limit is four. If a group still needs more than its verified limit times the number of available distance values, the partial board cannot succeed. The order used to propose groups can change the speed. The program checks every selected group against all possible squared distances.
4. **Covering short and long gaps.** For $d\le k\le\lfloor N/2\rfloor$, every compulsory short-partner distance is at most $k^2+\lfloor N/2\rfloor^2$. Any representation of a high gap $h$ has squared distance at least $h^2+1$. The program adds the lower bounds for the low and high sets only when all the high values exceed the low cutoff. To bound either set, it covers its gaps in windows of at most 15. For a window, it takes an uncovered gap and tries every squared distance that can cover it. It removes the gaps that choice covers and looks up the smaller problem. The empty set costs zero. A choice whose covered gaps are contained in those of another choice can be skipped. Overlapping windows give alternative bounds, so the program takes their maximum. It also checks groups on the high side with a verified limit of one gap per distance.
5. **Coordinates that can fit the budget.** Let $b$ be the number of distinct distances that can still be added, and let $k$ be the number of placed rooks. If $b<k$, select $b+1$ placed rooks. Any allowed new rook must give a known distance to one of them or equal distances to two of them. Otherwise it would use $b+1$ new values. Known distances give candidate coordinates from their possible gap pairs. For equality, write the second selected rook’s displacement from the first as $(u,v)$, and let $h$ be the new rook’s offset on the selected axis. Equality gives its offset on the other axis as $(u^2+v^2-2uh)/(2v)$. The denominator is nonzero since the placed rooks have different rows and columns. Only integer coordinates in range are allowed. For $b=k$, a candidate outside the known-distance and equality lists uses all $b$ new values. Each unmet short-partner requirement must then be met by one of those values. The program intersects the possible coordinate sets for up to five such requirements.

These tests allow some partial boards that later fail. If there were a full placement at the cap in a given rank, each of its partial placements would pass every test. Following its coordinates would eventually report that placement. A completed search with no such report rules out the entire rank.

## How the corner search rules out a shard

Fix the two corners and the two next rows given by the shard. The search then chooses an unfilled row and tries unused columns. It keeps the set of squared distances on the current branch and enforces the same cap of 25. It also applies these conditions.

1. **Distances to both corners.** For each row $x$ from 1 to 24, its column $y$ must be interior. Its squared distances to the corners are $x^2+y^2$ and $(L-x)^2+(L-y)^2$. The program lists the values that occur over all interior $y$. Give a squared distance one credit if it appears in the list for $x$ and two if it can give both distances for the same $y$. Each row needs two credits. This count allows extra possibilities, so it gives a safe bound. The program checks that every squared distance can give at most two credits in each selected group of rows. Reject if a group needs more than twice the remaining distance budget.
2. **Short row gaps.** The short-partner condition from the ranked search applies here too. Each row gap needs one credit. The corner program regenerates the squared-distance lists and checks that each value gives at most two credits in each selected group of gaps.
3. **Equal distances when the budget is tight.** For an unfilled row, look for $b+1$ placed rooks whose row gaps to it cannot occur in any known squared distance. Here $b$ is the remaining distance budget. The $b+1$ distances from that row would all lie outside the current set. Two must be equal. For each pair of these anchors $(X_i,Y_i),(X_j,Y_j)$, solve $2(Y_j-Y_i)y=X_j^2+Y_j^2-X_i^2-Y_i^2-2x(X_j-X_i)$ for the new column in row $x$. Try the union of the integer, unused columns that fit. An empty union rules out the branch because the row must be filled. When no such restriction is used, the program tries all unused columns of its chosen row.

Both programs generate their own tables. The corner program checks every ordered pair directly. The two programs share the cap, short-partner, bounded contribution and equal-distance arguments. The search source and these necessary conditions justify the lower bound. The saved run output records the completed cases.

## Build and rerun

Use Python 3.8 or later and a 64-bit C++17 compiler with the `__uint128_t` extension, such as Clang or GCC. The saved runs used Apple Clang on arm64 macOS. Run the commands from the directory containing this file.

```sh
mkdir -p replay &&
c++ -std=c++17 -O3 -Wall -Wextra search/checker.cpp -o replay/checker &&
c++ -std=c++17 -O3 search/corner_replay.cpp -o replay/corner_replay &&
./replay/checker count 49 &&
python3 -B search/checker_controls.py ./replay/checker &&
python3 -B search/corner_controls.py ./replay/corner_replay
```

The count command prints `CASES 1704`. The controls compare the main search with direct scoring of every five- and six-rook board and check the known 49-rook board. The corner controls compare every four- and five-rook corner board with direct scoring.

The following commands repeat the full 49-rook decision. The first searches all 1,680 noncorner ranks in one process. The second searches all 2,209 corner shards, including the 47 empty ones. The historical run took about 12 minutes in total on one core with separate launches for each noncorner rank. Time depends on the compiler and machine. The ranked search below allows an hour. The corner search has its wall and node limits disabled.

```sh
./replay/checker run 49 25 0 1680 3600 > replay/noncorner.log &&
./replay/corner_replay 49 25 0 2209 0 0 > replay/corner.log &&
python3 -B search/audit_runs.py fresh replay/noncorner.log replay/corner.log
```

For the lower bound, both programs must exit 0 and the audit must report `Coverage: 1704/1704 ranks (24 opposite-corner ranks)`. The ranked search gives `CLOSED 0 1680`. A witness appears as `HIT` and a board for that program, or as `WITNESS` and a board for the corner program. The audit only credits complete closure output. Exit 2 means a limit stopped the search. In that case increase the limit and rerun the request from its beginning.

To run a smaller interval, replace the two bounds in either search command. The upper bound is excluded. The ranked search can also take the interval `0 1704` to cover the corners itself. The historical result used the separate corner command above. [Historical run records](archive/README.md)
