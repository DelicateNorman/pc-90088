# Distance of the 612-site quantum Tanner code of PC-90088

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

**Scope.** We study only the two frozen binary matrices in
[PC-90088](https://github.com/OpenRSI-Foundation/physics-commons/issues/1164),
with ideal measurements and physical Hamming weight. We obtain
$d_Z=40$, $d_X\ge40$, hence $d=40$. This is a finite, computer-assisted
argument. No prior lower bound is an input.

We use the endpoint decomposition and four-free-source approach of
Qingyun Qian on other Tanner codes
([#1538](https://github.com/OpenRSI-Foundation/physics-commons/issues/1538),
[#1622](https://github.com/OpenRSI-Foundation/physics-commons/issues/1622))
and adapt our cyclic search for
[PC-90087](https://github.com/OpenRSI-Foundation/physics-commons/issues/1717).
The higher cutoff is significant: for example, there may be twelve
occupied sources with three of degree four. Fixing four arbitrary free
sources in an occupied set and searching only degree-three words
elsewhere would miss possibilities. We give a cover of triples on every
occupied twelve-set, and separate schedules for the other sizes.

The proposal reports $26\le d\le40$. Qian's subsequent
[#1742](https://github.com/OpenRSI-Foundation/physics-commons/issues/1742)
reports $31\le d\le40$ by excluding through 30. The argument below
excludes through 39 starting from the matrices. It does not use
either reported exclusion.

## Frozen data and upper bound

The files in DistQLDPC have prefixes `TN_612_2_26to40` at revision
`fae495bce77d6fff2cbb308aaca0676b45c8e98e`. Number the physical sites
from zero. Their check matrices are $306\times612$ and have SHA-256

```text
Hx  25fa7fd848b5962155b7341ed968ed568c97c694c5aca024979a710fc6f58831
Hz  862edde5942a2d6e79cd33cb7a26c4371e18b539b46be39ef6517e053b3b6c6d
```

Write $q=17a+t$ with $0\le a<36$ and $0\le t<17$. For each matrix and
each of two sides $c=0,1$, the site has exactly one endpoint
$u=t+o_c(a)\pmod {17}$, with a nine-bit label $L_c(a)$. Its entry in
row $153c+17k+u$ equals bit $k$ of that label ($0\le k<9$); all other
rows on that side are zero. The numerical offsets and labels are in
`instance.py`. Expanding these arrays, with single spaces between
digits and LF after each row, reproduces both hashes. Translating $t$ by
any constant thus permutes the rows of each matrix, preserving weight
and both logical tests. The one-step action is also checked directly.

Both ranks are 305 and $H_XH_Z^T=0$, over $\mathbb F_2$ throughout.
The published DistQLDPC GH-146 Z witness has support

```text
74 112 160 167 178 185 220 231 234 246 251 254 273 279
285 288 296 299 316 320 337 363 381 382 389 397 398
435 450 466 472 477 482 503 518 574 575 579 588 593
```

A second support, found by temporarily admitting weight 40, is

```text
0 423 526 36 442 530 561 592 37 84 220 236 355 490
546 593 71 207 327 342 463 580 55 221 253 309 492
564 286 390 478 17 49 424 510 206 270 310 357 476
```

Both have 40 distinct sites, satisfy every row of $H_X$, and raise
the rank of $H_Z$ to 306 when appended. Appending both still gives
306; their nonzero classes modulo the Z stabilizers agree. Comparing
all 17 translations shows that one support is not a translate of the
other. Either support suffices for $d_Z\le40$.

## Detection of logical operators

For X take $(H,S)=(H_Z,H_X)$ and source side $c=0$ of $H$. For Z take
$(H,S)=(H_X,H_Z)$ and source side $c=1$. The other side is called the
target. In each sector choose two rows $T$ in $\ker S$ increasing the
rank of $H$ to 307. We generate the dual space by solving pivot
equations one free coordinate at a time and keep independent extensions.
Since $\operatorname{row}(S)$ is orthogonal to all these rows and
$612-307=305$,
$$
 \ker \begin{pmatrix} H\\T\end{pmatrix}=\operatorname{row}(S).
$$
A zero-syndrome word $v$ is logical exactly when its tag $Tv^T$ is nonzero.
A translation need only preserve this predicate; the individual bits need
not be invariant.

There are 17 sources with 36 incident sites apiece. The labels at each
are distinct and nonzero. A word satisfying $H$ has a zero sum of labels
at each source. Its occupied sources have degree at least three, so a
word of weight at most 39 occupies at most 13 sources. Source groups
are disjoint and the physical weight is the sum of the degrees. The local
zero sums of degrees $3,4,5,6,7$ number respectively

$$
48,\quad 180,\quad 720,\quad 3720,\quad 15840
$$

per source. All such words are generated, including ones containing
smaller zero sums, by selecting increasing indices. The input audit
recounts them by dynamic programming in degree and the 512 syndromes.

## Four-source completion

Free all 144 sites on four sources $F$. The mask of any subset of sources
uses bit $u$ for vertex $u$. By the simultaneous translation action it
suffices to consider the numerically least masks in each orbit. Since 17 is
prime, any nonempty proper subset has orbit size 17. There are
$\binom{17}{4}/17=140$ canonical four-sets. Number the other vertices
from 0 through 12 in increasing order after translation.

Let $B$ consist of the free columns, retaining just the 36 checks at
the four free sources and all 153 target checks, for a total of 189 rows.
Removed checks are zero on these columns. For $k=144-\operatorname{rank}B$
the distribution over representatives is

| $k$ | 0 | 3 | 6 | 9 |
|---|---:|---:|---:|---:|
| X |55|59|19|7|
| Z |51|62|25|2|

For every such $B$, $T_F$ annihilates $\ker B$. Each dependent
column reduces to a zero-tag relation; we also check the equal ranks
before and after appending $T_F$ on **all** 2380 four-sets using
all 306 rows. Padding a word supported on at most four sources to a
four-set now excludes any logical there. We use no such claim for
five sources. In fact, restricting the full check rows to five
sources and testing the resulting kernel directly for membership
in the stabilizer row space gives one X orbit of five-sets admitting
logicals, with minimum weight 50 there, and none in Z (in the chosen
orientations). This separate check in `shorten.py` does not use tags.

Take outside local words on distinct sources, satisfying their own
source checks. Write $b$ for their total 189-bit syndrome and $\tau$
for their tag. Reduce $b$ by the pivot columns of $B$, accumulating a
free bit vector $p$ for the columns used. Form

$$
 R=b+Bp,\qquad \sigma=\tau+T_Fp.
$$

The fixed elimination map is linear, so $R,\sigma,p$ are all obtained
by XOR of quantities for single sites. A solution exists iff $R=0$;
the free choices are then $p+\ker B$, all with tag $\sigma$. Pivot
coordinates of $R$ vanish. We encode the remaining $45+k$ bits followed
by the two bits of $\sigma$ in an unsigned key $K$, using at most 56 bits.
Thus the full outside condition is exactly $0<K<4$. For two halves it is
equality of their residuals with *different* corrected tags.

Every dependent column yields a kernel vector having that column and
otherwise only earlier columns. These $k$ independent vectors span
$\ker B$. For a matching tuple we count occupied bits of each of the
$2^k$ free completions plus the sum of the outside degrees. We traverse
the basis coefficients in binary reflected Gray order: on step $i>0$
toggle basis vector $\nu_2(i)$. Indeed $i$ XOR $\lfloor i/2\rfloor$
is a bijection and changes just that bit. No lower limit is imposed on
free degrees, so padding or a tie in the choice of $F$ is harmless.

## Exhaustion of the outside choices

Throughout, two halves are matched as above and repeated source
positions are rejected. Every local choice in an indicated range is
allowed. The schedules are covers, not disjoint partitions. Let $s$ be
the number of occupied sources and $w_1\ge\cdots\ge w_s\ge3$ their degrees.
Useful necessary inequalities are
$$
 j w_j+3(s-j)\le39,\qquad
 5w_5+\sum_{i=6}^s w_i\le39 \quad(s\ge5).
$$

### Five through nine occupied sources

Free the four largest, breaking ties arbitrarily. Translate the free
set to its representative.

* At five, $w_5\le7$, so test directly. At six, $w_5\le7$ and
  $w_6\le6$, so query singletons through six against singletons
  through seven.
* At seven, $w_5\le6$ and either $w_6\le5$ or $w_6=6,w_7=3$.
  Query pairs through five each and pairs of degrees six and three
  (both orders), against the same singleton table.
* At eight, let the outside degrees be $a\ge b\ge c\ge d$.
  If $a=6$, all others are three. Otherwise $a\le5$, with at
  least one degree at most four since eight fives exceed 39.
  A pair of total degree at most nine leaves two degrees at most
  five: take the six with a three in the first case, and the two
  smallest in the other. All such pairs are queried against the
  table of pairs through five each.
* At nine the maximum outside degree is at most five. If it is
  five, the other four degrees sum to at most 14. The two smallest
  must be three and the third smallest is at most four. Query
  triples of degrees $3,3,3$ and $4,3,3$ (any position of the four)
  against the pair table through five. If all outside degrees are at
  most four, split the thirteen positions into six and seven. Some
  three of five are in the same part. Query all such triples against
  pairs using a cap of four throughout.

### Ten and eleven: high vertices and exceptions

Call the $h$ vertices with degree at least four high, and the others
among the occupied sources low. An exceptional vertex has degree at
least five. With $b=39-3s$ we have
$$
 h\le b,\qquad \#\text{exceptions}\le b-h.
$$
When $h\le4$, free the four largest as before. All outside degrees are
three. At ten, some three of six positions are among the first ten of
thirteen. Query those triples against all triples. At eleven, use a list
of 98 quadruples of the thirteen positions hitting every six-set (some
listed quadruple is contained in the set), hence also every seven-set.
Query these quadruples against all triples. The list is built by greedy
coverage and checked on all $\binom{13}6$ six-sets.

For $h>4$ we can and will free only high vertices and include every
exception. All outside highs then have degree exactly four. A choice of
$F$ is carried to its least rotation **together** with every designated
outside vertex. We may first translate the high set itself or a subset
thereof. Our schedules are generated in `schedule.py` and their
coverage is checked independently from the resulting records.

**Ten sources, $b=9$.** There are six positions outside $F$ to match.

1. $h=5$. Try each single omission from the five highs. At most
   four are exceptional. Split the twelve complementary vertices into
   four triples. Of five lows, two are in one triple. Query those two
   together with the omitted high, against triples of lows.
2. $h=6$. Divide the six highs into two groups of three; try each
   pair omitted within a group. At least three highs are nonexceptional,
   so some such pair is usable. Of the four lows, at least one is
   among the first eight of eleven complementary vertices.
   Query the omitted pair together with such a low against low triples.
3. $h=7$. Index the highs cyclically modulo seven in their sorted
   order. Try as omitted triple each translate of $\{0,1,3\}$
   in these indices. A given exceptional index lies in three of
   the seven translates; at most two exceptions therefore leave a
   disjoint triple. Query it against low triples.
4. $h=8$. Split the eight highs into two groups of four and try
   freeing either group. At most one exception must be included.
   For each job store three fixed outside highs and query the
   fourth high and any two of the nine complementary positions
   as lows.
5. $h=9$. No exceptions. Free any four highs. Store three of
   the other five and query the remaining two with any one of
   the eight complementary positions as a low.

The initial masks for the first three cases are the least rotations of
the high sets. The last two use deterministic choices to distribute the
jobs. No correctness claim depends on the load-balancing rule.

**Eleven sources, $b=6$.** In addition to all low triples the table stores
triples consisting of a designated high and any two other outside
positions as lows.

1. $h=5$. For each five-set try two distinct omissions; at most
   one high is exceptional. Store triples with the omitted vertex
   as high. Of the six lows, four are hit by the same 98 quadruples
   as above; query those four. Even when two choices of $F$ normalize
   to the same mask, designated high positions are carried along.
2. $h=6$. There are no exceptions. Choose a family of five-sets $K$
   such that each high six-set, up to translation, is $K\cup\{a\}$
   for some member and sixth vertex $a$. Greedy selection over
   the 728 six-set orbits gives 112 members. For each $K$ fix
   $b'\in K$ to query, take $F=K\setminus\{b'\}$, and store triples
   with each associated $a$ as the high. Split the twelve positions
   outside $K$ into two groups of six. The five lows include
   three in one group. Query those three and $b'$, and the two
   remaining lows can accompany $a$ in the table.

Pooling tables among jobs sharing a free set can add matches. Every
match is still checked for distinct positions, nonzero tag, consistency
and physical weight.

### Twelve and thirteen

At twelve there are at most three high vertices. For each occupied set
$W$ of size twelve, extend its high subset to any triple $D\subset W$.
We require a four-set $D\subset F\subset W$ such that after rotating $F$
to canonical form, $W\setminus F$ splits into a stored quadruple and a
queried quadruple on its thirteen outside positions. All eight of those
vertices then have degree three.

Here is the finite construction used in `quads.py`. For each canonical
$F$ first split the outside positions into six and seven, using a
deterministic order depending on $F$. Store all $\binom64$ quadruples of
the first part and query all $\binom74$ of the second. For each unmet
$(W,D)$ requirement, try $F=D\cup\{x\}$ for $x\in W\setminus D$. In any
such rotation the eight remaining positions have at least four in one
of the parts. One side of a match therefore already exists. Add the
complementary quadruple to the opposite list. This cannot destroy earlier
coverage. The finished lists use 2127 stored and 5467 queried quadruples
across the 140 systems (594 additions). A separate check expands **all**
disjoint pairs from the final two lists, rotates their union together
with $F$ to the canonical twelve-set, and marks each triple from the
rotated $F$. It verifies every
$364\binom{12}3=80{,}080$ requirement. This complete search is
`twelve.cpp`. The earlier size-twelve pass in `last.cpp` uses only one
free set per occupied mask and is redundant; we do **not** infer full
coverage from that pass.

At thirteen, $13\cdot3=39$, so all occupied degrees are three.
For each of 140 occupied-mask representatives one chosen $F\subset W$
suffices. Rotate it to canonical form and split the nine remaining
positions into a fixed four against a fixed five. This is the
size-thirteen pass of `last.cpp`.

## Audit of coverage and matching

The Python audit enumerates the 6255 sorted positive degree profiles with
$5\le s\le13$ and total at most 39. In particular it checks the existence
of the splits through size nine. It also checks the actual schedules,
independently of the procedures that generate them:

* In `schedule.dat` each row starts with $F$. Type 10 gives the
  number of initial highs in the next triple, then its three outside
  positions. Remaining slots are low; match against any low triple.
  Types 8 and 9 are the special ten-source jobs with eight or nine
  highs and give the four or five highs outside $F$. Type 1 gives
  a designated stored high for eleven sources. Type 11 gives a count
  (zero or one initial high), then a four-position query. Types 12 and
  13 give the entire outside position list. In `quads.dat` a 0 or 1
  after $F$ denotes a stored or queried quadruple.
* For $s=10,11$ and $h>4$, `coverage.py` maps positions back to
  the 17 vertices, reconstructs the high set (including $F$) from
  each schedule choice, and records under its least rotation both the
  translated free set and any lows required by the query. At eleven
  it pairs queries with every allowed disjoint designated high.
  For **each** high-set orbit, each subset of $39-3s-h$ designated
  exceptions and each choice of $s-h$ lows outside it, it checks that
  some free set contains the exceptions and the required lows are
  available. Smaller exception sets extend to this size. An empty
  low requirement covers all choices at once: the complement is
  filled by a universal triple table or by loops over all
  complementary low positions. The $h\le4$ queries, the twelve-source
  cover and all thirteen-source masks are checked separately.

The programs keep all entries, including duplicate keys. In the main
code the residual determines a bucket with four chains, one per tag.
Insertions set presence bits indexed by the same residual and tag as
in the lookup. A query may skip a tag only if it equals the query tag
or has a missing presence bit. Each remaining chain is traversed fully;
only exact key XORs $1,2,3$ pass. Hash collisions therefore cannot remove
a logical. On disjoint matches the code reconstructs and checks the
combined key again before expanding the free kernel.

The encodings are lossless. The largest local index in a singleton
table is below $2^{15}$; each entry of a stored pair needs 10 bits for
the word and four for position. A low vertex needs six word bits,
a degree-four vertex eight. Thus a stored low triple needs 30 bits
and even the mixed triple uses at most $12+10+10=32$ bits. The size-11
code uses unsigned packing and decoding for this reason. Fixed
high triples need three eight-bit fields. A fixed-position quadruple
uses four six-bit fields, with at most five extra bits identifying
a stored position list. The largest individual table has 360,087,552
entries; its list indices plus sentinel fit unsigned 32 bits.
All counters use unsigned 64-bit integers. They are diagnostic; decisions
test the original physical weight and do not depend on a counter.

A second implementation generated by `alternate.py` reverses site
order within each source, iterates integers of each specified popcount,
solves the free equations by row reduction starting with the last free
variable, expands the kernel by doubling a list of sums, and uses linear
probing of exact residuals with separate lists per tag. It shares the
position schedule, tuple encodings and physical weight test. In two
positive controls with undefined-behavior checks, allowing weight 40
recovers the second support from mask 1121 at size eight, and the
published support shifted by eight from mask 1553 at size nine.
Neither control is an exhaustive result at 40.

As further tests, for X at mask 1545 we allowed six higher matching
branches to return an arbitrary logical without a weight cap.
The two dedicated ten-source routines with eight and nine high
vertices returned weights 69 and 78; the ordinary ten-source,
eleven-source, complete twelve-source and thirteen-source routines
returned 66, 87, 80 and 85. All six supports were checked for
weight, zero syndrome and nontriviality on the full matrices.
These tests exercise tuple recovery; the actual exclusion uses
the unmodified programs below.

## Completed primary searches

At the cutoff 39, the programs exit immediately with a support if a
logical passes the weight test. All six primary runs ended normally,
each covering its full 140 systems. The counts of affine completions
tested, with repetitions, are:

| Occupancy schedule | X | Z |
|:--|--:|--:|
| 5 | 3 | 0 |
| 6 | 21,645 | 4,443 |
| 7 | 7,916,888 | 1,922,511 |
| 8 | 383,019,131 | 120,593,134 |
| 9 | 1,507,991,240 | 555,810,274 |
| 10 | 664,077,345 | 279,444,894 |
| 11 | 3,160,421,034 | 1,420,677,285 |
| 12 (complete) | 212,170,479 | 142,244,271 |
| 12 (extra) | 396,439 | 457,318 |
| 13 | 3,745,588 | 4,262,168 |
| Total | 5,939,759,792 | 2,525,416,298 |

The schedule label refers to the search branch. It need not equal
the final number of occupied sources since a free source may finish
empty. The 80 incidental occurrences at 40 in Z (51 at size eight,
29 at size nine) say nothing about multiplicity. No weight-40 X
occurrence is needed. The proof of coverage stops at weight 39.

The executable searches found no logical through 39 in either sector.
Together with the Z supports this gives $d_Z=d=40$ and $d_X\ge40$.
The six logs and their structural checks are supplied for comparison;
the lower bound depends on the full finite computation, not on the short
audit or an absence of reported candidates in an unfinished search.
