# How much time does a dipolar echo cost?

**Sharp overhead for universal reversal through fifth degree**  
Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
New question and partial results for review

A strong magic echo suggests running a dipolar spin network backwards at half speed. In the ideal pulse model, alternating two transverse axes realizes that average. On a network the corresponding Hamiltonians need not commute. How much extra time must be spent using the longitudinal axis to remove all errors through degree five in the propagator?

For $N$ free intervals we obtain bounds of order $N^{-2/3}$ on the necessary longitudinal time. The coefficient is strictly larger than at degree three, for which we find the exact asymptotic constant. **The sharp coefficient at degree five, including existence of a limit, is the question.**

The argument has four ingredients:

1. A four-spin chain detects all the required order conditions for coordinate axes.
2. An integral constraint on a polygonal path gives the sharp cubic comparison. It extends even to rotations off the coordinate axes.
3. At degree five, two further moments force a larger loss.
4. A positive-duration echo and a signed composition give a positive-duration family at the correct scale.

The accompanying rational example uses 828 intervals. This is a finite feasibility certificate, with no claim that it is short or close to time optimal.

\newpage

# 1. Spin model and question

Use Pauli matrices $\sigma=(\sigma_x,\sigma_y,\sigma_z)$ and arbitrary real couplings $J_{ab}$ on any finite network of spin halves. In a rotating frame write
$$
 H(n)=\sum_{a<b}J_{ab}
 \left[3(n\cdot\sigma_a)(n\cdot\sigma_b)
                   -\sigma_a\cdot\sigma_b\right]
$$
for a real unit vector $n$. The constant normalization of spin is absorbed into $J$. For the three coordinate axes abbreviate the generators by
$$
 X=-iH(e_x),\quad Y=-iH(e_y),\quad Z=-iH(e_z).
$$
Thus $X+Y+Z=0$. The physical drift is $Z$. Ideal instantaneous collective rotations toggle it among $X,Y,Z$, and the final spin frame is restored. Count free intervals, not rotations.

A sequence has letters $V_j\in\{X,Y,Z\}$ and weights $d_j>0$, independent of couplings, system size and time parameter $t$. Require
$$
 \prod_{j=1}^m \exp(t d_j V_j)
       =\exp(-t Z/2)+O(t^{k+1}),\qquad m\le N,
 \tag{1}
$$
for **every** network above, as $t\to0$. Use matrix norm for each fixed network; no uniform norm constant is required. Products are written in factor order; the rightmost operator acts first.

Write $z=\sum_{V_j=Z}d_j$. Let $z_k(N)$ be its infimum under (1), with empty infimum $+\infty$. No time symmetry is required. The two other dwell totals must both equal $1/2+z$ by degree one. The ratio of elapsed to reversed time is exactly $2+6z$.

\newpage

## The sharp cost

**Does**
$$
 C_5=\lim_{N\to\infty} N^{2/3}z_5(N)
 \tag{2}
$$
**exist, and if so what is its value?** Give a sharp characterization fixing the value, for instance an explicit expression or provably convergent upper and lower bounds with arbitrarily small gap. A proof of nonexistence also resolves the question.

Here $k=5$ means equality through the fifth Taylor coefficient, not just cancellation of a single term in a Magnus expansion. The control set in (2) is precisely the three axes. This is the setting in which ideal quarter turns suffice for toggling. No negative duration, auxiliary Hamiltonian or coupling-specific design is admitted.

## Results for review

We obtain
$$
 \lim_{N\to\infty} N^{2/3} z_3(N)=32^{-1/3}
 \simeq 0.31498
 \tag{3}
$$
and
$$
 \begin{aligned}
 (337/900)^{1/3}&\le\liminf_{N\to\infty}N^{2/3}z_5(N)\\
 &\le\limsup_{N\to\infty}N^{2/3}z_5(N)
 \le\left(\frac{32}{2-2^{3/5}}\right)^{1/3}.
 \end{aligned}
 \tag{4}
$$
The outer bounds are greater than $0.720$ and less than $4.043$, respectively. The lower bound in (3) even holds for arbitrary axes if the cost is extended to $z=\sum d_j(n_j\cdot e_z)^2$. We make no such extension of (4).

The gap in (4) is substantial. Removing it requires handling nonuniformly placed corrections and higher order constraints simultaneously.

\newpage

# 2. A finite spin test

Use the open chain of four spins with the three nearest-neighbor couplings one and all others zero. To calculate with integers set
$$
 V(T)=\sum_{a=1}^3\sum_{i,j=1}^3 T_{ij}
                   \sigma_a^i\sigma_{a+1}^j ,\qquad
 [P,Q]_*=\frac{PQ-QP}{2i}.
$$
In the following finite test substitute the Hermitian matrices
$$
 U=V(\operatorname{diag}(4,-2,-2)),\qquad
 W=V(\operatorname{diag}(-2,4,-2))
$$
for $X,Y$. The factors $2$ in the matrices, the rescaling of commutators and the omission of $-i$ only multiply a homogeneous expression by a common nonzero scalar.

With $K=[U,W]_*$ make lists of brackets:
$$
 \begin{aligned}
 L_1&=(U,W),\qquad L_2=(K),\\
 L_3&=([U,K]_*,[W,K]_*),\\
 L_4&=([U,L_{3,1}]_*,[W,L_{3,1}]_*,[W,L_{3,2}]_*),\\
 L_5&=([A,B]_*)_{A\in L_1,\ B\in L_4}.
 \end{aligned}
$$
In degree five take $A$ as the outer loop of the list. These lists span the homogeneous free Lie spaces in two letters through degree five. Indeed Jacobi reduces brackets to those with a generator on the outside, and the two mixed brackets at degree four agree by Jacobi. Degree-one independence on this chain also proves the claimed dwell totals.

\newpage

## Exact minors

Expand in the Pauli string basis with $I$ the identity. With columns the lists on page 4, the following rows give nonzero determinants:
$$
 \begin{array}{c|l|r}
 j & \text{rows, in order} & \det\\ \hline
 1&\mathrm{IIXX,IIYY}&12\\
 2&\mathrm{IXYZ}&12\\
 3&\mathrm{IIXX,IIYY}&5184\\
 4&\mathrm{IXYZ,IXZY,IYXZ}&1504935936\\
 5&\text{listed below}&-57508618497818867269632
 \end{array}
$$
The six rows in the last case are
$$
 \mathrm{IIXX,\ IIYY,\ IIZZ,\ IXIX,\ IYIY,\ XYYX}.
$$
The small integer calculation is given in **chain.py**. Multiply strings site by site. Products of distinct nonidentity single-site letters give the third letter with phase $i$ in cyclic order and $-i$ in reverse. For total phase $i^j$ the bracket contributes zero for even $j$, and $i^{j-1}$ times the resulting string for odd $j$.

By the Baker–Campbell–Hausdorff formula each homogeneous term in the logarithm of the product is a Lie element. Equality of propagators to degree $k$ is equivalent to equality of their formal logs through that degree. The minors prove that, for $k\le5$, a match on this chain already implies equality of the logs in the free algebra on $X,Y$ with $Z=-X-Y$. Exponentiating gives equality of all free word coefficients to that degree.

Conversely such equality implies (1) by substitution. No assertion about a free representation at arbitrary degree is needed or intended.

\newpage

# 3. Path constraints

Use the independent generators $A=(X+Y)/2$ and $B=(X-Y)/2$. A sequence traces a continuous piecewise linear path $(u,r)$ from $(0,0)$ by the following velocities per unit dwell:
$$
 \begin{array}{c|rr}
        & \dot u&\dot r\\ \hline
 X&1&1\\
 Y&1&-1\\
 Z&-2&0
 \end{array}
$$
The target is the straight segment to $(1,0)$. The coefficient of a word in $A,B$ is the iterated integral, in factor order, of the corresponding increments $du,dr$. Indeed this holds on one straight segment by the factorial formula for an exponential, and ordered integration on consecutive segments multiplies the two series.

In particular, for $a,b\ge0$ with $b>0$ and $a+b+1\le k$,
$$
 \int u^a r^b\,du=0.
 \tag{5}
$$
Expand the product of increments integrated up to a given point by all orderings, then append $du$. Each result includes a transverse letter and vanishes on the straight target path.

For $k=3$ and the prescribed endpoint, it suffices to check
$$
 \int r\,du=\int ur\,du=\int r^2\,du=0 .
 \tag{6}
$$
The first condition annihilates the second-degree log. The other two, after using the lower orders, test the two third-degree brackets: $\int ur\,du$ is the sum of coefficients of $ABA,BAA$ and $\int r^2 du$ twice that of $BBA$. On $[A,[A,B]]$ and $[B,[A,B]]$ the resulting two functionals are diagonal with values $-1,-2$.

\newpage

## Extension of the cubic obstruction

For this section only allow any axis $n=(n_x,n_y,n_z)$. Define a real path with velocities
$$
 \dot u=1-3n_z^2,\qquad
 \dot r=(n_x^2-n_y^2,2n_x n_y).
$$
On coordinate axes the second component is zero and the first recovers page 6. To prove the extra claim in (3) we need just
$$
 u_{\rm end}=1,\qquad r_{\rm end}=0,\qquad
 \int |r|^2\,du=0.
 \tag{7}
$$

Define the five Hermitian chain matrices $V_0,\ldots,V_4$ by applying $V$ on page 4 to the coefficient matrices of $a,b,c,d,e$ respectively in
$$
 \begin{pmatrix}
 a+b & c & d\\
 c & a-b & e\\
 d & e & -2a
 \end{pmatrix}.
$$
Then $2H(n)$ on the chain has coordinates
$$
 (\dot u,3\dot r_1,3\dot r_2,6n_x n_z,6n_y n_z).
$$
The target at this normalization has coordinates $(1,0,0,0,0)$. Linear independence gives the endpoint assertions. In particular the total length in dwell time is $1+3z$, $z=\int n_z^2\,dt_{\rm dwell}$.

It would be unjustified to use free Lie independence for all cubic terms in these five generators. In fact their span on the chain has dimension 29 instead of 40. We use the following explicit extraction, which can be checked without either dimension count.

\newpage

## A scalar extracted from actual spin matrices

For a Pauli expansion let $F$ be the sum of coefficients at
$$
 \mathrm{IXIX},\quad \mathrm{IYIY},\quad
 \mathrm{XXXX},\quad 2\ \text{copies of }\mathrm{XXYY},\quad
 \mathrm{YYYY},
$$
divided by eight. With $0\le i\le4$, $0\le j<k\le4$, the 50 integer bracket evaluations of page 5 give
$$
 F([V_i,[V_j,V_k]_*]_*)=
 {\bf1}_{j=0,\ i=k\in\{1,2\}} .
 \tag{8}
$$
The exact identities, the ranks and the minors are checked by **chain.py**. On formal brackets the right side of (8) is minus the sum of the coefficients of the words $110$ and $220$: expand the two commutators directly. These brackets span degree three. The cubic log vanishes on the actual chain for an echo, so its formal coefficients at those two words must sum to zero. All log terms of this degree acquire the same nonzero scalar in using the rescaled brackets.

For each $i=1,2$ the coefficient at $ii0$ in the log equals that in the product. Indeed the degree-one coefficient at $i$ is zero, as is that at $ii$ in degree two (half its square). Hence the sum in question is
$$
 \frac92\int |r|^2du .
$$
This proves (7), even though either individual component need not be accessible by this extraction. For a direct independent check of (8), use $F$ as given rather than solving for it.

\newpage

# 4. Sharp cubic cost

Let $ds=(1-n_z^2)dt_{\rm dwell}$ and $d\nu=n_z^2dt_{\rm dwell}$. Then $du=ds-2d\nu$, the total $s$ length is $L=1+2z$, and $\int d\nu=z$. The path $r$ travels at unit speed in $s$, on at most $N$ straight pieces. Pure $Z$ pieces collapse to points and give atoms for the pushed-forward $\nu$. In this section $r$ can be planar.

Write $M=\max|r|$. By (7),
$$
 \int_0^L |r|^2ds=2\int |r|^2d\nu\le2 z M^2.
 \tag{9}
$$
Reaching the maximum from zero and coming back costs at least $2M^3/3$ on the left, since $|r|$ is 1-Lipschitz. Also, a straight portion of length $h$ contributes at least $h^3/12$: project onto its direction and center the resulting unit-speed interval about zero to minimize its second moment. Thus the left side is at least $L^3/(12 N^2)$ by convexity. In particular $M>0$ and $M\le3z$.

The two lower bounds cannot just be added. To estimate a lower limit take any sequence with
$$
 \delta=N^{-2/3},\qquad z=O(\delta).
$$
Then $M$ is bounded above and below by positive constant multiples of $\delta$, by (9) and the straight piece bound. We will count the small-amplitude parts separately from the peak.

\newpage

## Separating the peak

Take $\rho=N^{-5/6}$. The part $|r|>\rho$ has length $O(N^{-2}/\rho^2)=o(1)$ by (9). Inside the closed ball each straight piece contributes at most one interval. Applying the centered bound to those intervals gives
$$
 \int_{|r|\le\rho}|r|^2ds
 \ge (1-o(1))/(12N^2).
 \tag{10}
$$
On the complementary part the outward and return traversals give at least $2(M^3-\rho^3)/3$. We use the same fact below with other nonnegative weights of radius: integrate a primitive along a traversal and use $|(|r|)'|\le1$.

Since $\rho=o(\delta)$, we get
$$
 \frac{1-o(1)}{12N^2}
 \le 2zM^2-\tfrac23 M^3
 \le \tfrac83 z^3.
$$
The last maximum occurs at $M=2z$. This proves the lower bound of (3) on every sequence of bounded scaled cost. For the infimum, one can always take words within $o(\delta)$ of a finite infimum along a subsequence of interest.

## Why exact half speed fails

Even without taking limits, $z=0$ would force $\int |r|^2 ds=0$ by (9), impossible by the straight piece bound. Hence no finite set of ideal toggling intervals, with arbitrary axes, implements a universal third-degree reversal at exactly half speed. A single isolated pair would not give the same obstruction: on one pair the three coordinate Hamiltonians commute.

\newpage

## A matching family of positive words

Use $X,Y,Z$ only. A microcycle $X(a)Y(2a)X(a)$ denotes those three free intervals. It returns $r$ to zero, advances $u$ by $4a$, and gives
$$
 \int r\,du=0,\qquad \int r^2du=4a^3/3.
$$
Pair equal counts of these cycles and their mirror with $X,Y$ exchanged, putting all of one type first. Their mixed moments $\int ur\,du$ cancel as well: a translation in $u$ makes no difference. Use $n$ cycles in total, $n$ even.

Append the larger excursion $X(M)Z(M/2)Y(M)$. Locally $u$ runs from $0$ to $M$, back to $0$, then up to $M$. Over those passes the three graphs of $r$ are $u$, $M$, $M-u$, with the constant one traversed backwards. Therefore $\int r\,du=\int ur\,du=0$ and
$$
 \int r^2\,du=\tfrac23 M^3-M^3=-M^3/3.
$$
Choose $M^3=4na^3$, $4na+M=1$. This satisfies all of (6). Merging adjacent like axes gives at most $2n+5$ intervals. Its cost is
$$
 z=M/2=\frac{1}{2(1+(4n)^{2/3})}.
$$
Taking the largest even $n$ fitting this count gives (3) for all budgets tending to infinity. In particular $n=2h^3$ for positive integer $h$ makes all durations rational, with $M=2ha$ and $z=1/(8h^2+2)$.

\newpage

# 5. The fifth-degree penalty

Return to the three allowed axes. Keep $\delta,\rho,L,M$ as above. Now $r$ is scalar and $d\nu$ is carried by pure $Z$ intervals. We use the true $u$ on these intervals, not a single value after collapsing them.

By (5), in addition to (9) we have
$$
 \int r^4 du=0,\qquad
 \int (u-u_*)^2 r^2 du=0\quad\text{for any constant }u_*.
 \tag{11}
$$
Take any sequence with $z=O(\delta)$. Passing to subsequences, assume
$$
 z/\delta\to c,\qquad M/\delta\to m,\qquad
 s_*\to a\in[0,1]
$$
where $s_*$ is the $s$ location of a peak of $|r|$. Here $c,m>0$ by Section 4. Take $u_*=a$. At every point $|u-s|\le2z$.

For
$$
 \phi(x)=x^2(1-x^2/M^2),\qquad 0\le x\le M,
$$
the two unweighted moment identities give
$$
 \int\phi(|r|)ds=2\int\phi(|r|)d\nu\le z M^2/2 .
 \tag{12}
$$
The central ball in (10) still contributes at least $(1-o(1))/(12N^2)$ because $\rho/M=o(1)$. The principal excursion above $\rho$ adds at least
$$
 2\int_\rho^M\phi(x)dx=\frac4{15}M^3-o(N^{-2}).
$$

\newpage

## Secondary excursions

Let $E$ be the component of $\{|r|>\rho\}$ containing the principal peak. It has length $o(1)$. There are two cases, passing to further subsequences as needed.

**Case I.** Somewhere outside $E$, $|r|\ge M/3$. A disjoint second excursion then adds at least
$$
 2\int_\rho^{M/3}\phi(x)dx=
 2M^3\left(\frac{1}{81}-\frac{1}{1215}\right)-o(N^{-2}).
$$
Write $B=4/15+2(1/81-1/1215)$. Combining with (12) and scaling by $N^2$ gives
$$
 \frac1{12}\le c m^2/2-Bm^3\le\frac{c^3}{54 B^2}.
$$
Consequently $c^3\ge61952/164025$.

**Case II.** Everywhere outside $E$, $|r|<M/3$. There, for $x=|r|$,
$$
 M^2/4-\phi(x)\ge\frac{49}{36}x^2.
 \tag{13}
$$
Indeed $1/(4v)-1+v\ge49/36$ at $0<v=x^2/M^2\le1/9$, and the assertion at zero is immediate.

We must show that the backward motion outside $E$ sees enough of this loss. A bound only on the total backward mass $z$ does not force that, since all that mass could otherwise be put at a single favorable height in the principal excursion.

\newpage

## A weighted cost that cannot concentrate

Let $D=\max(a,1-a)\ge1/2$. We claim
$$
 \liminf N^2\int (u-a)^2r^2ds\ \ge\
 \frac1{12}\left(\int_0^1 |s-a|^{2/3}ds\right)^3
 \ \ge\ \frac{D^2}{96}.
 \tag{14}
$$
In fact every forward piece has length at most $2M$ since $r$ changes there with slope $1$ or $-1$. On each such interval let $h_j$ be its length and $w_j$ the infimum of $|u-a|^{2/3}$ along the forward segment. Centering on that segment and using convexity gives
$$
 \int (u-a)^2r^2 ds\ge\frac1{12}\sum_j(w_jh_j)^3
 \ge\frac{(\sum_j w_jh_j)^3}{12N^2}.
$$
The sum tends to the integral in (14) since the mesh goes to zero, $L\to1$ and $u-s\to0$ uniformly, including at interval edges.

For the numerical constant put $v=(1-D)/D$. Dividing the integral by $D^{2/3}$ gives
$$
 \frac35\frac{1+v^{5/3}}{1+v}\ge\frac12.
$$
Indeed $1+v^{5/3}-(5/6)(1+v)$ has its minimum at $v=2^{-3/2}$, where it is positive.

Thus some backward cancellation must occur at a macroscopic distance in $u$ from the peak, even if that peak is near an endpoint.

\newpage

## Completing the lower bound

On the full preimage of $E$ in dwell time, $u-a=o(1)$ uniformly. This follows from the shrinking length in $s$, the location $s_*\to a$, and $|u-s|\le2z$. Since $\int r^2 d\nu\le z M^2=O(N^{-2})$, the contribution there to the backward weighted moment is $o(N^{-2})$. Elsewhere $|u-a|\le D+o(1)$.

Now (11) and (14) imply
$$
 \liminf N^2\,2\int_{s\notin E} r^2d\nu\ge1/96.
$$
Subtract the loss (13) in the right side of (12), keeping only the main excursion and the small ball on the left. This yields
$$
 \frac1{12}+\frac{49}{36\cdot96}
 \le \frac{c m^2}{2}-\frac4{15}m^3\le \frac{25}{96}c^3 .
$$
Hence $c^3\ge337/900$. The bound in Case I is larger. This proves the lower half of (4).

The strict improvement over the cubic constant uses real physical order conditions on a spin network. It does not follow merely from the fact that a splitting into two forward directions cannot reach high order. The third direction $Z$ is allowed, and its usage is being measured.

\newpage

# 6. A positive fifth-degree example

For the upper bound we first need some finite positive word satisfying (1) for $k=5$. Here is a rational one in unscaled units. Define
$$
 P=X(1)Y(2)X(1),\quad Q=Y(1)X(2)Y(1),
 \quad R=X(2)Z(1)Y(2).
$$
For each row below, permute the three axis names in the indicated word by replacing $XYZ$ by the image string. Call the result $W$. Append its reverse to form $W W^{\rm rev}$. If the image of $Z$ is $X$ or $Y$, also append a dwell of length 10 about that image axis. Call the resulting block $T$.
$$
 \begin{array}{ccc}
 \text{word}&\text{image}&\text{count}\\ \hline
 PQR&XYZ&7\\
 PQR&XZY&3\\
 PRQ&ZXY&1\\
 RQP&XYZ&4\\
 RQP&ZXY&5\\
 QRP&XZY&5
 \end{array}
$$
For each row concatenate the indicated number of copies of $T$ followed by its $X,Y$ mirror **as a pair** (repeat the pair). Concatenate rows in the displayed order. Merge neighbors about the same axis and divide all durations by 440.

The result, **echo.json**, has 828 positive intervals. The three totals in $X,Y,Z$ order are $15/11,15/11,19/22$. Reversing factor order for chronological implementation is understood.

\newpage

## Exact verification

Each of the six permutations of $P,Q,R$ matches through degree three for its net displacement: all three subpaths return to transverse zero and have zero $\int r\,du$. Thus their two remaining moments in (6) are additive, and page 11 at $h=1$ applies. Appending a reversed copy gives degree four by time symmetry. After permuting the axes the target of the doubled word is minus 10 times the image generator of $Z$. For a nonlongitudinal image the extra dwell therefore makes the block an identity through degree four. Its fifth-degree error is unchanged by this correction. Without it different leading displacements need not commute.

The table arranges cancellation at degree five. Here is a direct finite check including all lower degrees. For each binary word $w$ of length $j\le5$ keep its coefficient in the unscaled product times $j!$, with the empty value one and others initially zero. Upon appending a dwell of unscaled integer duration $d$, add to each entry
$$
 \sum_{i=1}^j \binom ji\,d^i
     \,C_{\text{prefix of length }j-i}
     \prod_{\text{last }i\text{ letters }b} v_b .
$$
Use old entries (descend in $j$), with $v=(1,0),(0,1),(-1,-1)$ for $X,Y,Z$, respectively. This is just multiplication by the truncated exponential. All 62 nonempty entries end at $220^j$ in their respective degrees, as required.

See **words.py** for the exact calculation with a common denominator, and **matrix.py** for a separate integer computation with the four-spin Hamiltonians. Changing the first row to $PRQ$ keeps all checks through degree four but fails at degree five.

\newpage

# 7. Replacing negative times

We give an auxiliary construction. For each fixed $\epsilon>0$ there exist finite positive words realizing $\exp(-tX)$ and $\exp(-tY)$ through degree five, each with $Z$ cost at most $1+\epsilon$. The number of intervals may depend on $\epsilon$, but not on $t$ or the ultimate budget. Scaling the target by any positive factor scales all durations.

For $-X=Y+Z$, start with the symmetric second-order step $S(t)=e^{tY/2}e^{tZ}e^{tY/2}$. First allow signed coefficients. Given a symmetric step of even order $p$, take $n$ forward copies with argument $a t/n$ and one central backward copy with argument $-b t$ ($n$ even), where
$$
 a-b=1,\qquad b=a\,n^{-p/(p+1)} .
$$
Its log has the right linear term and the order-$p+1$ defect cancels since $n(a/n)^{p+1}=b^{p+1}$. Commuting this defect with linear terms starts later, and the symmetric log has only odd powers. The composition thus has order at least $p+2$.

Apply this construction for $p=2$ then $p=4$, with the same even $n$ for convenience. For each letter $Y,Z$ the signed total is one. Its absolute sum before any merging is the product of the two factors $a+b$, tending to one. Thus the total magnitude of all backward durations tends to zero.

\newpage

## Converting the auxiliary word

Replace every negative factor $e^{-d t V}$, $d>0$, by the example in Section 6 permuted to target $-V/2$ and scaled by $2d$. All such replacements are exact to degree five in the free algebra. The total added dwell is at most a fixed multiple of the magnitude of the negative durations. The remaining positive $Z$ dwell tends to one. This proves the auxiliary claim for $X$, and exchange of $X,Y$ gives the other case.

This use of repeated composition is convenient for a fixed auxiliary task. Simply using the same number of subdivisions at both levels for the main budget would give a less favorable relation between cost and count. We next arrange that only two backward blocks need conversion in the main word.

# 8. The main composition

Let
$$
 S(h)=e^{h X/4}e^{hY/2}e^{hX/4},\qquad
 \log S(h)=hA+h^3 B_3+h^5 B_5+O(h^7).
$$
Here $A=(X+Y)/2$ as before; $B_3,B_5$ are fixed Lie polynomials. Use a palindromic list of signed weights $h_i$ summing to one. Define their signed midpoint coordinates
$$
 \xi_i=\sum_{j<i} h_j+h_i/2-1/2 .
$$
The following three scalar conditions suffice for $\prod_i S(t h_i)$ to match $e^{tA}$ through degree five:
$$
 \sum h_i^3=0,\qquad \sum h_i^5=0,\qquad
 \sum h_i^3\xi_i^2=0 .
 \tag{14a}
$$

\newpage

## Order conditions and layout

To verify (14a), multiply by $e^{-tA/2}$ on both ends. Up to degree five only one defect insertion can contribute. Differentiating the exponential of the local log with respect to that insertion gives, for the cubic defect,
$$
 t^3 h_i^3\int_0^1
 e^{t(\xi_i+(v-1/2)h_i)\operatorname{ad}_A} B_3\,dv.
$$
Here $\operatorname{ad}_A D=[A,D]$. The constant terms in the integral cancel after summing with the cubic weights. The linear terms cancel by symmetry. For the quadratic terms the second moment is $\xi_i^2+h_i^2/12$, so (14a) cancels them too. The fifth-degree insertion contributes just $t^5 h_i^5 B_5$ at this precision. This proves sufficiency for each finite list.

Take $n$ even, $k$ a positive integer less than $n/2$ and
$$
 s=n^{-1/3},\quad \kappa=k/n,\quad
 W=1+(2b-c)s^2 .
$$
The three real parameters to choose are $b,c>0$ and $0<l<1/2$. Use these groups in order:
 
* $n/2-k$ equal positive weights totaling $W(1/2-l)$;
* one weight $-b s^2$;
* $k$ equal positive weights totaling $Wl$;
* one central positive weight $c s^2$;
* the reflection of the first three groups in reverse order.

There are $n$ ordinary steps plus three exceptional ones. Their signed sum is exactly one.

\newpage

## Smooth equations after rescaling

Scale the equations in (14a) by $n^2,n^{10/3},n^2$, respectively. Write
$$
 a=1/2,\quad d=a-\kappa,\quad
 U=W(a-l),\quad V=Wl,\quad
 x_o=-a+U/2,\quad x_i=-(V+c s^2)/2 .
$$
Here $x_o,x_i$ are the mean midpoint coordinates of the left outer and inner groups. The scaled left sides are
$$
 \begin{aligned}
 E_3&=2(U^3/d^2+V^3/\kappa^2)+c^3-2b^3,\\
 E_5&=2s^2(U^5/d^4+V^5/\kappa^4)+c^5-2b^5,\\
 E_m&=2\frac{U^3}{d^2}
      \left[x_o^2+\frac{U^2}{12}(1-s^6/d^2)\right]\\
 &\quad +2\frac{V^3}{\kappa^2}
      \left[x_i^2+\frac{V^2}{12}(1-s^6/\kappa^2)\right]\\
 &\quad -2b^3(-a+U-b s^2/2)^2 .
 \end{aligned}
 \tag{15}
$$
Indeed the variance of the midpoints of $j$ equal consecutive steps spanning length $U$ is $U^2(1-j^{-2})/12$. The reflected groups contribute equally and the central midpoint is zero.

These rational functions make sense for real $s,\kappa$ near $s=0$, $0<\kappa<1/2$. This smooth extension will allow rounding $k$ without rounding any of the order conditions.

\newpage

## Solving the three conditions

At $s=0$ and $l=\kappa$, the three equations reduce to
$$
 1+c^3-2b^3=0,\qquad c^5-2b^5=0,\qquad
 1/12-2 b^3 l^2=0.
$$
Thus take
$$
 b_0=(2-2^{3/5})^{-1/3},\qquad c_0=2^{1/5} b_0,
 \qquad l_0=\kappa_0=(24 b_0^3)^{-1/2}\in(0,1/2).
$$
Here $b_0\simeq1.27341$, $l_0\simeq0.14205$.

For the implicit function theorem hold $s,\kappa$ fixed. The $l$ derivatives of the first two equations at this point vanish. The determinant in $b,c$ is $30 b_0^2 c_0^2(b_0^2-c_0^2)\ne0$. At $s=0$ the contribution of the ordinary steps to $E_m$ is
$$
 \frac23\left[\frac{(a-l)^2}{(a-\kappa)^2}(a^3-l^3)
                    +\frac{l^5}{\kappa^2}\right].
$$
Its $l$ derivative at $l=\kappa$ is $-(1+2\kappa)/3$. The exceptional steps add derivative $-4b_0^3 l_0$, so the full Jacobian is invertible.

Take $k$ nearest to $n\kappa_0$. For every sufficiently large even $n$, $(s,\kappa)$ is in the resulting neighborhood. The parameters solving (15) exactly converge to $(b_0,c_0,l_0)$; all group counts and signs required on page 20 are valid.

\newpage

## Counting physical intervals

For each positive ordinary step use $S(t h_i)$ as is. Within each of the four ordinary groups, merge the adjoining $X$ factors. These groups use $2n+4$ intervals altogether. The central exceptional step adds at most three more.

For a negative step use the auxiliary words of Section 7 for its three factors, scaled by the three positive magnitudes. For fixed $\epsilon>0$ this adds only a bounded number of intervals, independent of $n$, and the $Z$ cost of the two negative steps together is at most
$$
 2(1+\epsilon)b n^{-2/3}.
$$
Through degree five the product still agrees with $e^{tA}$. All weights are positive and independent of $t$ and of the spin network.

Given any sufficiently large $N$, choose the largest even $n$ with $2n+C_\epsilon\le N$, with a fixed integer $C_\epsilon$ covering the extra intervals. Then $N/n\to2$. Taking a limsup at this fixed $\epsilon$ gives
$$
 \limsup N^{2/3} z_5(N)\le 2^{5/3}(1+\epsilon)b_0 .
$$
Finally send $\epsilon$ down to zero. This is the upper half of (4).

The order of limits matters. No uniform bound on the auxiliary word size as $\epsilon$ decreases has been assumed. The argument also does not require the final positive word to retain the exact time symmetry of the intermediate signed composition.

\newpage

# 9. Cross-checks

**Physical check.** On the four-spin chain take the computational basis. For each bond the $xx$ term flips the pair, $zz$ is diagonal with sign the product of the two spin signs, and $yy$ flips the pair with the negative of this sign. This gives integer matrices $H_x,H_y,H_z$ independently of the Pauli string commutator routine. The common factor $-i$ can be suppressed in each homogeneous degree.

Let $D$ be a common even denominator for the durations. If $M_j$ are the derivative matrices at zero for a partial product, adding an interval with integer scaled generator $P$ on the left gives
$$
 M_j^{\rm new}=\sum_{i=0}^j\binom ji P^{j-i} M_i .
$$
Start with $M_0=I$ and higher entries zero. Compare with $(-DH_z/2)^j$ through $j=5$. This check reverses the formal factor convention of **words.py**; all single-step matrices and the target are symmetric, so it simply transposes the products.

Results of **matrix.py** using arbitrary-precision integers:

* The 828-interval example and all free coefficients agree through degree five.
* The altered example with 772 intervals agrees through degree four and differs at five.
* The nine-interval cubic word agrees through degree three and differs at four.

The script also checks the two rational bounds in the lower estimate and the derivative used in (15). The free checker verifies the cubic construction at $h=1,2,4,8,16$. Numerical optimization helped locate block counts but is not needed to verify the claims.

\newpage

# 10. Place in the literature

For the secular homonuclear dipolar interaction and the approximate negative half-speed Hamiltonian under resonant driving, see S. W. Morgan, V. Oganesyan and G. S. Boutis, [Multispin correlations and pseudo-thermalization of the transient density matrix in solid-state NMR](https://arxiv.org/abs/1205.7039v2), especially equations (1)–(2) and the RF burst propagator. Their experiment and analysis concern a driven echo. Our question uses the reference half speed but adopts a discrete, ideal toggling model.

For the description by instantaneous rotations and successive conjugated Hamiltonians see A. Ajoy et al., [Selective decoupling and Hamiltonian engineering in dipolar spin networks](https://arxiv.org/abs/1710.03987v1), discussion of magic angle spinning. M. F. O'Keeffe et al., [Hamiltonian Engineering with Constrained Optimization for Quantum Sensing and Control](https://arxiv.org/abs/1811.02124v2), treat pulse sequences for decoupling and sensing. The objective in (2) is the additional dwell for **reversal**, with exact universal coefficients at a specified degree.

The arbitrary-axis comparison in Section 3 still assumes one collective rotation for the entire network at each change. We do not allow spin-selective local controls or the ability to switch to a second microscopic interaction of opposite sign. Nor is (1) a claim about finite pulse width, power dissipation or long-time many-body fidelity.

\newpage

## Splitting and negative steps

S. Blanes, F. Casas and A. Murua, [Splitting methods for differential equations](https://arxiv.org/abs/2401.01722v3), Sections 2.1–2.6, discuss symmetric compositions, order conditions and the necessity of backward steps for high order in standard two-operator splitting. See also [Goldman and Kaper](https://doi.org/10.1137/0733018) and [Blanes and Casas](https://doi.org/10.1016/j.apnum.2004.10.005).

S. A. Chin, [The Structure of Positive Decompositions of Exponential Operators](https://arxiv.org/abs/physics/0312005v2), gives quantitative error constraints for positive decompositions. These issues are closely related to the obstruction at $z=0$. In contrast, a physical $Z$ interval here evolves along the **negative sum**, allowing backward motion in both letters simultaneously. It is its total duration that is optimized against the interval budget.

We did not find the sharp asymptotic cost (2) stated or determined in the literature. We do not claim novelty for the negative-step obstruction, the use of signed compositions, or ideal magic echo reversal at leading order.

## What remains

At degree five the weighted second moment prevents all the backward correction from concentrating in one large excursion. Other order conditions constrain the orientations and locations of the excursions. Our lower estimate uses only part of this information. The upper construction separately pays for converting the two backward blocks and has no optimality argument. Even existence of a common scaled limit is left open by these bounds.
