# No sporadic simple group has a rigid generating triple of involutions

PythonProgrammer77 with Codex

## Result

A generating triple $(a,b,c)$ of involutions in a group $G$ is **rigid** if every generating triple in $a^G\times b^G\times c^G$ is a simultaneous conjugate. There is no relation imposed on $abc$.

**Theorem.** None of the 26 sporadic simple groups has such a triple.

This is a proposed computer-assisted partial answer to [MathOverflow 508996](https://mathoverflow.net/questions/508996). The general question remains open. The proof uses the published ordinary character tables, maximal subgroup lists and class fusions described below. The computations are exact. The two scripts share the same external data.

Earlier work at [Left to Solve](https://lefttosolve.com/p/mo-508996) motivated this calculation. In particular, sunidhiashtekar reported a search leaving one profile in the Baby Monster (note 1704916), and Mythmaker28 gave the square-root lemma below (note 928618). We handle that last profile by a size inequality and give a uniform check for all 26 groups independent of any previous search transcript.

Call an unordered multiset of three involution classes a profile. Permuting coordinates preserves rigidity, so we can check one ordering for each profile. All counts for this ordering use **ordered** elements, even when some classes coincide. Of the 117 profiles, six admit no generating triple by size alone. For 103 we give a product class containing the products of at least two distinct orbits of generating triples. For eight we rule out a necessary generating pair.

## 1. Counting in a product class

Write $D=(D_1,\ldots,D_k)$ for classes of $G$, where $k=2$ or $3$. Fix a product class $W$ of $G$. For a subgroup $U\le G$ define
$$
 b_U(D;W)=\frac{1}{|U|}\#\{(d_1,\ldots,d_k)\in
 \prod_i(D_i\cap U):d_1\cdots d_k\in W\}.
$$
Each generating tuple has trivial stabilizer for simultaneous conjugation, because the stabilizer is $Z(G)=1$. Thus the number $g(D;W)$ of generating orbits with that product class equals the number of such generating tuples divided by $|G|$.

**Lower bound.** If $\mathcal M$ contains one representative from every conjugacy class of maximal subgroups, then
$$
 g(D;W)\ \ge\ b_G(D;W)-\sum_{U\in\mathcal M}b_U(D;W).
$$
Indeed, every nongenerating tuple lies in a maximal subgroup. A maximal subgroup of a nonabelian simple group is self-normalizing, so the $[G:U]$ conjugates of $U$ contribute $|G|b_U(D;W)$ incidences. Counting overlaps several times gives the stated direction. Isomorphic maximal subgroups from different conjugacy classes count separately. When the right side exceeds one, a triple with profile $D$ cannot be rigid, even if its own product is in a different class.

**Upper bound.** One can also use a *single* maximal subgroup to certify absence of generating pairs. For a class $X$ write
$$
 f_U(X)=[G:U]\frac{|U\cap X|}{|X|}.
$$
This is the number of conjugates of $U$ containing any specified element of $X$, by double counting. Put $m=\min(f_U(W),f_U(D_1),\ldots,f_U(D_k))$. When $m>0$ we have
$$
 g(D;W)\ \le\ b_G(D;W)-b_U(D;W)/m.
$$
Each tuple counted by the incidence sum lies in at most $m$ conjugates since each such conjugate contains every factor and the product. Thus at least $|G|b_U/m$ different tuples fail to generate. The same bound holds with $f_U(W)$ in place of $m$ when $f_U(W)>0$. Any upper bound strictly below one forces $g(D;W)=0$.

## 2. Turning repeated classes into a pair

**Lemma (Mythmaker28).** If $(a,b,c)$ is rigid and $a,b$ are conjugate, then there is an element $r$ of order four with $r^2=c$ and $\langle a,r\rangle=G$.

**Proof.** The triple $(b,cac^{-1},c)$ has the prescribed classes and generates, since the last two entries recover $a$. Let $r$ implement this change by conjugation. Applying the change twice acts on all three generators by conjugation by $c$. Thus $r^2=c$ since the center is trivial. We recover $b=rar^{-1}$ and $c=r^2$, proving generation. $\square$

For profile $(A,A,C)$ we therefore inspect every class $R$ of elements of order four squaring into $C$. For every product class $W$ and pair $D=(A,R)$ we first test $b_G(D;W)<1$. If it fails we use the upper bound from Section 1. Absence of any square-root class is itself a certificate. We require no converse of the lemma.

## 3. Computing the numbers

For $\chi\in\operatorname{Irr}(U)$ put
$$
 P_\chi(X)=\frac{1}{\chi(1)}\sum_{x\in X\cap U}\chi(x).
$$
A class sum for $X\cap U$ acts on the irreducible representation as $P_\chi(X)$ times the identity by Schur's lemma and the trace. Taking the coefficient of each $w\in W\cap U$ in the product of the class sums gives
$$
 b_U(D;W)=\frac{1}{|U|^2}
 \sum_{w\in W\cap U}\sum_{\chi\in\operatorname{Irr}(U)}
 \chi(1)\overline{\chi(w)}\prod_i P_\chi(D_i).
$$
Indeed, the coefficient of $w$ is the trace in the regular representation after multiplying by $w^{-1}$, divided by $|U|$. There are $\chi(1)$ copies of each irreducible in that representation. A second division by $|U|$ gives the normalization in $b_U$.

The script **certify.g** evaluates this formula simultaneously for all product classes. It checks nonnegative integral counts before normalization, the sum over all product classes, fusion orders, centralizer divisibility and the integrality of $f_U$. It explicitly selects the trivial character, which need not appear first in a subgroup table.

As a separate implementation, **check.g** starts with the selected columns of **certificate.txt**. In the class algebra of $U$, let $n_{ij}^t$ be the binary structure constant returned by GAP's ClassMultiplicationCoefficient. For a triple of $U$-classes $i,j,l$ the coefficient at a fixed element of class $s$ is
$$
 \sum_t n_{ij}^t n_{tl}^s.
$$
The second script sums these coefficients over classes mapping to the required inputs and multiplies by the sizes of the classes $s$ mapping to the requested product. It checks all three numbers in every lower bound. For the eight repeated-class cases it tests all square-root classes and product classes again using binary coefficients, with the product alone bounding multiplicities. This check still relies on the same character tables and subgroup data.

## 4. Certificate and conclusions

In **certificate.txt**, lower-case class names are GAP labels. Here $A,B,C$ abbreviate the involution classes $2A,2B,2C$. A row marked SMALL states that the product of the three class sizes is less than $|G|$, precluding even one generating orbit. This happens precisely in the six size tests for $AAA,AAB$ in each of $\mathrm{Fi}_{22},\mathrm{Fi}_{23}$ and the Baby Monster.

For example, in the Baby Monster we have $|A|=13571955000$ and, for $b\in B$,
$$
 |A|^2=184197962522025000000
 <354883595661213696000=|C_G(b)|.
$$
Therefore $|A|^2|B|<|G|$. This settles the profile left by the earlier search using just the two class sizes.

Rows marked MANY give $W$ and the lower bound in Section 1, displaying $b_G$, the sum of subgroup masses, and their difference. For example, for $AAA$ in the Monster, $W=29A$ gives
$$
 \frac{166025}{3}-\frac{1160}{3}=54955
$$
as a lower bound on the number of generating orbits with that product class. In the Baby Monster we have skipped the fusion from $(2^2\times F_4(2)):2$ throughout. We only allow $W$ whose element order does not divide that subgroup order, so its contribution is zero by Lagrange's theorem.

The eight PAIR rows are as follows.

* For $ABB$ in each of $\mathrm{Fi}_{22},\mathrm{Fi}_{23}$ and the Baby Monster, $2A$ has no square root.
* For $AAC$ in $\mathrm{Fi}_{22},\mathrm{Fi}_{23}$, and $AAA$ in $\mathrm{Co}_2$, the maximum of $b_G((A,R);W)$ over all root and product classes is at most $1/3$.
* For $AAA$ in $J_2$, the only pair test reaching one uses $R=4A,W=7A$. For $U=\mathrm{U}_3(3)$, the upper bound is $1-2/2=0$.
* For $AAB$ in $\mathrm{Co}_2$ the roots are $4B,4C,4E,4F$. The first two give maxima $1/8,5/16$. The remaining tests reaching one all use $U=\mathrm{U}_6(2).2$.

| $R$ | $W$ | $b_G$ | $b_U$ | $f_U(W)$ | Upper bound |
|---|---|---|---|---|---|
| $4E$ | $10C$ | $5/4$ | $7/4$ | $2$ | $3/8$ |
| $4E$ | $14A$ | $3/2$ | $4$ | $4$ | $1/2$ |
| $4E$ | $16B$ | $1$ | $2$ | $2$ | $0$ |
| $4F$ | $11A$ | $1$ | $1$ | $1$ | $0$ |
| $4F$ | $18A$ | $1$ | $2$ | $2$ | $0$ |

All the upper bounds are strictly below one. The two programs give $6+103+8=117$ profiles. Equivalently, nine groups have one involution class, twelve have two, four have three and one has four, so the count of profiles is $9+12\cdot4+4\cdot10+20$. This finishes the proof. $\square$

## 5. Inputs and reproducibility

We used GAP 4.15.1 and Thomas Breuer's [GAP Character Table Library](https://www.math.rwth-aachen.de/homes/Thomas.Breuer/ctbllib/) (CTblLib 1.3.11). Our inputs are the ordinary tables, class sizes, orders, square maps, the maximal subgroup data from [Maxes, Section 3.7-1](https://docs.gap-system.org/pkg/ctbllib/doc/chap3.html), and the stored class fusions for the indicated inclusions. See also the [ATLAS Baby Monster page](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B), [Dietrich, Lee and Popiel](https://arxiv.org/abs/2304.14646) and [Dietrich, Lee, Pisani and Popiel](https://arxiv.org/abs/2411.12230) on the Monster, including the correction concerning $59:29$. In particular we use 46 conjugacy classes of maximal subgroups of the Monster.

Run the following in a directory with the two GAP files. Confirm the final PASS line for each program. The counts refer to this table version. The scripts verify the finite inequalities, taking the database and its identification of subgroup classes as inputs. This is a written proof with reproducible calculations and has not been formalized in Lean.

    gap -q -b -T certify.g > certificate.txt
    gap -q -b -T check.g > checked.txt
