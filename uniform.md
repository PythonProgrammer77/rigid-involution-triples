# Uniform generation in prescribed classes at bounded Lie rank

PythonProgrammer77 with Codex

## 1. Statement

Fix a bound on the absolute Lie rank. Let $S$ be a finite simple group of Lie type over $\mathbb F_q$ within this bound. Put
$$
 Q=q\quad\text{in ordinary and diagram-twisted types},\qquad
 Q=\sqrt q\quad\text{in Suzuki and Ree types}.
$$
Here $q$ in a Suzuki or Ree name is an odd power of $2$ or $3$. A **list** is an ordered list $C_1,\ldots,C_k$ of conjugacy classes in $S$, with repetitions allowed. Take $x_i$ independently and uniformly from $C_i$.

**Theorem.** There are constants $Q_*,c>0$ and an integer $b$, depending only on the rank bound, with the following property. Suppose $Q>Q_*$ and some tuple in $\prod_i C_i$ generates $S$. There is a set $J$ of at most $b$ coordinates such that
$$
 \Pr(\langle x_i:i\in J\rangle\ne S)\ \le\
 \begin{cases}
 c Q^{-1/2} & \text{in ordinary and diagram-twisted types},\\
 c Q^{-1/3} & \text{in Suzuki and Ree types}.
 \end{cases}
$$
For ordinary groups over prime fields one may use $c/Q$. In addition, the probability of **any one simultaneous conjugacy orbit** of the subtuple on $J$ is at most $c/Q$. Both conclusions hold for the whole list as well. The constants are uniform in the length of the original list, in the orders of the elements and in the classes.

Thus the number of generating orbits on the full list, whenever positive, is at least $Q/(2c)$ for $Q$ sufficiently large. In particular, only finitely many simple groups of any bounded Lie rank can have a rigid generating tuple of any length, even without the involution assumption. Section 7 applies this to [MathOverflow 508996](https://mathoverflow.net/questions/508996).

This is a proposed proof for independent checking. It draws on [Guralnick, Liebeck, Lübeck and Shalev](https://arxiv.org/abs/1810.01737) (GLLS), especially the idea of using an open condition followed by a test for subfield subgroups. Their zero-one laws concern families of irreducible varieties. Here we vary the individual finite classes without a fixed variety of tuples, even allowing the length to grow. We work on the space of independent conjugators, using [Larsen and Pink](https://people.math.ethz.ch/~pinkri/ftp/LP5.pdf) (LP) directly. A bounded list of word invariants detects both concentration on one orbit and concentration over smaller fields.

## 2. Structural input and point counting

There are finitely many root systems under consideration. Fix one and let $G$ be the corresponding connected simple **adjoint** algebraic group over $K=\overline{\mathbb F}_p$. Use the split integral model and set $d=\dim G$. Write $\phi$ for the standard $p$-power Frobenius. Up to algebraic conjugation the Frobenius maps we use have the following forms.

1. The ordinary case, including diagram twists, has $F=\gamma\phi^f$ with $\gamma$ a diagram automorphism, possibly trivial, and $q=p^f$.
2. The very twisted case has $F=\delta\phi^m$ with $\delta^2=\phi$, $f=2m+1$ and $q=p^f$. The special isogeny $\delta$ occurs in type $B_2$ or $F_4$ in characteristic two and type $G_2$ in characteristic three.

These are the standard forms from the isogeny theorem and Lang's theorem, which removes inner twists. We use these facts also for auxiliary Frobenius maps. See LP, Section 3, and Malle and Testerman, *Linear Algebraic Groups and Finite Groups of Lie Type*, on Steinberg endomorphisms. For large $Q$,
$$
 S=(G^F)',\qquad |G^F|\asymp Q^d,\qquad [G^F:S]=O(1)
$$
by LP, Theorem 3.4. The constants below can depend on the root system. The same order estimates hold for any auxiliary Frobenius map with sufficiently large parameter.

The heavy structural input is LP, Theorem 0.6. There is a fixed matrix representation $\rho$ over the integral model such that if every subspace invariant under a finite $H\le G$ in this representation is $G$-invariant, then for a Frobenius map $F_0$ of $G$,
$$
 (G^{F_0})'\ \le H\le\ G^{F_0}.
 \tag{1}
$$
We enlarge $\rho$ by the adjoint representation, which preserves the implication by considering subspaces of the original summand. Set $N=\deg\rho$. Here and below an algebraic group is evaluated on $K$-points unless a fixed point group is indicated.

**Counting lemma.** For a bounded number $l$ of factors, a regular function on $G^l$ of ambient polynomial degree at most $D\ge1$ which is not identically zero vanishes on a proportion $O_l(D/Q)$ of $S^l$. The bound is uniform in the coefficients, including coefficients outside the defining field.

Indeed, choose a fixed affine embedding of the group scheme. Products, inverses and the fixed representations have bounded coordinate degrees in that embedding, with determinant inverses included as coordinates if needed. The degrees of the embedded fibers are bounded by the degrees of a fixed set of equations and Bézout. The fixed point equations for $F$ have degree $O(Q)$, because raising coordinates to $p^m$ in the very twisted case costs $p^m\le Q$ and the finitely many special isogenies have bounded degree. Use the displayed standard form for $F$.

The zero locus in $G^l$ has dimension at most $ld-1$ and sum of component degrees $O_l(D)$. On each component of dimension $s$, the common zeros of the fixed point equations form a finite set of size at most its degree times $(C Q)^s$. To see this, successively cut by generic linear combinations of those equations over $K$, avoiding identical vanishing on any current positive-dimensional component. This is possible because the base locus is finite. Apply affine Bézout at each cut, retaining any isolated points. Divide the resulting $O_l(D Q^{ld-1})$ estimate by $|S|^l$. This proves the lemma.

## 3. Selecting boundedly many coordinates

For a subset $Y\subseteq G$ write $L(Y)$ for the $K$-linear span of $\rho(Y)$ in the matrix space. For $Q$ sufficiently large,
$$
 L(S)=L(G).
$$
Otherwise a linear functional on the matrices would vanish on $\rho(S)$ without vanishing on $\rho(G)$, contradicting the counting lemma with $l=1$.

Choose a generating tuple $(a_i)$ from the given classes. Start with the scalar algebra and adjoin matrices $\rho(a_i)$ whenever they increase the generated unital algebra. At termination this algebra contains every $\rho(a_i)$ and its inverse by Cayley-Hamilton. Hence it is $L(S)=L(G)$. The selected index set $J$ has size $l\le N^2$. Relabel its members $1,\ldots,l$.

Products of length at most $N^2$, including the empty product, already span this algebra. Indeed, equality in two successive spans by length implies stabilization under multiplication by the generators. Choose basis products and a nonvanishing maximal minor of their vectorized matrices. For $u=(u_1,\ldots,u_l)\in G^l$ put
$$
 y(u)=(u_i a_i u_i^{-1})_{1\le i\le l}.
$$
Evaluate the same minor using $\rho(y_i(u))$. It has bounded degree and is nonzero at the identity tuple. For independent uniform $u_i\in S$, outside a set of probability $O(1/Q)$ the group $H=\langle y_i(u)\rangle$ thus satisfies $L(H)=L(G)$. In particular every $H$-invariant subspace is $G$-invariant and (1) applies. The $y_i(u)$ have exactly the independent distributions in the theorem. The argument does not assume the selected entries of the original tuple already generate $S$.

## 4. A nonconstant invariant of bounded degree

Write $\chi_j(g)$ for the coefficients of the characteristic polynomial of $\operatorname{Ad}(g)$ on $\operatorname{Lie}(G)$, and $c_j=\chi_j(1)$. These are integral regular functions in our model. They are invariant under all algebraic automorphisms, by the induced linear maps on the Lie algebra.

We claim that for some word $w$ in the derived group of the free group on $l$ letters, and some $j$, the function
$$
 h(u)=\chi_j(w(y(u)))
 \tag{2}
$$
is nonconstant, with the length of $w$ bounded solely in terms of the root system.

First take $H_*=\langle a_i:i\in J\rangle$. Its matrix span equals $L(G)$. If all of $H_*'$ consisted of elements with unipotent adjoint matrices, it would be a $p$-group. In fact the adjoint action has trivial kernel on points. The kernel is a proper normal algebraic subgroup on points and $G$ is simple adjoint. The action is nontrivial since the torus acts by roots. A unipotent matrix in positive characteristic has $p$-power order, so Cauchy's theorem applies.

A finite group with derived group a $p$-group is triangularizable in any representation over $K$. On a simple constituent its normal $p$-subgroup has a nonzero fixed vector and hence acts trivially. The resulting abelian action makes the constituent one-dimensional. A full $H_*$-invariant flag in $\rho$ would be $G$-invariant by equality of spans, impossible for a nontrivial adjoint action of a simple group. Thus some derived word at $(a_i)_{i\in J}$ has $\chi_j\ne c_j$.

For uniformity, in the coordinate ring over $\mathbb Z$ of the $l$-fold product of the split adjoint group take the ideal generated by all $\chi_j(w)-c_j$ with $w$ a derived word. This ring is Noetherian, so a finite subset of these very generators suffices. Evaluating the integral identities in any characteristic shows that one of the finitely many tests already detects our tuple. There are only finitely many $l\le N^2$.

On the other hand each $a_i$ can be conjugated over $K$ into a common Borel subgroup, since every element of a connected reductive group lies in a Borel and all Borels are conjugate. Its derived group is unipotent. At these conjugators the test has value $c_j$, proving the claim.

For any $\alpha\in K$, the counting lemma gives
$$
 \Pr(h(u)=\alpha)=O(Q^{-1}).
 \tag{3}
$$
Each simultaneous conjugation orbit has a single value of (2). This already proves the orbit bound, including for orbits containing nongenerating tuples.

## 5. The field tests

Assume now that (1) holds and $H<S$ is proper. Write $Q_0$ for the parameter of $F_0$, and $q_0=p^g$ for the conventional field size, so $Q_0=p^g$ in ordinary types and $Q_0=p^{g/2}$ in very twisted types, with $g$ odd in the latter case.

**Comparison of sizes.** For sufficiently large $Q$ we must have $Q_0<Q$. Indeed otherwise (1) and the order estimates of Section 2 give bounded index $[S:H]$. A nonabelian finite simple group of growing order has no proper subgroups of bounded index, by the faithful coset action.

**Common field.** Every $\chi_j$ on $G^F$ takes values in $\mathbb F_{p^f}$. For an ordinary twist use invariance under $\gamma$ and the fact that the coefficients are defined over the prime field. In the very twisted case use $F^2=\phi^f$. Conjugating the group does not change the conclusion. The same applies to $G^{F_0}$ with exponent $g$. Consequently (2) lies in $\mathbb F_{p^{\gcd(f,g)}}$.

If $f$ does not divide $g$, this is a proper subfield of $\mathbb F_q$. For even $f$ the union of all proper subfields has size $O(\sqrt q)$, and for odd $f$ it has size $O(q^{1/3})$. Indeed every proper subfield is contained in one of index a prime dividing $f$. Sum the field sizes $q^{1/r}$ over such primes $r$. For even $f$ the terms beyond $r=2$ total at most $(\log_2 f)q^{1/3}$ and for odd $f$ the terms beyond $r=3$ total at most $(\log_2 f)q^{1/5}$. When $f=1$ the union is empty.

Applying (3), the resulting probability is $O(Q^{-1/2})$ for ordinary ambient groups and $O(Q^{-1/3})$ for very twisted ambient groups, as $f$ is then odd and $Q=\sqrt q$. These estimates sum over all possible smaller fields at once.

**The remaining possibility.** Suppose $f\mid g$. From $Q_0<Q$, the only case left is an ordinary ambient group and a very twisted auxiliary group with $g=f=2m+1$. This concerns just $B_2,F_4$ in characteristic two and $G_2$ in characteristic three. In particular $p$ is fixed here and $m$ grows. A subfield test alone does not handle this case.

Use the special isogeny $\delta$ of the auxiliary group in standard coordinates and put
$$
 h_*(u)=\chi_j(\delta(w(y(u)))).
$$
The functions $h,h_*$ have bounded degree independent of $m$. If $z$ belongs to the fixed points of $\delta\phi^m$, then $\chi_j(z)=\chi_j(\delta(z))^{p^m}$ since $\delta$ commutes with $\phi=\delta^2$. This equality also holds for conjugates of $z$ because $\delta$ is a group homomorphism and $\chi_j$ is a class function. Hence the event under consideration forces
$$
 h(u)-h_*(u)^{p^m}=0. \tag{4}
$$
We may use any standard representative of the special isogeny for the type. Inner changes have no effect on the coefficient.

For large $m$, (4) is a proper equation. In the split big cell $U^- T U$ of each factor of $G^l$, regular functions become polynomials in root coordinates and Laurent polynomials in torus coordinates. The substitution is fixed. Thus the absolute exponents of the monomials of $h$ are bounded independently of $m$, even as the $a_i$ vary. At least one surviving monomial has a nonzero exponent because $h$ is nonconstant and the cell is dense. Every exponent on the other side is divisible by $p^m$, ruling out identity. This also handles inseparability.

The degree of (4) is $O(p^m)=O(\sqrt Q)$ in the ordinary ambient group, so its probability is $O(Q^{-1/2})$. There are only finitely many special types, and this exception cannot arise for large prime fields.

## 6. Conclusion and scope

Failure of (1) costs $O(Q^{-1})$ by Section 3. If it holds, the bounds of Section 5 account for every proper generated subgroup. For a prime field of sufficiently large order both field exceptions are absent. This proves the probability estimates. Adding back the other entries can only increase the probability of generation. Projection takes each simultaneous orbit into one simultaneous orbit, so (3) bounds each orbit of full tuples as well. For large $Q$ the generating tuples have probability at least $1/2$, and hence occupy at least $Q/(2c)$ orbits. This proves the theorem. $\square$

In particular, for every fixed rank bound there is a bound on the order of a simple group of Lie type admitting a rigid generating tuple. No explicit numerical cutoff is claimed. The proof allows arbitrary finite lists of classes, with no relation imposed on their product. Conditioning on a prescribed product would change the problem.

## 7. Where an infinite family of involution triples could remain

**Corollary.** Up to finitely many isomorphism types, a nonabelian finite simple group with a rigid generating triple of involutions must be one of the following.

* $\operatorname{Sp}_{2n}(2)$ with no transvection in the triple.
* $\Omega^+_{2n}(2)$ with $n$ even and with at least one entry $x$ such that $(x-1)V$ is a maximal totally singular $n$-space of the natural module.

This is a necessary condition. The existence of even one example is unresolved. We include details of the reduction because a statement about asymptotics in field size alone does not restrict families of growing rank over small fields.

**Outer automorphisms.** If an automorphism stabilizes each of the classes in a rigid list, its action on the chosen generating tuple agrees with a single inner automorphism. Hence it is inner. For $A_n$, conjugation by an odd permutation is outer, and fixes every involution class since the centralizer in $S_n$ contains one of the constituent transpositions. Thus alternating groups give no examples.

By the classification of finite simple groups and the theorem, it suffices for this corollary to consider classical groups of large absolute rank, say at least five. In what follows we use the standard automorphism theorem for finite simple groups of Lie type, including its description of diagonal, field and graph automorphisms (see Gorenstein, Lyons and Solomon, *The Classification of the Finite Simple Groups*, Number 3, Section 2.5). In these ranks a nonidentity diagonal class gives an outer automorphism. The inverse-transpose automorphism in linear and unitary type is outer. A field automorphism inducing a nontrivial field power on the base field remains outer after composition with a graph automorphism. In even-dimensional orthogonal type in even characteristic, conjugation by an element outside $\Omega$ in the full orthogonal group gives an outer automorphism.

**Odd characteristic.** Take the simply connected algebraic cover $\widetilde G$ with the given Frobenius. A lift of a projective involution in $\widetilde G^F$ is semisimple, since its square is central of order prime to $p$. Its algebraic centralizer is connected by Steinberg's connectedness theorem. Thus rational points of its algebraic class are a single $\widetilde G^F$-class by Lang's theorem. A diagonal automorphism comes from an algebraic conjugation normalizing $\widetilde G^F$, so fixes every involution class downstairs.

The order of the diagonal outer group equals $|Z(\widetilde G)^F|$. In types $B,C,D$, including the minus form in type $D$, the simply connected center has a rational element of order two. For the spin groups one can take the nontrivial element of the kernel of the map to the special orthogonal group. Thus we need consider only linear and unitary groups with trivial rational center in odd characteristic.

**Linear and unitary groups.** Use the standard Frobenius on $\operatorname{SL}_n$ or its composition with inverse transpose, so that inverse transpose commutes with the defining map. In the remaining odd-characteristic case projective involutions lift to involutions. In even characteristic the rational center has odd order, so the same holds by multiplying any lift by a central element. An involution and its inverse transpose are conjugate in the algebraic special linear group, by Jordan form and adjustment by a scalar over the algebraic closure.

The algebraic centralizer of the lift is connected also in characteristic two. Indeed the centralizer in $\operatorname{GL}_n$ of a unipotent with blocks of size one and two has connected unipotent radical and reductive quotient $\operatorname{GL}_{m_1}\times\operatorname{GL}_{m_2}$ on the multiplicity spaces, omitting absent block sizes. This follows by taking the units in the endomorphism algebra of the direct sum of the cyclic Jordan modules modulo its radical. The determinant on the quotient is $\det(A)\det(B)^2$. If $m_1>0$ its kernel is connected by solving for the first determinant, and if $m_1=0$ the reduced kernel is special linear in characteristic two. Lang's theorem therefore gives rational conjugacy in both forms. Inverse transpose fixes all the required classes, excluding type $A$.

**Even characteristic in the other classical groups.** Type $B$ gives the symplectic groups. In $\operatorname{Sp}_{2n}(q)$ the classes of involutions are determined by the rank of $x-1$ and whether the associated symmetric form is alternating. Equivalently the second test asks whether $B(v,xv)$ vanishes identically for the symplectic pairing $B$. Thus the field automorphism stabilizes them all when $q>2$. For $q=2$ the companion paper *A transvection obstruction to rigidity in characteristic two* rules out triples containing a transvection.

For the orthogonal case we use the involution classification in [Fulman, Guralnick and Stanton](https://arxiv.org/abs/1602.03611), proofs of Theorems 4.3 and 5.6. In even characteristic the full $O^\epsilon_{2n}(q)$ classes are again determined by the two tests above on the symplectic polar form. Among them at most one class inside $\Omega$ splits into two $\Omega$-classes. Splitting requires plus type, $n$ even, and the alternating case of rank $n$. For the last condition note that the preserved quadratic form $P$ satisfies
$$
 P((x-1)v)=B(v,xv).
$$
Thus it says precisely that the image is a maximal totally singular $n$-space. One can also see the necessity directly. If $\ker(x-1)$ contains a nonsingular vector, its orthogonal symmetry centralizes $x$ and lies outside $\Omega$, preventing splitting. Otherwise $\ker(x-1)$ is totally singular of dimension at least $n$ and equals $(x-1)V$.

If $q>2$, a semilinear isometry inducing the squaring automorphism of the base field exists, since the field twist of a quadratic form has the same type. It preserves rank and the alternating test, so stabilizes every full orthogonal class. If it switches the two halves of the unique split class, compose with conjugation by an element of $O\setminus\Omega$. This gives an outer automorphism fixing all $\Omega$-classes of involutions. When $q=2$, conjugation by an element of $O\setminus\Omega$ alone excludes every profile missing the split class. This proves the corollary. $\square$

## References

* M. J. Larsen and R. Pink, [Finite subgroups of algebraic groups](https://people.math.ethz.ch/~pinkri/ftp/LP5.pdf), *J. Amer. Math. Soc.* 24 (2011), 1105–1158. Theorems 0.6 and 3.4.
* R. M. Guralnick, M. W. Liebeck, F. Lübeck and A. Shalev, [Zero-one generation laws for finite simple groups](https://arxiv.org/abs/1810.01737), especially Sections 2 and 3.
* G. Malle and D. Testerman, [Linear Algebraic Groups and Finite Groups of Lie Type](https://www.cambridge.org/core/books/abs/linear-algebraic-groups-and-finite-groups-of-lie-type/centralizers-and-conjugacy-classes/E4E4CD5C0A21C06FEF0B11A011EBB62F), Cambridge University Press, 2011.
* D. Gorenstein, R. Lyons and R. Solomon, *The Classification of the Finite Simple Groups*, Number 3, AMS, 1998.
* J. Fulman, R. Guralnick and D. Stanton, [Asymptotics of the number of involutions in finite classical groups](https://arxiv.org/abs/1602.03611), Sections 4 and 5.
