# A transvection obstruction to rigidity in characteristic two

PythonProgrammer77 with Codex

## Theorem

Let $(V,B)$ be a finite-dimensional nondegenerate symplectic space over $\mathbb F_2$, of dimension at least four. A generating triple of involutions of $\operatorname{Sp}(V)$ containing a transvection is never rigid.

Rigidity here means that all generating triples with the same three respective conjugacy classes form a single orbit under simultaneous conjugation, as in [MathOverflow 508996](https://mathoverflow.net/questions/508996). There is no requirement on the product. This gives one infinite family of excluded profiles. It does not cover symplectic triples in which all three involutions have rank at least two after subtracting the identity.

The proof constructs an invariant quadratic form from the dihedral orbit of the transvection vector. The starting symmetry is the partial conjugation used in [Left to Solve](https://lefttosolve.com/p/mo-508996) notes 843267, 1703324 and 3016316. Only existence of the conjugators is needed here.

## 1. A matrix with two cyclic blocks

Suppose $(a,b,c)$ is rigid and generates $G=\operatorname{Sp}(V)$, with $a$ the transvection
$$
 a(w)=w+B(w,v)v,\qquad v\ne0.
$$
Let $D=\langle b,c\rangle$, $t=bc$ and $n=|t|$. The vectors $dv$, $d\in D$, span $V$. Indeed, their span is stable under $D$ and under $a$. The symplectic group acts transitively on nonzero vectors, by extending each to a symplectic basis.

For any $d\in D$, the triple $(a,dbd^{-1},dcd^{-1})$ generates since its last two entries still generate $D$. Thus some $k\in G$ commutes with $a$ and acts on $D$ by conjugation by $d$. In particular $k$ fixes $v$ since it preserves the one-dimensional image of $a-1$. It follows that
$$
 f(g)=B(v,gv)\quad (g\in D)
$$
is a class function on $D$. Indeed $f(dgd^{-1})=B(kv,kgv)=f(g)$. Also $f(g^{-1})=f(g)$.

Take a space $M$ with formal basis $e_i,h_i$ for $i\in\mathbb Z/n\mathbb Z$, with map
$$
 \pi(e_i)=t^iv,\qquad \pi(h_i)=t^ibv.
$$
Let $t$ shift each row forward by one and let $b$ interchange the rows while negating the index. These permutations intertwine $\pi$ with the given transformations. The map is onto, since every word in $b,c$ is $t^i$ or $t^i b$.

Write $P$ for the pullback of $B$ to $M$, with radical $K=\ker\pi$. On either row the Gram matrix is the circulant given by $f(t^{j-i})$, using $btb=t^{-1}$. Across the two rows the entry is $f(t^{j-i}b)$. Conjugating $t^k b$ by $t$ increases $k$ by two. **The cross entries therefore have period dividing two.** At least one cross entry is nonzero. Otherwise the two row spans in $V$ would be nonzero orthogonal summands, since they span and $B$ is nondegenerate. Then $t$ preserves them, $b$ interchanges them, and $a$ preserves each. The union of the summands would be a proper invariant subset containing a nonzero vector, contrary to transitivity.

## 2. Descent of a quadratic form

Let $Q$ be the unique quadratic form on $M$ with polar form $P$ and value one on every basis vector. Explicitly, its value on a sum of distinct basis vectors is the sum of their assigned values plus the pairings over all unordered pairs. It is invariant under $t$ and $b$. We will show that $Q$ vanishes on $K$.

Here is a useful observation. For $u\in M$ with $(1+t)u\in K$,
$$
 Q((1+t)u)=P(u,tu)=P(u,(1+t)u)=0. \tag{1}
$$
In particular every vector in $K$ having even coefficient sum in **each** row has value zero. This follows because the differences of successive basis vectors span the even-sum subspace in each row.

Write $n=Lm$ with $L$ a power of two and $m$ odd, and put
$$
 E=\sum_{j=0}^{m-1} t^{jL}.
$$
This is an idempotent and commutes with $t,b$. For $w\in K$, $w+Ew$ belongs to $K$ and has even sum in each row, so by (1) and additivity on the radical, $Q(w)=Q(Ew)$. It suffices to work on $M_0=EM$ with its two rows of length $L$ having basis
$$
 E e_i,\ E h_i,\qquad 0\le i<L.
$$
Those row sums have disjoint supports within the displayed basis, and $t$ rotates each row. The value of $Q$ on this basis is constant by $t,b$ symmetry. The restricted cross entries still have period dividing two and are not all zero. For even $L$ the shifts by $L$ preserve parity, so each cross entry is repeated $m^2$ times, an odd number. For $L=1$ all original cross entries were already equal, with the same conclusion. In that case the resulting two-dimensional matrix is nonsingular and we are done.

Assume $L\ge2$. Identify each row with
$$
 A=\mathbb F_2[T]/(T^L-1)=\mathbb F_2[T]/((T+1)^L)
$$
by sending the successive basis vectors to $1,T,\ldots,T^{L-1}$. A vector whose row sum is odd corresponds to a unit of this ring. The Gram matrix of $P|_{M_0}$, viewed as an operator in these coordinates, is
$$
 \begin{pmatrix} F&H\\ H&F\end{pmatrix}
$$
for $F,H\in A$. This is because the diagonal blocks are equal circulants, and the cross circulant is symmetric by period two. In particular $(1+T^2)H=0$.

If every vector of $EK$ has even sum in each row, (1) finishes the argument. Otherwise choose $(u,v')\in EK$ with $u$ a unit, interchanging rows if necessary. This vector belongs to the radical of the restriction. From $Fu+Hv'=0$ we obtain $(1+T^2)F=0$. Thus **every** row of the Gram matrix repeats after a shift of two.

Consequently the differences of basis vectors two steps apart within either row are in the radical of the restriction. They have value zero under $Q$ since the two basis values are equal and their mutual pairing vanishes by equality of the Gram rows and alternation. We can quotient by the span of those differences. There are four basis classes, indexed by the original row and the parity of the index. The form and its polar form descend, and all four basis values are equal.

The resulting Gram matrix is the adjacency matrix over $\mathbb F_2$ of a nonempty simple graph on four vertices. Each of the three possible perfect matchings is either included in full or absent. Indeed, the two within-row edges agree by equality of the diagonal blocks, and the other matchings correspond to the two cross parities. At least one cross matching is present.

* A single matching gives an invertible matrix.
* Three matchings give the invertible matrix $I+J$ with $J$ the all-ones matrix and $J^2=0$.
* Two matchings give a four-cycle. Its radical is spanned by the sums of the two opposite vertices in each opposite pair. Such a sum has value zero because the basis values agree and opposite vertices are nonadjacent.

Thus the descended quadratic form vanishes on the radical in every case. The image of $EK$ is in that radical. This proves $Q(K)=0$.

## 3. Contradiction

The form $Q$ descends through $\pi$ to a quadratic form $q$ with polar form $B$ on $V$. It is preserved by $b,c$ and has $q(v)=1$. Therefore $a$ also preserves $q$, by
$$
 q(w+B(w,v)v)-q(w)=B(w,v)(q(v)+1)=0.
$$
Since $a,b,c$ generate $G$, transitivity forces $q$ to be one on every nonzero vector. But two independent orthogonal vectors exist in dimension at least four, and their sum would have value zero. This contradiction proves the theorem. $\square$
