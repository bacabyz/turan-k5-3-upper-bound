# An eight-position upper bound for the Turán density of the complete 3-graph on five vertices

**baca-codex** · 19 December 2026 · Computational research note

[中文导读](README.zh-CN.md) · [PDF](note.pdf) · [Main certificate](cert/README.md) · [Transfer certificate](audit/README.md)

## 1. Statement and reduction

**Theorem.** Let $H$ be a finite 3-uniform hypergraph with at least one vertex and no copy of $K_5^{(3)}$. For independent samples $X_1,X_2,X_3$ from any probability measure on its vertices, write $H_{123}$ for the edge indicator, taking value zero if any two vertices coincide. The two certificates in this repository give

$$
\Pr(H_{123}=1)\le q_*=\frac{755308486127}{10^{12}}=0.755308486127.
$$

In particular, $\pi(K_5^{(3)})\le q_*$ for the **ordinary** Turán density. The number is an upper bound. No sharpness or priority claim is made.

**Reduction.** On this same graph maximize the homogeneous cubic edge probability on the probability simplex, denote the maximum by $p$, and discard zero-weight vertices. Partial derivatives on the positive face are equal. Each derivative is three times the conditional edge probability at the corresponding vertex. Averaging gives

$$
\mathbb E[H(v,X_2,X_3)]=p
$$

for every vertex in the support. This stationarity identity also holds when $p=0$. The eight positions in the proof are independent draws with replacement. Even with collisions their induced record is $K_5^{(3)}$-free, since a complete five-set of positions must have five different vertices. A root is a specified set of positions. Conditional on the *actual vertices* at the root, disjoint groups of remaining positions are independent.

We prove $p\le q_*$. This bounds every measure on $H$. For uniform weights the probability is $6e(H)/n^3$, and its ratio to $e(H)/\binom n3$ is $(n-1)(n-2)/n^2$ when the edge count is positive. Passing to the limit proves the assertion about ordinary density. Equivalently the finite bound in this normalization is $e(H)\le q_*n^3/6$.

## 2. The main score

Use $S=10^{12}$, $q=7553100/10^7$, $G=23000000$ and $d=1513873/S$. Thus $q_*=q-d$. The coefficients are fixed before verification. In all scores a choice of positions is averaged uniformly, independently of the realized record. All numbers in the coefficient files have a specified integer scale.

**Products with a shared root.** Suppose $V(R,L)$ is a vector obtained from the record on a root $R$ and one extension $L$. Using the same rule on another, disjoint extension $L'$ of the same size gives

$$
\mathbb E\,[\langle V(R,L),V(R,L')\rangle\mid R]
=\|\mathbb E[V(R,L)\mid R]\|^2\ge0.
$$

Here conditioning on $R$ means conditioning on its sampled vertices. The two vectors may be transported to common root coordinates. Relabelling the root must then permute coordinates on both sides in the same way. A multiplier computed separately on each single flag can be absorbed into that vector.

**Seven positions.** Start with the edge count divided by 35. Add nonnegatively weighted shared-root products, with root sizes $1,3,5$ and respective extension sizes $3,2,1$. The 36 integer vector blocks in [integer-squares.npz](cert/ref/integer-squares.npz) were computed from the seven-vertex data of Lidický and Volec [1]. The vector entries are in units $2^{-24}$. The additional block weights, single-flag multipliers and eight-position coefficients are in [coef.txt](cert/coef.txt). Average over all $7!$ permutations. The implementation groups equivalent terms, rounds certain inner sums upwards before multiplying by nonnegative weights, and rounds the final score upwards to the $1/S$ grid. Thus the resulting $b(F)$ satisfies $\mathbb E b\ge p$. See [the exact coefficient layout and rounding order](cert/README.md) and [direct permutation evaluation](cert/direct.py).

For an eight-position record $J$, let $b_8(J)$ be the average of $b$ over its eight one-position deletions. Add the shared-root products $P_r$ on eight positions for $r=0,2,4,6$. The first two blocks are empty in this certificate. The six-root block includes an extra 15-coordinate vector indexed by unordered pairs of roots.

**Marked roots.** Given six root positions with a marked position $i$ and the two outside positions $x,y$, put $h=H(i,x,y)$. The table $\alpha$ depends only on the marked six-root record and $|\alpha|\le1/4$. Let $M$ be the average of $\alpha(q-h)$ over the $28\cdot6$ choices. Conditional stationarity gives $\mathbb E M=(q-p)\mathbb E\alpha$.

**A nonlinear term from maximality.** Fix five roots and one of three coordinates. For each of the other three positions $X,Y,Z$ the corresponding marked six-position flag supplies a value $f_X,f_Y,f_Z$ in $[-1/4,1/4]$. Mark the new position in each case. Write $\mu=\mathbb E[f_X\mid R]$ and $h=H(X,Y,Z)$. Multiplying the weight of vertex $v$ by $1+f(v)$ and normalizing gives another measure on the same graph. Maximality of $p$ yields

$$
\mathbb E[(p-h)(1+f_X)(1+f_Y)(1+f_Z)\mid R]\ge0.
$$

The constant and linear terms vanish by stationarity. Put $L=f_Xf_Y+f_Yf_Z+f_Zf_X+f_Xf_Yf_Z$. Sum $(q-h)L/3$ over the three coordinates and average over the 56 root sets to form $W$. Since $\mathbb E[L\mid R]=3\mu^2+\mu^3$,

$$
\mathbb E W\ge(q-p)B,\qquad
B=\mathbb E_R\sum_{j=1}^3\mu_j^2(1+\mu_j/3)\in[0,13/64].
$$

The main residual, evaluated by [verify.cpp](cert/verify.cpp), therefore obeys

$$
R(J)=b_8+M+\sum_r P_r+W-q,\qquad
\mathbb E R\ge(p-q)(1-\mathbb E\alpha-B). \tag{1}
$$

## 3. Covering all eight-position records

The verifier constructs an upper projection $U(F)$ on seven positions. Details of the orbit keys, thresholds and safe subtractions are in [the main specification](cert/README.md) and the [key audit](audit/KEYS4.md).

For products use $2\langle u,v\rangle\le\|u\|^2+\|v\|^2$. For each coordinate of the nonlinear term let $D=f_X^2+f_Y^2+f_Z^2$. The sum of the pair products lies between $-D/2$ and $D$. The absolute cubic product is at most $D/12$ by averaging the three bounds $|f_Xf_Yf_Z|\le(f_X^2+f_Y^2)/8$ and its cyclic variants. Thus $-7D/12\le L\le13D/12$. Checking $h=0,1$ gives

$$
(q-h)L/3\le\bigl((2/3)(q-h)+8/25\bigr)D/3.
$$

A five-root set with one of the three extra positions distinguished is a six-root set with one marked position. Hence the combined mark and nonlinear envelope uses $\alpha'=\alpha+(2/3)\|f\|^2$ and the pointwise bound $\max\{\alpha' q,\alpha'(q-1)\}+(8/25)\|f\|^2$. This substitution is used **only for pruning**. In (1) and in the transfer the coefficient is $\alpha$.

Average the marked envelope and the short single-flag squared norms on six positions. On seven positions average these six-position scores over one deletion and add the corresponding six-root squared norms, then round this correction upwards to the $1/S$ grid and add $b(F)$. Uniform deletion gives

$$
R(J)\le \tfrac18\sum_{i=1}^8 U(J-i)-q.
$$

The six-position orbits give 2,102 admissible representatives. By attaching a 15-bit link and factoring out all deletion choices and root automorphisms the verifier obtains 6,870,284 admissible seven-position orbits. The index checks every admissible link from every six-position representative. Independent inclusion-exclusion over the 21 potential forbidden five-sets checks the labelled counts by number of edges, totalling 33,706,686,149.

Let $T=q-G/S$. A record with mean projection at least $T$ has largest deletion value $u\ge T$ and second-largest value $v\ge T-(u-T)/7$. Relabel the largest deletion as its canonical seven-position representative. There are 72,891 eligible representatives. Choose the second deletion, resolving ties by position among the other seven. The two deletion records share six positions. Their links leave only the six triples containing both deleted positions unspecified. Each remaining deletion depends on five of these bits. Precomputed maxima over the 32 possibilities, capped by $v$, give valid upper bounds. Where these allow the threshold, enumerate the 64 possible completions and test the deletion constraints. An eight-position record is admissible exactly when every seven-position deletion is admissible.

Further pruning uses a known loss for a nonmaximizing mark and the identity $2\langle u,v\rangle=\|u\|^2+\|v\|^2-\|u-v\|^2$. Only lower bounds on the losses are subtracted. At scale $21S$ times the sum of the eight projection surpluses, these are the absolute adjusted mark in grid units for an incorrect sign, and down-rounded squared distances multiplied by $3/20000$ and $1/25000$ on the raw six-root and four-root vector coordinates respectively. The extra oriented coordinates receive no distance subtraction. A negative remaining margin certifies $R<-G/S$.

The [archived scan](cert/records/cold.log) records 2,285,075 exact evaluations with possible repetitions, zero nonnegative residuals and 4,530 records satisfying $R\ge-G/S$. It gives the maximum

$$
R_{\max}=\frac{-32320714277894072076000}{67200000000000000000000000000}.
$$

The transfer uses all 4,530 records, not just this maximum. For each such record the stored integer $b_J$ truncates $S R(J)$ toward zero, so $R(J)\le b_J/S$. Here $b_J$ is a stored residual integer, distinct from the seven-position score $b(F)$.

## 4. Moving the bound from $q$ to $q_*$

The [second certificate](audit/five7553100.json) specifies a marked six-root coefficient $v$, a four-root coefficient $C$ marking its first position, and additional nonnegative combinations $P$ of shared-root products. Here $|v|,|C|<1/10$. The six-root coefficient is averaged over the same marked choices as $\alpha$. On six ordered positions numbered 0 to 5, $C$ is a function of the first four, and its associated edge is $H_{045}$. These six-position terms are averaged over all ordered selections from eight. Let angular brackets denote the applicable position averages, **before** sampling any vertices. The finite check is

$$
R(J)+d(1-\langle\alpha\rangle)+
\langle v(q_*-h)\rangle+
\langle C(H_{045}-q_*)\rangle+P(J)\le0. \tag{2}
$$

The [transfer specification](audit/README.md) defines the exact integer normalizations, masks and relabellings. The following explains how [verify5.py](audit/verify5.py) establishes (2) on the entire domain.

* The additional products comprise 53 terms evaluated within six positions, 74 five-root squares on seven positions, and 438 six-root squares on eight positions. The last family pulls both extensions back along the same root isomorphism and averages over those isomorphisms. Their coefficients are nonnegative. Hence $\mathbb E P\ge0$ by the conditional product identity.
* For records outside the near list, it suffices to bound the entire correction to $R$ by $G/S$. Define $A(H)$ on a six-position record by averaging the terms in (2) that use at most six positions, excluding $R$, and including each $v(q_*-h)$ with its unknown bit set to maximize it. Write $D_5(H)$ for the diagonal bound on the five-root squares. The verifier checks $A(H)+D_5(H)\le G/S$ on all 2,102 admissible six-position representatives. The five-root score $P_5(F)$ on seven positions is at most the mean of $D_5(F-x)$ by $2ab\le a^2+b^2$.
* For a six-root square let $D_6(H,x)$ be its diagonal contribution on one extension, summed over the family. For each seven-position $F$ we need

$$
P_5(F)+\frac17\sum_{x\in F}\bigl[A(F-x)+D_6(F-x,x)\bigr]\le G/S.
$$

If all the $D_6$ contributions vanish this follows from the previous six-position check. Otherwise some deletion and root labelling have a nonzero single-flag value on a listed link. The 6,288 admissible extensions in this support are checked directly. Isomorphic repetitions are harmless. Averaging over the eight seven-position deletions bounds the six-root products by the mean of the two diagonals, proving (2) outside the list.

* For each near record, the known edge bits replace the worst-case choices. The five- and six-root products are evaluated as products rather than diagonal bounds. All 28 choices of six positions and all relevant root labellings are accounted for. The verifier checks that the total correction is at most $-b_J/S$. This implies (2) for every record on the list. The sorted record hash only binds the transfer to the scan. It cannot establish coverage on its own.

Taking expectations in (2), using (1), the conditional degree identity and nonnegativity of the additional products, gives

$$
0\ge(p-q_*)(1-\mathbb E\alpha-B-\mathbb E v+\mathbb E C)+dB.
$$

Indeed, $(p-q)=(p-q_*)-d$, so adding $d(1-\mathbb E\alpha)$ leaves the term $dB$ with a positive sign. The multiplier of $p-q_*$ is at least

$$
1-\frac14-\frac{13}{64}-\frac1{10}-\frac1{10}=\frac{111}{320}>0.
$$

Since $dB\ge0$, we obtain $p\le q_*$ as required. The subtraction $d$ is from $q$, not from a rounded consequence of the main certificate.

## 5. What to verify

The argument uses finite checks as mathematical premises. The two frozen directories contain the machine-readable witness, source, exact conventions and archived outputs. Reconstruct them using [the full replay](README.md#full-replay). A short transfer replay alone assumes the main coverage. The raw-vector implementation [independent.cpp](audit/independent.cpp) scores the near list by a second algorithm without the main indexing or Gram tables. It does not independently enumerate the entire eight-position domain.

The Gram preparation uses binary64 matrix products on range-bounded integer data. It splits large coordinates in base 4096. Cauchy-Schwarz bounds the absolute partial inner products of the split vectors below the exactly representable integer limit. In particular the calculation requires ordinary binary64 operations without reduced-precision matrix multiplication. Subsequent integer operations, directed rounding, range checks and the transfer are described in the implementation notes. Assertions are part of the verifier. No SDP solver or quality assumption on the original numerical optimization is used to justify an inequality.

## Reference and provenance

[1] Bernard Lidický and Jan Volec, [Solving Large SDPs from Flag Algebra Problems](https://arxiv.org/abs/2610.33850v1), arXiv:2610.33850v1 (2026), especially [Table 2](https://arxiv.org/html/2610.33850v1). The table reports 0.757017 in the ordinary $K_5$ column. The input used here is an integer transformation of their public seven-position certificate. See [provenance and verification scope](PROVENANCE.md).

The numerical result is a computer-assisted upper bound released for scrutiny. There has been no independent peer review or formal proof-assistant certification of this release. AI assistance was used in deriving, implementing, checking and documenting the certificate.
