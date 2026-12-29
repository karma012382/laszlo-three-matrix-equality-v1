# Equality in László's inequality for three real matrices

Kangsu Kim | ORCID 0009-0003-3133-8151 | KΛRMA Research | KARMA082@proton.me

**Abstract.** For three real matrices put $D=A[B,C]+B[C,A]+C[A,B]$ and $S=\|A\|^2\|[B,C]\|^2+\|B\|^2\|[C,A]\|^2+\|C\|^2\|[A,B]\|^2$ in the Frobenius norm. Hu, Lian and Tian proved László's inequality $\|D\|^2\le\frac32S$ in every order and asked which triples attain equality. If $S>0$, these are exactly the triples of nonzero, pairwise orthogonal matrices of trace zero whose rows and columns lie in one common plane. Zixuan He stated this classification earlier, in an abstract that relies on the computer certificate of Hu, Lian and Tian. We give a written proof that does not use the certificate. We also classify equality in Shikunov's stronger inequality $\sqrt2\|D\|\le\mu$, where $\mu$ is a nuclear norm, and find one further class there. The proof follows Shikunov's analytic argument and tracks strictness at every step.

## 1. Equality and its support

**The question.** For $n\ge2$, which triples attain equality in the inequality $\|D\|^2\le 3S/2$ proved by Hu, Lian and Tian [2, Theorem 1.1]? They ask this in [2, Section 7]. In order one every triple commutes.

Write $(A_1,A_2,A_3)=(A,B,C)$ in $M_n(\mathbb R)$, $[U,V]=UV-VU$ and $K_i=[A_j,A_k]$ for cyclic $(i,j,k)$. Use the Frobenius inner product $\langle U,V\rangle=\operatorname{tr}(U^*V)$ and its norm, where $X^*$ denotes the transpose for real matrices and the conjugate transpose in complex coordinates. Set

```math
D=\sum_i A_i K_i,\qquad S=\sum_i\|A_i\|^2\|K_i\|^2,\qquad \tau=\operatorname{tr}(D)/3.
```

For a real plane $E$, let $P_E$ be orthogonal projection onto $E$, $M(E)=\{Y:Y=P_EYP_E\}$ and $\mathfrak{sl}(E)=\{Y\in M(E):\operatorname{tr}Y=0\}$.

**Theorem A.** We have $2\|D\|^2\le3S$. The case $S=0$ occurs precisely when a matrix is zero or all three commute pairwise. Then $D=0$. For $S>0$, equality holds exactly when all three matrices are nonzero, pairwise orthogonal and in $\mathfrak{sl}(E)$ for some plane $E$.

**Theorem B.** On matrix space put $T(Y)=\sum_i A_i\operatorname{tr}(K_iY)$ and let $\mu$ be the sum of the singular values of $T$. Then $\sqrt2\|D\|\le\mu$. Equality holds exactly in the following cases.

**(0)** The matrices $A_1,A_2,A_3$, which we call the generators, are linearly dependent or commute pairwise.

**(i)** Their span is $\mathfrak{sl}(E)$ for a plane $E$.

**(ii)** Their span contains $P_E$, they commute with $P_E$, and their restrictions commute pairwise on $E^\perp$ but fail to do so on $E$.

The classification in Theorem A was stated earlier by Zixuan He [5], and the bound in Theorem B is due to Shikunov [4, Theorem 1.1]. Section 15 gives the details.

For example, $(P_E,E_{12},E_{21})$ on the first two coordinates gives $\mu^2=2\|D\|^2=4$ and $3S=12$. Thus case (ii) matters even though it cannot give positive equality in A. In contrast, replacing $P_E$ by $E_{11}-E_{22}$ gives equality in both theorems.

**Remark.** If $T$ has rank three, equality in B is equivalent to equality in A after a change of generators, by the real form of [4, Corollary 4.3]. Indeed, in (i) one may choose an orthogonal basis of the traceless space. Conversely, equality in A forces equality in B by the bounds of Section 2, and equality in B is invariant under a change of generators. Case (ii) has rank one and is not visible in A.

### How to test a triple

Equality with $S>0$ can be tested directly. It holds exactly when $\operatorname{tr}D\ne0$, which makes all $A_i$ nonzero, and $P=2D/\operatorname{tr}D$ satisfies

```math
P=P^*=P^2,\quad \operatorname{tr}P=2,\quad PA_i=A_iP=A_i,\quad
\operatorname{tr}A_i=0,\quad \langle A_i,A_j\rangle=0\quad(i\ne j).
```

This recovers the unique plane without a choice of basis.

**Outline of the proof.** Sections 2 and 3 deduce A from B, so it remains to prove B. If $D=0$, equality in B amounts to case (0). If $D\ne0$ but $\operatorname{tr}D=0$, equality forces the singular vectors of $T$ for positive singular values onto one plane, and counting dimensions leaves only case (ii) (Sections 4 and 5). If $\operatorname{tr}D\ne0$, we balance the generators and test $D$ against a matrix of Frobenius norm $\sqrt2$ whose Hermitian part is a nonnegative multiple of a Hermitian matrix $X$ with $\|X\|^2=2$ (Section 3). If the largest eigenvalue $x$ of $X$ is at most one, equality forces the common plane (Section 6). If $x>1$, the inequality is strict. A shift settles small off-diagonal blocks (Sections 6 and 7), and the rest reduces to 26 polynomial inequalities in one variable (Sections 8 to 14).

## 2. From the nuclear norm to the plane

Let $V,U$ have columns $A_i,K_i^*$ in matrix space. Jacobi and cyclicity give

```math
D=\sum_iK_iA_i,\qquad T=VU^*,\qquad U^*V=\tau I_3,\qquad
\mu\le\sum_i\|A_i\|\|K_i\|\le\sqrt{3S}.
```

The last two bounds use the nuclear norm triangle inequality on rank-one terms and Cauchy-Schwarz. Both $T$ and $D$ are alternating trilinear. Under $V\mapsto VR$ with $R$ invertible they scale by $\det R$, while $U$ becomes $(\det R)UR^{-*}$ by cofactors. Thus equality in B is invariant under this change. We only change generators in A after recording the equalities in the displayed chain.

### Computation on a plane

After an orthogonal change of basis carrying $E$ to the span of the first two coordinate vectors, use $F_1=E_{11}-E_{22}, F_2=E_{12}+E_{21}, F_3=E_{12}-E_{21}$. Here $E_{jk}$ are the matrix units. The three matrices form an orthogonal basis with squared norms two. For $F(u)=\sum u_j F_j$, direct multiplication gives

```math
[F(u),F(v)]=-2F(u\times v)^*,\qquad
D(F(u_1),F(u_2),F(u_3))=-6\det[u_1,u_2,u_3]P_E.
```

Indeed both identities follow on basis vectors by alternation. In case (i), change to this basis. Then $K_i=-2F_i^*$ and $\mu=12=\sqrt2\|D\|$. More generally if $A_i\in M(E)$ and $\tau\ne0$, their traceless parts are independent by the trace formula, so we can arrange $A_i=F_i+\alpha_iP_E$. Now $U^*U=8I$, $V^*V=2(I+\alpha\alpha^*)$ and $D=-6P_E-2F(\alpha)^*$. Hence

```math
\mu=4(2+\sqrt{1+\|\alpha\|^2}),\qquad 2\|D\|^2=16(9+\|\alpha\|^2).
```

The difference of the squares is $64(\sqrt{1+\|\alpha\|^2}-1)$, zero exactly in (i).

### Deduction of A assuming B

If equality holds in A with $S>0$, all three products $\|A_i\|\|K_i\|$ are equal and positive. Case (0) has $D=0$. In (ii) the generators are independent, since otherwise their span, which contains $P_E$ and commutes with it, would be commutative. So we may choose $(P_E,A'_2,A'_3)=VR$ with $R$ invertible, and put $K'_{1}=[A'_2,A'_3]$, $\kappa=1/\det R$. Then $K'_{1}$ is supported on $E$, and the original maps satisfy

```math
T(Y)=\kappa P_E\operatorname{tr}(K'_{1}Y),\qquad D=\kappa K'_{1}.
```

This proves sufficiency in B(ii). Using the original first commutator here would fail for $(E_{12},P_E,E_{21})$, whose first commutator vanishes. Here $T$ has rank one and, under the assumed positive equality in A, every $\|A_i\|\|K_i\|$ is positive. Pair $T$ with unit left and right singular vectors, the left one parallel to $P_E$. Equality in the triangle bound forces every $A_i$ parallel to $P_E$, a contradiction.

## 3. The orthogonality test and a variance estimate

In (i) put $A_i=F(u_i)$, $R_0=\prod_i\|u_i\|^2$ and let $\lambda$ denote the eigenvalues of the Gram matrix of the unit directions $u_i/\|u_i\|$. Write $e_j$ for elementary symmetric functions. The plane formulas and the squared area identity give $\|D\|^2=72R_0 e_3$, $S=16R_0 e_2$ and $e_1=3$. Thus

```math
3S-2\|D\|^2=16R_0(e_1e_2-9e_3)
=16R_0\sum_{\rm cyc}\lambda_1(\lambda_2-\lambda_3)^2.
```

All eigenvalues are positive, so equality means all are one. This proves the orthogonality test in both directions. The determinant formula gives $P=P_E$, and conversely the projection test puts all matrices on its range. If $S=0$, then for each $i$ either $A_i=0$ or $K_i=0$, so some $A_i$ is zero or all three commute. The converse is clear, and $D=0$ in both cases. This finishes the deduction.

### A dual expression

We prove B. If $D=0$, equality means $T=0$. Dependence gives this by alternation, and for independent columns $VU^*=0$ forces $U=0$. Hence assume $D\ne0$. For any decomposition $T=\sum |M_j\rangle\langle N_j|$, with this notation denoting $Y\mapsto M_j\langle N_j,Y\rangle$, we have

```math
D=\tfrac12\sum_j(M_jN_j^*+N_j^*M_j),\qquad
\sqrt2\|D\|=\sum_j\operatorname{Re}\langle N_j,J_W M_j\rangle,\quad W=\sqrt2D^*/\|D\|.
```

The first expression is linear in the operator by expansion in matrix units and agrees on $VU^*$ by Jacobi. The second follows by taking the trace against $W$. Write $J_H M=(HM+MH)/2$, $A_H M=(HM-MH)/2$. Split $W=tX+i\ell Z$ into Hermitian and skew-Hermitian parts with $\|X\|^2=\|Z\|^2=2$, $t,\ell\ge0$, $t^2+\ell^2=1$. If a coefficient vanishes use any Hermitian matrix of the prescribed norm. We use complex coordinates for these estimates, extending the inner product conjugate-linearly in the first slot.

### Centering

For a unit matrix $N$ put $\mathcal C Y=Y-\langle N,Y\rangle N$. For Hermitian $G,H$ put $U_\pm N=(GN\pm NH)/2$. Let $h_1,g$ be the means of the eigenvalues of $G,H$ under the squared row and column norms of $N$ in their respective eigenbases. Let $V_0$ be the average of the two variances. Then

```math
\langle N,U_+N\rangle=(h_1+g)/2,\qquad
\|\mathcal C U_+N\|^2+\|\mathcal C U_-N\|^2=V_0
```

by the parallelogram law. On $[m,M]$ a variance with mean $h$ is at most $(M-h)(h-m)\le(M-m)^2/4$, by averaging $(M-x)(x-m)\ge0$.

## 4. The trace-zero branch

For Hermitian $X$ let $\rho_j=\sum_k(|N_{jk}|^2+|N_{kj}|^2)/2$ in its eigenbasis, $H_X=\sum\rho_j x_j$, $V_X=\sum\rho_j x_j^2-H_X^2$. Entrywise,

```math
\|\mathcal C J_XN\|^2+\|A_XN\|^2=V_X\le1.
```

Indeed $(M-m)^2\le2(M^2+m^2)\le4$ for distinct extreme eigenvalues. If all eigenvalues coincide, $V_X=0$. Equality $V_X=1$ requires simple eigenvalues $1,-1$, all others zero and mass one half at each extreme. In particular both rows and columns are supported on that plane.

The identity $[U_+,J_Z]=[U_-,A_Z]$ shows that the imaginary parts of $\langle U_+N,J_ZN\rangle$ and $\langle U_-N,A_ZN\rangle$ coincide by self-adjointness. Centering leaves these parts unchanged since all four means are real. Expanding the square, bounding the cross term by $2t\ell\|\mathcal C U_-N\|\|A_ZN\|$ and completing a square gives

```math
\|\mathcal C (tU_++i\ell J_Z)N\|^2\le t^2 V_0+\ell^2 V_Z.
```

For $G=H=X$ use uncentered commutators in the cross term to obtain

```math
\|\mathcal C J_WN\|^2\le t^2 V_X+\ell^2 V_Z-(t\|A_XN\|-\ell\|A_ZN\|)^2.\tag{1}
```

### Classification when $\tau=0$

Take a real singular decomposition $T=\sum\sigma_j|M_j\rangle\langle N_j|$ with positive singular values. The two systems are mutually orthogonal since $U^*V=0$. Since $N_j\perp M_j$, the pairing $\langle N_j,J_WM_j\rangle$ equals $\langle N_j,\mathcal C J_WM_j\rangle$ with $\mathcal C$ taken along $M_j$. So (1) bounds it by one, which gives B. All $\sigma_j$ are positive, so at equality each pairing is one, and (1) forces $V_X(M_j)=1$ if $t>0$ and $V_Z(M_j)=1$ if $\ell>0$. Applying (1) also to $J_W^*=J_{W^*}$, which replaces $Z$ by $-Z$, shows that both systems are supported on the same plane for any active component $X$ or $Z$. This is a real plane since the corresponding squared matrix is a real projection.

Since $D\ne0$ the generators are independent, so $V$ is injective, $r=\operatorname{rank}T=\operatorname{rank}U\ge1$ and the $N_j$ span the range of $U$. Rotate generators with determinant one so that $K_i=0$ for $i>r$. The first $r$ generators then span the range of $T$, which is the span of the $M_j$. Hence all $K_i$ and the first $r$ generators lie in $M(E)$. Rank three would give two orthogonal three-spaces in dimension four.

At rank two the first two generators commute. Independent commuting two-by-two matrices span the identity together with a nonscalar matrix. Indeed for nonscalar $H$ choose $v,Hv$ independent, then any commuting map is determined by its value on $v$ and lies in the span of $I,H$. Thus $P_E=c_1A_1+c_2A_2$, and $[P_E,A_3]$ is a nontrivial linear combination of the first two commutators. It is supported on $E$ but its compression there vanishes, contradicting independence.

## 5. Balancing and the largest eigenvalue

At rank one write $K=[B,C]$. Then $A$ commutes with $B,C,K$, and $\operatorname{tr}K=\operatorname{tr}(AK)=0$. The same centralizer argument gives $A=\alpha P_E+\beta K$ and $\beta\operatorname{tr}(K^2)=0$. If $\beta\ne0$, Cayley-Hamilton gives $K^2=0$, so $D=\alpha K$ while $\|A\|^2=2\alpha^2+\beta^2\|K\|^2$, contradicting equality. Thus $A=\alpha P_E$ with $\alpha\ne0$. Since $A$ commutes with $B$ and $C$, all generators commute with $P_E$. Their only nonzero commutators are multiples of $K$, which lies in $M(E)$. This is case (ii).

### Nonzero trace

Make $V$ orthonormal and rotate to diagonalize $U^*U=\operatorname{diag}(s_i^2)$. All $s_i>0$ since $U^*V=\tau I$. Scale column $i$ of $V$ by $\sqrt{s_i/(s_1s_2s_3)}$. The cofactor rule gives $V^*V=U^*U$, so $\mu=\sum\|A_i\|^2$ by the polar decompositions. Replace $V$ by $-V$ if necessary so that $\tau>0$, and form $W$ from the new $D$. The identities $V^*V=U^*U$ and $\mu=\sum\|A_i\|^2$ persist under special orthogonal changes. Pad by zero rows and columns to $n\ge4$ if needed. This changes neither $\|D\|$ nor the nonzero singular values of $T$, so strictness also descends. In case (i) the plane descends since it is the range of $D$.

Now $t\operatorname{tr}X=\operatorname{tr}W>0$. Diagonalize real symmetric $X$ with $x=x_1$ largest. In the kernel of $a\mapsto(Va)_{11}$ choose a two-space and diagonalize the Gram form on it. Completing an oriented orthonormal basis gives $B_{11}=C_{11}=0$ and $B\perp C$. Put $K=[B,C],L=[C,A],M=[A,B]$. The matrices $K,B,C$ are nonzero. Let $N_i$ be $K,B,C$ divided by their norms, let $p_i$ be the squares of those norms and let $G_i$ be, respectively, $A^*,L^*,M^*$. Project by $\Pi_1$ onto $N_1$ and by $\Pi_2=\Pi_3=\Pi$ onto the span of $N_2,N_3$. Then

```math
\|G_i\|^2=p_i,\quad \Pi_i G_i=\tau N_i/\sqrt{p_i},\quad H_i=H_X(N_i),\quad
r_i=\|(1-\Pi_i)J_WN_i\|,\quad S_i=\sqrt{1-r_i^2}/t-H_i.
```

By trace cyclicity we can interchange $A,K$ in the first dual term. Each term is bounded by

```math
\sqrt{p_i}\operatorname{Re}\langle G_i,J_WN_i\rangle
\le t\tau H_i+\sqrt{p_i^2-\tau^2}\,r_i\le p_i-t\tau S_i
```

by Cauchy-Schwarz on the perpendicular part and on the pair $(\tau,\sqrt{p_i^2-\tau^2})$. Here $r_i\le1$ by (1), since $\Pi_i$ dominates the projection onto $N_i$, and $\tau\le p_i$ since $\Pi_i$ is a contraction. Summing and using (1) gives

```math
\sqrt2\|D\|\le\mu-t\tau\sum S_i,\qquad S_i\ge\sqrt{1-V_X(N_i)}-H_i.\tag{2}
```

## 6. Strictness away from the plane

**If $x\le1$.** The spectral width is at most two. Thus $V_X\le(x-H_i)(2-x+H_i)$, giving $S_i\ge|1-x+H_i|-H_i\ge1-x$. Since $t\tau>0$, equality in B forces $\sum_i S_i\le0$ by (2), hence $x=1$ and $S_i=0$ for each $i$. Consequently $\sum\rho_j x_j^2=1$ for each $N_i$. All $|x_j|\le1$, and $1,-1$ together would force trace zero. Thus the matrices $N_i$ are supported on the $+1$ eigenspace $E$. Its dimension is at most two and at least two since $B\ne0$ and $B_{11}=0$. Hence $X=P_E$.

Here $H_i=1$, $V_X=0$, $r_i^2=\ell^2$. If $\ell>0$, (1) forces $V_Z=1$ and $A_ZN_i=0$. Then $B,C$ are supported on the two simple extreme eigenlines of $Z$ and diagonal there, contradicting $K\ne0$. Thus $t=1,r_1=0$. Equality in the first term gives $p_1=\tau$, whence $A^*=\sqrt{p_1}N_1$. All generators are supported on $E$ and Section 2 gives (i).

**If $x>1$.** Set $z=\sqrt{2-x^2}$, $\gamma=x-1$, $d=x^2-1=1-z^2$, $P=E_{11}$, $Q=I-P$. All other $|x_j|\le z$. In sums without limits below, $i=2,3$. Define

```math
e=\sum\|QN_iQ\|^2,\quad v=\min\left(\sum\|QN_iP\|^2,\sum\|PN_iQ\|^2\right).
```

We prove strictness. For the next estimate take the smaller mass on the column side, interchanging row and column roles and reversing the shift signs if necessary.

### A shifted estimate following [4, Theorem 2.1]

For $0<\sigma\le x-z$ put $c=(x+z+\sigma)/2$, $c_0=c-\sigma$, $c'=\sqrt{2-c^2}$, $\eta=x-(c+c')/2$, $\beta=\sigma(x-\sigma/2)$. Shift $J_X$ by $+\sigma A_P$ on $K$ and $-\sigma A_P$ on $B,C$. The total correction is zero by Jacobi, being proportional to $\operatorname{tr}(P\sum_{i=1}^3[A_i,K_i])$. These are the operators $U_+$ with $(G,H)=(X\pm\sigma P,X\mp\sigma P)$. The widths are bounded by $2c,2c_0$ in some order. Thus $V_0\le(c^2+c_0^2)/2\le1$ since $\sigma\le x-z$. Repeat (2) using line projections and shifted means $\bar m=(h_1+g)/2$, and put $S^\prime_i=\sqrt{1-(r^\prime_i)^2}/t-\bar m$, with $r^\prime_i$ the norm of the centered shifted image of $N_i$. We obtain $S'_i\ge\sqrt{1-V_0}-\bar m$ for all three terms.

For $K$ put $u=x+\sigma-h_1$, $w=x-\sigma-g$, both nonnegative. The variance bound gives $V_0\le cu+c_0w-(u^2+w^2)/2$. Therefore

```math
4(1-V_0)-(c+c'-u-w)^2\ge (u-w-c+c')^2+4(c'-c_0)w\ge0,
```

where $c'\ge c_0$ because $c^2+c_0^2\le2$. So $S'_1\ge-\eta$, since $\bar m=x-(u+w)/2$.

## 7. Small column mass and the complementary block

For $i=2,3$ set $v_i=\|QN_iP\|^2$ and $m_i=v_i+\|PN_iQ\|^2$. Before shifting, the average second moment is at most $m_i+(1-m_i)z^2$. The change is $-\beta m_i+2x\sigma v_i$. Since $V_0+\bar m^2$ is at most the shifted second moment,

```math
1-V_0-\bar m^2\ge d(1-m_i)+\beta m_i-2x\sigma v_i.
```

If $v\le\beta/(2x\sigma)$, the right side is nonnegative since $\beta\le d$. Then $\bar m^2\le1-V_0\le1$, so $\sqrt{1-V_0}+\bar m\le2$. Factoring $1-V_0-\bar m^2$ shows that the right side divided by two bounds $S'_i$ below. Thus the shifted sum of all three losses is at least $\beta-\eta+(d-\beta)e/2-x\sigma v$. The sum is positive if also $x\sigma v<\beta-\eta+(d-\beta)e/2$.

Take $\sigma=\min(x-z,x/2)$. The first threshold $\beta/(2x\sigma)$ is at least $3/8$. Writing $u=z/x$, we claim $(\beta-\eta)/(x\sigma)>8/25$. For $u\ge1/2$ it equals $(1+u)/2-\sqrt{(1+u^2)/2}/2$, increasing from $3/4-\sqrt{5/32}>8/25$. Otherwise it equals

```math
\frac34-\frac{\sqrt{1+u^2}}{4\sqrt2}
\left(5-2u-\sqrt{4+12(1/2-u)^2}\right).
```

Use $\sqrt{4+12a^2}\ge2+5a^2/2$ for $0\le a\le1/2$. The parenthesis is at most $g=19/8+u/2-5u^2/2\le12/5$. Then $g\sqrt{1+u^2}\le g+6u^2/5\le63/26<43\sqrt2/25$. This proves strictness whenever $v\le8/25$.

### A rank estimate

We use $\|[G,F]\|^2\le2\|G\|^2\|F\|^2$. To see this, a positive top eigenvalue of $F\mapsto[G^*,[G,F]]$ has multiplicity at least two since $[G,F]^*$ is a second eigenvector orthogonal to $F$ by cyclicity. For $G=U_{\rm s}\operatorname{diag}(s_j)V_{\rm s}^*$, $s_1$ largest, choose a unit top eigenvector with $R_{11}=L_{11}$ for $R=V_{\rm s}^*FV_{\rm s}$, $L=U_{\rm s}^*FU_{\rm s}$. Sum $|s_iR_{ij}-s_jL_{ij}|^2$. The first diagonal term vanishes and elsewhere $s_i^2+s_j^2\le\|G\|^2$, including repeated indices $i=j>1$. Cauchy-Schwarz gives the claim.

Write $N_i$ in first row, first column and remaining block as $R_i,U_i,H'_i$. For $K_0=[N_2,N_3]$ we have $QK_0Q=\Lambda+\Xi$ with $\Lambda=U_2R_3-U_3R_2$ and $\Xi=[H'_2,H'_3]$. Thus $\|\Xi\|\le e/\sqrt2$. Project onto the range of $\Lambda$ by $P_0$. In $\operatorname{tr}(P_0\Xi)$ only products of opposite off-diagonal blocks relative to $P_0$ remain, giving absolute value at most $e/2$ by twice-product bounds.

## 8. Two diagonal entries

Assume $K_{11}\ne0$. Put $r=\|QKQ\|/|K_{11}|$, $k_0=|(K_0)_{11}|=|\operatorname{tr}\Lambda|$. Since $P_0$ has rank at most two, $k_0\le\sqrt2rk_0+e/2$. If $r<1/\sqrt2$, then

```math
\|\Lambda\|\le rk_0+e/\sqrt2\le e\left(\frac1{\sqrt2}+\frac{r}{2(1-\sqrt2r)}\right).\tag{3}
```

Transpose if needed and rotate just the normalized pair so $U_2,U_3$ are orthogonal with squared lengths $\lambda_*\ge\nu$, $\lambda_*+\nu=v$. This preserves the relevant norms. Expanding gives $\|\Lambda\|^2\ge v-2\lambda_*\nu-\lambda_* e\ge\phi(v)=v-(2v+e)^2/8$ by completing the square. Since $v\le1-e/2$, $\phi$ is increasing up to this endpoint. If the square of the last bound in (3) is at most $\phi(8/25)$ then $v\le8/25$, also when the endpoint itself is below $8/25$. This implication needs no restriction $e\le1/2$.

For $e\le1/2$ and $v>8/25$ we conclude

```math
r^2\ge(1/2-e)/(1-e/2).\tag{4}
```

Indeed this is immediate for $r\ge1/\sqrt2$. Otherwise put $T_1=\sqrt{16/25-(8/25+e/2)^2}>1/2$. Since $T_1^2=2\phi(8/25)$ and $v>8/25$, the reverse strict comparison in (3) yields $r>(T_1-e)/(\sqrt2(T_1-e/2))$. Cross multiplication for (4) gives the difference $e[3T_1^2/2+3e/4-(1+e)T_1]$. Using $T_1\le5(T_1^2+9/25)/6$, the bracket is bounded below, with $\zeta=e-2/5$, by

```math
5\zeta^3/24+7\zeta^2/20-47\zeta/1500+2/625
\ge4\zeta^2/15-47\zeta/1500+2/625>0
```

by $\zeta\ge-2/5$ and the negative discriminant.

### The second diagonal entry

Order the remaining eigenvalues with $y=x_2$ largest in absolute value. Set $s=2-e$, $a_j=\sum_i(|(N_i)_{1j}|^2+|(N_i)_{j1}|^2)$ for $j>1$, $f=\sum_{j\ge3}a_j$, $b=e-\sum_i|(N_i)_{22}|^2$. We claim

```math
|K_{22}|^2\ge(1-e-f-b/3)|K_{11}|^2.\tag{5}
```

Only $\theta=|K_{22}/K_{11}|<1$ needs proof. The two columns of coordinates of the pair on $E_{12},E_{21}$ form a contraction $\Theta$ with squared norm $2-e-f$. Hence $\det(I-\Theta^*\Theta)\ge0$ gives $|\det\Theta|^2\ge1-e-f$. The first two diagonal entries of $K_0$ are $\det\Theta,-\det\Theta$ up to errors at most $f/2,b/2$ respectively, by bounding the remaining products. Thus $(1-\theta)|\det\Theta|\le(\theta f+b)/2$.

## 9. Controlling the first loss

Consequently $\Psi=e+f+((\theta f+b)/(2(1-\theta)))^2\ge1$. This convex function of $(f,b,e-b)$ vanishes at the origin. At the other vertices of the nonnegative simplex $f+4b/3+(e-b)\le1-\theta^2$, the respective values of $1-\Psi$ are

```math
\theta^2(1-(1+\theta)^2/4),\qquad (39\theta^2-18\theta+7)/64,\qquad\theta^2.
```

All are nonnegative. Strict inequality in the simplex constraint gives positive weight to the origin and would give $\Psi<1$. This proves (5).

For $i=2,3$ put $P_i=1-\sum_j\rho_j(N_i)x_j^2$, $p=P_2+P_3$. Each entry contributes with coefficient $1-(x_j^2+x_k^2)/2$, nonnegative off $(1,1)$ and at least $d$ in the remaining block. Thus $p\ge ed$ and $S_i\ge\sqrt{H_i^2+P_i}-H_i\ge P_i/2$ since $H_i\le\sqrt{H_i^2+P_i}\le1$.

If $0\le a\le\gamma$ and $\sum_j\rho_j(N_1)(x_j-a)^2\le1$, then $S_1\ge-a$ by (2) since the sum equals $V_X(N_1)+(H_1-a)^2$. Outside $(1,1)$ the coefficients are at most one since $z+a\le1$ and $(x-a)^2+(z+a)^2\le2$. Thus $a=\gamma$ always works. For $e\ge1$ we have $p/2\ge d/2>\gamma$. For $K_{11}=0$ use $a=0$. If also $p=0$ then $e=0$ and $K=QKQ$, so $S_1>0$ since $z<1$. These cases give strictness.

### Refining the shift

Assume now $K_{11}\ne0$, $v>8/25$, $e<1$. Set $h=(1-z)/(1+x)$, $H=1+h^2$. Direct substitution gives $Hx=1+2h-h^2$, $Hz=1-2h-h^2$, $0<h\le\sqrt2-1<5/12$. We show $S_1\ge-a$ for

```math
a=\begin{cases}
\gamma q,\quad q=\min(1,e+1/2,e+f+b/3),&y\ge0,\\
\gamma-(14/5)h^2(1/2-e)_+/H,&y<0.
\end{cases}
```

When $y\ge0$ the excess at $(1,1)$ is $(1-q)(d-\gamma^2q)$. For $q=1$ it vanishes. For $q=e+f+b/3$ the slack at $(2,2)$ is $1-(y-a)^2\ge d-\gamma^2 q$, so (5) suffices. If $q=e+1/2$, all remaining eigenvalues lie in $[-z/\sqrt2,z]$. Check the concave slack $1-(x_j-a)^2$ at the endpoints. At $z$ it is at least $d-\gamma^2q$. At the left endpoint its difference from this bound is $(z/\sqrt2-q\gamma)^2+\gamma^2q(1-2q)\ge-2e\gamma^2$. As $4\gamma^2\le2\gamma\le d-\gamma^2q$, (4) covers the excess.

## 10. Projecting the pair together

For $y<0$ put $\rho_*=(1/2-e)_+$ and $c_1=14/5$. Then $0\le a\le\gamma$ by $2(1-h)\ge c_1\rho_* h$. We have $\|QKQ\|^2\ge\rho_* |K_{11}|^2$ by (4) or $\rho_*=0$. The slack on this block is at least $1-(z+a)^2$. Direct expansion gives

```math
\begin{aligned}
&H^2\{\rho_*[1-(z+a)^2]-[(x-a)^2-1]\}\\
&=\rho_* h^2\{8(1-h^2)-2c_1 H+c_1\rho_*[2(1-3h^2)-c_1(1+\rho_*)h^2]\}.
\end{aligned}
```

The first difference inside braces is at least $7/180$ and the square bracket at least $11/48$ by $h^2\le25/144$, $\rho_*\le1/2$. This proves the bound. Both formulas for $a$ also give $\gamma$ at $e=1$.

### Two estimates for the skew component

For Hermitian $Y$ set $v_Y=(A_YN_2,A_YN_3)$, $R_Y=\sum_i\|(1-\Pi)J_YN_i\|^2$, $D_Z=2-R_Z$, $k=68e/125$. The single-vector variance bound gives $D_Z\ge\|v_Z\|^2$. We also need

```math
D_Z\ge(5-\sqrt5)/4>69/100,\qquad
|\operatorname{Im}\langle v_P,v_Z\rangle|^2\le kD_Zs/4.\tag{6}
```

Let $\sigma_1\ge\sigma_2$ be the singular values of $(1-\Pi)J_Z$ on the projected two-space. For each paired right and left singular vector, the normalized sum and difference have Rayleigh quotients differing by $2\sigma_i$. Complete orthonormal systems for zero singular values. Any orthonormal system has Rayleigh sum bounded by the sum of that many largest eigenvalues, by weighting the eigenvalues with diagonal entries of its projection. Apply this also to the negative operator. Since $J_Z$ has eigenvalues $(z_j+z_l)/2$ for descending eigenvalues of $Z$, its two largest eigenvalues are $z_1$ and $(z_1+z_2)/2$, and its two smallest are $z_n$ and $(z_n+z_{n-1})/2$. Put $u=(z_1-z_n)/2$, $w_0=(z_2-z_{n-1})/2$. Then

```math
\sigma_1\le u,\qquad \sigma_1+\sigma_2\le u+(u+w_0)/2.
```

Multiply by $\sigma_1-\sigma_2,\sigma_2$ respectively, add and use Cauchy-Schwarz. Thus $R_Z=\sigma_1^2+\sigma_2^2\le u^2+(u+w_0)^2/4\le(3+\sqrt5)/4$ by the largest eigenvalue of this quadratic form and $u^2+w_0^2\le1$ since $n\ge4$.

Write $N_i=V_i+N'_i$ with $N'_i=QN_iQ$. Rotate the pair to make the latter parts orthogonal, hence also the $V_i$. The sums in (6) are invariant. Conjugating by a complex unitary matrix that fixes the first axis, arrange $PZQ+QZP=c_2 Z_1$ for $Z_1=E_{12}+E_{21}$, $0\le c_2\le1$. The $N_i$ may become complex, but both sides of (6) are unchanged.

## 11. The loss of the pair

We have $\|v_P\|^2=s/4$ and $J_PN_i=V_i/2$. The imaginary-part identity of Section 4 gives

```math
\operatorname{Im}\langle v_P,v_Z\rangle
=\tfrac{c_2}4\sum_i\operatorname{Im}\langle Q(Z_1V_i+V_iZ_1)Q,N'_i\rangle.
```

Indeed the self-pairings with $J_ZV_i$ are real. On the off-diagonal first row and column the displayed map sends $E_{1j},E_{j1}$ to $E_{2j},E_{j2}$, overlapping only at $E_{22}$. Its two largest squared singular values are two and one. Normalize the nonzero orthogonal $V_i$ and apply Cauchy-Schwarz with $e_i=\|N'_i\|^2$. The square is at most $3\sum e_i(1-e_i)/16\le3es/32\le kD_Zs/4$ by $375\le8(69/100)68$. This proves (6).

### Energy of the residual

Set $I_{XZ}=\operatorname{Im}\langle v_X,v_Z\rangle$, $\mathcal E=\|v_X\|^2-I_{XZ}^2/D_Z$. Expanding the two residuals gives $\sum r_i^2=t^2R_X+\ell^2R_Z-2t\ell I_{XZ}$. The removed part has real trace since it is a product of Hermitian compressions, and Section 4 gives the remaining cross term. Thus, with $\omega=\ell/t$,

```math
\sum_i(2H_i S_i+S_i^2)\ge p+\|v_X\|^2+\omega^2D_Z-2\omega|I_{XZ}|\ge p+\mathcal E,
```

using $R_X\le\sum V_X(N_i)-\|v_X\|^2$ and completing a square.

Let $w=\min(|y|,\sqrt{z^2-y^2})$ and $L_\delta=\sum_{j>1}a_j(x_j+\delta z)^2+b(|y|+w)^2$. For $0<\lambda\le1$ and $\delta\ge0$,

```math
\mathcal E\ge\frac{1-\lambda}{4}
\left[s(1-k)(x+\delta z)^2-L_\delta/\lambda\right].\tag{7}
```

Indeed on the real inner product space with product $\operatorname{Re}\langle\cdot,\cdot\rangle$ put $u=iv_Z/\sqrt{D_Z}$ and $J=(I-u\otimes u)^{1/2}$. This is a contraction, $\mathcal E=\|Jv_X\|^2$ and $\|Jv_P\|^2\ge s(1-k)/4$ by (6). Entrywise $4\|v_X-(x+\delta z)v_P\|^2\le L_\delta$, since other eigenvalue differences in the block are bounded by $|y|+w$. Use $\|l+m\|^2\ge(1-\lambda)(\|l\|^2-\|m\|^2/\lambda)$ with $l=(x+\delta z)Jv_P$ and $m=Jv_X-l$.

## 12. Two scalar comparisons

Write $B_*=(x+z)/2\in[1/\sqrt2,1)$ and $C_a=1+3a/4$. Since the first diagonal entries vanish, $H_i\le B_*$. Averaging $(x_j-x)(x_j-z)\ge0$ and using $1+xz=2B_*^2$ gives $P_i\le2B_*(B_*-H_i)$. Also $P_i=(\sqrt{H_i^2+P_i}-H_i)(\sqrt{H_i^2+P_i}+H_i)\le(1+B_*)S_i$ by the bounds in Section 9.

We claim $S_2+S_3>a$ if either $p>2a$ or

```math
C_a p+\mathcal E>(x+z)a+127a^2/125.\tag{8}
```

The first test follows from $S_i\ge P_i/2$. Suppose the sum is at most $a$. Increase the losses to $s_2+s_3=a$, relabeling so $s_2\le s_3$. This increases or preserves the quadratic sum in Section 11 since $H_i+S_i\ge0$. Use $H_i\le B_*-P_i/(2B_*)$ and $P_2s_3+P_3s_2\le ps_2+(1+B_*)s_2(s_3-s_2)$ to get

```math
\begin{aligned}
p+\mathcal E&\le2B_*a+a^2-pa/B_*+
\{s_2[p+(1-B_*)a]-2s_2^2\}/B_*\\
&\le2B_*a+\left(1+\frac{(1-B_*)^2}{8B_*}\right)a^2
-\frac{5+B_*}{8B_*}pa.
\end{aligned}
```

Here maximize the quadratic and use $p^2\le(1+B_*)ap$. The coefficients of $a^2$ and $-pa$ are respectively below $127/125$ and at least $3/4$, contradicting (8).

### Nonnegative second eigenvalue

For $q=0$ the pair spans $E_{12},E_{21}$. Its $J_X$ residual vanishes so $r_i\le\ell$ and $S_i\ge1-B_*>0$. Otherwise put $p_0=ed+(q-e)z^2/2$, $Y=\max(y,z/\sqrt2)$, $W_0=\sqrt{z^2-Y^2}$. Then

```math
p\ge p_0+bz^2/3,\qquad L_0\le(2-q+11b/6)z^2.
```

Indeed for $j\ge3$ we have $|x_j|\le W_0$. If $y\ge z/\sqrt2$ then $x_j^2\le z^2-y^2$, and otherwise $|x_j|\le y<z/\sqrt2=W_0$. The two squared eigenvalues at each position counted by $b$ sum to at most $z^2$, also for repeated indices $j\ge3$. Summing entry contributions yields

```math
\begin{aligned}
p&\ge ed+(1+e/2)W_0^2+(f+b)(Y^2-W_0^2)/2,\\
L_0&\le(s-f)Y^2+fW_0^2+b(Y+W_0)^2.
\end{aligned}
```

Insert $f\ge q-e-b/3$. The first surplus is at least $(1+3e/2-q-2b/3)W_0^2\ge0$. For the second use $2YW_0\le Y^2/2+2W_0^2$, $q\le1$ and $b\le e$. The remaining coefficient of $W_0^2$ is $2+e-2q-5b/6\ge b/6$.

## 13. Reduction to 26 polynomials

For $h\le1/12$, $z\ge119/145$ and $\gamma\le22/145$, so $z^2/2>2\gamma$ and $d>2\gamma$. Hence $p\ge p_0>2a$ for $q>0$. Otherwise use (7) with $\delta=0$, $\lambda\ge11/19$. As $(1-\lambda)/(4\lambda)\le2/11$, the term $bz^2/3$ covers the error in $L_0$. It suffices to show

```math
C_a p_0+\frac{1-\lambda}{4}\left[s(1-k)x^2-(2-q)z^2/\lambda\right]
>(x+z)a+127a^2/125.\tag{9}
```

### Negative second eigenvalue

Here $z>0$ and $-1\le x_j/z\le1/\sqrt2$ for $j>1$. Take $\lambda=1/2,\delta=7/16$ in (7). The block contributes at least $ed+bz^2/2$ to $p$, covering the cost $b(|y|+w)^2/4$. The row and column contribute $(z^2-x_j^2)/2$ per unit mass. On the indicated interval the concave expression $C_a(1-\xi^2)/2-(\xi+7/16)^2/4$ is at least $-81/1024$ by checking both ends (the right end uses $49<50$). Summing with $\xi=x_j/z$, it suffices to show

```math
C_a ed+\frac{s(1-k)}8(x+7z/16)^2-\frac{81}{1024}sz^2
>(x+z)a+127a^2/125.\tag{10}
```

### A hand-checkable certificate following [4, Lemma 4.1]

For (9) take $\lambda=3/4$ on $[1/12,1/8]$ and $11/19$ on $[1/8,5/12]$. For (10) use $[0,5/12]$. Multiply the left minus right difference by $H^3$, where $H=1+h^2$. Put $X_0=Hx$, $Z_0=Hz$, $A_0=Ha$. The resulting polynomial is

```math
F=\mathcal P(H+3A_0/4)+H[G-(X_0+Z_0)A_0-127A_0^2/125],
```

where $\mathcal P=H^2p_0$ or $H^2ed$ respectively, and $G$ is the part on the left after the first term with $x,z$ replaced by $X_0,Z_0$. It has degree at most six in $h$ and two in the mass variables on the following domains.

For (9), $0\le e\le q\le\min(1,e+1/2)$ has vertices $(0,0),(0,1/2),(1/2,1),(1,1)$ in that order. For (10) take the endpoints of $[0,1/2]$ and $[1/2,1]$ separately in increasing order. Write $\nu_i$ for these vertices, indexed from zero. For convex weights $\theta_i$, expansion gives

```math
F(\sum\theta_i \nu_i)=\sum_{i,j}\theta_i\theta_j F_{ij},\quad
F_{ij}=2F((\nu_i+\nu_j)/2)-(F(\nu_i)+F(\nu_j))/2.
```

## 14. Arithmetic and conclusion

For $T_0=1000F_{ij}$ on $[l,u]$ write $\Delta=h-r$ and $T_0=T_0(r)+T'_0(r)\Delta+\Delta^2\sum_{j=0}^4 c_jh^j$. Set $m_4=c_4$, $m_j=c_j+\min(lm_{j+1},um_{j+1})$ down to zero. Since $h\ge0$ this bounds the quotient below. Take

```math
\alpha_0=\lfloor T_0(r)\rfloor,\quad \beta_0=\lfloor T'_0(r)+1/2\rfloor,\quad \chi_0=\lfloor m_0\rfloor.
```

Then $T_0\ge \alpha_0+\beta_0 \Delta-|\Delta|+\chi_0 \Delta^2$. Its lower bound $m_*$ is the floor of the minimum of this last expression. Check the endpoints, zero and, when $\chi_0>0$, each vertex $(\pm1-\beta_0)/(2\chi_0)$ on the corresponding half-interval. The first ten rows use (9) in interval order with $r=1/8,1/4$ respectively. The last three use (10) in increasing order of the $e$ intervals with $r=1/4,0$ respectively. The entries $(\alpha_0,\beta_0,\chi_0,m_*)$ below are those of the tables in [4, Section 4.1]. We recomputed all of them from the displayed formulas. For example, the right-hand group at index $21$ gives $2-19^2/(4\cdot3273)>1$.

```math
\begin{array}{c|rrrr|rrrr}
ij&\alpha_0&\beta_0&\chi_0&m_*&\alpha_0&\beta_0&\chi_0&m_*\\ \hline
00&102&1133&-160&54&388&1993&-1432&116\\
10&72&-86&1339&72&236&1126&755&106\\
11&41&-1469&1822&41&52&-19&2419&51\\
20&49&-59&2302&49&187&1211&1685&61\\
21&21&-1463&2497&21&2&18&3273&1\\
22&22&-1293&3635&22&10&319&4297&4\\
30&55&1187&1763&8&289&2161&428&25\\
31&32&-73&2690&32&134&1200&2652&25\\
32&50&280&4579&45&204&1813&3277&28\\
33&92&1894&5460&22&429&3387&1698&32\\ \hline
00&10&246&6547&7&163&-1084&2470&43\\
10&15&282&4764&10&83&-319&3324&75\\
11&91&581&2729&59&38&501&4037&38
\end{array}
```

All 26 values of $m_*$ are positive. This proves (9) and (10). In the remaining cases $K_{11}\ne0$, $v>8/25$ and $e<1$. If $y\ge0$, then $S_2+S_3>a$ by Section 12 for $q=0$, by $p>2a$ for $q>0$ and $h\le1/12$, and by (9) for $h\ge1/12$. If $y<0$, it follows from (10). Together with $S_1\ge-a$ this gives strictness by (2). The small-mass case used the shifted sum instead. Equality at nonzero trace therefore requires the plane found in Section 6. This completes Theorem B and hence A.

### A second arithmetic check

The accompanying program `verify.py` expands each row on $h=l+(u-l)t$ by exact interpolation. For power coefficients $d_j$ it computes the degree-six Bernstein coefficients $\sum_{j\le k}d_j\binom{k}{j}/\binom{6}{j}$, bisecting intervals with a nonpositive coefficient. The basis functions are nonnegative and sum to one. Over 31 final intervals all 217 coefficients are positive, with minimum $365057275/1358954496$ for the scaled rows $1000F_{ij}$. This minimum refers to coefficients on this subdivision. The program checks positivity independently of the integer table above.

## 15. Verification and attribution

**Finite checks.** Run `python -I -B -X utf8 verify.py` with Python 3.9 or later. Adding `--force-fail` negates one minimum Bernstein coefficient and gives exit code one. All calculations use integers or exact fractions. The proof is written, not formalized in a proof assistant. The program checks finite parts of it.

The script tests 4,623 real triples, including all 4,096 binary triples of order two, higher-order examples through order six, changes of support and degenerate cases. It recovers the projection in (i) as in A. In (ii), $D$ is a nonzero traceless two-by-two block, so $DD^*+D^*D=\|D\|^2P_E$ by direct multiplication. The script checks span membership by a Gram determinant since $D\ne0$ implies independence. It also tests block invariance and support of the commutators. These samples check the criteria on the stated inputs only.

To compare with the nuclear norm exactly let $a,b,c$ be the elementary symmetric functions of the eigenvalues of $(V^*V)(U^*U)$. They are computed by traces and determinant. These eigenvalues are the squared singular values of $T$, padded to three, by cycling rectangular factors. Squaring the pairwise product sum of the singular values gives $(\mu^2-a)^2=4b+8\mu\sqrt c$. For $L=2\|D\|^2<a$ the inequality is strict. On $L\ge a$ compare $(L-a)^2-4b$ to $8\sqrt{cL}$, checking signs before squaring. The difference is strictly convex, nonpositive at $a$, and has its unique zero there or to the right at $\mu^2$ (if $b=0$, also $c=0$).

**Prior work.** László [1, (4.6)] conjectured the inequality for real matrices and asked about real or complex matrices of every order. Hu, Lian and Tian [2, Theorem 1.1] proved it for real matrices of every order with a computer-assisted certificate. They settled equality for traceless matrices of order two [2, Remark 1.2] and asked for all equality triples [2, Section 7]. Nicolas [3, Proposition 3.2] classified equality for real and complex matrices of order two, and Dong [6, Theorem 3.1] gave another criterion there.

Zixuan He stated the classification in Theorem A on 12 December 2026 in the abstract of a Zenodo record [5]. The abstract derives it from relations that it attributes to the certificate of [2]. The record was removed on 18 December 2026, and only the abstract remains readable, through DataCite. The proof given here uses neither the certificate nor those relations. The abstract does not mention the nuclear norm inequality of Theorem B.

Shikunov [4, Theorem 1.1] proved the nuclear norm bound and the sharp complex inequality in every order. Sections 3 to 14 follow Shikunov's argument. The dual expression is [4, Corollary 4.2], and the estimates, numerical constants and tables of Sections 5 to 14 are taken from [4]. New here are the classification at trace zero, where [4] argues by continuity, the equality analysis for $x\le1$, the cases $q=0$ and $K_{11}=0$, and strict inequalities throughout.

## References

[1] L. László. A norm inequality for three matrices. Electronic Journal of Linear Algebra 38 (2022), 221-226.

[2] R. Hu, P. Lian and Y. Tian. László's norm inequality for three real matrices in every order. arXiv:2612.14601 (2026).

[3] Jérôme Nicolas. László's three-matrix inequality for two-by-two matrices and Casimir extensions. 23 July 2026. DOI 10.5281/zenodo.21511344.

[4] Vasilij Shikunov. Analytic proof of László's inequality for complex matrices of every order. 13 December 2026. DOI 10.13140/RG.2.2.27526.00329.

[5] Zixuan He. All equality cases in the real three-matrix László inequality. 12 December 2026. DOI 10.5281/zenodo.25123854 (record removed, abstract at DataCite).

[6] HanYu Dong. The two-dimensional László inequality. 23 October 2026. DOI 10.5281/zenodo.23598182.

**Disclosure.** Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
