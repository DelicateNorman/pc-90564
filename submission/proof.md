---
title: "A stabilizer purity gap for two row directions and a parity neighborhood of two ququints"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90564"
---

# Scope

Write a pure two-ququint state as a unit array $c=(c_{x,z})$, $x,z\in\mathbb F_5$, with row vectors $r_x\in\mathbb C^5$. For a unitary single-ququint displacement $W$ from the product Pauli convention of [PC-90564](https://openrsi.foundation/openrsi-physics/commons/p/PC-090564/), write
$$
 h_{a,b,W}=\sum_x \langle r_{x+a},W r_x\rangle\omega^{bx},\qquad
 P=\frac1{25}\sum_{a,b,W}|h_{a,b,W}|^4,\qquad \omega=e^{2\pi i/5}.
$$
There are 25 choices of $W$ including the identity. Global phases of the displacement representatives are immaterial.

**Theorem.** Suppose at most four rows are nonzero and these lie in the union of two complex lines. The directions are arbitrary and need not be orthogonal. Then $625P>49.2$. If the four row positions can be grouped in two pairs with proportional rows in each pair, allowing zeros, then $625P>50$.

These bounds extend to exclusions of $625P\le49$ at the following distances from the indicated sets. Distance between unit vectors is $\sqrt{1-|\langle c,d\rangle|^2}$.

| Set of unit vectors | Lower bound on $625P$ on set | Exclusion radius |
|:--|:--:|:--:|
| At most four nonzero rows in two directions | $49.2$ | $1/250$ |
| Two proportional pairs and a zero row | $50$ | $1/60$ |
| $c_{-x,z}=-c_{x,z}$ | $625\cdot29/320$ | $0.19$ |

The radii include their endpoints. The lower bound on the odd sector in the last row is due to [Magicalliuning, Section 4](https://gist.github.com/Magicalliuning/d2317af26d5a0d219b40534a647fd66f/a04f4c41098ffefd3d548e2b6f6008bf8a8018e9). We improve the exclusion radius given there from $0.10$ to $0.19$. All statements remain valid after any unitary normalizing the product Pauli group, as it preserves $P$ and distances. This is a partial result. General Schmidt rank two allows more directions and all five rows. The unrestricted conjecture remains open.

# Marginal tests

Let $M=5\operatorname{Tr}(\rho^2)-1$ where $\rho$ is either one-body marginal. Put
$$
   S=5\sum_x\|r_x\|^4-1,\qquad Z=25P.
$$
The squared displacement magnitudes sum to 25 by Hilbert–Schmidt orthogonality. On either local subgroup the sum excluding the identity is $M$. On the four nonidentity diagonal displacements of the first ququint it is $S$ by Fourier orthogonality. Cauchy–Schwarz within each group gives
$$
 Z\ge f(M,S)=1+\frac{M^2}{12}+\frac{(24-2M)^2}{576}
                      +\frac3{10}(S-M/6)^2.                       \tag{1}
$$
The last term comes from splitting one of the two groups of 24 into four and twenty. For two directions $M\ge3/2$ by Schmidt rank. If all rows lie on one line, $M=4$ suffices in (1).

We may relabel rows by any invertible affine map over $\mathbb F_5$, since this only permutes the shifts and frequencies up to phases. We can include zeros to obtain either a three-plus-one or a two-plus-two grouping of four rows. For three plus one let $u$ be the squared norm of the singleton. Then
$$
 M\ge 5(u^2+(1-u)^2)-1,\qquad S\ge 5(u^2+(1-u)^2/3)-1.
$$
Indeed the second marginal is a mixture of two pure states, and the three row weights obey Cauchy–Schwarz. Use the tangent to the convex quadratic $f$ at $(79/50,2/5)$, whose two slopes are $1889/18000,41/500$. After substitution the minimum of that tangent in $u$ is $10184599127/5171400000>49.2/25$.

For two pairs let the squared norms within them be $u(1\pm j),v(1\pm k)$ where $u+v=1/2$ and $|j|,|k|\le1$. Each row may have its own phase. If either $j^2$ or $k^2$ exceeds $4/5$, assume the former by naming the pairs. Now
$$
 M\ge20(u^2+v^2)-1,\qquad
 S=10\big((1+j^2)u^2+(1+k^2)v^2\big)-1\ge18u^2+10v^2-1.
$$
Use the tangent to $f$ at $(8/5,63/100)$ with slopes $773/9000,109/500$. On substituting the lower bounds its minimum is $4833485081/2414700000>2$. For both tangent computations one can use $\min_{x+y=b}(\alpha x^2+\beta y^2)=\alpha\beta b^2/(\alpha+\beta)$ for positive coefficients.

# A fourth-moment bound at each second displacement

Write the two unit row directions, scaled by $\sqrt u,\sqrt v$, as $U,V$. Fix $W$ and put
$$
 \begin{array}{ll}
 A=|\langle U,WU\rangle|^2,& B=|\langle V,WV\rangle|^2,\\
 C=|\langle V,WU\rangle|^2,& D=|\langle U,WV\rangle|^2.
 \end{array}
$$
Let $T=A+B$, $R=C+D$, $s=A/T$ and $y=2\sqrt{CD}/R$. When a denominator vanishes use zero for that parameter. Also write
$$
 a=j^2,\quad b=k^2,\quad l=as+b(1-s),\quad
 t=(1-a)s,\quad w=(1-b)(1-s),\quad r=(1-a)(1-b).
$$
The letters $a,b$ here are squared imbalances, independent of the displacement indices in the definition of $h$. Define
$$
          Z_W=\frac15\sum_{\alpha,\beta}|h_{\alpha,\beta,W}|^4 .
$$
The zero first shift contributes at least $4(1+l)^2 T^2$ by Cauchy–Schwarz and Parseval. A nonzero first shift leaves three terms in arithmetic progression. If the squared magnitudes in progression order are $X,Y,Z'$ then its contribution is at least
$$
 (X+Y+Z')^2+2XZ'+2Y(\sqrt X-\sqrt{Z'})^2.                        \tag{2}
$$
Indeed the mean fourth power of the Fourier transform is the sum of squared circular autocorrelations. For the difference of the two outside positions there is a single product, and for the consecutive difference the two products have sum of modulus at least the difference of their moduli. Both reverse differences count as well.

Translate the missing row to zero. There are two types of pairing up to multiplication by a nonzero field element.

**Opposite pairs.** Take rows $1,-1$ along $U$ and $2,-2$ along $V$, in plus, minus order. For shifts 1 and 2 the triples for (2) are
$$
 \begin{split}
 &( (1+j)(1+k)C,\ (1-b)B,\ (1-j)(1-k)D ),\\
 &( (1+j)(1-k)C,\ (1-a)A,\ (1-j)(1+k)D ).
 \end{split}
$$
For the reverse shifts interchange $C,D$, allowing reversal of the triples. Adding gives
$$
                  Z_W\ge L T^2+2NTR+H R^2,
$$
where, with $d=|t-w|$,
$$
 \begin{split}
 L&=5+6l+5l^2+d^2,\\
 N&=(4-2\sqrt r\,y)(1-l)-4\sqrt{ab}\,d,\\
 H&=4+4ab+2ry^2+4(a+b)(1-y^2).
 \end{split}                                                    \tag{3}
$$
Here the signed mixed term $4jk(w-t)$ in $N$ was replaced by its negative absolute value.

**Adjacent pairs.** Take rows $1,2$ along $U$ and $3,4$ along $V$, in plus, minus order. The remaining pairing is obtained by scaling. Write
$$
 c_0=(1-j)(1+k),\quad e=(1+j)(1-k),\quad
 p=(1+j)(1+k),\quad q=(1-j)(1-k),\quad v_0=p+q .
$$
For shifts 1 and 2 use
$$
             ((1-a)A,c_0 C,(1-b)B),\qquad(qC,eD,pC).
$$
Again interchange $C,D$ for the reverse shifts. Put $J=c_0^2+v_0^2+e^2+2r$. A lower bound of the same form follows with
$$
 \begin{split}
 L&=6+4l+6l^2+4tw,\\
 N&=c_0(2(1-l)-2\sqrt{tw}),\\
 H&=\min\{J,J/2+e(2v_0-2\sqrt r)\}.
 \end{split}                                                    \tag{4}
$$
In fact the coefficient of $R^2$ before minimization is $J(1-y^2/2)+e(2v_0-2\sqrt r)y^2$.

The following finite comparisons are proved in Section 5.
$$
\begin{array}{c|c|c}
\text{formula}&\text{range}& Z_W\ge K(T+R)^2\\\hline
(3)&0\le a,b\le 4/5&K=69/20\\
(4)&|j|,|k|\le4/5&K=69/20\\
(4)&|j|,|k|\le9/10&K=10/3
\end{array}                                                     \tag{5}
$$

# Summation

Over all 25 choices of $W$, $\sum_W(T+R)=5(u+v)^2=5/4$ by Pauli orthogonality. At the identity, $T+R=u^2+v^2+2|\langle U,V\rangle|^2=(M+1)/20$. For this special displacement we retain the first-ququint marginal test. For the other 24 use (5) and Cauchy–Schwarz. This gives
$$
 Z=5\sum_W Z_W\ge g_K(M,S)
 =1+\frac{M^2}{24}+\frac3{10}(S-M/6)^2
       +\frac{5K}{24}\left(\frac54-\frac{M+1}{20}\right)^2.       \tag{6}
$$
For $K=69/20$, discard the square involving $S$. The remaining convex quadratic increases for $M\ge3/2$, and gives $4103/2048>2$.

The only case still needed has adjacent pairs with $4/5<\max(|j|,|k|)\le\sqrt{4/5}<9/10$. Then
$$
 S\ge 10\min_{u+v=1/2}\big((41/25)u^2+v^2\big)-1=73/132.
$$
Use (6) with $K=10/3$. Both partial derivatives at $(3/2,73/132)$ are positive. By convexity $Z\ge185875/92928>2$, as required.

# Rational verification of (5)

For $T,R\ge0$ the following three checks imply the desired quadratic comparison by completing a square,
$$
             L\ge K,\qquad H\ge K,\qquad
             (L-K)(H-K)\ge\max(0,K-N)^2 .
$$
The accompanying **rational.py** verifies these checks on closed boxes using lower bounds for $L,N,H$. In (3) use the variables $a,b,s,y$ in the indicated ranges with $s,y\in[0,1]$. In (4) use $j,k,s$ with $s\in[0,1]$. Split one interval at its midpoint if a box fails any check. Use exact rationals, rounding a square root of a nonnegative rational $x$ up by
$$
           2^{-32}\left(1+\left\lfloor\sqrt{\lfloor 2^{64}x\rfloor}\right\rfloor\right).
$$

For clarity, $l$ is bounded by evaluating its multilinear expression at endpoints of $a,b,s$. In (3), bound $d$ by taking the absolute-value range of the interval for $t-w$. For $H$ minimize the last two terms jointly at the endpoints of $y$ after replacing their coefficients by lower bounds, since the sum is affine in $y^2$. In (4), take the interval of each square $a,b$ including zero when appropriate. Use $tw=r s(1-s)$ and bound $s(1-s)$ below at the endpoints, above by the smaller of $1/4$ and the product of the separate upper bounds. The program uses both the displayed bounds in (4) and $1-l\ge2\sqrt{tw}$, $v_0\ge2\sqrt r$ in the respective subtractions. All factors multiplied as lower bounds there are nonnegative. The three runs finish with 8880, 24162 and 13807 accepted boxes respectively.

# Two-copy form and neighborhoods

We recall the two-copy representation used in [Magicalliuning, Section 1](https://gist.github.com/Magicalliuning/d2317af26d5a0d219b40534a647fd66f/a04f4c41098ffefd3d548e2b6f6008bf8a8018e9). For an array on $G=\mathbb F_5^2$ define a matrix
$$
        F(c)_{s,t}=c_{s+t}c_{s-t},\qquad s,t\in G.
$$
It has Hilbert–Schmidt norm one, since the coordinate change is bijective. Its columns are even in $t$, so regard $F(c)$ as a map on the 13-dimensional even subspace. Then
$$
               P(c)=\operatorname{Tr} G_c^2,\qquad G_c=F(c)^*F(c).   \tag{7}
$$
Indeed at every shift $a$ the normalized sum of fourth powers over frequencies equals the sum of squared Fourier coefficients of the squared overlaps. The coefficient at $2t$ is
$\sum_s \overline{c_{s+t+a}}c_{s+t}c_{s-t+a}\overline{c_{s-t}}$.
Summing its squared modulus over $a,t$ and changing the two summation centers in the square to their midpoint and half-difference gives (7). More explicitly, for centers $m+h,m-h$, the two rows of $F$ in this product are $m,m+a$ and the columns are $h+t,h-t$. The transformation is bijective.

For two unit vectors at distance $h$, align phases so the overlap is nonnegative. Then
$\|F(c)-F(d)\|_{\rm HS}=\sqrt2 h$ by the same bijection. Suppose $625P(c)\le49$. Since
$$
      \|G_c-I/13\|_{\rm HS}^2=P(c)-1/13 ,
$$
we get $\|F(c)\|_{\rm op}\le\sqrt{1/13+\sqrt{49/625-1/13}}<0.34$. By the matrix product inequality,
$$
       \sqrt{P(d)-1/13}\le \sqrt{49/625-1/13}
                          +\sqrt2 h(0.68+\sqrt2 h).                 \tag{8}
$$
At $h=1/250,1/60$ the right sides are respectively below $0.04232,0.05502$, while the lower bounds on the left for the two row classes exceed $0.04238,0.05546$. These comparisons follow by squaring, or using $1.414214$ as an upper bound on $\sqrt2$.

## Odd parity on the first coordinate

First we give the earlier argument of Magicalliuning, Section 4, to specify the sector and normalization. Suppose $c_{-x,z}=-c_{x,z}$. View $F$ as a matrix with row indices $(i,r)$ and column indices $(j,t)$, separating the two ququints. Exchanging just $i,j$ negates it. Reflecting both $i,j$ leaves it unchanged. In the same real parity basis on these first coordinates, the two indices therefore have matching parity. Evenness under simultaneous reflection of both column indices forces $t$ to share that parity too. The matrix splits into two rectangular blocks with 9 and 4 columns. Let $\alpha$ be the squared Hilbert–Schmidt norm of the first block, with even $i,j,t$. Reflection in $j$ alone interchanges the first-ququint entries of the two copies of $c$. Thus its mean is $\operatorname{Tr}(\rho^2)$, as follows by contracting the two copies. Consequently $\alpha=(1+\operatorname{Tr}(\rho^2))/2\ge3/4$ since the first marginal has rank at most two.

The first block has the form $B=\sum_{i=1}^3 J_i\otimes A_i$, where $J_i$ are the three skew $3\times3$ matrices $(J_i)_{kl}=\varepsilon_{ikl}$ and $A_i$ are $5\times3$. Put $S_0=\sum_i A_i^*A_i$ and $T_0=\sum_i A_i A_i^*$. Both have trace $\alpha/2$. The Levi-Civita contraction gives the $(k,l)$ block of $B^*B$ as $\delta_{kl}S_0-A_l^*A_k$. Squaring and tracing gives
$$
 \operatorname{Tr}((B^*B)^2)=\operatorname{Tr}(S_0^2)+\operatorname{Tr}(T_0^2)
       \ge (\alpha/2)^2(1/3+1/5).
$$
Including the four-column block gives $P\ge2\alpha^2/15+(1-\alpha)^2/4\ge29/320$.

To extend this bound, for a Hermitian matrix $\sigma$ set
$$
            p(\sigma)=\frac1{25}\sum_D|\operatorname{Tr}(\sigma D)|^4
$$
over the 625 displacements. This is convex and invariant under parity on the first coordinate. For any pure state with density matrix $\tau$, put $\chi_D=\operatorname{Tr}(\tau D)$. The linear map
$$
                 \Phi(X)=\frac1{25}\sum_D |\chi_D|^2 D X D^*
$$
is positive and satisfies $\Phi(E)=|\chi_E|^2E$ on displacements. Indeed the coefficient of $E$ is the symplectic Fourier sum of $|\chi_D|^2$ obtained by the commutation relation. Expanding $\tau$ in the orthogonal displacement basis gives the same sum, up to conjugation, as $\operatorname{Tr}(\tau E\tau E^*)=|\chi_E|^2$. Hence the directional derivative of $p$ at $\tau$ in a Hermitian direction $X$ is $4\operatorname{Tr}(\Phi(\tau)X)$.

For pure-state densities $\tau,\sigma$ and $s,t\ge0$, this positivity argument gives
$$
   p(s\tau+t\sigma)\ge s^4p(\tau)+t^4p(\sigma)+6s^2t^2/25.          \tag{9}
$$
Indeed both mixed coefficients of types $(3,1),(1,3)$ are nonnegative by the derivative formula, which works for any pure state. For overlaps $x,y$ at a given displacement the remaining mixed coefficient is $2|x|^2|y|^2+4(\operatorname{Re}(\bar x y))^2$. Retain just the identity displacement for this term.

Average the density matrix of $c$ with its reflection on the first coordinate. The result is $s\tau+t\sigma$ with $t=h^2$, $s=1-t$, where $h$ is distance to the odd sector and $\tau,\sigma$ are the normalized odd and even components. At $h=0$ only the odd component is used. Convexity and invariance under reflection, then (9), give
$$
      P(c)\ge(1-t)^4\frac{29}{320}+\frac6{25}(1-t)^2t^2>\frac{49}{625}
                                      \qquad (0\le h\le0.19).
$$
The middle expression decreases on $0\le t\le0.19^2$ by differentiation and at the upper endpoint exceeds $49.07/625$.
