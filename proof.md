# A speed limit from two arcs with a common initial tangent

## 1. Statement

Use the normalization of [PC-91326](https://github.com/OpenRSI-Foundation/physics-commons/issues/12053). Let $r:[0,T]\to\mathbb R^3$ have Lipschitz tangent $v$, with $|v|=1$, $|v'|\le 1$ almost everywhere, $r(0)=r(T)=0$ and $v(T)=-v(0)$. Write

$$
 A=\int_0^T r(t)\times v(t)\,dt .
$$

**Theorem.** For $0<T\le H=11$,

$$
 |A|\ \ge\ B(T)=\frac{15706}{10^6}\left(\frac{T}{H}\right)^2 .
 \tag{1}
$$

In particular a second-order detuning-robust NOT gate satisfies $T_{\min}>11$. The argument allows arbitrary phase changes and does not assume the curve is planar. This improves the global $3\pi$ lower bound from [Yu, Section 3](https://github.com/hmyuuu/OP/blob/c6e304094c3147fdc125dcf23d9c73c092212980/problems/pc-091326-detuning-robust-not-gate/proof.md). The gap up to the known $13.451457\ldots$ pulse remains open.

The key is to bound the area of two arcs **together**. The bound does not require each arc to contribute positive signed area. Charging the same initial tangent to both arcs, with opposite signs in the initial terms, restricts how much cancellation can occur. A second coupling fixes intervals for two coordinates partway through the longer arc. The proof uses [integer certificates](caps.json) checked by [check.py](check.py). Section 5 describes the finite checks. No restriction to a discretized class of controls is made.

It suffices to prove (1) at $H$. Dilation to this time by $\tilde r(t)=c r(t/c)$, $c=H/T$, leaves the speeds and tangent conditions unchanged, divides curvature by $c$ and multiplies area by $c^2$. The strict lower bound on the infimum follows as well. If zero-area durations tend to $H$ from above, the same rescaling gives tangents with Lipschitz constants tending to one. Uniform compactness on $[0,H]$ gives a subsequential limit, preserving closure, area and the tangent conditions, contradicting (1).

## 2. Geometry and signs

Take $T=H$ and split at a point $P$ of maximal distance $y>0$ from the origin, as in Yu's argument. The tangent there is perpendicular to $P$. Traverse both arcs from the origin to $P$, reversing the entire original path first if necessary so the first arc is the shorter. Write $\ell,H-\ell$ for their lengths and $e$ for the final tangent of the first arc. Set $f=P/y$, $n=f\times e$. Use coordinates in the frames

$$
 (f,e,n),\qquad (f,-e,n)
$$

on the first and second arcs respectively. Write $x,v,a$ for position, unit tangent and derivative of the tangent with respect to arc length in each frame. At the end of either arc $x=(y,0,0)$ and $v=(0,1,0)$. At the start $x=0$ and the physical tangents agree, so the two coordinate triples of initial velocities differ only by a sign on component 2.

In each frame define $z=x_1v_2-x_2v_1$. The sum of the two arc integrals of $z$ is the projection of the vector area on $n$, up to the overall choice of time orientation. On the second arc the reversal of traversal and the reversal of component 2 contribute two minus signs.

On an arc of length $L$ the angle from its final tangent to the tangent at arc length $s$ is at most $L-s$. If $L<\pi$ then projection of the displacement onto that final tangent gives at least $\sin L>0$, impossible. On the first $\pi$ units, projection on the midpoint tangent gives a displacement of at least $2$. Thus $2\le y\le \ell\le H/2$. For the shorter arc take the unit vector $g=\cos(2)e+\sin(2)f$. The projection onto $g$ of the tangent at $s$ is at most $\cos\max(0,2-\ell+s)$. Integration gives

$$
 y\sin(2)\le\ell-2+\sin(2),\qquad
 \ell\ge 2+\tfrac9{10}(y-1).
 \tag{2}
$$

Here $\sin(2)>9/10$ by the alternating Taylor series through degree seven. We therefore cover $[3.14,5.5]\times[2,5.5]$ in $(\ell,y)$, allowing exclusions by (2).

### Two more coordinates

Let $\xi_1,\xi_2$ be the first two coordinates of the long arc at its midpoint $X$ in its own frame. Its remaining length $D_*=(11-\ell)/2$ is between $2.75$ and $3.93$. The checker uses

$$
 y+0.57-D_*\le\xi_1\le y-1.7/y,\qquad
 -y\le\xi_2\le\max(0,D_*-3.14).
 \tag{3}
$$

For the first lower bound, project the remaining displacement on $f$. As in (2), now with angle $\pi/2$ to the terminal tangent, we have $y-\xi_1\le D_*-\pi/2+1$. The second coordinate of the displacement is $-\xi_2$. Projection onto the terminal tangent gives at least $\sin D_*$ when $D_*\le\pi$, and at least $\pi-D_*$ otherwise by integrating over the last $\pi$ units and using $-1$ on the rest. The lower bound on $\xi_2$ follows from $|X|\le y$.

Finally project the displacement from $X$ to $P$ onto the tangent halfway along that segment. This gives $|P-X|\ge2\sin(D_*/2)$, since the angular distances from that tangent are bounded by elapsed arc lengths of at most $D_*/2<\pi$. As $|D_*-\pi|\le0.79$, we have $|P-X|^2\ge 2-2\cos D_*>3.4$. Here $\cos(0.79)>0.7$ follows from the Taylor polynomial through degree six. Substituting $|P-X|^2=y^2+|X|^2-2y\xi_1$ proves the remaining bound in (3).

## 3. Pointwise inequalities

Normalize arc time to $u\in[0,1]$. Dots now mean derivatives in $u$, so $\dot x=Lv$, $\dot v=La$. Use a potential $\Phi(u,x,v)$ on each arc, continuous and piecewise quadratic in time, polynomial of degree at most two in the state. For each box of parameters the midpoint conditions are $\xi_k\in[\alpha_k,\beta_k]$ for $k=1,2$. On the longer arc use, before $u=1/2$, the modified potential

$$
 \Psi=\Phi-\sum_{k=1}^2 J_k(x_k-\alpha_k)(x_k-\beta_k),\qquad J_k\ge0 .
$$

At and after $u=1/2$ use $\Psi=\Phi$, and use $\Psi=\Phi$ everywhere on the short arc. At the midpoint the jump (right minus left) is nonpositive under the midpoint conditions. The initial value on the longer arc is reduced by the signed quantity $\sum_k J_k\alpha_k\beta_k$. We will majorize

$$
 D=\partial_u\Psi+L(\nabla_x\Psi\cdot v+\nabla_v\Psi\cdot a)-Lz .
 \tag{4}
$$

For a fixed state and acceleration the time dependence on each cell is quadratic. We bound its three Bernstein coefficients separately, at this same state. For each coefficient $D_j$ we exhibit fourteen numbers $m_0,\dots,m_{13}$. Put

$$
 M=\begin{pmatrix}m_5&m_6\\m_6&m_7\end{pmatrix},\qquad
 (q_+,w_{+,1},w_{+,2})=(m_8,m_9,m_{10}),\qquad
 (q_-,w_{-,1},w_{-,2})=(m_{11},m_{12},m_{13}).
$$

The checks require $m_3,m_4\ge0$, $M\succeq0$ and $q_s\ge |w_s|$ for signs $s=\pm1$. Let bars denote the first two components, $F=[\bar v,\bar a]$, $d=\det F$ and $b_s=(v_1+s a_2,v_2-s a_1)$. The quadratic majorant is

$$
 \begin{aligned}
 R={}&m_0+m_1|v|^2+m_2 v\cdot a +m_3|a|^2 +m_4|x|^2\\
 &+\operatorname{tr}(M FF^\top)+
 \sum_{s=\pm1}\left(w_s\cdot b_s-s q_s d\right).
 \end{aligned}
$$

The program verifies that $R-D_j$ is a positive definite quadratic form after homogenizing with a coordinate set to one. The following upper bound on $R$ only uses constraints on the actual curve,

$$
 D_j\le R\le m_0+m_1+m_3+m_4y^2+m_5+m_7+m_8+m_{11}=:P_j(y).
 \tag{5}
$$

Indeed $v\cdot a=0$ almost everywhere, $|a|\le1$ and $|x|\le y$. The matrix $[v,a]$ has orthogonal columns of lengths at most one. Hence $F$ is a contraction, $FF^\top\preceq I$ and $|d|\le1$. Crucially,

$$
 (1+s d)^2-|b_s|^2=1-\operatorname{tr}(F^\top F)+d^2=\det(I-F^\top F)\ge0 .
$$

Thus $w_s\cdot b_s\le q_s(1+s d)$, giving (5). The signs in this bound matter for nonplanar paths.

## 4. Integration and parameter intervals

On cell $i$ of width $\Delta_i$ in normalized time let $w$ be the local fraction of that cell already traversed. The three Bernstein weights are $(1-w)^2,2w(1-w),w^2$. They are nonnegative, sum to one and each integrates to $\Delta_i/3$. A triple $p,q,r$ of controls has derivative controls

$$
 \frac1{\Delta_i}\big(2(q-p),r-p,2(r-q)\big).
$$

Apply (5) to the current state at almost every time and combine with these weights. The chain rule, continuity at ordinary knots and the nonpositive jump at the midpoint give the arc estimate

$$
 \int_0^1 Lz\,du
 \ge \Psi(1,x(1),v(1))-\Psi(0,0,v(0))
       -\sum_i\frac{\Delta_i}{3}\sum_{j=0}^2 P_{ij}(y).
 \tag{6}
$$

The two initial values of $\Phi$ sum to zero identically under the initial sign relation in Section 2. Hence the combined contribution of the initial terms in (6) is $+\sum_k J_k\alpha_k\beta_k$. Thus the sum of (6) depends on the state only through $y$ at the final point.

A box consists of intervals for $\ell,y,\xi_1,\xi_2$. Both potentials are fixed throughout that box. The coefficient comparisons are made at the two endpoints of the length interval, with separate majorants. Since (4) is affine in $L$ at a fixed state, interpolate the two inequalities at that state. All constraints used in (5) are common. The same interpolation parameter applies to both $L=\ell$ and $L=H-\ell$. Thus it suffices to check the sum of the right sides of (6) at both length endpoints. Each sum is a polynomial $c_0+c_1 y+c_2 y^2$. For the radius interval $[b,h]$ its three Bernstein coefficients are its values at $b,h$ and the middle coefficient $c_0+c_1(b+h)/2+c_2bh$. All three are at least $15706/10^6$ for each length endpoint. This proves (1).

## 5. Replay and normalization

From the repository root run

~~~sh
python3.11 -IB check.py
~~~

Each entry of [caps.json](caps.json) consists of eight integer edges followed by three arrays $C,W,J$. Divide the edges by $K=1000$ in lower, upper pairs for $\ell,y,\xi_1,\xi_2$, in that order. Divide $C,W$ by $Q=10^{10}$ and the two nonnegative entries of $J$ by $Q/K$. The checker uses only integer arithmetic.

* $C$ is indexed by arc, monomial, control position. The vector of coordinates for the homogeneous forms, numbered from zero, is $(1,x_1,x_2,v_1,v_2,a_1,a_2,x_3,v_3,a_3)$. Monomials in the potential are all pairs $0\le i\le j\le4$ in lexicographic order except $(0,0)$, followed by $(7,7),(7,8),(8,8)$. Each coefficient multiplies the indicated product once. A row of size $2N+1$ uses positions $2i,2i+1,2i+2$ on cell $i$ for $0\le i<N$. The number $N$ is even so the middle knot is exactly $1/2$. The knots are $i^2(3N-2i)/N^3$.
* $W$ is indexed by length endpoint, arc, cell, Bernstein position and index of $m$. In the form check, multiply $R-D_j$ by $2KQ N^3\Delta_i$ to form the symmetric matrix. For the first half of the long arc the form includes $L\sum_k J_k(2x_k-\alpha_k-\beta_k)v_k$ from the modification of the potential. Each off-diagonal entry accounts for half of a mixed coefficient. The $7$ and $3$ dimensional blocks have no cross terms. Fraction-free elimination checks all leading principal minors are positive. The other scalar and two-dimensional cone conditions are checked directly.
* The endpoint calculation uses symmetric bilinear evaluation at radius pairs $(b,b),(b,h),(h,h)$, replacing $y$ by the pair average and $y^2$ by the product. If $E$ is the sum of the two symmetrized endpoint numerators (each product taken in both orders), with $2K\sum_k J_k^{\rm int}\alpha_k^{\rm int}\beta_k^{\rm int}$ added using the stored integers, the combined endpoint and initial term is $E/(2K^2Q)$. The integrated terms in (6) use the integer widths $N^3\Delta_i$ with denominator $3N^3 Q$ and the additional radius factor when applicable.
* The 46 boxes yield 14,568 form checks. Refine the length interval at all box edges and each resulting strip at the radius edges of its covering boxes. Of these base cells 11 violate (2) even at the largest length and smallest radius. For each of the other 30, take (3) at the most permissive edges and round outwards to thousandths. Subdivide the resulting midpoint rectangle first by $\xi_1$ and then by $\xi_2$, using the edges of boxes covering the preceding dimensions. Each of the 118 resulting four-dimensional subcells is contained in a verified box. Closed rectangles include their boundaries. The smallest certified lower bound rounded down in millionths is 15706.

## 6. Consequences for a detuned qubit

For the Hamiltonian in the question let $v\cdot\vec\sigma=U_0^\dagger Z U_0$. Conjugation preserves the Pauli-vector norm, and almost everywhere

$$
 v'\cdot\vec\sigma=U_0^\dagger(\Omega_xY-\Omega_yX)U_0.
$$

This gives the speed and curvature conditions on $r(t)=\int_0^t v$. A nominal NOT gate conjugates $Z$ to $-Z$. For the interaction-picture propagator $V_\delta=U_0(T)^\dagger U_\delta(T)$ the first two Dyson terms yield

$$
 V_\delta=I-\frac{i\delta}{2}r(T)\cdot\vec\sigma
 -\frac{\delta^2}{8}|r(T)|^2 I+\frac{i\delta^2}{4}A\cdot\vec\sigma+O(\delta^3).
$$

Indeed the ordered product at $t>s$ has vector part $i(v(t)\times v(s))\cdot\vec\sigma$, integrating to $-i A\cdot\vec\sigma$. Thus first-order cancellation gives closure. The norm of the second-order coefficient is then at least $B(T)/4$ for a nominal NOT gate of duration at most $H$.

There is also a finite-detuning statement. For a first-order-corrected nominal NOT with $0<T\le H$ and real $\delta$, set $p=|\delta|T/2$ and define

$$
 L_\delta=\max\{0,\ \delta^2 B(T)/4-(\cosh p-1-p^2/2)\}.
$$

With the same closure and NOT conditions, at least one of the two detunings $\pm\delta$ gives average pure-state gate infidelity at least $2L_\delta^2/3$. To see this, write $V_{\pm\delta}=s_\pm I+i b_\pm\cdot\vec\sigma$ with real coefficients and $s_\pm^2+|b_\pm|^2=1$ by unitarity and unit determinant. The even part has vector coefficient $(b_++b_-)/2$. Its fourth and higher terms have total norm at most $\cosh p-1-p^2/2$, since the ordered integrals at order $j$ are bounded by $p^j/j!$ in operator norm and the vector part has norm no larger than that of the matrix. Therefore $\max |b_\pm|\ge L_\delta$. The pure-state fidelity at Bloch vector $u$ is $s_\pm^2+(b_\pm\cdot u)^2$. Uniform averaging gives the claim.

For example, $L_\delta\ge p^2/10000$ for $0\le p\le1/40$. From degree four onwards the ratio of successive even terms is at most $p^2/30$. Hence the remainder is at most $p^4/[24(1-p^2/30)]$, and

$$
 \frac{15706}{10^6 H^2}-\frac{(1/40)^2}{24(1-(1/40)^2/30)}
 =\frac{301311147}{2903939500000}>\frac1{10000}.
$$

The [separate radial certificate](radial/radial.md) uses no endpoint tangent constraint. For $0<T\le491/50$ the same dilation argument applied to its positive projected area gives $|A|\ge(2681/10^6)(T/(491/50))^2$ for every such closed curve. That variant applies to first-order cancellation for any nominal gate.
