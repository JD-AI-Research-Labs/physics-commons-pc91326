# A radial lower bound from the signed area

**Claim.** Let $r:[0,T]\to\mathbb R^3$ have unit speed, a Lipschitz tangent $v=r'$ with $|v'|\le 1$ almost everywhere, and $r(0)=r(T)=0$. If its signed vector area vanishes then

$$
 T>491/50=9.82 .
$$

Here $T>0$. No condition on the two endpoint tangents is needed. The bound therefore applies to the geometric problem in [PC-91326](https://github.com/OpenRSI-Foundation/physics-commons/issues/12053). It does not determine the sharp time. The farthest-point split and the directional length estimate below also appear in [Huai-Ming Yu's proof, Section 3](https://github.com/hmyuuu/OP/blob/c6e304094c3147fdc125dcf23d9c73c092212980/problems/pc-091326-detuning-robust-not-gate/proof.md). Here the area density itself is a state variable. A contraction of two moving frames controls how it can change together with radial motion.

A shorter curve would dilate to the claimed threshold by replacing $r(t)$ by $c r(t/c)$ with $c\ge1$. This preserves unit speed and zero area and lowers the curvature bound. Thus take $T=491/50$. The same strict bound holds for the infimum over these curves, or over the subclass with opposite endpoint tangents. Indeed a sequence with durations tending to the threshold could be rescaled to this fixed interval with curvature bounds tending to one. Uniform compactness of the tangents then gives an admissible limiting curve at the threshold.

## 1. Two arcs

At a point $t_0$ where $|r|$ attains its maximum $y$, put $P=r(t_0)$ and $n=(P\times v(t_0))/y$. Then $P\perp v(t_0)$ and $|n|=1$. Take both arcs from the origin to $P$. On the time-reversed arc also reverse $n$. On either arc write $L$ for its length, $t$ for local time, and $r,v,n$ for the resulting position, tangent and chosen normal. Put

$$
 D=|r|^2,\quad p=r\cdot v,\quad z=(n\times r)\cdot v,\quad
 a=p'-1=r\cdot v',\quad b=z'=(n\times r)\cdot v'.
$$

Thus $D'=2p$, and the endpoint triples $(D,p,z)$ are $(0,0,0)$ and $(y^2,0,y)$. Since reversing both time and normal keeps the area contribution unchanged, the sum of the two values $Z=\int_0^L z(t)\,dt$ is zero.

Write $e=v(L)$ on one arc. The angle to $e$ at time $t$ is at most $L-t$. If $L<\pi$ then $P\cdot e\ge\sin L>0$, impossible. Also $y\ge 2$, since the displacement on the first $\pi$ units has projection at least $\int_0^\pi \cos(t-\pi/2)\,dt=2$ on the midpoint tangent. For $\pi/2\le\chi<\pi$ the unit vector $g=\cos\chi\, e+\sin\chi\,P/y$ satisfies $v(t)\cdot g\le\cos\max(0,\chi-L+t)$. Integrating gives

$$
 L\ge\chi+(y-1)\sin\chi .
$$

For the shorter length $l$, taking $\chi=\pi/2$ gives $y\le 1+T/2-\pi/2<4.4$. Thus the rectangle $[3.14,T/2]\times[2,4.4]$ covers $(l,y)$. Some subrectangles are excluded solely by the last length estimate. For these the verifier takes $\chi=\pi-x$, $x=k/100$ for $1\le k\le150$, using $\pi>3.14159$ and the alternating Taylor lower bound $\sin x\ge x-x^3/6+x^5/120-x^7/5040$.

## 2. A local contraction and a lower bound

The matrix

$$
 X=\begin{pmatrix}p&a\\z&b\end{pmatrix}
 =\begin{pmatrix}r^T\\(n\times r)^T\end{pmatrix}
   \begin{pmatrix}v&v'\end{pmatrix}
$$

has operator norm at most $\sqrt D$. The two rows of the first factor are orthogonal with lengths at most $\sqrt D$. The columns of the second factor are orthogonal with lengths at most one. For every real two by two matrix $H$ and $\mu>0$, this gives

$$
 \langle H,X\rangle \le \|H\|_*\sqrt D
 \le \mu D+\frac{\|H\|_*^2}{4\mu},\qquad
 \|H\|_*^2=\sum_{ij}H_{ij}^2+2|\det H| .
$$

The pairing is entrywise and the nuclear norm is the sum of singular values. Both formulas follow by singular value decomposition.

Use $u=t/L$. Choose continuous piecewise quadratic functions $U,V,W$ on $[0,1]$ and use a dot for their derivatives with respect to $u$. Differentiating $UD+Vp+Wz$ and integrating gives

$$
 Z=U(1)y^2+W(1)y-\int_0^1
 \big[L V+\dot U D+\langle H,X\rangle\big]\,du,
 \qquad H=\begin{pmatrix}
 2LU+\dot V &LV\\ \dot W-L&LW
 \end{pmatrix}.
$$

In a cell $[u_0,u_1]$, let $L_{\rm hi}$ be the upper end of the range of lengths for this arc. Use the bounds

$$
 0\le D,\quad y^2-(y-1)[L_{\rm hi}(1-u_0)]^2\le D,\quad
 D\le y^2,\quad D\le(L_{\rm hi}u_1)^2 .
$$

Indeed $p'\ge1-y$ and $p(L)=0$, so $p(t)\le(y-1)(L-t)$ and $D(t)\ge y^2-(y-1)(L-t)^2$. The upper bounds are immediate.

## 3. Exact certificate

The [verifier](certify.py) reads [radial.json](radial.json). Run with Python 3.11 and assertions enabled.

~~~sh
python3.11 -IB certify.py
~~~

The three rows of a test are the Bernstein coefficients of $U,V,W$ multiplied by $10^8$. Each row has $2m+1$ entries. Cell $i$ uses entries $2i,2i+1,2i+2$, numbered from zero. The knots are $3(i/m)^2-2(i/m)^3$. A triple $x,y_1,z_1$ represents the quadratic with weights $(1-w)^2,2w(1-w),w^2$ in the cell coordinate $w$. The derivatives in the same basis have coefficients $2(y_1-x),z_1-x,2(z_1-y_1)$ divided by the cell width.

For each of the three coefficient positions take the corresponding $H,\dot U,V$ from the displayed integral. The integrand at that position, with the actual state at any point in the cell, is bounded above by

$$
 LV + \frac{\|H\|_*^2}{4\mu} + (\dot U+\mu)D .
$$

The verifier chooses a positive rational $\mu$ for each position. The choice only affects tightness. It substitutes either upper bound on $D$ when its coefficient is nonnegative, or either lower bound otherwise. The midpoint of the $y$ interval is used to select one of these valid expressions, never to replace the variable $y$ in that expression. This produces a quadratic upper bound in $y$. Bernstein weights are nonnegative and each integrates to one third of the cell width. Subtract the weighted upper bounds from the endpoint term to get a lower polynomial for $Z$.

Each tree split bisects the interval of $l$ or $y$. A null leaf gives a directional length exclusion as in Section 1. At any other leaf the two test indices refer to the shorter and longer arcs. For each endpoint of the shorter length interval we set the lengths to $l,T-l$, add the two lower polynomials and check their minimum on the entire $y$ interval, including an interior minimum if applicable. This covers intermediate lengths as well. In fact the integrand is affine in $L$ at fixed state and fixed $u$. The endpoint upper bounds hold for every such state obeying the common radius and contraction bounds for the whole box. Interpolating the two inequalities therefore bounds the actual integrand with its actual state for intermediate lengths. The same interpolation parameter applies to both arcs.

All these checks use rational arithmetic. The search for test coefficients used floating-point linear optimization with successive supporting inequalities. The verifier needs neither the optimizer nor an optimality claim about the tests. It checks 40 test triples in 62 area boxes and excludes 16 more boxes by length. The sum of the two area contributions is at least $2681/10^6$ in each area box. This contradicts zero vector area.
