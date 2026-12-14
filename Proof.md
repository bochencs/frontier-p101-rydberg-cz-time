# A half-time polynomial separator for the Rydberg CZ gate

**Theorem.** With perfect two-atom blockade and a single shared laser of Rabi frequency bounded in modulus by $\Omega_{\max}$, every exact CZ gate up to final one-qubit phases satisfies
$$
T\Omega_{\max}>38/5.
$$

The proof constructs a real polynomial observable that is strictly positive on every state reachable at time $19/5$ but changes sign under the transformation relating the two halves of a CZ. The positivity proof uses a continuous piecewise cubic in time, not a discretization of the admissible controls.

## 1. State and normalization

Use dimensionless time $t=\Omega_{\max}t_{\rm phys}$. A zero drive bound cannot implement CZ, so take $\Omega_{\max}>0$. In each single-active sector use the ground and Rydberg amplitudes $(a,b)$. In the doubly active sector use $(c,d)$ for $|11\rangle$ and $(|r1\rangle+|1r\rangle)/\sqrt2$. The two equal matrix elements add with the normalization $1/\sqrt2$; the antisymmetric state decouples and perfect blockade removes $|rr\rangle$. The inactive state $|00\rangle$ is stationary. Thus with the factor $-i$ absorbed into the normalized complex Rabi drive $u$, the equations are
$$
 x=(a,b,c,d),\quad x_0=(1,0,1,0),\qquad
 \dot x=f_u(x)=\tfrac12(-\bar u b,ua,-\sqrt2\bar u d,\sqrt2 u c),\quad |u|\le1.
$$
Here the physical off-diagonal single-atom Hamiltonian element in frequency units has magnitude $|\Omega|/2$. A common laser detuning on the singly excited levels, if represented explicitly, is removed by the same time-dependent phase on $b,d$, preserving the drive bound and the ground amplitudes. The equations allow arbitrary measurable bounded controls: solutions are absolutely continuous, and differentiation of the squared norms gives
$$
 |a|^2+|b|^2=|c|^2+|d|^2=1.
$$
Write $X$ for this product of spheres. Exact return requires $b=d=0$. Since the two single-active sectors evolve identically, their final phases coincide, even when initially allowed to be independent. The CZ condition is therefore precisely the endpoint $(e^{i\phi},0,-e^{2i\phi},0)$ for some real $\phi$.

## 2. Folding the horizon

Define the commuting transformations
$$
 P_\phi x=(e^{i\phi}a,e^{i\phi}b,e^{2i\phi}c,e^{2i\phi}d),\quad
 Jx=(a,b,-c,-d),\quad E_zx=(a,zb,c,zd),\quad |z|=1.
$$
Both $P_\phi$ and $J$ commute with all the vector fields. Also $f_z(E_zx)=E_z f_1(x)$.

Put $H=19/5$. A gate of duration at most $2H$ can be padded with zero control to end at time $2H$. For a trajectory ending at $P_\phi Jx_0$, the curves
$$
 x(t),\qquad y(t)=P_{-\phi}Jx(2H-t),\qquad 0\le t\le H
$$
both start at $x_0$, the second with admissible drive $-u(2H-t)$. It suffices to prove that every such first-half endpoint satisfies $V(H,x(H))>0$, where $V$ is invariant under $P_\phi$ and $V(H,Jx)=-V(H,x)$. Indeed the two endpoints would have opposite values. This argument does not impose a symmetry on a pulse.

## 3. Reading the polynomial

The five arrays in `certificate.json` are, in order, the mesh, storage monomials, square bases, storage table and square factors. All entries at the leaves are integers. Put
$$
 D=10^{14},\qquad S=10^{24},\qquad R=10^{18}.
$$
The mesh entries $g_i$ give times $g_i/D$, strictly increasing from zero to $H$, with 60 intervals. A key $k$ of eight nonnegative integers denotes the monomial $m_k$ in the ordered variables
$(a,b,c,d,\bar a,\bar b,\bar c,\bar d)$; put $p_k=\operatorname{Re}m_k$. For $j=0,\ldots,3$, set
$$
 B_j(s)=\binom3j s^j(1-s)^{3-j},\qquad
 C_j(x)=\sum_k v_{3i+j,k}p_k(x),\qquad
 V(t,x)=S^{-1}\sum_{j=0}^3 B_j(s) C_j(x),
 \quad s=\frac{Dt-g_i}{w},\quad w=g_{i+1}-g_i.
$$
Here $v$ is the storage table with 181 rows and 23 columns; $C_j$ is local to interval $i$. Adjacent endpoints use the very same row, so $V$ is continuous. Its state degree is at most six.

Let $h_\ell=k_\ell-k_{\ell+4}$ with indices starting at zero. The checker verifies for each key
$$
 h_0+h_1+2h_2+2h_3=0,\qquad h_1+h_3=0.
$$
These give invariance under $P_\phi,E_z$, respectively. For every nonzero last-row coefficient, $h_2+h_3$ is odd, giving the required terminal sign under $J$. At $x_0$, precisely the keys with no excited coordinates contribute, each with value one. Their first-row coefficients sum to
$$
 I=2889782554714926219264,\qquad V(0,x_0)=I/S.
$$

## 4. Coefficientwise squares

Write $L_u$ for the directional derivative along $f_u$. For the unit real drive, the coefficient of $B_j$ in $2wS(\partial_t+L_1)V$ is
$$
 A_{ij}=2D\big[(3-j)(C_{j+1}-C_j)+j(C_j-C_{j-1})\big]+w(2L_1)C_j,                 \tag{1}
$$
omitting terms with zero multiplier. This follows by differentiating the cubic Bernstein expansion and raising the resulting quadratic back to cubic degree. The derivation $2L_1$ substitutes $(-b,a,-\sqrt2 d,\sqrt2 c)$ for the four coordinates one factor at a time, and their conjugates for conjugate factors. The routine `derivative` implements exactly this product rule.

For each index $4i+j$, the last data array supplies six integer matrices $F$, one for each square basis $(\lambda, (k_r)_r)$. In a block let $m=(m_{k_r})_r$. Define its contribution to $Q_{ij}$ by
$$
 \begin{cases}
  2\|F\operatorname{Re}m\|^2,&\lambda=0,\\
  2\|F\operatorname{Im}m\|^2,&\lambda=-1,\\
  \|Fm\|^2,&\text{otherwise}.
 \end{cases}
$$
Sum these contributions. All are real sums of squares, splitting complex outputs into real and imaginary parts. In the last case the real symmetric kernel is $\operatorname{Re}(\bar m_r m_s)$; in the first two cases add or subtract $\operatorname{Re}(m_r m_s)$, respectively. These identities give `kernel`. The checker forms entries of $F^\mathsf{T}F$ by integer dot products and counts off-diagonal entries twice. There is no eigenvalue test.

To compare polynomials on $X$, replace every $a\bar a$ by $1-b\bar b$ and every $c\bar c$ by $1-d\bar d$, expanding recursively. Within a real part a key and its conjugate agree; choose their lexicographic minimum. These are identities, so no linear independence of the resulting functions is needed. The routine `residual` thereby computes integers $r_k,q_k$ for each $(i,j)$ such that on $X$
$$
 A_{ij}-2wQ_{ij}=\sum_k(r_k+\sqrt2 q_k)p_k.                                  \tag{2}
$$

## 5. Exact completion and integration

Let $l=\lfloor\sqrt{2R^2}\rfloor$, computed by integer square root. For each coefficient in (2), set
$$
 e_k=|Rr_k+lq_k|+|q_k|,\qquad E_{ij}=\sum_k e_k.
$$
Since $l\le R\sqrt2<l+1$, this gives $|r_k+\sqrt2 q_k|\le e_k/R$. Each $|p_k|\le1$, so $A_{ij}+E_{ij}/R\ge 2wQ_{ij}\ge0$.

In fact the correction is itself an algebraic SOS completion modulo the sphere equalities. For any monomial $m=z_1\cdots z_n$ in the eight variables,
$$
 2(1\pm\operatorname{Re}m)=|1\pm m|^2+
 \sum_{h=1}^n |z_1\cdots z_{h-1}|^2(1-|z_h|^2).
$$
The sum telescopes and each final factor equals the squared modulus of the partner coordinate on its sphere. For $\alpha=r_k+\sqrt2 q_k$, $\beta=e_k/R$, write $\beta+\alpha p_k$ as the sum of $(\beta\pm\alpha)(1\pm p_k)/2$ over the two signs. Both weights are nonnegative. Thus (2) supplies exact weighted squares, including the residual, not a numerical tolerance. The time weights $B_j$ are nonnegative products of powers of $s$ and $1-s$ on the interval.

Consequently, for real unit drive,
$$
 (\partial_t+L_1)V(t,x)\ge -\frac{\sum_j B_j(s)E_{ij}}{2wSR}.
$$
The right side is state independent. By $E_z$-invariance and the vector-field identity in Section 2, the same bound holds for every unit drive. Every point of the closed unit disk is a convex combination of two opposite unit drives, and the left side is real affine in the drive. Thus the bound holds for the full disk, including zero.

Apply the chain rule almost everywhere on each interval and sum, using continuity at knots. As $dt=(w/D)ds$ and $\int_0^1 B_j(s)\,ds=1/4$, the result for every trajectory from $x_0$ is
$$
 V(H,x(H))\ge \frac{8DR I-\sum_{i,j} E_{ij}}{8DRS}.
$$
The integer calculation in `verify_certificate.py` gives

```text
8 D R I    = 2311826043771940975411200000000000000000000000000000000
sum E_ij   =   63832357561414219574746206558126976651080962556821504
difference = 2247993686210526755836453793441873023348919037443178496
```

The denominator is $8\cdot10^{56}$, so the lower bound exceeds $28/10000$. This proves strict positivity on the half-time reachable set. The opposite-sign endpoints in Section 2 are impossible, proving the theorem.
