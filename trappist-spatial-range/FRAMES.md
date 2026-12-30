# Moving frames, physical derivatives and spectral bounds

[range_frames.py](range_frames.py) verifies [frames.json](frames.json) over $-1\le s\le1$ in the normalized planet-d mass of [SECTION.md](SECTION.md). The physical parameter is real. All state-space operator estimates are Euclidean unless marked $G$. Complexification of a real matrix does not change its Euclidean operator norm.

## Matrix and chart inputs

Fix the mass. Write $P$ for the horizontal projection, $B=N^+$ for the two event rows and $O$ for the ambient symplectic form scaled by $10^{11}$ on **both** blocks. Extend $B$ by zero on the vertical block. Let $X_{ji}$ be the product of the physical variational matrices from knot $i$ to $j$, with the closing rotation included at knot 72. Its derivative holds the shared period, rotation and mass fixed. Put $X=X_{72,0}$. On the horizontal space $U$ the corrected derivative is $A=PX|_U$ and the form at the origin is $\Omega=O|_U$.

The exact derivative takes the level tangent into itself. For horizontal $u,v$, $Xv-PXv$ is a combination of the time and axial generators. Thus $u^TOXv=u^T\Omega Av$. The local return preserves the pulled-back symplectic form. The fixed-time flow and constant rotation are symplectic. The terms from differentiating the event parameters pair generators with vectors tangent to all the levels and hence vanish, including the mutual generator pairing. The axial action preserves the fixed angular-momentum vector because its transverse components vanish. These facts also apply to the nonlinear germ.

The 13 pinned v2 model matrices at each panel define the exact degree-12 Lagrange polynomial $C_i(s)$. For each block and each panel select the eight derivative records by digest from the [v2 certificate](../trappist-full-orbit/full-range-certificate.json). Check the polynomial, panel number, interval containment, shooting radius, row count and model chain. If $e_{i,k,r}$ bounds the row sum of the physical error on cell $k$, then
$$
 X_{i+1,i}=C_i+E_i,\qquad
 \|E_i\|_2\le\epsilon_i=\max_{k=0,\ldots,7}\sqrt{\sum_r e_{i,k,r}^2}.
$$
This follows by bounding the Frobenius norm. Extra period and angle columns can only enlarge the row sums. The enclosures extend throughout each closed cell and the shooting tube, including between integration nodes.

For $P,O,B$ take the polynomial entrance with the two exact phases and free component errors up to $10^{-16}$. For a target mass hold its actual offset fixed throughout an auxiliary Taylor path. This avoids any assumption on derivatives of the unknown shooting error. Evaluate the field, Gram matrices and inverses in Arb series at zero through degree 15, and bound the degree-16 Taylor remainder coefficient by series evaluation on $[-1,1]$. The Gram determinants stay positive. The auxiliary path need not consist of exact orbits. Only the final target uses the geometric projection identities. Products involving the interval remainder are bounded pointwise in $s$.

A polynomial is bounded on this interval by summing coefficient norms. An operator can be bounded by its Frobenius norm or the square root of the maximum absolute row sum of a Gram matrix. For a sharper Gram estimate split off its symmetric midpoint, bound that midpoint by powering and taking a root of the row-sum bound, and add the interval error before taking the square root. For matrix polynomials $U,V$ the discarded terms above degree $k$ cost at most
$$
 \mathcal T_k(U,V)=\sum_{a+b>k}\|U_a\|\,\|V_b\|.
$$
The implementation multiplies the lower coefficients with signs before bounding them.

## Signed transitions and the inverse test

Let $H_0=I$, $H_{j+1}=[C_j H_j]_{\le16}$. Put $d_j=\mathcal T_{16}(C_j,H_j)$. The formal right inverse $V_j$ of $H_j$ is computed through degree **10**, beginning with an interval inversion of the constant term. Therefore $\delta_j=\mathcal T_{10}(H_j,V_j)$ bounds $\|I-H_jV_j\|$, including every forward coefficient above degree 10. For the exact model transitions $Y_{ji}$,
$$
 Y_{ji}=H_jV_i+Y_{ji}(I-H_iV_i)+
 \sum_{k=i}^{j-1}Y_{j,k+1}(C_kH_k-H_{k+1})V_i .
$$
Let $b_{ji}$ bound $\|H_jV_i\|$ by keeping signed products through degree two, or use the prefix alone for $i=0$. With $b=\max(1,\max_{i<j} b_{ji})$ and $\nu_i\ge\|V_i\|$,
$$
 M=\frac b{1-\max_i\delta_i-(\max_i\nu_i)\sum_k d_k}
$$
bounds every model transition. The subtracted quantities total less than 0.000127 on the plane and less than $1.6\,10^{-11}$ vertically. Substitute $M$ into the identity for the individual model bounds $R_{ji}=b_{ji}+M(\delta_i+\nu_i\sum_{k=i}^{j-1}d_k)$. The physical recurrence is
$$
 D_{ji}=R_{ji}+\sum_{k=i}^{j-1}R_{j,k+1}\epsilon_k D_{ki},\qquad D_{ii}=R_{ii}=1 .
$$
It bounds $\|X_{ji}\|$ by forward substitution. The largest physical bounds are 1553.654 and 15.874 respectively. Reversing and transposing the degree-16 construction gives the suffix approximants $Q_i$ for $X_{72,i}$, with local model errors $d'_i$ and $Q_{72}=I$.

## Congruence and direct angle proof

The [planar](planar-basis.json) and [normal](normal-basis.json) proposals specify degree-eight polynomials $S,W$ through nine rational nodes and exact binary64 hexadecimal values. Their original numerical generation used Cholesky factors and pseudoinverses. Replay reads the exact dyadics and verifies the results independently of how they were selected. The dimensions of $S$ are checked as $28\times24$ and $14\times12$ respectively, and those of $W$ are transposed.

Set $Z=PS$, $J=Z^TO$ and $W_p=WP$. The dual defect $\eta=\|W_pZ-I\|<1$ shows that $Z$ is a basis of $U$. For $Y=J,W_p,B$ use
$$
 f_i=\epsilon_i\|H_i Z\|+d_i\|Z\|,\qquad
 t_i(Y)=\epsilon_i\|YQ_{i+1}\|+d'_i\|Y\|.
$$
The two telescoping errors are
$$
 \|X_{j0}Z-H_jZ\|\le\sum_{i<j}D_{j,i+1}f_i,\qquad
 \|YX_{72,j}-YQ_j\|\le\sum_{i\ge j}D_{ij}t_i(Y).
$$
Write $b_j(Y)$ for the latter bound plus $\|YQ_j\|$. All right-hand norms can be replaced by upper bounds.

First check the symmetric form $K_0=\operatorname{sym}(\Omega A)=\Omega(A-A^{-1})/2$. The physical congruence satisfies
$$
 \|Z^TK_0Z-I\|\le
 \|\operatorname{sym}(JH_{72}Z)-I\|+\sum_i b_{i+1}(J)f_i=\xi.
$$
It follows that $K_0$ is positive definite. Symplecticity gives $A^TK_0 A=K_0$, so $A$ is diagonalizable with unit-circle spectrum. This argument establishes positivity without assuming that a unit-circle spectrum alone suffices.

For the upper eigenangle bound, the reduced $A-I$ in the $Z$ basis equals
$$
 (W_p Z)^{-1} W_p (X-I)Z .
$$
The second factor differs from the enclosed polynomial $T=W_p(H_{72}-I)Z$ by at most $\gamma=\sum_i b_{i+1}(W_p) f_i$. On each **closed subinterval** evaluate $T$ by interval Horner. For enclosure $V$ with midpoint $V_0$ use
$$
 |\lambda-1|\le
 \frac{\|(V_0^TV_0)^{512}\|_\infty^{1/1024}
             +\|V-V_0\|_F+\gamma}{1-\eta}.
$$
Here the interval error uses entrywise absolute upper endpoints. The script partitions the entire normalized range into equal closed subintervals and checks every one, including all shared faces.

| Block | $\eta$ upper | $\xi$ upper | Closed subintervals | Maximum chord upper |
|---|---:|---:|---:|---:|
| Planar | $1.697\,10^{-6}$ | 0.001831 | 32 | 0.503976691145 |
| Normal | $1.46\,10^{-12}$ | 0.001781 | 8 | 0.476552712004 |

Eight planar subintervals gave an upper estimate of 0.5071101 on the first failed box, above the required $2\sin(0.51/2)>0.5044908$. Finer interval evaluation resolved the excess. Positivity and this direct test avoid any assumption about continuing eigenvalue labels or resolving close multipliers.

## Invariant norm and body operators

With $a=0.51$ the real principal logarithm $L=\log A$ is skew-adjoint in $K_0$. The positive form $G=\Omega L$ acts relative to $K_0$ by the factors $\theta/\sin\theta$ on spectral planes. Consequently
$$
 K_0\le G\le K_0/(1-a^2/6),\qquad
 1/\min|\theta|=\|\Omega\|_G\le\|JZ\|/(1-\xi)\le49.985416024703.
$$
The middle equality uses $\Omega=GL^{-1}$ in the bilinear norm. A $G$ unit ball is enclosed by the image of the Euclidean unit ball under $Z/\sqrt{1-\xi}$. On output,
$$
 \|Py\|_G\le\frac{\sqrt{(1+\xi)/(1-a^2/6)}}{1-\eta}\,\|W_py\|_2.
$$
The two blocks are orthogonal, so their maximum suffices. These factors are also applied to the signed prefix and suffix bounds. Pairing the forward defects with $b_{i+1}(B)$ bounds the signed linear event correction.

The forward products $H_jZ$ and transposed adjoint products $(W_p Q_j)^T$ retain the signed coefficients through degree five, with the product tail bounded separately. In the planar rows of each body, fit a cubic row of coefficients along $(J_c q,J_c v)$ for the forward and $(-J_c v,J_c q)$ for the adjoint, where $J_c$ is clockwise. The fits use polynomial division at zero only to propose the coefficients. The full residual, including all powers of the direction times the cubic, the product tail and the propagated physical defects, is then bounded. Actual knot directions include the shooting offsets. The normal block has zero rotation coefficient and all its motion is residual. Knot 72 uses entrance directions in the derotated frame. The resulting four numbers per knot and planet bound the two rotation coefficients and the two residuals used in [the nonlinear proof](PROOF.md).

