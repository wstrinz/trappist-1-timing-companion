# Moving invariant norm and signed transitions

[frames.py](frames.py) computes the two sets of operators in [frames.json](frames.json). The mass parameter is real. All bounds in this file hold simultaneously for $0\le s\le1/3$. Only the neighboring trajectories and the short event will require complex displacements.

## From the moving section to the physical matrices

At each mass use the horizontal projector $P$ and the signed event inverse $B=N^+$ of [SECTION.md](SECTION.md). Extend the planar $B$ by zero on the normal block. Write $O$ for the ambient symplectic form multiplied by $c=10^{11}$, the same on both blocks. Let $X_{ji}$ be the product from knot $i$ to knot $j$ of the exact spatial variational matrices, block by block. The last panel incorporates this mass's closing rotation. Variations hold the mass, period and closing rotation fixed. With $X=X_{72,0}$ the derivative of the corrected map on the horizontal space $U$ is $A=PX|_U$. Its restriction form is $\Omega=O|_U$.

For $z,y\in U$, $Xy$ lies in the level tangent. Projecting $Xy$ into $U$ changes it only by generators annihilated by $z^TO$. In particular $z^TOXy=z^T\Omega Ay$. This identity lets us estimate the physical quadratic form without differentiating an eigenbasis.

The return is symplectic for the pulled-back form. This follows from the Hamiltonian flow and rotation, since differentiating the event parameters adds only generators symplectically orthogonal to the level tangent. The fixed $J_x=J_y=0$ makes the axial action tangent to that level. The [angle test](ANGLE.md) gives $|\theta|<a=0.51$ for all reduced eigenangles. As a quantitative check of positivity we enclose
$$
K_0=\operatorname{sym}(\Omega A)=\Omega(A-A^{-1})/2.
$$
Here $\operatorname{sym}(Y)=(Y+Y^T)/2$. Positivity gives an $A$-invariant scalar product. The real principal logarithm $L=\log A$ is skew-adjoint in it. On its spectral planes $G=\Omega L$ has ratio $\theta/\sin\theta$ to $K_0$, hence
$$
K_0\le G\le K_0/(1-a^2/6).
$$
We bound $K_0$ before using this comparison.

## Whole-cell arithmetic

Use $z=6s-1\in[-1,1]$. The 13 v2 nodal matrices specify **exact** Lagrange polynomials $C_i(z)$ of degree at most 12. The certificate pins each node through the cyclic and segment records. By the inherited derivative cover,
$$
 X_{i+1,i}=C_i+E_i,\qquad
 \|E_i\|_2\le\epsilon=\sqrt{d}\max_i e_i ,
$$
where $d=28$ or $14$ and the $e_i$ are the full-cell v2 matrix row-sum bounds. Dropping period and angle columns can only reduce a row sum. The full replay checks the selected bounds against the stored tapes. These are uniform physical derivative errors including the shooting tube.

For $P,O,B$, the entrance is the degree-12 family polynomial with the two phases imposed exactly and a free offset of at most $10^{-16}$ per other component. For any target mass **freeze its actual offset as a constant** along an auxiliary Taylor path. No derivatives of the unknown shooting error enter the proof. The Hamiltonian kernel, mass transform, Gram inverses, projection and event inverse are evaluated in Arb series at $z=0$ through degree 7, with the degree-8 coefficient evaluated on the whole interval. Taylor's theorem gives the desired enclosure at the target, even though the auxiliary path need not be an orbit family. The chart formulas agree with the physical projector at each actual target. All Gram determinants are checked strictly positive and the operations stay on the real analytic branch. In subsequent polynomial multiplications the last interval coefficient may depend on the target. Only pointwise bounds are used.

For a polynomial matrix the sum of coefficient norms bounds the norm on this interval. The script uses Frobenius norms, or the row-sum bound for a Gram matrix. For the sharper variant it separates the Gram midpoint and interval error, bounds the midpoint by the sixteenth root of a row-sum bound on its sixteenth power, and adds the Gram error before taking the square root. In a product one can keep signed coefficients through degree $k$ and add $\sum_{i+j>k}\|U_i\|\|V_j\|$. The script uses $k=3$ for many individual operator norms.

## Uniform bounds on internal propagation

Write $H_0=I$ and $H_{j+1}=[C_jH_j]_{\le8}$. Each discarded tail is bounded by $d_j$ using the coefficient sum above. Construct formal right inverses $V_i$ through degree 8 with $H_iV_i=I$ to that order. Invertibility of the constant term is checked by interval inversion. The discarded powers bound $\delta=\max_i\|I-H_iV_i\|$. Let $v=\max_i\|V_i\|$ and $b$ bound every $\|H_jV_i\|$ with $j>i$, as well as 1. The constant coefficient is multiplied with signs before bounding all higher powers.

For the model transitions $Y_{ji}$, the identity
$$
 Y_{ji}=H_jV_i+Y_{ji}(I-H_iV_i)+
 \sum_{k=i}^{j-1}Y_{j,k+1}(C_kH_k-H_{k+1})V_i
$$
gives $M=\max\|Y_{ji}\|\le b/(1-\delta-v\sum d_j)$. The second perturbation from model to physical gives
$$
 \max_{i\le j}\|X_{ji}\|\le D=\frac{M_{\rm upper}}{1-72\epsilon M_{\rm upper}}.
$$
Both denominators are verified positive. The upper bounds for $D$ are 7918.219 planar and 16.308 normal. Backward products $Q_i$ approximate the signed suffixes $X_{72,i}$ by the same truncation applied to the transposed model in reverse order, with one-step model defects $d'_i$ and $Q_{72}=I$.

## Congruence and operator bounds

The stored [planar](planar-basis.json) and [normal](normal-basis.json) proposals specify degree-six polynomials $S,W$ by rational nodes and dyadic matrices. Their original construction used approximate eigenvectors at the cell center, projected Cholesky bases and pseudoinverses at seven nodes. The verifier reads the exact proposals. Their accuracy and rank are established by inequalities over the whole cell.

Set $Z=PS$, $J=Z^TO$, $W_p=WP$. The defect $\eta=\|W_pZ-I\|<1$ implies that $Z$ spans $U$. For any row operator $Y$ chosen from $J,W_p,B$, write
$$
 f_i=\epsilon\|H_iZ\|+d_i\|Z\|,\qquad
 t_i(Y)=\epsilon\|YQ_{i+1}\|+d'_i\|Y\|.
$$
All norms on the right may be replaced by upper bounds. Telescoping the physical systems gives
$$
 \|X_{j0}Z\|\le\|H_jZ\|+D\sum_{i<j}f_i,\qquad
 \|YX_{72,j}\|\le b_j(Y)=\|YQ_j\|+D\sum_{i\ge j}t_i(Y).
$$
Thus the congruence defect of the true reduced form satisfies
$$
 \|Z^TK_0Z-I\|\le
 \|\operatorname{sym}(JH_{72}Z)-I\|+\sum_{i=0}^{71}b_{i+1}(J)f_i=\xi .
$$
The error sum pairs each physical residual with the corresponding signed adjoint. For the planar block $\xi<0.018787$ and $\eta<2.691\,10^{-8}$. For the normal block $\xi<0.014883$ and $\eta\le10^{-12}$. This proves positivity independently in each moving chart. Replacing $J$ by $B$ gives the bound on $\|BXZ\|$ with leading term $\|BH_{72}Z\|$.

A unit $G$ ball is contained in the image by $Z/\sqrt{1-\xi}$ of the unit Euclidean ball. For any ambient $y$,
$$
 \|Py\|_G\le
 \frac{\sqrt{(1+\xi)/(1-a^2/6)}}{1-\eta}\|W_py\|_2.
$$
These give the two conversions, the forward prefix gains, projected suffix gains and signed event gains in the record. Orthogonality of the two blocks permits taking their maximum. Finally
$$
 \frac1{\min|\theta|}=\|L^{-1}\|_G
 =\|\Omega\|_G\le \frac{\|JZ\|}{1-\xi}\le49.774850803375.
$$
The middle norm of a form is its bilinear norm, using $\Omega=GL^{-1}$. No particular eigenvector labeling or separation at collisions is assumed.

