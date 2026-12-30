# Independent check of the spatial section

The check uses the same exact E36 root, the tightened nominal enclosure, and the archived E38 planar and E42 normal reductions. It verifies the change of coordinates and the signs of the generators. The regional ODE and tangent tapes are inherited inputs.

## Replay from this directory

Run these commands in PowerShell with Python 3.10, python-flint 0.9.0, and the NumPy installation used by the main verifier. The archive defaults to the user's codex-scratch directory. The environment variable TRAPPIST_ARCHIVE selects a different archive root.

~~~powershell
jobberth run --project trappist-spatial-returns --cores 1 --mem 1 --lane background --timeout 5m --label "Independent spatial section" -- python -B independent.py --compare
python -B independent.py --corrupt
~~~

The first command should return a JSON receipt and exit successfully. The second should exit unsuccessfully with a d(Jx,Jy) versus oriented tilts error at row 1, column 0. It reverses the sign of the computed second transverse angular-momentum gradient in memory, after reading the input data. The ordinary replay runs the same negative control internally and requires its rejection.

## Independent coordinates

The audit differentiates the scalar spatial ADM Hamiltonian and the three components of angular momentum in all 42 proxy coordinates. Let $\Omega$ denote the pulled-back canonical form with positive upper right block. In each spatial direction that block is $\operatorname{diag}(m)-mm^T/(1+\sum_i m_i)$. The positive-time vector $f$ and the clockwise generator $c$ satisfy $f^T\Omega=dH$ and $c^T\Omega=-dJ_z$. The last-panel time column in E36 measures a change in the total period. Multiplying this column by 72 gives the positive-time vector at the closed entrance.

In the planar block, solve the four equations with rows $dH,dJ_z,f^T,c^T$ for coordinates $1,5,15,17$ using zero-based indices. In the vertical block solve $dJ_x,dJ_y$ for the first two vertical positions. For each resulting graph $K$ the orthogonal projector is $K(K^TK)^{-1}K^T$. These two pivot constructions give dimensions 24 and 12. Writing $N=[f,c]$, the derivative of the event adjustments with respect to endpoint displacement is $D=-(N^TN)^{-1}N^T$. It satisfies $DN=-I$. The correction $I+ND$ applied to the projection onto the planar level tangent agrees with the planar graph projector.

The infinitesimal tilts $B$ have rows $(y,-x)$ on each planar position and proxy pair. Their pairing matrix satisfies

$$
 B^T\Omega B = \begin{pmatrix}0&J_z\\-J_z&0\end{pmatrix}.
$$

The independent gradient calculation gives $(dJ_x,dJ_y)^T=B^T\Omega$ in row notation. Thus at fixed angular momentum the tilt plane is transverse to the physical normal space. In particular the twelve retained normal coordinates represent every allowed normal direction. The fixed nonzero angular momentum vector leaves only the axial rotation as a continuous rotational symmetry on this leaf.

## Transport comparison

At each knot, $E,L$ denote the E42 lift and quotient, with $LE=I$, $LB=0$ and $B^T\Omega E=0$. Let $A_k$ be the archived 12-dimensional transfer. Conservation, equivariance and the direct-sum decomposition into the tilt and physical planes give the ambient transfer

$$
 E_{k+1}A_k L_k + B_{k+1}C_k(B_k^T\Omega B_k)^{-1}B_k^T\Omega.
$$

Here $C_k=I$ except for the last panel, where it rotates the tilt axes by the archived clockwise closing rotation. The audit checks this formula against the 12 raw normal columns at each panel, totaling 12,096 interval components. The incorrect choice $C_{71}=I$ fails the raw closing check.

For either block, let $P$ be the graph projector, $E,L$ the entrance lift and quotient in the archived coordinates, and $Q$ the archived reduced return. On the planar level tangent the archived and horizontal representatives differ by a combination of the two event generators. On the normal level tangent the lift already lies in the physical plane. Consequently the horizontal ambient matrix is $PEQLP$ and its oblique representative is recovered by multiplying on the left by $L$ and on the right by $E$. The comparison checks both representations against the main calculation, covering 980 ambient entries and 720 oblique entries. Entrywise intersection tests consistency of the two implementations. The algebraic identities above justify the coordinate changes.
