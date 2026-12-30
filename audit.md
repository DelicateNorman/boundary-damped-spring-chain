# Checks on the single-damper problem

## State and normalization

The chain has $n$ independent displacements, including that of the damped mass. There is no free motion of the whole chain because the last spring meets a fixed wall. The $n$ spring elongations together with the velocities form $N=2n$ independent variables. Interleaving them repeats each square root of stiffness twice in the path couplings except for the final spring. The damping coefficient in these coordinates is one. For a mode the decay of amplitude equals the fraction of its squared state norm in the first velocity coordinate. This gives the half-plane and the rate convention of (4). Decay of the quadratic energy would introduce a factor of two.

The variable $m$ denotes the stiff layer length in (2) and Section 6. It is a separate size parameter in Sections 7 and 8, where the layer length is the nearest integer to $\pi m^2/4$. The examples have $N=m^3$ and $\epsilon=m^{-4}$, so $N\sqrt\epsilon=m$ and $N\epsilon=1/m$.

## Upper bounds

- The rank-one determinant ratio is $1+i m(X)$ with $m'(X)<0$. Taking the imaginary part of the logarithmic derivative gives the positive sum of widths after changing the sign. Multiplication by $\sqrt\epsilon$ gives (7). The denominator tends to two. The second derivative error is bounded using $m'=O(\epsilon^{-1/2})$ and $m''=O(\epsilon^{-3/2})$ at each fixed scaled point outside the band.
- The diagonal of the symmetric part in a unitary triangularization gives the convex comparison even for a defective matrix. The missing bond at the first site bounds each imaginary displacement by its distance to the comparison point. This controls the compact part of the comparison. The parameter $R$ in the negative tail estimate is fixed before taking the sequence limit. Only afterwards is $R$ sent to infinity.
- The heat bound on the endpoint is obtained from positive walk weights. At a cut the endpoint difference counts only walks leaving the retained block. Bounding that difference by the analogous constant-path difference allows use of continuous grading without any uniform derivative assumption. For the block trace, taking the number of blocks fixed first is necessary to make the normalized rank errors vanish.
- The density inequality has an inverse-square-root density on the bulk side and a square-root density on the endpoint side. A positive-measure zero set forces the scaled rate to vanish, by the limit from negative spectral coordinates. Integrating first from zero and then from every interior point gives the bound and equality condition. A uniform distribution of stiffness changes is a necessary condition at equality. The result does not assert sufficiency for arbitrary rearrangements.

## Constructions

The diagonal commutator cancels all second-neighbor terms. The real flux through the cut at site $l$ equals $\delta$ times the norm squared of the portion strictly beyond that site. The odd and even masses in the state norm agree for modes with nonzero frequency. For zero frequency the separate first-order recurrence in Section 5 gives $\delta\ge1/n$.

In the layer calculation the interface site is $p+1$. The bond entering it has coupling $L$ and the one leaving has coupling one. Thus $\cos k\,v_{p+1}-Lv_p$ is the sine coefficient before division by $\sin k$. For a positive limiting spectral coordinate the terminal equation has two terms of the same sign. For a negative one the strict estimate $\cos^2((\pi/2)\sqrt{1+r})\le(\pi^2/16)r^2$ bounds the averaged norm. At zero the phase across the soft part can stay bounded or diverge. The assumption $N\epsilon\to0$ is used in both cases. The endpoint function for the final complex-root argument is analytic by recurrence, avoiding branch issues in the auxiliary angles. No bound outside the stated two-scale regime is intended for this layer.

## Numerical checks and literature search

The interval script shifts the characteristic polynomial of the $N$-state path matrix, proving strict stability at the lower end of each bracket and failure of strict stability at the upper end. Uncertain pivots cause a hard failure. Moving each of the three smallest-chain brackets by two units in either direction fails its check.

The second script assembles the full first-order system from the physical difference matrix and a diagonal spring matrix. It then refines the numerically slowest root using the quadratic pencil in the $n$ mass coordinates. At 60 and 90 decimal digits the roots agree within $10^{-45}$. The full matrix and refined root give scaled rates agreeing within $10^{-6}$. The interval polynomial test covers all roots independently. The figure uses only direct numerical eigenvalues for intermediate layer lengths.

We checked the arXiv PDF of Becker and Menegaki, especially the model, Proposition 3.2 and the terminal resolvent discussion near (3.10). We checked bibliographic metadata and the journal abstract excerpt for Ervedoza, Marica and Zuazua on meshes and boundary observability. Searches covered boundary-damped chains, weak stiffness variation, graded meshes, harmonic network gaps and single dampers. Physics Commons PC-91021 treats damping on a fixed string. We did not locate a resolution of this optimization over a small stiffness contrast. These searches cannot establish novelty.
