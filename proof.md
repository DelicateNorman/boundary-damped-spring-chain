# How fast can one damper quiet a spring chain?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A uniform chain has modes close to the upper frequency edge that barely move its damped end. We allow a small change in each spring and ask how rapidly the slowest mode can then decay. A short layer of slightly stiffer springs beats every continuous grading on the scale of the whole chain.

## Question

There are $n$ unit masses with scalar displacements $x_1,\ldots,x_n$. Spring $j$ connects mass $j$ to mass $j+1$ with $x_{n+1}=0$ at a fixed wall. Only mass one is damped. In dimensionless units
$$
 \begin{aligned}
  \ddot x_1&=-\dot x_1+k_1(x_2-x_1),\\
  \ddot x_j&=k_{j-1}(x_{j-1}-x_j)+k_j(x_{j+1}-x_j),
                                      \qquad 2\le j\le n .
 \end{aligned}
$$
Write $\gamma(k)$ for minus the largest real part among the $2n$ characteristic roots of this system. This is the slowest exponential rate for amplitude. Put
$$
        N=2n,\qquad
        \Gamma_n(\epsilon)=\max_{1\le k_j\le1+\epsilon}\gamma(k).
$$
The maximum exists by continuity of the roots as a multiset. All stiffnesses are constant in time. Consider the regime
$$
                N^2\epsilon\to\infty,\qquad N\epsilon\to0,
                     \qquad n\to\infty. \tag{1}
$$

**Does every sequence in (1) satisfy**
$$
                         \frac{N\Gamma_n(\epsilon)}{\epsilon}\longrightarrow1\ ?
$$

No monotonicity or smoothness is imposed on the spring choices. The normalization uses the state dimension $N$, twice the number of masses.

\newpage

# Results for review

**Theorem 1.** Along all sequences in (1),
$$
   1\le \liminf \frac{N\Gamma_n(\epsilon)}{\epsilon}
         \le\limsup \frac{N\Gamma_n(\epsilon)}{\epsilon}
         \le \frac{\mathrm e}2 .
$$
An explicit choice attaining a limit of one is
$$
      k_j=
        \begin{cases}
             1+\epsilon,& j\le m,\\
             1,&j>m,
        \end{cases}
      \qquad m=\text{nearest integer to }\frac{\pi}{4\sqrt\epsilon}.
                                                       \tag{2}
$$
The choice at a tie is immaterial. The layer contains many springs but a vanishing fraction of the chain.

**Theorem 2.** Suppose there is a continuous $g:[0,1]\to[0,1]$ such that
$$
       \max_{1\le j\le n}
         \left|\frac{k_j-1}{\epsilon}-g\left(\frac{j-1}{n-1}\right)\right|
                    \longrightarrow0 . \tag{3}
$$
Then $\limsup N\gamma(k)/\epsilon\le1/2$. Equality requires $g(0)=1$ and $g$ to carry uniform measure on $[0,1]$ to uniform measure. In particular among nonincreasing profiles only $g(x)=1-x$ can give equality. The exact linear taper $k_j=1+\epsilon(n-j)/(n-1)$ attains a limit of $1/2$.

## Approach

We use the eigenvalues of a path matrix with an imaginary term at one end. In a window of width $\epsilon$ at the upper edge, the sum of mode decay rates against a smooth test is determined to leading order by the spectral measure of the corresponding undamped endpoint. This gives the upper bounds. The lower bounds use a commutator for the linear taper and a direct calculation for (2). The latter includes modes arbitrarily close to the upper edge of the softer part of the chain.

\newpage

# 1. The path matrix

Use alternating velocity and spring variables
$$
       u_{2j-1}=\dot x_j,\qquad
       u_{2j}=\sqrt{k_j}(x_{j+1}-x_j).
$$
This is an invertible linear choice of state. Write $b_l=\sqrt{k_{\lceil l/2\rceil}}$ for $1\le l<N$ and $P=e_1e_1^*$. The generator is $A-P$, where $A$ has entries $b_l$ above and $-b_l$ below the diagonal and is otherwise zero. Conjugating by a diagonal unitary with successive phases differing by $-\pi/2$ gives $-iJ-P$, with $J$ the real symmetric zero-diagonal path matrix with off-diagonals $b_l$.

Set $H=J-iP$ and write its eigenvalues, with algebraic multiplicity, as
$$
                     z_j=E_j-i\delta_j .
$$
The corresponding time exponents are $-iz_j$. For any eigenvector $v$ the imaginary part of its Rayleigh quotient gives
$$
             \delta_j=\frac{|v_1|^2}{\sum_l|v_l|^2}>0,\qquad
             \gamma(k)=\min_j\delta_j. \tag{4}
$$
Indeed a zero first entry forces the whole vector to vanish by recurrence. Reflection of the real parts about zero preserves the multiset, by complex conjugation of the original time exponents.

Write $L=\sqrt{1+\epsilon}$. Since
$2\operatorname{Re}(\bar v_l v_{l+1})\le |v_l|^2+|v_{l+1}|^2$,
we have
$$
                      L\delta_j\le 2L-E_j . \tag{5}
$$
This follows by keeping the missing neighbor at the first endpoint in the bound on the Rayleigh quotient. In particular all real parts and all eigenvalues of $J$ are at most $2L<2+\epsilon$.

The proofs of the upper bounds below need only $\epsilon\to0$ and $N\sqrt\epsilon\to\infty$. The second condition in (1) will also enter the layer construction.

\newpage

# 2. Decay rates and undamped spectral weights

Let $\lambda_j,w_j$ be the eigenvalues of $J$ and corresponding first-coordinate weights of orthonormal eigenvectors. Write
$$
                  y_j=(E_j-2)/\epsilon,\quad
                  d_j=\delta_j/\epsilon,\quad
                  x_j=(\lambda_j-2)/\epsilon .
$$
Here $x_j$ denotes a spectral coordinate only. Introduce four positive measures on $(-\infty,1]$, using $[x]$ for unit mass at $x$,
$$
 \begin{aligned}
     \mu &=\frac1{N\sqrt\epsilon}\sum_j[y_j],&
     \mu_0&=\frac1{N\sqrt\epsilon}\sum_j[x_j],\\
     \nu &=\frac1{\epsilon^{3/2}}\sum_j\delta_j[y_j],&
     \nu_0&=\frac1{\epsilon^{3/2}}\sum_j w_j[x_j].
 \end{aligned}
$$
For a measure $\rho$, write $\rho(f)=\int f\,d\rho$.

**Comparison lemma.** For continuous $f$ with $(2-y)^2 f(y)$ having a finite limit as $y\to-\infty$,
$$
        \mu(f)=\mu_0(f)+o(1),\qquad
        \nu(f)=\tfrac12\nu_0(f)+o(1). \tag{6}
$$
These estimates hold along any allowed sequence of stiffnesses.

## Resolvent identities

For $t>1$ fixed let $X=2+t\epsilon$, $m(X)=((X-J)^{-1})_{11}$ and $g_t(y)=(t-y)^{-2}$. The ratio of the characteristic determinants of $H,J$ is $1+i m(X)$ by expansion in the first entry. Differentiate its logarithm once and take the imaginary part. This gives
$$
   \frac1{\epsilon^{3/2}}
       \sum_j\frac{\delta_j}{(t-y_j)^2+d_j^2}
          =\frac{\nu_0(g_t)}{1+m(X)^2}. \tag{7}
$$
Here $-m'(X)=\sum_j w_j/(X-\lambda_j)^2$. Logarithmic differentiation counts the roots of the determinants with multiplicity regardless of diagonalizability.

\newpage

We give the uniform estimates needed to pass from (7) to (6). For $X>2L$ the series in powers of $J/X$ has nonnegative entries. Therefore $m(X)$ is between the value for the length-$N$ path with all off-diagonals one and that for the half-line with constant off-diagonal $L$. The upper comparison also holds for $-m'$ by differentiating the series. The half-line function is
$$
                  m_L(X)=\frac{X-\sqrt{X^2-4L^2}}{2L^2},
$$
obtained by eliminating the first site and selecting the root asymptotic to $1/X$. The unit path of length $N$ gives $\sinh(N\theta)/\sinh((N+1)\theta)$ for $X=2\cosh\theta$, by the determinant recurrence. Consequently
$$
       m(2+t\epsilon)\to1,\qquad
       \limsup\nu_0(g_t)\le\frac1{2\sqrt{t-1}} . \tag{8}
$$
The first limit uses $N\theta\to\infty$.

For the trace, compare powers entry by entry with the whole line of off-diagonal $L$. Its diagonal resolvent is $1/\sqrt{X^2-4L^2}$ by summing the central binomial coefficients of the even powers. Thus
$$
   \mu_0(g_t)\le
   \frac{\epsilon^{3/2}X}{(X^2-4L^2)^{3/2}},\qquad
   \limsup\mu_0(g_t)\le\frac1{4(t-1)^{3/2}}. \tag{9}
$$
Also $\mu(g_t)\le\mu_0(g_t)$. Indeed triangularize $H$ unitarily. In that basis the diagonal of $J=(H+H^*)/2$ consists of the $E_j$. Each is a convex average of the $\lambda_j$ with squared unitary entries, which sum to one also in each column. Apply convexity.

By (5) one has $d_j\le t-y_j$. Hence (7) gives $\nu(g_t)\le2\nu_0(g_t)$. For each of the four measures the integral of $g_t$ over $y<-R$ has limsup tending to zero as $R\to\infty$. To see this use $g_t\le4g_R$ there and apply (8)–(9) at the fixed parameter $R$ before sending $R$ to infinity.

\newpage

## Removing the imaginary displacements

On each fixed compact interval of $y_j$ the inequality $\nu(g_t)=O(1)$ gives $\delta_j=O(\epsilon^{3/2})$ for each such mode, so $d_j=O(\sqrt\epsilon)$. The denominators in (7) can therefore be replaced by $(t-y_j)^2$ on the compact interval with $o(1)$ error in the sum. The tail bound just proved extends this replacement to the whole interval. This proves the second claim of (6) for $g_t$.

For the first claim take a second logarithmic derivative in the determinant identity. We get
$$
 \frac1{N\sqrt\epsilon}
     \sum_j\operatorname{Re}(t-y_j+i d_j)^{-2}
          = \mu_0(g_t)+o(1).
$$
In fact the difference is bounded by
$\epsilon^{3/2}(|m''|+|m'|^2)/N$,
which tends to zero by (8) and $|m''|\le 2|m'|/(X-2L)$. The summands on the left are bounded in absolute value by $g_t(y_j)$, so the same compact and tail argument applies.

To finish (6), let $w=1/(2-y)\in(0,1]$. The ratios $g_t/g_2=(1+(t-2)w)^{-2}$ span a dense subspace of the continuous functions on $[0,1]$ after taking uniform closure. Indeed their derivatives in $t$ at two are nonzero multiples of all monomials in $w$, approximable by finite differences. Use polynomial approximation and the uniform bounds on all four integrals against $g_2$. This proves the lemma.

## A consequence for optimization

For every continuous nonnegative test as in (6), (4) gives
$$
              \frac{N\gamma(k)}{\epsilon}\,\mu(f)\le\nu(f).
                                                        \tag{10}
$$
Thus any positive lower bound on all decay rates forces a whole measure inequality, even if there is no ordering of individual damped and undamped modes. We next apply it using exponentials and then by localization in the spectral variable.

\newpage

# 3. A heat trace bound

Write $f_t(y)=e^{ty}$ for fixed $t>0$. First consider a path of length $m$ with constant off-diagonal $\sqrt{1+\epsilon c}$ for $0\le c\le1$ and $m\sqrt\epsilon\to\infty$. In the measures $\mu_0,\nu_0$ replace $N$ by $m$. Then
$$
   \mu_0(f_t)\to\frac{e^{tc}}{2\sqrt{\pi t}},\qquad
   \nu_0(f_t)\to\frac{e^{tc}}{2\sqrt\pi\,t^{3/2}}. \tag{11}
$$
Indeed the eigenvalues are $2\sqrt{1+\epsilon c}\cos\theta_j$, with endpoint weights $2\sin^2\theta_j/(m+1)$ for $\theta_j=\pi j/(m+1)$, $j=1,\ldots,m$. Put $u=\theta_j/\sqrt\epsilon$. The scaled eigenvalues tend to $c-u^2$ on compact ranges and the scaled squared sine to $u^2$. The sums give the integrals over $u>0$ with densities $1/\pi$ and $2u^2/\pi$ respectively. The tails are bounded by Gaussian sums using $1-\cos\theta\ge2\theta^2/\pi^2$ and $|\sin\theta|\le\theta$.

The quantities in (11) for arbitrary stiffnesses are positive multiples of the trace and first diagonal entry of $\exp(tJ/\epsilon)$, respectively. Both are nondecreasing in each off-diagonal by the series with nonnegative coefficients. Hence among all systems
$$
 \liminf\mu_0(f_t)\ge\frac1{2\sqrt{\pi t}},\qquad
 \limsup\nu_0(f_t)\le\frac{e^t}{2\sqrt\pi\,t^{3/2}}.
$$
Equations (6) and (10) give $\limsup N\Gamma_n/\epsilon\le e^t/(2t)$. Taking $t=1$ proves the upper bound in Theorem 1.

This argument allows arbitrary arrangements of soft and stiff springs. In particular it already bounds the optimal gap by a constant times $\epsilon/N$ without an assumed limiting stiffness profile.

\newpage

# 4. Continuous grading

Suppose (3) holds. We claim that $\mu_0$ and $\nu_0$ converge on continuous compactly supported tests to the measures specified by
$$
 \begin{aligned}
   \mu_g(f)&=\frac1\pi\int_0^1\int_0^\infty f(g(x)-u^2)\,du\,dx,\\
   \nu_g(f)&=\frac2\pi\int_0^\infty u^2 f(g(0)-u^2)\,du .
 \end{aligned} \tag{12}
$$

## Trace and endpoint localization

For the trace on exponentials, cut the path into a fixed number $p$ of equal blocks up to rounding. Each cut changes the matrix by rank at most two. The eigenvalue counting functions differ by at most the rank by the min-max principle. Integration against the increasing exponential on the scaled interval $(-\infty,1]$ thus gives total error bounded by $2pe^t/(N\sqrt\epsilon)$ in the normalized trace.

Inside each block, bracket the entries by constant paths using the local minimum and maximum of the scaled stiffness change. Equation (11) applies since the block length times $\sqrt\epsilon$ diverges. The block limits are weighted by length over $N$. The uniform convergence in (3), with two successive off-diagonals for each spring except the last, and uniform continuity of $g$ give the first expression in (12) on sending $p$ to infinity.

For the endpoint, retain only the first $\lfloor N/p\rfloor$ sites. The removed contribution to $\nu_0(f_t)$ consists of nonnegative terms corresponding to paths from the first site that leave this block and return. It is bounded by the same contribution for the constant stiff path. That difference tends to zero by (11) applied to the full and truncated lengths. The remaining endpoint entry is bracketed using the stiffnesses in the first block, giving the second expression of (12) as $p\to\infty$.

These arguments prove (12) on exponentials. To pass to compactly supported tests, approximate $e^{-y}f(y)$ as a continuous function of $e^y$ on $[0,\mathrm e]$, defining the value at zero by continuity. Polynomial approximation and the uniform bounds on the integrals of $e^y$ suffice.

\newpage

## Rigidity at equality

Pass to a subsequence such that $N\gamma(k)/\epsilon\to D$ with $D$ the limsup. By (6), (10) and (12) we have $D\mu_g\le\nu_g/2$ as measures. Suppose $D>0$. In density form, for almost every $y$ this gives
$$
     D \int_{\{x:g(x)>y\}}\frac{dx}{\sqrt{g(x)-y}}
               \le \sqrt{(g(0)-y)_+} . \tag{13}
$$
The notation $z_+$ means $\max(z,0)$. The densities follow by substitution in $u$, with nonnegative tests and Tonelli's theorem.

The set where $g$ vanishes must have zero length. Otherwise the left side of (13) diverges at least as a positive constant times $1/\sqrt{-y}$ as $y$ approaches zero from below, while the right side is bounded. Multiply (13) for $y>0$ by $1/\sqrt y$ and integrate. The left side is $\pi D$ since
$$
           \int_0^a\frac{dy}{\sqrt{y(a-y)}}=\pi
                        \quad\text{for }a>0.
$$
The right side is $\pi g(0)/2$. This proves $D\le1/2$.

If $D=1/2$, necessarily $g(0)=1$ and (13) is an equality almost everywhere on $(0,1)$. For $0<z<1$, multiply this equality by $(y-z)^{-1/2}$ and integrate for $z<y<1$. The same beta integral now gives
$$
                    |\{x:g(x)>z\}|=1-z.
$$
Thus the distribution of the scaled stiffness is uniform. A continuous nonincreasing function with these level-set lengths equals $1-x$.

The conclusion for constant $g$ is stronger than $D\le1/2$. If $g$ is positive constant, (13) fails near its value for every $D>0$. If it is zero the earlier zero-set argument applies. This agrees with the slow decay of a uniform chain.

\newpage

# 5. The exact linear taper

Use the original coordinates of Section 1. Suppose $(A-P)u=(-\delta+iE)u$ with $\sum |u_j|^2=1$. Then $|u_1|^2=\delta$. Set $b_0=b_N=0$ and $d_j^*=b_{j-1}^2-b_j^2$. The commutator $JA-AJ$ is diagonal with entries $2d_j^*$ by multiplication. Consequently
$$
 \sum_{j=1}^N d_j^* |u_j|^2
   =\operatorname{Re}\langle Ju,Au\rangle
   =-\delta\langle u,Ju\rangle+(1-\delta)\delta .
$$
The last term uses $b_1u_2=(1-\delta+iE)u_1$. Summing the real parts of the eigenvector equations against $\bar u_j$ over sites $1,\ldots,l$ gives
$$
 b_l\operatorname{Re}(\bar u_l u_{l+1})
          =\delta\sum_{j>l}|u_j|^2 .
$$
Thus $\langle u,Ju\rangle=2\delta\sum_j(j-1)|u_j|^2\ge0$ and
$$
              \sum_{j=2}^N d_j^* |u_j|^2\le (1+b_1^2)\delta .
                                                        \tag{14}
$$

For $E\ne0$ the odd and even sites each have norm squared $1/2$. Indeed in the unitarily equivalent eigenproblem for $H$ the real parts of the partial quadratic forms over odd and even sites coincide because the off-diagonal contributions are conjugates and the damping is imaginary. Division by the nonzero real part of the eigenvalue yields the claim.

For the linear taper all interior even terms of (14) vanish. The odd differences for $j\ge3$ equal $\epsilon/(n-1)$, and the final term is nonnegative. Therefore
$$
       \frac{\epsilon}{n-1}(1/2-\delta)
                          \le (2+\epsilon)\delta .
$$
This gives $\liminf N\delta/\epsilon\ge1/2$ for every sequence of such modes.

\newpage

If $E=0$, rescale to $u_1=1$ and put $a_j=u_{2j-1}$ and $c_j=\sqrt{k_j}u_{2j}$ for $1\le j\le n$. The equations give
$$
      c_0=1,\quad c_j=c_{j-1}-\delta a_j,\quad
      a_{j+1}=a_j-\delta c_j/k_j,\quad a_{n+1}=0 .
$$
If $\delta<1/n$, induction gives $1-j\delta\le c_j,a_{j+1}\le1$ through the end, a contradiction. These modes cannot reduce the lower bound. Combining with Section 4 proves Theorem 2.

# 6. The layer construction

For (2) let $p=2m$ be the number of stiff off-diagonals. Then
$$
       p\sqrt\epsilon=\pi/2+O(\sqrt\epsilon),\qquad p=o(N).
$$
Consider any sequence of eigenvalues $z=E-i\delta$ with $E\ge0$ and $\delta\le C\epsilon/N$ for fixed $C$. Such sequences include a slowest mode by symmetry and the upper bound in Section 3. Normalize the eigenvector of $H$ by $v_1=1$. We shall prove
$$
                 \limsup\frac{\epsilon}{N}\sum_{j=1}^N|v_j|^2\le1 ,
                                                        \tag{15}
$$
which gives the required lower bound by (4).

Use the recurrence with boundary data
$$
 v_0=-i/L,\qquad v_1=1,\qquad v_{N+1}=0 .
$$
Here we use the fictitious end couplings $L$ at the left and $1$ at the right only to write the recurrence for $H$. With $2L\cos\theta=z$, across the stiff layer one has
$$
        v_j=\frac{\sin(j\theta)+(i/L)\sin((j-1)\theta)}
                     {\sin\theta},\qquad 1\le j\le p+1. \tag{16}
$$
Put $2\cos k=z$. The solution on the softer part is
$$
     v_{p+1+l}=v_{p+1}\cos(kl)
          +(\cos k\,v_{p+1}-L v_p)\frac{\sin(kl)}{\sin k},
                       \quad 0\le l\le N-p. \tag{17}
$$
In particular the last expression at $l=N-p$ is zero.

\newpage

Choose the angles with nonnegative real and imaginary parts, real parts at most $\pi/2$. This is possible by $E\ge0,\delta>0$. We consider subsequences along which $(E-2)/\epsilon$ has a limit $q$ in $[-\infty,1]$.

## Frequencies below the edge scale

If $q=-\infty$, put $\Delta=2-E$, so $\Delta/\epsilon\to\infty$. We have
$$
       |\sin k|\asymp|\sin\theta|\asymp\sqrt\Delta,\qquad
       |\operatorname{Im} k|+|\operatorname{Im}\theta|
                      \lesssim \delta/\sqrt\Delta.
$$
The first estimate follows by squaring the cosines. For the second continue the inverse cosines along the short vertical segment from $E$ to $z$, on which the sine magnitudes obey the same bounds. Hence the imaginary parts times $N$ tend to zero.

Formula (16) bounds the layer values by $O(1/\sqrt\Delta)$ and successive differences by $O(1)$, by the sine difference formula. The coefficient $\cos k\, v_{p+1}-L v_p$ in (17) is $O(1)$ since $|\cos k-L|=O(\Delta)$. The same bound $O(1/\sqrt\Delta)$ holds for all values by (17). Thus the normalized sum in (15) tends to zero, in fact incompatible with the assumed small damping.

## Bounded edge variable

Set $Q=(z-2)/\epsilon\to q$ finite and write
$$
   U=\frac{\sqrt\epsilon}{1+i}v_{p+1},\qquad
   V=\frac{\cos k\,v_{p+1}-L v_p}{1+i},\qquad P_0=\pi/2.
$$
Uniformly for bounded $Q$, (16) gives
$$
 \begin{aligned}
     U &=\frac{\sin(P_0\sqrt{1-Q})}{\sqrt{1-Q}}+O(\sqrt\epsilon),\\
     V &=\cos(P_0\sqrt{1-Q})+O(\sqrt\epsilon).
 \end{aligned} \tag{18}
$$
The quotient at zero argument is taken by continuity. Indeed $\theta^2/\epsilon=1-Q+O(\epsilon)$ by the cosine expansion. The scaled sine quotients are analytic in $\theta^2/\epsilon$ on the bounded ranges for small $\epsilon$, using $\sin w/w$. For $V$ one takes the consecutive difference in (16) and uses $(\cos k-L)v_{p+1}=O(\sqrt\epsilon)$.

\newpage

The same estimate on (16) throughout the layer gives $|v_j|=O(1/\sqrt\epsilon)$ there. Its contribution to (15) vanishes by $p=o(N)$. Put $D=N-p$. The scaled soft-part values satisfy
$$
  Y_l=\frac{\sqrt\epsilon}{1+i}v_{p+1+l}
      =U\cos(kl)+\sqrt\epsilon\,V\frac{\sin(kl)}{\sin k},
            \qquad Y_D=0. \tag{19}
$$
The contribution to (15) from the $D-1$ sites after the interface is $(2/N)\sum_{l=1}^{D-1}|Y_l|^2$.

## Positive and negative limits

If $q>0$, then $k/\sqrt\epsilon\to i\sqrt q$ by the cosine expansion. As $D\sqrt\epsilon\to\infty$, $\tan(kD)\to i$. Divide $Y_D=0$ by $\cos(kD)$ to conclude
$$
    \frac{\sin(P_0\sqrt{1-q})}{\sqrt{1-q}}+
            \frac{\cos(P_0\sqrt{1-q})}{\sqrt q}=0 .
$$
Both terms are positive, including the continuous interpretation at $q=1$. Thus no such limit occurs.

For $q=-r<0$, we have $k/\sqrt\epsilon\to\sqrt r$ and $N\operatorname{Im}k=O(N\delta/\sqrt\epsilon)=o(1)$. The sines and cosines in (19) can be replaced uniformly by their real-angle versions with $o(1)$ error. Their mean squares tend to $1/2$ and their mean product tends to zero by summing the geometric series, since $D|\sin(\operatorname{Re}k)|\to\infty$. Hence the normalized sum tends to
$$
  \frac{\sin^2(P_0\sqrt{1+r})}{1+r}
       +\frac{\cos^2(P_0\sqrt{1+r})}{r}
          =\frac{r+\cos^2(P_0\sqrt{1+r})}{r(1+r)}\le1.
$$
Indeed
$$
      |\cos(P_0\sqrt{1+r})|
       \le P_0(\sqrt{1+r}-1)\le\frac\pi4 r.
$$
The inequality is strict for every $r>0$.

\newpage

## The limit at the upper edge of the soft part

It remains to treat $q=0$. Here $U\to1$, $k=o(\sqrt\epsilon)$ and
$$
             |\sqrt\epsilon V|\lesssim\epsilon+|k|^2/\sqrt\epsilon,
                                                        \tag{20}
$$
using (18) and $|Q|\lesssim |k|^2/\epsilon$. If $D|k|$ stays bounded, the second term of (19) is uniformly small. Indeed $|\sin(kl)/\sin k|\le C D$ and
$$
         D\epsilon+1/(D\sqrt\epsilon)\to0.
$$
This is where $N\epsilon\to0$ enters. Along a further subsequence $kD$ tends to a zero of cosine by $Y_D=0$. All such zeros are real and are odd multiples of $\pi/2$. The mean square of the limiting cosine on this scaled interval equals $1/2$ by integration. Thus (15) has limit one.

If $D|k|\to\infty$, we have
$$
         \left|\frac{\sqrt\epsilon V}{\sin k}\right|
            \lesssim\frac{\epsilon}{|k|}+\frac{|k|}{\sqrt\epsilon}=o(1),
$$
again by (1). In (19) the endpoint condition forces $\operatorname{Im}(kD)\to0$ since $|\cos w|\ge\sinh|\operatorname{Im}w|$ and $|\sin w|\le\cosh|\operatorname{Im}w|$. Therefore the second term is uniformly small throughout the soft part. The same geometric-series average as before applies to the first term. This concludes (15) in all cases.

\newpage

## Attainment of the limit

It suffices to exhibit a mode with $Dk\to\pi/2$. Write $k=w/D$, $z=2\cos(w/D)$ for complex $w$ in a fixed small disk centered at $\pi/2$. Define (16)–(19) using the recurrence, so the endpoint $Y_D$ is analytic in $w$. All estimates in (18) and (20) hold throughout this disk by the same analytic expansions. In particular $Q\to0$, $U\to1$ and
$$
      Y_D(w)=\cos w+O(|U-1|+D\epsilon+1/(D\sqrt\epsilon))
                 \longrightarrow\cos w
$$
uniformly there. Rouché's theorem gives an endpoint zero tending to $\pi/2$, hence an eigenvalue. For its eigenvector the bounded-$D|k|$ calculation above applies directly, using only (18)–(20). Its normalized sum tends to one, so $N\delta/\epsilon\to1$ by (4). This proves the assertion for (2) and completes Theorem 1.

# 7. Finite chains

Put $N=m^3$ and $\epsilon=m^{-4}$ for even integers $m$ in this section only. The table gives bounds on $N\gamma(k)/\epsilon$. A tabulated integer $v$ represents the interval $[v/1000,(v+1)/1000]$.
$$
 \begin{array}{c|r|rrr}
  m& n &\text{uniform } k_j=1&\text{linear taper}&\text{layer (2)}\\ \hline
  4&32 &602&898&1316\\
  6&108&272&600&1184\\
  8&256&153&524&1126
 \end{array}
$$
These finite examples compare three choices of stiffness. They make no claim of optimality at those lengths. Section 8 describes reproducible checks of all nine intervals.

In (2) it is the length of the stiff part, measured from the damper, that matters. At the upper edge of the soft part the stiff layer contributes a phase close to $\pi/2$ in (18), which suppresses the term proportional to $\sin(kl)/\sin k$. The resulting large cosine in the bulk sets the slowest decay scale.

\newpage

# 8. Checking the rates

The state matrix of Section 1 gives a scalar recurrence for the characteristic polynomial. Write
$$
 P_0=1,\qquad P_1=s+1,\qquad
 P_{j+1}=sP_j+b_j^2P_{j-1},\quad 1\le j<N .
$$
These are successive leading principal determinants by expansion from the last row. The desired polynomial is $P_N$. To certify $\gamma(k)>r$ it suffices to check that $P_N(s-r)$ has all roots in the open left half-plane.

## A recursive sign test

For a real polynomial $F$ of degree $d\ge1$ with positive leading coefficient, let $F=A+B$ where $A$ takes the powers of the same parity as $d$. A necessary condition for strict stability is positivity of the coefficient of $s^{d-1}$ by the sum of the roots. Assuming this, let $c>0$ be the leading coefficient ratio of $A$ to $B$ and let $D=A-csB$, of degree at most $d-2$. Then
$$
               A+B\ \text{is strictly stable}
          \quad\Longleftrightarrow\quad
               B+D\ \text{is strictly stable}.
$$
Indeed on the imaginary axis $B$ and $D$ have perpendicular real and imaginary directions. Thus a zero there of $(1+tcs)B+D$ for any $0\le t\le1$ requires $B=D=0$, and rules out strict stability in both tests. Otherwise the number of right half-plane roots is constant for $0<t\le1$. As $t\downarrow0$, $d-1$ roots approach those of $B+D$ with multiplicities and one tends to negative real infinity, since the root sum is $-1/(tc)$. This proves the recursion, which ends at a positive constant.

The script **verify.py** carries out the test in ball arithmetic at both ends of the table intervals. The physical rate tested for entry $v$ is $v/(1000m^7)$ at the lower end and $(v+1)/(1000m^7)$ at the upper end. A negative pivot proves failure of strict stability. An unresolved sign stops the calculation. Neither a small imaginary part nor a nearly repeated root requires a numerical root-matching convention.

\newpage

## Finite layer lengths

![](layer.png){width=100%}

For the three choices in Section 7 the graphs vary the number of consecutive stiff springs from the damped end. Orange points show (2), with certified rates from the last column of the table. The remaining points use direct numerical eigenvalues, and lines join consecutive integer choices. The scale on each horizontal axis is the number of springs. The horizontal dashed lines mark the asymptotic value one.

An independent calculation, **audit.py**, constructs the first-order matrix in displacement and velocity coordinates and then refines the least damped root of the quadratic pencil. The two calculations agree within the listed intervals. The asymptotic theorems do not require numerical inputs.

# 9. Sources and remaining question

S. Becker and A. Menegaki, [The optimal spectral gap for regular and disordered harmonic networks of oscillators](https://arxiv.org/abs/2009.06572v1), Section 3.2 and Proposition 3.2, give the inverse-cube gap scale for homogeneous chains with positive uniform pinning and terminal friction in a Langevin setting. They discuss the scalar resolvent for friction at one end near (3.10). Our chain has no on-site pinning, has one fixed wall and uses a prescribed deterministic damper. We optimize the spring strengths under a vanishing contrast bound.

S. Ervedoza, A. Marica and E. Zuazua, [Numerical meshes ensuring uniform observability of one-dimensional waves: construction and analysis](https://doi.org/10.1093/imanum/drv026), study nonuniform meshes for wave observability. We consulted the journal abstract excerpt in search results. The present objective is the least modal decay rate.

We have no general bound excluding an improvement over (2) by changing stiffness on several length scales or by a rapidly varying pattern. A proof of the proposed limit must handle those choices too.
