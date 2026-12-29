# Persistence of the current in a single file

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

In a one-dimensional lattice gas particles cannot pass each other. In equilibrium, what is the probability that the net number of particles transported from left to right across a bond has never been positive? The answer can depend on the initial state of the two sites even on time scales where the current has a universal Gaussian limit.

## Problem

On $\mathbb Z$ put independent Bernoulli occupations of density $1/2$. Each bond has an independent Poisson clock of rate $1/2$. Exchange the two occupations at every ring. Across $(0,1)$ count $+1$ for a particle jumping to the right, $-1$ to the left and zero for no change. Let $J_t$ be this accumulated current from $J_0=0$, $M_t=\sup_{0\le s\le t}J_s$ and $q(t)=\mathbb P(M_t=0)$. Include every jump time.

**Open question.** Does $t^{3/4}q(t)$ converge to a finite positive number as $t\to\infty$? A proof or disproof suffices.

## Results for review

Take $H=1/4$, $\sigma^2=\frac14\sqrt{2/\pi}$, $B$ standard fractional Brownian motion of index $H$ and $m=\mathbb E\max_{[0,1]}B$. Then
$$
 \left(\frac{11}4\,\sigma m+o(1)\right)t^{-3/4}
 \le q(t)\le t^{-3/4}\exp(C\sqrt{\log t})
 \tag{1}
$$
for all large $t$. Conditioning initially on a particle at zero and a hole at one gives instead
$$
 q_{10}(t)\sim 2\sigma m\,t^{-3/4}.
 \tag{2}
$$
Under this latter initial condition and survival we identify a limiting path law. Its endpoint has the size-biased law of the fractional Brownian maximum.

\newpage

# 1. Record identity

Let $\pi$ denote the initial product law and $\mathbb P_{ab}$ its conditioning on $(\eta_0(0),\eta_0(1))=(a,b)$. We use subscripts $ab$ on persistence probabilities as in (2). The stationary process is reversible, since each elementary exchange preserves the product law and has the same rate in reverse. Finite-volume reversibility passes to the infinite graphical construction by locality. For instance the path of a label in the interchange construction is a rate-one nearest-neighbor random walk. Dependence of a fixed bond record up to fixed time on very distant sites has probability tending to zero by the tails of clock paths.

A strict new maximum needs a right jump at the running maximum, hence
$$
 \mathbb E M_t=\frac12\int_0^t
 \mathbb P\big(J_s=M_s,\ (\eta_s(0),\eta_s(1))=(1,0)\big)\,ds
 =\frac18\int_0^t q_{10}(s)\,ds .
 \tag{3}
$$
The first equality uses the clock rate and the fact that each record increases the maximum by one. The test uses the state just before the jump, immaterial at deterministic integration times. For the second equality reverse the segment. The reversed current at elapsed time $u$ is $J_{s-u}-J_s$ with the usual left-limit convention at jumps. The record test becomes nonpositivity of this reversed path. The state at the start of the reversed segment has probability $1/4$ to be $10$.

By Peligrad and Sethuraman [1, Corollary 3.5] the processes $J_{tu}/(\sigma t^H)$ converge in law on compact time intervals to $B_u$, whose covariance is $(u^{2H}+v^{2H}-|u-v|^{2H})/2$. We use the continuous-limit form of this convergence. Also the rescaled maxima of absolute current have bounded moments of every fixed order for $t\ge1$. Indeed use [1, Lemma 3.2] with arbitrarily high even moments on the integer grid. Between consecutive grid points the difference is bounded by the number of central clock rings in one unit. For the maximum of $O(t)$ such counts the $p$th moment is bounded by their summed $p$th moments, sufficient for $p\ge 4$. In particular $\mathbb E M_t\sim\sigma m\,t^H$.

\newpage

Since $q_{10}$ is decreasing, difference quotients of (3) on $[t,(1+\epsilon)t]$ and $[(1-\epsilon)t,t]$ followed by $\epsilon\downarrow0$ prove (2). The use of maxima is related to the stationary-increment range argument of Aurzada, Guillotin-Plantard and Pène [2, Theorem 3]. Here a continuous-time clock rate selects a particular microscopic pair.

## The initial pair matters

Use the same clocks for all initial states. Increasing a single occupation on the left can only increase each current value. The added occupation contributes one exactly when its stirring label is on the right. Increasing a right occupation can only decrease the current by the same reasoning with sides exchanged. Thus $q_{10}$ is the smallest of the four probabilities and $q_{01}$ the largest.

Compare initial $00$ and $10$. With probability
$$
 b_t=(1-e^{-3t/2})/3
$$
the central clock rings before either adjacent clock and before time $t$. This kills survival in the $10$ case. In the $00$ case the first ring has no effect, and the occupations beyond the pair at this time remain independent fair bits. Indeed the exterior clocks evolve a product equilibrium independently of the three specified clocks. Thus the probability of surviving in the second case on that event is at least $b_t q_{00}(t)$. By the monotone coupling,
$$
 q_{00}(t)-q_{10}(t)\ge b_t q_{00}(t).
$$
The same argument holds for $11$ in place of $00$. The largest case is at least as large as both, so averaging gives
$$
 q(t)\ge \tfrac14 [1+3/(1-b_t)]q_{10}(t).
$$
This proves the lower bound of (1).

# 2. A path law selected by records

For $u>0$ write $D_u=\max_{0\le s\le u} B_s$. Define a probability measure $\mu$ on continuous paths on $[0,1]$ by
$$
 \mu(\Phi)=\frac1m\mathbb E\int_0^1
 \Phi\left(\left(\frac{B_s-B_{s(1-v)}}{s^H}\right)_{0\le v\le1}\right)\,dD_s.
 \tag{4}
$$

\newpage

The point $s=0$ has zero mass. The measure is supported on nonnegative paths starting at zero. We claim
$$
 {\cal L}_{10}\left(
  \left(-\frac{J_{tv}}{\sigma t^H}\right)_{0\le v\le1}\ \middle|\ M_t=0\right)
 \Longrightarrow\mu.
 \tag{5}
$$
Use the Skorokhod topology, with $J$ taken right continuous. For these conditional laws the magnitude of each jump tends to zero.

Fix a bounded continuous path test $\Phi$, and $0<\epsilon<1$. Mark each record jump at $s\in(t,(1+\epsilon)t]$ by applying $\Phi$ to the preceding path of length $t$ read backward, measured downward from the pre-jump current and divided by $\sigma t^H$. More precisely its input is
$$
 \left((J_{s-}-J_{(s-tv)-})/(\sigma t^H)\right)_{0\le v\le1}.
$$
The expected sum of these marks equals
$$
 \frac18\int_t^{(1+\epsilon)t}
  \mathbb E_{10}\left[\mathbf1_{\{M_s=0\}}
         \Phi\left(\left(-J_{tv}/(\sigma t^H)\right)_{0\le v\le1}\right)\right]ds .
 \tag{6}
$$
This is the same predictable rate and time reversal as in (3). The marks only use earlier current values.

After division by $\sigma t^H$, the sum converges in expectation to
$$
 \mathbb E\int_1^{1+\epsilon}
          \Phi\big((B_s-B_{s-v})_{0\le v\le1}\big)\,dD_s .
 \tag{7}
$$
Indeed the rescaled integrator is the running maximum. At uniform convergence to a continuous path, the marked segments converge uniformly in the window location as well, since the pre-jump and post-jump values differ by at most a vanishing jump. The limiting segments form a compact set, so the bounded continuous test also converges uniformly there. The maximum measures converge weakly on the stated interval since the limiting maximum is continuous. Apply the functional limit and the moment bound in Section 1 for uniform integrability.

\newpage

## Removing the window average

Write $R_s(v)=(B_s-B_{s(1-v)})/s^H$. By self-similarity, the expected marked measure of $(s,R_s)$ with weight $dD_s$ is the product $m\,d(s^H)\,\mu(df)$. Indeed on $(0,r]$ its integral against any mark test is $mr^H$ times (4) by dilation. Thus (7) divided by $m((1+\epsilon)^H-1)$ tends to $\mu(\Phi)$ as $\epsilon\to0$. The mark in (7) is the test at $s^H R_s(v/s)$, which converges to the test at $R_s(v)$ in this product integral by continuity and boundedness.

Now divide (6) by the same expression with $\Phi=1$. Replacing $\mathbf1_{\{M_s=0\}}$ in its numerator by $\mathbf1_{\{M_t=0\}}$ changes the integrand by at most $\|\Phi\|_\infty(q_{10}(t)-q_{10}((1+\epsilon)t))$. Make the same replacement in the denominator. The resulting difference of ratios tends to zero in the successive limits $t\to\infty$, $\epsilon\downarrow0$ by (2). The ratio after replacement is precisely the expectation in (5), proving the claim.

## Endpoint

The last value of the mark $R_s$ on record times is $D_s/s^H$. For integer $k\ge0$, the product description above and continuity of the running maximum give
$$
 m\ \mu(f(1)^k)\int_0^1 s^{kH}\,d(s^H)
    =\mathbb E\int_0^1 D_s^k\,dD_s=\frac{\mathbb E D_1^{k+1}}{k+1}.
$$
Hence the endpoint law is $x\,\mathbb P(D_1\in dx)/m$. The moments determine it, since the supremum of a continuous centered Gaussian process on a compact interval has Gaussian tails. One may also see the tail bound here by using successive dyadic meshes. At refinement level $j$ assign an allowed increment of order $y\,2^{-jH/2}$. The union bound on the Gaussian increments fails with probability at most $C2^j\exp(-c y^2 2^{jH})$, summable with a Gaussian bound for large $y$.

\newpage

# 3. A comparison for equilibrium survival

Write $h_t(\eta)=\mathbb P_\eta(M_t=0)$, where the subscript fixes the full initial occupation configuration. We will use
$$
 \int h_t(\eta)(1-h_s(\eta))\,\pi(d\eta)
 \ \le\ \mathbb E M_{t+s}-\mathbb E M_t
 \ \le\ C s t^{-3/4},\qquad t\ge1 .
 \tag{8}
$$
For the first inequality put the cut between the two segments at time $t$. Relative to the height at the cut, the past maximum and future maximum are conditionally independent given the configuration there. By reversibility and stationarity they have the conditional laws of $M_t,M_s$ starting from that configuration. The increment of the running maximum is at least one when the first is zero and the second strictly positive. For the second inequality use (3) and (2).

Our goal is a list of times $s$ much smaller than $t$ such that outside an exceptional set of initial configurations, at least one $1-h_s(\eta)$ is appreciable. A single time would have to handle highly unfavorable density fluctuations. We will compare the conditional mean current on many scales and bound the conditional probability of overcoming a moderate negative mean.

## A heat-kernel martingale

Let $p_r(x)$ denote the transition kernel from zero of the continuous-time symmetric random walk jumping at rate $1/2$ to each neighbor. Put
$$
 b_r(x)=\mathbb P(x+S_r>0)-\mathbf1_{\{x>0\}},
 \qquad m_r(\eta)=\sum_{x\in\mathbb Z} b_r(x)(\eta(x)-1/2)
$$
where $S_r$ is the walk from zero. Since $\sum |b_r(x)|=\mathbb E|S_r|\le\sqrt r$ and $\sum b_r(x)=0$, this is well defined. For fixed horizon $s$ we have the martingale
$$
 Z_u=J_u+m_{s-u}(\eta_u)-m_s(\eta_0),\qquad 0\le u\le s.
 \tag{9}
$$

\newpage

Specifically it is the compensated sum over bond rings of jumps
$$
 g_x(u)=p_{s-u}(x)(\eta_{u-}(x)-\eta_{u-}(x+1)).
$$
Indeed the discrete forward difference of $b_r$ at $x$ equals $p_r(x)-\mathbf1_{\{x=0\}}$. Adding the current jump gives the stated integrand. Its expected instantaneous rate is $\frac12\sum_x p_{s-u}(x)(\eta(x)-\eta(x+1))$ at the current configuration. The backward time derivative cancels this by the heat equation, since $\partial_r b_r(x)=(p_r(x)-p_r(x-1))/2$. These calculations are valid by summability. On every fixed time horizon the heat tails are bounded by tails of the walk's Poisson number of steps. In particular $m_s(\eta)=\mathbb E_\eta J_s$.

The predictable quadratic variation at the horizon is
$$
 V_s=\frac12\int_0^s\sum_x p_{s-u}(x)^2
           (\eta_{u-}(x)-\eta_{u-}(x+1))^2\,du .
$$
We have $V_s\le C\sqrt s$ for $s\ge1$, since
$$
 \sum_x p_r(x)^2=p_{2r}(0)\asymp (1+r)^{-1/2}.
$$
The comparison follows by Fourier inversion with multiplier $\exp[-2r(1-\cos k)]$ for $|k|\le\pi$. Also $\sup_x p_r(x)\le C(1+r)^{-1/2}$.

## Lower tail of the quadratic variation

There are positive constants $c_0,c_1,C_1$ such that
$$
 \mathbb P_\pi(V_s<c_0\sqrt s)\le C_1 e^{-c_1\sqrt s}
 \qquad (s\ge1).
 \tag{10}
$$
For fixed $u\in[0,s/2]$ the instantaneous integrand has mean at least $c/\sqrt s$ by equilibrium independence. Changing one occupation changes its value by at most the sum of the two adjacent squared kernel weights. The sum of squared sensitivities over all occupations is therefore $O(s^{-3/2})$ by the heat estimates.

\newpage

The bounded differences inequality gives probability at most $e^{-c'\sqrt s}$ for the integrand to be less than half this mean. One may first truncate to finitely many occupation variables, since the summable tails are deterministic. If this bad event occupies less than half the interval $[0,s/2]$, then $V_s\ge c_0\sqrt s$ for a suitable $c_0>0$. Otherwise bound the probability by Markov's inequality on the amount of bad time. This proves (10), without requiring independence between different times.

By averaging over initial configurations, outside a set of $\pi$-probability $C e^{-c\sqrt s}$ we have
$$
 \mathbb P_\eta(V_s<c_0\sqrt s)\le C e^{-c\sqrt s}.
 \tag{11}
$$
The constants in this and subsequent bounds can be changed.

## Conditional probability of positive current

For every initial configuration satisfying (11) and all sufficiently large $s$,
$$
 m_s(\eta)\ge -R s^{1/4}
 \quad\Longrightarrow\quad
 1-h_s(\eta)\ge e^{-C R^2},
 \qquad 1\le R\le c_2 s^{1/4}
 \tag{12}
$$
for absolute $c_2>0$ small enough. We prove this directly, to avoid assuming a uniform conditional Gaussian approximation for rare configurations.

For $0\le\theta\le1$ write
$$
 A_\theta=\tfrac12\int_0^s\sum_x
       (e^{\theta g_x(u)}-1-\theta g_x(u))\,du .
$$
The compensated clock exponential satisfies
$$
 \mathbb E_\eta e^{\theta Z_s-A_\theta}=1,\qquad
 c\theta^2 V_s\le A_\theta\le C\theta^2 V_s .
$$
Indeed the jump multiplier is $e^{\theta g_x}$ and the displayed compensator cancels its drift. This gives a local martingale by the compensated Poisson formula. Its square is the exponential at $2\theta$ times $\exp(A_{2\theta}-2A_\theta)$, bounded in expectation at bounded stopping times by $\exp(C\theta^2\sqrt s)$ since the exponential at $2\theta$ is a positive local martingale. This justifies expectation one by localization. The sums converge by the heat bounds, and the same proof works with $2\theta$ in place of $\theta$.

\newpage

Take $\theta=A R s^{-1/4}$ with $A$ a fixed large constant. The contribution of $V_s<c_0\sqrt s$ to the expectation of the compensated exponential is at most
$$
 C\exp(C A^2 R^2-c\sqrt s)
$$
by Cauchy–Schwarz and (11). For small enough $c_2$ and large $s$ this is at most $1/2$, and $\theta\le1$. Consequently
$$
 \mathbb E_\eta e^{\theta Z_s}\ge \tfrac12 e^{c A^2 R^2},
 \qquad
 \mathbb E_\eta e^{2\theta Z_s}\le e^{C A^2 R^2}.
$$
The part of the first moment on $Z_s\le R s^{1/4}$ is at most $e^{A R^2}$. Choose $A$ large enough for this to be less than half the lower bound, then choose $c_2$ as above. Cauchy–Schwarz on the rest gives probability at least $e^{-C'R^2}$ of $Z_s>R s^{1/4}$. Under the hypothesis this implies $J_s>0$, proving (12).

# 4. Comparing scales

For $1\le r\le s$ we have
$$
 \sum_x\frac{|b_r(x)b_s(x)|}{(rs)^{1/4}}\le(r/s)^{1/4}
$$
by the $\ell^1$ bound on $b_r$ and $|b_s|\le1$. Thus for times $s_j=s_0 2^j$, $0\le j<k$, $s_0\ge1$, the sum of the normalized coefficient vectors has squared $\ell^2$ norm at most $Ck$, by the geometric series. The occupation bits in the initial state are independent. Applying the bounded-variable exponential inequality to the single linear statistic $\sum_j m_{s_j}/s_j^{1/4}$ gives
$$
 \pi\{\ m_{s_j}<-R\,s_j^{1/4}\ \text{for all }j\ \}
          \le e^{-c k R^2}.
 \tag{13}
$$
The drift comparisons are not assumed independent across scales.

\newpage

Choose
$$
 s_0=(\log t)^4,\qquad
 k=\lceil\sqrt{\log t}\rceil,\qquad R^2=A_0\sqrt{\log t},
$$
where $A_0$ is sufficiently large. Equation (13) gives an exceptional probability at most $t^{-2}$, and the union of the exceptional sets from (11) costs at most $Ck e^{-c\sqrt{s_0}}$. On the remaining initial configurations at least one comparison time gives $1-h_{s_j}\ge e^{-C R^2}$ by (12). Thus (8) implies
$$
 q(t)\le t^{-2}+Ck e^{-c\sqrt{s_0}}
           +C e^{C R^2}\,t^{-3/4}\sum_{j<k}s_j .
$$
This proves (1).

# 5. Scope and prior results

The comparison uses short segments of increasing length. It gives the exponent $3/4$ but does not give a bounded upper estimate after multiplication by $t^{3/4}$. Equation (3) selects precisely the pair capable of a right jump. The initial equilibrium mixture gives weight to other configurations. Already the lower bound in (1) excludes simply applying the conditioned prefactor to equilibrium.

Peligrad and Sethuraman [1] give the equilibrium functional limit used here. Theorem 3 of [2] treats integer-valued stationary increments and first returns in discrete time. Sanders and Ambjörnsson [3] study first passage in single-file diffusion and fractional Brownian motion by analytic approximations and simulation. Levernier et al. [4] investigate survival prefactors, including a decoupling approximation for processes with long memory. We have not found a proof that decides the proposed equilibrium lattice prefactor.

1. M. Peligrad and S. Sethuraman, [On fractional Brownian motion limits in one dimensional nearest-neighbor symmetric simple exclusion](https://arxiv.org/abs/0711.0017v1).
2. F. Aurzada, N. Guillotin-Plantard and F. Pène, [Persistence probabilities for stationary increment processes](https://arxiv.org/abs/1606.00236v2).
3. L. P. Sanders and T. Ambjörnsson, [First passage times for a tracer particle in single file diffusion and fractional Brownian motion](https://arxiv.org/abs/1205.1931v1).
4. N. Levernier et al., [Survival probability of stochastic processes beyond persistence exponents](https://arxiv.org/abs/1907.03632v1).

\newpage

# 6. Finite-time checks on the infinite line

The verifier encloses the following probabilities. All bounds in the table are in millionths.
$$
 \begin{array}{c|cc}
 t & 10^6 q(t)&10^6 q_{10}(t)\\ \hline
 1 &(898651,898653)&(669905,669907)\\
 2 &(826878,826979)&(510701,510801)
 \end{array}
$$

Keep sites $1-r,\ldots,r$ and suppress exterior clocks. Any effect on the central bond by time $t$ requires a time-ordered sequence of rings on $r$ successive bonds from one of the two boundaries toward the center. Indeed a first discrepancy needs a neighboring earlier discrepancy or an exterior update. The expected number of ordered ring tuples for a given side is $(t/2)^r/r!$ by independence and the simplex volume. Thus the absolute error is at most twice this quantity, also under either initial condition.

In the box, conditional on a number $m$ of clock rings, the ordered bond choices are independent uniform choices from the $2r-1$ bonds. Write $p_m(\eta,k)$ for the probability of never exceeding net current $k$. At $m=0$ this is one for $k\ge0$. At the next recursion average over the first bond, swapping the occupations and subtracting its signed central current from the remaining allowance. A negative allowance fails immediately. An allowance at least $r$ always suffices because the net current is a difference in the number of occupied sites in the right half.

The verifier uses $r=8$ and rounds each such average down in units of $2^{-43}$. The error is at most $m 2^{-43}$ by induction. The largest sum over all initial states is at most $2^{59}$ in these units. Transition sums are at most $15\cdot2^{43}$, so signed 64-bit integers suffice. The mixture over $m$ uses Poisson weights with mean $(2r-1)t/2$ in real ball arithmetic. Terms through 72 are retained with the remaining Poisson mass added to the upper error.

An independent program enumerates every initial state and every sequence of rings on three smaller boxes. It computes the current directly by the right population difference. It also verifies that the expected record increment per discrete ring equals $q_{10}$ at the preceding number of rings divided by $4(2r-1)$, the discrete form of (3). These checks do not bound the long-time prefactor.
