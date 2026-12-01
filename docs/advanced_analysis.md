# Stability and sensitivity analysis

This extension distinguishes analytical equilibria, linearized growth and conditional finite-time trajectories. All three are useful but answer different questions.

## Isolated-region dynamics

For an isolated region, write $x=B/(M+B)$ and $k=b(1-\tau)>0$. The scalar equation is

$$\dot x=F(x)=(\rho+\sigma x^a)(1-x)-kx.$$

The interval $[0,1]$ is positively invariant. With $a=1$,

$$F(x)=\rho+(\sigma-\rho-k)x-\sigma x^2.$$

For $\sigma>0$ the attracting nonnegative root is

$$x_* = \frac{\sigma-\rho-k+\sqrt{(\sigma-\rho-k)^2+4\sigma\rho}}{2\sigma}.$$

For $\sigma=0$, $x_*=\rho/(\rho+k)$. The code uses a cancellation-resistant form when the linear coefficient is negative. At the positive attracting root the derivative is the negative discriminant square root. With $\rho=0$, $x=0$ has slope $\sigma-k$ and $x_*=1-k/\sigma$ is positive for $\sigma>k$. The zero and positive branches exchange stability at $\sigma=k$. An exactly zero initial fraction stays zero when policy acquisition vanishes, even if the equilibrium is unstable.

For $a>1$ and $\rho=0$, positive equilibria satisfy

$$\sigma x^{a-1}(1-x)=k.$$

The left-hand factor $x^{a-1}(1-x)$ is maximal at $x=(a-1)/a$. Thus the positive equilibria appear at

$$\sigma_{SN}=k\frac{a^a}{(a-1)^{a-1}}.$$

Above this threshold the lower positive root is unstable and the upper positive root stable; zero remains locally stable. This is a bistable regime, in contrast to the linear zero-policy case. The representative value $k=0.0046835781$ yr⁻¹ uses the initial-population-weighted birth rate and $\tau=0.26$; it is not a fitted common demographic parameter.

## Network spectrum

For the full directed mobility generator $L$, $\mathbf 1^T L=0$ and all eigenvalues lie in the closed left half-plane. The computed spectrum includes a zero eigenvalue. The internal block $L_{II}$ retains losses to the fixed exterior reservoir.

At $\rho=0$, $a=1$ and zero bilingual counts, the first-order count dynamics are

$$\dot B_I=A(\sigma)B_I,\qquad A(\sigma)=L_{II}+\operatorname{diag}(b_i\tau-d_i+\sigma).$$

For spatially uniform $\sigma$, $A(\sigma)=A(0)+\sigma I$, so the spectral abscissa changes linearly with $\sigma$. The count-growth threshold is

$$\sigma_c=-\max_j\Re\lambda_j(A(0)).$$

This is a local criterion for bilingual **counts**, not a persistence threshold for speaker fractions in a changing total population. The fixed-exterior network does not share the closed mobility generator's conservation property.

## Finite-time sensitivity

The parameter grid samples 21 values of $\rho$ between 0 and 0.01 and 21 values of $\sigma$ between 0 and 0.03, using RK4 with step 0.5 yr and 100-year horizon. Initial conditions are identical across runs. The central grid point is checked with a separate 0.1-year integration; the observed difference is below $10^{-6}$ percentage points.

The exponent experiment uses $a\in\{1,1.31,1.6,2\}$, $\rho=0.001$, $\sigma=0.015$, and a 0.2-year step. The education experiment uses the age-structured model, four youth acquisition rates (0, 0.01, 0.03, 0.11) and both adult-migration settings. The spatial experiment records all 33 regional fractions every five years for the central education scenario with migration.

## Numerical convergence

The RK4 order is measured against $y'=y$, $y(0)=1$, $y(1)=e$ at step sizes $1/4,1/8,1/16,1/32$. The fitted log-log slope is 3.91, consistent with fourth-order convergence. The original scenario reproduction separately checks the actual age-structured integration by timestep refinement.

## Reproduction

```bash
python -m scripts.advanced_analysis --output runs/advanced --check
```

The generated tables provide the numerical basis for the figures. The comparison tolerances allow small floating-point differences between supported numerical-library versions. See [the dataset description](../data/README.md) for input provenance.
