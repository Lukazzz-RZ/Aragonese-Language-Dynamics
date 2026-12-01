# Mathematical model

## SIS reference problem

For a fixed population $N$, the SIS equation is $\dot I=\beta I(N-I)-\mu I$. The equilibria are $I=0$ and $I=N-\mu/\beta$, with a transcritical threshold at $N\beta=\mu$. The positive equilibrium is admissible above the threshold.

## Regional model

The states $M_i$ and $B_i$ represent non-speakers and bilingual speakers. The acquisition term $\beta_i M_i$ transfers population between states without changing the local total. Births from bilingual adults are assigned to the bilingual class with probability $\tau_i$; the remainder enter the non-speaker class.

Writing $N_i=M_i+B_i$ and $x_i=B_i/N_i$, an isolated region obeys

$$\dot N_i=(b_i-d_i)N_i,$$

$$\dot x_i=(\rho_i+\sigma_i x_i^a)(1-x_i)-b_i(1-\tau_i)x_i.$$

For the linear acquisition law and $\rho=0$, this reduces to

$$\dot x=x[\sigma(1-x)-b(1-\tau)].$$

This explains the competition between social transmission and demographic dilution. With positive social transmission, a positive equilibrium exists when $\sigma>b(1-\tau)$.

## Directed mobility

Let $W_{ij}$ be the nonnegative flow rate from origin $j$ to destination $i$, with zero diagonal. The generator is $L=W-\operatorname{diag}(\sum_i W_{ij})$. Thus $\mathbf 1^T L=0$ and migration conserves population when every node evolves. The case study fixes the external node as a reservoir; conservation applies to the complete evolving closed network, not the internal subset alone.

## Age-structured extension

For each region, let $X_J,X_A,X_N$ denote the young, adult and senior components of either language class. Let $m=0.056$ yr⁻¹ and $e=0.021$ yr⁻¹ denote maturation and ageing, respectively. Define $q_g=(\rho_g+\sigma_g x_g)M_g$, where $g\in\{J,A,N\}$.

The six equations (with region indices omitted except for mobility) are:

$$\dot M_J=-q_J+b[M_A+(1-\tau)B_A]-mM_J,$$

$$\dot B_J=q_J+b\tau B_A-mB_J,$$

$$\dot M_A=-q_A+mM_J-eM_A+(LM_A)_i,$$

$$\dot B_A=q_A+mB_J-eB_A+(LB_A)_i,$$

$$\dot M_N=-q_N+eM_A-dM_N,$$

$$\dot B_N=q_N+eB_A-dB_N.$$

The age-specific birth, death and migration rates are rescaled from the regional inputs using the initial total-to-adult or total-to-senior population ratios. In the illustrated school-acquisition scenarios, only the young class has a nonzero policy acquisition rate. The age-group initial bilingual fractions are based on the original 10%/30%/60% distribution of bilingual counts across age groups.

The model describes conditional scenario dynamics with fixed rates; the numerical experiments do not estimate causal policy effects.

## Numerical integration

The classical four-stage RK4 method advances the state using the usual weighted average of stage slopes. The reproduction script compares all stored trajectory values against fresh Python integrations and tests refinement in the central age-structured scenario.

The original C derivative excerpts are retained separately in [reference](../reference/README.md). The executable edition is implemented in Python, following the mathematical equations above.
