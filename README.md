# Aragonese Language Dynamics

**Nonlinear dynamical systems, metapopulation modelling and numerical integration.**

A numerical study of language survival in Aragón, Spain, using regional demographics, language acquisition, migration networks and age-structured population dynamics. This repository is a curated implementation of the original academic study.

[![Numerical checks](https://github.com/Lukazzz-RZ/Aragonese-Language-Dynamics/actions/workflows/tests.yml/badge.svg)](https://github.com/Lukazzz-RZ/Aragonese-Language-Dynamics/actions/workflows/tests.yml)

## Representative results

![Regional scenario trajectories](figures/regional_scenarios.svg)

![Age-structured school-policy scenarios](figures/school_policy.svg)

The panels show new numerical experiments with the regional input tables and the equations described below. The age-structured model includes adult migration. The curves are conditional simulations, not predictions of actual future language use.

| Model | Acquisition rate ρ (yr⁻¹) | Migration | Initial | Year 100 |
| --- | ---: | --- | ---: | ---: |
| Regional | 0 | Yes | 1.82% | 1.99% |
| Regional | 0 | No | 1.82% | 3.59% |
| Regional | 0.001 | Yes | 1.82% | 11.65% |
| Regional | 0.001 | No | 1.82% | 17.98% |
| Regional | 0.01 | Yes | 1.82% | 53.65% |
| Regional | 0.01 | No | 1.82% | 69.71% |
| Age-structured | 0.01 | Yes | 1.80% | 12.45% |
| Age-structured | 0.03 | Yes | 1.80% | 25.19% |
| Age-structured | 0.11 | Yes | 1.80% | 41.94% |

For the selected regional scenario with $\rho=0.001$, the 100-year bilingual fraction is 11.65% with migration and 17.98% without migration. In the age-structured model, increasing the youth acquisition rate from 0.01 to 0.03 yr⁻¹ increases the final total bilingual fraction from 12.45% to 25.19%. These are comparisons within the specified model and parameter choices.

All scenarios use $\sigma=0.015$ yr⁻¹, $\tau=0.26$, linear acquisition and RK4 with a 0.2-year step. Percentages are population-weighted over the 33 internal regions; the exterior reservoir is excluded. [Trajectory data](results/trajectories.csv) · [Endpoint summary](results/summary.csv).

<details>
<summary>Additional numerical results</summary>

![Age-specific trajectories](figures/age_groups.svg)

![Analytical SIS equilibrium](figures/sis_bifurcation.svg)

The SIS illustration uses the positive equilibrium branch $I^*/N=1-\mu/(N\beta)$ above the threshold $\beta=\mu/N$ and the zero equilibrium below it.

</details>

## Mathematical framework

Each region contains non-speakers $M_i$ and bilingual speakers $B_i$. The local acquisition rate is

$$\beta_i(x_i)=\rho_i+\sigma_i x_i^a,\qquad x_i=\frac{B_i}{M_i+B_i}.$$

Here $\rho$ represents acquisition independent of the current speaker fraction, $\sigma$ represents social transmission, and $a=1$ defines the baseline model. Family transmission is represented by $\tau$. The model assumes language retention after acquisition.

The regional equations are

$$\dot M_i=-\beta_iM_i+b_i[M_i+(1-\tau_i)B_i]-d_iM_i+\sum_j L_{ij}M_j,$$

$$\dot B_i=\beta_iM_i+b_i\tau_iB_i-d_iB_i+\sum_j L_{ij}B_j.$$

The directed migration generator has zero column sums when all regions are evolved. The Aragón case uses 33 comarcas and a fixed external reservoir, so the internal population can exchange people with the exterior.

## Numerical experiments

| Model | Focus |
| --- | --- |
| SIS | Scalar equilibrium and transcritical bifurcation |
| Regional | Policy-driven and social acquisition, births, deaths and migration |
| Age-structured | Young (0–17), adult (18–64) and senior (65+) groups; intergenerational transmission and school-policy scenarios |

All trajectory experiments use classical fourth-order Runge–Kutta integration. In the age model, births enter the youngest group, only adults migrate and mortality acts on seniors. Initial age fractions rescale the demographic rates. Scenario curves are model outputs under specified assumptions, not empirical forecasts or estimates of causal policy effects.

## Reproduce the experiments

From the repository root, using Python 3.11:

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m language_dynamics --model regional --rho 0 0.001 0.01 --sigma 0.015 --years 100 --output runs/regional
python -m language_dynamics --model age --rho 0.01 0.03 0.11 --years 100 --output runs/age
```

Each experiment saves English-labelled SVG scenario curves and a regional CSV time series. Use `--no-migration`, `--dt` or `--exponent` (regional model) for sensitivity studies. The age implementation includes the migration terms specified in the mathematical model; `--legacy-age-mobility` reproduces their omission in the historical derivative kernels.

### Reproduce the featured results

```bash
python -m scripts.reproduce_results --output runs/publication --check
```

This runs the nine published 100-year scenarios, exports the complete summary and sampled time series, redraws the four figures and compares the numerical results with the committed tables. It also checks timestep refinement from 0.2 to 0.1 years in the central age-structured scenario. The published SVGs use the same numerical traces and an editorial layout.

## Verification

The automated suite checks migration conservation, demographic balance, age transitions, the SIS equilibrium, fourth-order convergence and fixed-exterior integration on the regional inputs. See [data documentation](data/README.md) for table definitions and [historical kernels](reference/README.md) for implementation provenance.

## Model derivations

The [mathematical notes](docs/model.md) explain the SIS threshold, the isolated-region dynamics, population balance and age-structured equations.

## Citation

See [CITATION.cff](CITATION.cff) for project citation metadata.

## Scientific references

- D. M. Abrams and S. H. Strogatz, *Modelling the dynamics of language death*, Nature **424**, 900 (2003).
- T. Louf et al., *Capturing the diversity of multilingual societies*, Physical Review Research **3**, 043146 (2021).
- A. Eito Mateo et al., *Charrando aragonés. La lengua aragonesa en su zona de uso predominante*, Prensas de la Universidad de Zaragoza (2025).

## Project context

Academic project in Physics and Mathematics at the University of Zaragoza. This edition is maintained by Lucas Ramírez Zalduendo.
