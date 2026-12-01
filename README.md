# Aragonese Language Dynamics

**Nonlinear dynamical systems, metapopulation modelling and numerical integration.**

A numerical study of language survival in Aragón, Spain, using regional demographics, language acquisition, migration networks and age-structured population dynamics. This repository is a curated implementation of the original academic study.

[![Advanced study](https://github.com/Lukazzz-RZ/Aragonese-Language-Dynamics/actions/workflows/advanced.yml/badge.svg)](https://github.com/Lukazzz-RZ/Aragonese-Language-Dynamics/actions/workflows/advanced.yml)
[![Geographic maps](https://github.com/Lukazzz-RZ/Aragonese-Language-Dynamics/actions/workflows/geographic.yml/badge.svg)](https://github.com/Lukazzz-RZ/Aragonese-Language-Dynamics/actions/workflows/geographic.yml)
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

## Geographic evolution

![Geographic distribution of bilingual population at years 0, 50 and 100](figures/geographic_evolution.svg)

The maps use matched administrative boundaries for all 33 comarcas and a fixed 0–100% colour scale. They depict the age-structured scenario with youth acquisition $\rho=0.03$ yr⁻¹, social transmission $\sigma=0.015$ yr⁻¹ and adult migration.

<details>
<summary>Animated geographic evolution (21 frames, years 0–100)</summary>

![Animated regional bilingual population](figures/geographic_evolution.gif)

</details>

Boundary source: Instituto Geográfico de Aragón (IGEAR), official WFS layer `VISOR2D:v101d_comarcas`; geometries simplified for visualisation. See [boundary documentation](data/README.md).

## Stability, bifurcations and network sensitivity

![Equilibrium and finite-time parameter sweep](figures/phase_diagram.svg)

The 21 × 21 grid compares the attracting equilibrium of an isolated region with the population-weighted network outcome after 100 years. The isolated-region calculation uses a population-weighted birth rate and the same family transmission parameter as the regional scenarios.

| Diagnostic | Result |
| --- | ---: |
| Isolated-region zero-policy invasion threshold (linear acquisition) | 0.004684 yr⁻¹ |
| Isolated-region saddle-node threshold, exponent 1.31 and zero policy | 0.009591 yr⁻¹ |
| Bilingual-count growth threshold, fixed-exterior network | 0.008386 yr⁻¹ |
| Observed RK4 convergence order | 3.91 |

The network threshold refers to **linearized bilingual counts**, not the long-time fraction of speakers. See the [stability derivation](docs/advanced_analysis.md) for the distinction.

![Local language bifurcation](figures/language_bifurcation.svg)

![Sensitivity to the social-transmission exponent](figures/exponent_sensitivity.svg)

At fixed policy acquisition of 0.001 yr⁻¹ and social transmission of 0.015 yr⁻¹, the 100-year network fraction changes from 11.65% for the linear law to 7.69% for exponent 1.31, 6.55% for 1.6 and 6.07% for 2. These are model sensitivity results.

<details>
<summary>Migration spectrum, numerical convergence and spatial dynamics</summary>

![Mobility spectrum](figures/mobility_spectrum.svg)

![RK4 convergence](figures/rk4_convergence.svg)

![School acquisition with and without adult migration](figures/education_sensitivity.svg)

![Regional population trajectories](figures/spatial_evolution.svg)

The spatial panel reports all 33 comarcas on a common scale for a youth acquisition rate of 0.03 yr⁻¹. The geographical units retain their original names.

</details>

[Parameter grid](results/phase_grid.csv) · [Exponent sensitivity](results/exponent_sensitivity.csv) · [Mobility eigenvalues](results/mobility_spectrum.csv) · [RK4 errors](results/rk4_convergence.csv) · [Education scenarios](results/education_sensitivity.csv) · [Regional trajectories](results/spatial_trajectories.csv) · [Summary](results/advanced_summary.json).

## Parameter uncertainty experiment

In addition to one-at-a-time parameter sweeps, the following experiment samples acquisition, social transmission, nonlinear exponent and mobility intensity jointly:

```bash
python -m scripts.uncertainty_analysis --samples 128 --seed 2026 --output runs/uncertainty
```

It exports all sampled inputs and 100-year endpoints, conditional percentiles, marginal Pearson correlations and scatter plots. The independent uniform ranges are illustrative assumptions, **not fitted probability distributions**. The resulting percentile range describes model sensitivity under these assumptions, not statistical confidence in future language use. The [workflow](.github/workflows/uncertainty.yml) produces downloadable results.

### Recorded uncertainty results

[CI run 46707939859](https://github.com/Lukazzz-RZ/Aragonese-Language-Dynamics/actions/runs/46707939859), 128 scenarios, seed 2026, 100 years:

| Conditional endpoint statistic | Bilingual fraction |
| --- | ---: |
| 5th percentile | 1.86% |
| Median | 7.96% |
| 95th percentile | 14.98% |

Pearson correlations with the endpoint are +0.884 for policy acquisition, +0.272 for social transmission, −0.243 for the nonlinear exponent and −0.153 for the mobility multiplier. These are sample correlations under the stated independent uniform ranges, not causal effect estimates or confidence intervals.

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

### Reproduce the advanced study

```bash
python -m scripts.advanced_analysis --output runs/advanced --check
```

This regenerates the seven advanced plots and verifies the numerical tables. The parameter sweep integrates all 441 scenarios in a vectorized RK4 batch; the central grid point is independently checked using the scalar scenario interface with a finer step.

### Reproduce the geographic figures

```bash
python -m pip install -r requirements-maps.txt
python -m scripts.geographic_analysis --geometry data/comarcas.geojson --output runs/maps
```

The map script uses the committed geographic snapshot and validates the correspondence between the numerical data and all 33 regions. To retrieve a fresh official snapshot, use `--fetch-official` instead.

## Verification

The automated suite checks migration conservation, demographic balance, age transitions, SIS and local equilibria, analytical stability thresholds, the count invasion operator, fourth-order convergence and fixed-exterior integration on the regional inputs. See [data documentation](data/README.md) for table definitions and [historical kernels](reference/README.md) for implementation provenance.

## Model derivations

The [mathematical notes](docs/model.md) explain the SIS threshold, the isolated-region dynamics, population balance and age-structured equations. The [advanced analysis](docs/advanced_analysis.md) derives the local bifurcations and the network count-growth criterion.

## Citation

See [CITATION.cff](CITATION.cff) for project citation metadata.

## Scientific references

- D. M. Abrams and S. H. Strogatz, *Modelling the dynamics of language death*, Nature **424**, 900 (2003).
- T. Louf et al., *Capturing the diversity of multilingual societies*, Physical Review Research **3**, 043146 (2021).
- A. Eito Mateo et al., *Charrando aragonés. La lengua aragonesa en su zona de uso predominante*, Prensas de la Universidad de Zaragoza (2025).

## Project context

Academic project in Physics and Mathematics at the University of Zaragoza. This edition is maintained by Lucas Ramírez Zalduendo.
