"""Conditional parameter-uncertainty experiment, not a calibrated forecast."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from language_dynamics.model import load_data, regional_setup, integrate

ROOT = Path(__file__).resolve().parents[1]

def study(data, samples, seed, years, dt):
    rng = np.random.default_rng(seed)
    # Explicit illustrative ranges, not inferred probability distributions.
    rho = rng.uniform(0., .002, samples)
    sigma = rng.uniform(.0075, .0225, samples)
    exponent = rng.uniform(1., 1.6, samples)
    mobility = rng.uniform(.5, 1.5, samples)
    rows = []
    dem, weights, ages, names = data
    for i in range(samples):
        initial, rhs = regional_setup((dem, weights*mobility[i], ages, names),
                                      rho[i], sigma[i], True, exponent[i])
        _, states = integrate(rhs, initial, years, dt, sample_every=years)
        m, b = states[-1, :, :33].sum(axis=1)
        rows.append([rho[i], sigma[i], exponent[i], mobility[i], 100*b/(m+b)])
    return np.array(rows)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", type=int, default=128)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--years", type=float, default=100.)
    p.add_argument("--dt", type=float, default=.5)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    if a.samples < 8 or not np.isfinite([a.years,a.dt]).all() or min(a.years,a.dt)<=0:
        p.error("at least eight samples and positive finite time parameters required")
    rows = study(load_data(ROOT/"data"), a.samples, a.seed, a.years, a.dt)
    if not np.isfinite(rows).all() or not ((rows[:,-1]>=0)&(rows[:,-1]<=100)).all():
        raise ValueError("Invalid simulated fractions")
    a.output.mkdir(parents=True, exist_ok=True)
    names = ["rho_per_year","sigma_per_year","exponent","mobility_multiplier","final_bilingual_percent"]
    with (a.output/"samples.csv").open("w", newline="") as f:
        writer=csv.writer(f)
        writer.writerow(names)
        writer.writerows(rows)
    report = {"seed":a.seed,"samples":a.samples,"years":a.years,"dt":a.dt,
              "scope":"Illustrative independent uniform inputs; not fitted to data or predictive intervals.",
              "uniform_ranges":dict(zip(names[:-1], [[0,.002],[.0075,.0225],[1,1.6],[.5,1.5]])),
              "endpoint_percentiles_5_50_95":np.percentile(rows[:,-1],[5,50,95]).tolist(),
              "pearson_correlations_with_endpoint":dict(zip(names[:-1],np.corrcoef(rows.T)[-1,:-1].tolist()))}
    (a.output/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes=plt.subplots(2,2,figsize=(9,7),constrained_layout=True)
    for i,ax in enumerate(axes.flat):
        ax.scatter(rows[:,i],rows[:,-1],s=12,alpha=.65)
        ax.set(xlabel=names[i],ylabel="Final bilingual population (%)")
    fig.savefig(a.output/"sensitivity.svg")
    plt.close(fig)
    print(json.dumps(report,indent=2))

if __name__ == "__main__":
    main()
