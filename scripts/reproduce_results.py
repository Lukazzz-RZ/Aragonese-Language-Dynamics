"""Reproduce the published scenario data and figures.

Run from the repository root with:
    python -m scripts.reproduce_results --output runs/publication --check
The check compares new integrations with the committed numerical tables.
"""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from language_dynamics.model import load_data, regional_setup, age_setup, integrate, fraction

ROOT = Path(__file__).resolve().parents[1]
HEADER = ["model", "rho", "migration", "year", "bilingual_percent",
          "young_percent", "adult_percent", "senior_percent"]
SUMMARY_HEADER = ["model", "rho", "migration", "initial_percent", "year_100_percent"]
COLORS = ["#166a91", "#008577", "#b86b16"]


def calculate():
    data = load_data(ROOT / "data")
    records, summaries, traces = [], [], {}
    for model, rates in [("regional", [0, .001, .01]), ("age", [.01, .03, .11])]:
        for rho in rates:
            for migration in ([True, False] if model == "regional" else [True]):
                if model == "regional":
                    initial, rhs = regional_setup(data, rho, .015, migration)
                else:
                    initial, rhs = age_setup(data, rho, .015, migration)
                t, y = integrate(rhs, initial, 100, .2, sample_every=5)
                y = y[..., :33].sum(axis=-1)
                if model == "age":
                    per_age = 100 * fraction(y[:, 1], y[:, 0])
                    y = y.sum(axis=-1)
                else:
                    per_age = None
                totals = 100 * fraction(y[:, 1], y[:, 0])
                key = model, rho, int(migration)
                traces[key] = (t, totals, per_age)
                for k, year in enumerate(t):
                    age_values = list(per_age[k]) if per_age is not None else [""]*3
                    records.append([*key, year, totals[k], *age_values])
                summaries.append([*key, totals[0], totals[-1]])
    return records, summaries, traces


def compare(path, expected_header, rows):
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.reader(f)
        if next(reader) != expected_header:
            raise AssertionError(f"Unexpected columns in {path}")
        original = list(reader)
    if len(original) != len(rows):
        raise AssertionError(f"Row count mismatch in {path}")
    for old, new in zip(original, rows):
        if old[0] != new[0]:
            raise AssertionError("Model mismatch")
        for a,b in zip(old[1:],new[1:]):
            if b == "":
                if a != "":
                    raise AssertionError("Missing-value mismatch")
            else:
                np.testing.assert_allclose(float(a),float(b),rtol=1e-9,atol=1e-9)
    print(f"Verified {len(rows)} rows against {path.name}")


def figure(path, title, xlabel, ylabel, series):
    fig,ax = plt.subplots(figsize=(8.5,4.8), layout="constrained")
    for x,y,label,color,style in series:
        ax.plot(x,y,label=label,color=color,linestyle=style,linewidth=2)
    ax.set(title=title,xlabel=xlabel,ylabel=ylabel)
    ax.set_ylim(bottom=0)
    ax.grid(alpha=.22)
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(loc="best",fontsize=9)
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("runs/publication"))
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    records, summaries, traces = calculate()
    for name, header, rows in [("trajectories.csv", HEADER, records),
                               ("summary.csv", SUMMARY_HEADER, summaries)]:
        if args.check:
            compare(ROOT/"results"/name, header, rows)
        with (args.output/name).open("w",newline="",encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(header)
            writer.writerows(rows)
    series = []
    for i,rho in enumerate([0,.001,.01]):
        for migration in [1,0]:
            t,y,_ = traces["regional",rho,migration]
            series.append((t,y,f"ρ = {rho:g} · "+("migration" if migration else "no migration"),COLORS[i],"-" if migration else "--"))
    figure(args.output/"regional_scenarios.svg","Regional language dynamics","Time (years)","Bilingual population (%)",series)
    series = []
    for i,rho in enumerate([.01,.03,.11]):
        t,y,_ = traces["age",rho,1]
        series.append((t,y,f"ρ = {rho:g}",COLORS[i],"-"))
    figure(args.output/"school_policy.svg","Age-structured acquisition scenarios","Time (years)","Bilingual population (%)",series)
    t,_,age = traces["age",.03,1]
    figure(args.output/"age_groups.svg","Language acquisition across generations","Time (years)","Bilingual population (%)",
           [(t,age[:,i],name,COLORS[i],"-") for i,name in enumerate(["Young (0–17)","Adults (18–64)","Seniors (65+)"])])
    beta=np.linspace(0,.05,101)
    eq=np.zeros_like(beta)
    eq[beta>.01]=100*(1-.01/beta[beta>.01])
    figure(args.output/"sis_bifurcation.svg","SIS equilibrium and transcritical threshold","Transmission coefficient β","Equilibrium fraction (%)",[(beta,eq,"Stable equilibrium",COLORS[0],"-")])
    data=load_data(ROOT/"data")
    initial,rhs=age_setup(data,.03,.015,True)
    _,fine=integrate(rhs,initial,100,.1,sample_every=100)
    _,medium=integrate(rhs,initial,100,.2,sample_every=100)
    def total_fraction(z):
        m,b=z[-1,...,:33].sum(axis=(1,2))
        return 100*b/(m+b)
    diff=abs(total_fraction(fine)-total_fraction(medium))
    print(f"Age scenario, step refinement 0.2 → 0.1 yr: {diff:.12g} percentage points")
    if args.check and diff > 1e-6:
        raise AssertionError("Step-refinement tolerance exceeded")


if __name__=="__main__":
    main()
