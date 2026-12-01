"""Run reproducible regional or age-structured scenario experiments."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .model import load_data, regional_setup, age_setup, integrate, fraction


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=("regional","age"), default="regional")
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--rho", type=float, nargs="+", default=[0,0.001,0.01])
    parser.add_argument("--sigma", type=float, default=0.015)
    parser.add_argument("--exponent", type=float, default=1)
    parser.add_argument("--years", type=float, default=100)
    parser.add_argument("--dt", type=float, default=0.05)
    parser.add_argument("--no-migration", action="store_true")
    parser.add_argument("--legacy-age-mobility", action="store_true")
    parser.add_argument("--output", type=Path, default=Path("runs/demo"))
    args=parser.parse_args()
    if not np.isfinite([*args.rho,args.sigma,args.exponent]).all() or min([*args.rho,args.sigma])<0 or args.exponent<=0:
        parser.error("Rates must be nonnegative and exponent positive")
    if args.model=="age" and args.exponent!=1:
        parser.error("The age model uses a linear acquisition rate")
    if args.model!="age" and args.legacy_age_mobility:
        parser.error("Legacy age mobility applies only to the age model")
    args.output.mkdir(parents=True,exist_ok=True)
    data=load_data(args.data)
    fig,ax=plt.subplots(figsize=(8,4.6),layout="constrained")
    with (args.output/"trajectories.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.writer(f)
        writer.writerow(["rho","year","region","non_speakers","bilingual_speakers","bilingual_fraction"])
        for rho in args.rho:
            if args.model=="regional":
                y,rhs=regional_setup(data,rho,args.sigma,not args.no_migration,args.exponent)
            else:
                y,rhs=age_setup(data,rho,args.sigma,not args.no_migration,args.legacy_age_mobility)
            t,z=integrate(rhs,y,args.years,args.dt)
            if args.model=="age":
                z=z.sum(axis=2)
            M,B=z[:,0,:33],z[:,1,:33]
            frac=fraction(B,M)
            for k,year in enumerate(t):
                for i,name in enumerate(data[3]):
                    writer.writerow([rho,year,name,M[k,i],B[k,i],frac[k,i]])
            ax.plot(t,100*fraction(B.sum(axis=1),M.sum(axis=1)),label=f"ρ = {rho:g}")
    ax.set(title="Aragonese language acquisition scenarios",xlabel="Time (years)",ylabel="Bilingual population (%)")
    ax.grid(alpha=.25)
    ax.legend(title="Policy-driven acquisition")
    fig.savefig(args.output/"scenarios.svg")
    plt.close(fig)
    print(f"Results saved to {args.output}")

if __name__=="__main__":
    main()
