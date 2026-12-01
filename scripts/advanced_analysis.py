"""Generate the stability, sensitivity, mobility and convergence study."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from language_dynamics.model import (load_data, mobility_generator, regional_setup,
    age_setup, integrate, fraction, rk4_step)
from language_dynamics.stability import local_equilibrium, local_slope, saddle_node_threshold, count_invasion_operator

ROOT=Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                     "svg.fonttype":"none","axes.titleweight":"bold"})
COLORS=["#166a91","#008577","#b86b16","#7256a5"]


def table(path,header,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        writer=csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def save(fig,path):
    fig.savefig(path,metadata={"Date":None},bbox_inches="tight")
    plt.close(fig)


def percentage(y):
    m,b=y[...,:33].sum(axis=-1).T
    return 100*fraction(b,m)


def sweep(data,rho,sigma,years=100,h=.5):
    """Batch RK4 integrations with all parameter pairs on the same grid."""
    dem,w,_,_=data
    N,x,b,d=dem.T
    L=mobility_generator(w)
    b,d=np.r_[b,0],np.r_[d,0]
    tau=np.r_[np.full(33,.26),0]
    rr,ss=np.meshgrid(rho,sigma,indexing="xy")
    r,s=rr.ravel()[:,None],ss.ravel()[:,None]
    shape=(len(r),34)
    M=np.broadcast_to(np.r_[N*(1-x),1351591.],shape).copy()
    B=np.broadcast_to(np.r_[N*x,0.],shape).copy()
    def rhs(y):
        m,z=y
        q=(r+s*fraction(z,m))*m
        dm=-q+b*(m+(1-tau)*z)-d*m+m@L.T
        dz=q+b*tau*z-d*z+z@L.T
        dm[:,-1]=dz[:,-1]=0
        return np.stack((dm,dz))
    y=np.stack((M,B))
    for _ in range(round(years/h)):
        y=rk4_step(rhs,y,h)
    if not np.isfinite(y).all() or y.min() < -1e-8:
        raise AssertionError("Invalid parameter sweep")
    m,z=y[...,:33].sum(axis=-1)
    return (100*fraction(z,m)).reshape(rr.shape)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path("runs/advanced"))
    parser.add_argument("--check",action="store_true",help="Compare generated CSVs with committed results")
    args=parser.parse_args()
    out=args.output
    out.mkdir(parents=True,exist_ok=True)
    data=load_data(ROOT/"data")
    dem,w,ages,names=data
    N,x,b,d=dem.T
    k=float(np.average(b,weights=N)*.74)
    rho=np.linspace(0,.01,21)
    sigma=np.linspace(0,.03,21)
    R,S=np.meshgrid(rho,sigma)
    equilibrium=local_equilibrium(R,S,k)
    np.testing.assert_allclose((R+S*equilibrium)*(1-equilibrium)-k*equilibrium,0,atol=1e-13)
    assert (local_slope(equilibrium,R,S,k)<=1e-12).all()
    finite=sweep(data,rho,sigma)
    initial,rhs=regional_setup(data,.005,.015,True)
    _,reference=integrate(rhs,initial,100,.1,sample_every=100)
    expected=percentage(reference)[-1]
    np.testing.assert_allclose(finite[10,10],expected,atol=1e-6,rtol=0)
    table(out/"phase_grid.csv",["rho","sigma","isolated_equilibrium_percent","network_year100_percent"],
          zip(R.ravel(),S.ravel(),100*equilibrium.ravel(),finite.ravel()))
    fig,axes=plt.subplots(1,2,figsize=(11,4.6),layout="constrained")
    for ax,z,title in zip(axes,[100*equilibrium,finite],["Isolated region: attracting equilibrium","Network: 100-year scenario"]):
        im=ax.pcolormesh(rho,sigma,z,cmap="viridis",vmin=0,vmax=100,shading="nearest")
        ax.set(title=title,xlabel="Policy acquisition ρ (yr⁻¹)",ylabel="Social transmission σ (yr⁻¹)")
    axes[0].scatter([0],[k],color="white",edgecolor="black",s=35,label="Zero-policy threshold")
    axes[0].legend(loc="lower right",fontsize=8)
    fig.colorbar(im,ax=axes,label="Bilingual population (%)",shrink=.8)
    save(fig,out/"phase_diagram.svg")
    fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
    sig=np.linspace(0,.035,500)
    ax.plot(sig,100*local_equilibrium(0,sig,k),color=COLORS[0],label="Attracting branch, positive seed")
    ax.plot(sig[sig>k],np.zeros(sum(sig>k)),ls="--",color="#888888",label="Unstable zero branch")
    ax.axvline(k,color=COLORS[2],ls=":",label="Transcritical threshold")
    ax.set(xlabel="Social transmission σ (yr⁻¹)",ylabel="Equilibrium fraction (%)",title="Bifurcation of the isolated language model")
    ax.legend(fontsize=9);ax.grid(alpha=.2)
    save(fig,out/"language_bifurcation.svg")
    fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
    sensitivity=[]
    for a,c in zip([1,1.31,1.6,2],COLORS):
        initial,rhs=regional_setup(data,.001,.015,True,a)
        t,y=integrate(rhs,initial,100,.2,sample_every=5)
        p=percentage(y)
        ax.plot(t,p,color=c,label=f"a = {a:g}")
        sensitivity.extend(zip([a]*len(t),t,p))
    table(out/"exponent_sensitivity.csv",["exponent","year","bilingual_percent"],sensitivity)
    ax.set(title="Sensitivity to the social-transmission exponent",xlabel="Time (years)",ylabel="Bilingual population (%)")
    ax.legend();ax.grid(alpha=.2)
    save(fig,out/"exponent_sensitivity.svg")
    L=mobility_generator(w)
    eigen=np.linalg.eigvals(L)
    internal=L[:33,:33]
    count_eigen=np.linalg.eigvals(count_invasion_operator(internal,b,d,.26,0))
    np.testing.assert_allclose(L.sum(axis=0),0,atol=1e-14)
    assert max(eigen.real)<1e-12
    assert min(abs(eigen))<1e-12
    threshold=-max(count_eigen.real)
    table(out/"mobility_spectrum.csv",["operator","real","imaginary"],
          [(label,v.real,v.imag) for label,values in [("closed_mobility",eigen),("internal_mobility",np.linalg.eigvals(internal)),("count_invasion_sigma0",count_eigen)] for v in sorted(values,key=lambda v:(v.real,v.imag))])
    fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
    ax.scatter(eigen.real,eigen.imag,s=30,label="Closed mobility generator",color=COLORS[0])
    ie=np.linalg.eigvals(internal)
    ax.scatter(ie.real,ie.imag,s=24,marker="x",label="Fixed-exterior internal block",color=COLORS[2])
    ax.axvline(0,color="#777777",lw=.8)
    ax.set(title="Spectrum of the migration operator",xlabel="Real part (yr⁻¹)",ylabel="Imaginary part (yr⁻¹)")
    ax.legend();ax.grid(alpha=.2)
    save(fig,out/"mobility_spectrum.svg")
    # Order study with an analytical reference, plus actual network refinement.
    steps=np.array([.25,.125,.0625,.03125])
    errors=[]
    for h in steps:
        _,y=integrate(lambda y:y,np.array([1.]),1,h,sample_every=1)
        errors.append(abs(y[-1,0]-np.e))
    order=float(np.polyfit(np.log(steps),np.log(errors),1)[0])
    assert 3.8<order<4.2
    table(out/"rk4_convergence.csv",["step","absolute_error"],zip(steps,errors))
    fig,ax=plt.subplots(figsize=(7,4.5),layout="constrained")
    ax.loglog(steps,errors,"o-",color=COLORS[0],label=f"Measured slope = {order:.2f}")
    ax.loglog(steps,errors[0]*(steps/steps[0])**4,"--",color=COLORS[2],label="Fourth-order reference")
    ax.set(title="RK4 convergence against the analytical solution",xlabel="Step size",ylabel="Absolute endpoint error")
    ax.legend();ax.grid(alpha=.2,which="both")
    save(fig,out/"rk4_convergence.svg")
    education=[]
    for r in [0,.01,.03,.11]:
        for mobility in [False,True]:
            y,rhs=age_setup(data,r,.015,mobility)
            t,z=integrate(rhs,y,100,.2,sample_every=5)
            totals=z[...,:33].sum(axis=(2,3))
            p=100*fraction(totals[:,1],totals[:,0])
            education.extend((r,int(mobility),tt,pp) for tt,pp in zip(t,p))
    table(out/"education_sensitivity.csv",["youth_rho","migration","year","bilingual_percent"],education)
    fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
    for r,c in zip([0,.01,.03,.11],COLORS):
        for mob in [0,1]:
            arr=np.array([row[2:] for row in education if row[:2]==(r,mob)])
            ax.plot(arr[:,0],arr[:,1],color=c,ls="-" if mob else "--",label=f"ρ = {r:g}" if mob else None)
    ax.set(title="School acquisition and adult migration",xlabel="Time (years)",ylabel="Bilingual population (%)")
    ax.legend(title="Solid: migration; dashed: none",fontsize=9);ax.grid(alpha=.2)
    save(fig,out/"education_sensitivity.svg")
    initial,rhs=age_setup(data,.03,.015,True)
    t,z=integrate(rhs,initial,100,.2,sample_every=5)
    y=z[...,:33].sum(axis=2)
    regional=100*fraction(y[:,1],y[:,0])
    table(out/"spatial_trajectories.csv",["year","region_id","region","bilingual_percent"],
          ((tt,i+1,name,regional[j,i]) for j,tt in enumerate(t) for i,name in enumerate(names)))
    fig,ax=plt.subplots(figsize=(9,9),layout="constrained")
    im=ax.imshow(regional.T,aspect="auto",cmap="viridis",vmin=0,vmax=100,interpolation="nearest")
    ax.set(yticks=np.arange(33),yticklabels=names,xticks=np.arange(0,len(t),4),xticklabels=t[::4].astype(int),
           title="Spatial evolution across the 33 comarcas",xlabel="Time (years)")
    ax.tick_params(axis="y",labelsize=8)
    fig.colorbar(im,ax=ax,label="Bilingual population (%)",shrink=.7)
    save(fig,out/"spatial_evolution.svg")
    result={"isolated_dilution":k,"zero_policy_threshold":k,"nonlinear_saddle_node_a_1_31":saddle_node_threshold(1.31,k),
            "count_invasion_sigma_threshold":threshold,"closed_mobility_zero_mode":float(min(abs(eigen))),
            "rk4_measured_order":order,"sweep_reference_difference_pp":float(abs(finite[10,10]-expected)),
            "exponent_final_percent":{str(a):float(p) for a,t,p in sensitivity if t==100},
            "education_final_percent":{f"{r:g}_{mob}":float(p) for r,mob,t,p in education if t==100}}
    (out/"advanced_summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))
    if args.check:
        for path in out.glob("*.csv"):
            old=ROOT/"results"/path.name
            with old.open(encoding="utf-8") as a,path.open(encoding="utf-8") as bfile:
                A,B=list(csv.reader(a)),list(csv.reader(bfile))
            assert A[0]==B[0] and len(A)==len(B),path.name
            for ra,rb in zip(A[1:],B[1:]):
                for v,w in zip(ra,rb):
                    try: v,w=float(v),float(w)
                    except ValueError:
                        assert v==w
                        continue
                    np.testing.assert_allclose(v,w,rtol=1e-7,atol=1e-9)
        print("Verified all advanced result tables")


if __name__=="__main__":
    main()
