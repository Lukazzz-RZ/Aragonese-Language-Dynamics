"""Analytical and spectral diagnostics for the regional model."""
import numpy as np


def local_equilibrium(rho, sigma, dilution):
    """Attracting root for a=1; rho=0 is the positive-seed branch.

    Dilution b*(1-tau) must be positive. Exactly zero initial speakers
    remain at zero when rho=0 even above the invasion threshold.
    """
    r,s,k=np.broadcast_arrays(np.asarray(rho,float),np.asarray(sigma,float),np.asarray(dilution,float))
    if not np.isfinite([r,s,k]).all() or (r<0).any() or (s<0).any() or (k<=0).any():
        raise ValueError("Nonnegative rates and positive dilution required")
    c=s-r-k
    D=np.sqrt(c*c+4*s*r)
    out=np.divide(r,r+k)
    pos=(s>0)&(c>=0)
    out=np.where(pos,np.divide(c+D,2*s,out=np.zeros_like(c),where=s>0),out)
    neg=(s>0)&(c<0)
    out=np.where(neg,np.divide(2*r,D-c,out=np.zeros_like(c),where=D>c),out)
    return out


def local_slope(x,rho,sigma,dilution):
    return sigma-rho-dilution-2*sigma*x


def saddle_node_threshold(exponent,dilution):
    """For rho=0 and a>1, positive equilibria merge at this sigma."""
    a=float(exponent)
    if a<=1 or dilution<=0:
        raise ValueError("Require a>1 and positive dilution")
    return dilution*a**a/(a-1)**(a-1)


def count_invasion_operator(L,birth,death,tau,sigma):
    """Linearized bilingual-count operator at rho=0, a=1.

    A fixed exterior has no bilingual influx; L is the internal block
    of the full migration generator (including losses to the exterior).
    """
    return L+np.diag(sigma+birth*tau-death)
