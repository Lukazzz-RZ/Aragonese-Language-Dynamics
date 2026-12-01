"""SIS, regional and age-structured dynamical systems.

States contain non-speakers (M) and bilingual speakers (B).
Mobility rates are indexed [destination, origin].
"""
from pathlib import Path
import numpy as np


def fraction(B, M):
    total = B + M
    return np.divide(B, total, out=np.zeros_like(total, dtype=float), where=total > 0)


def mobility_generator(weights):
    """Build the column-conservative migration generator."""
    w = np.array(weights, dtype=float, copy=True)
    if w.ndim != 2 or w.shape[0] != w.shape[1] or not np.isfinite(w).all() or (w < 0).any():
        raise ValueError("Mobility must be a finite nonnegative square matrix")
    np.fill_diagonal(w, 0)
    return w - np.diag(w.sum(axis=0))


def sis_rhs(I, population, beta, mu):
    return beta * I * (population - I) - mu * I


def regional_rhs(y, birth, death, tau, rho, sigma, L, exponent=1.0, fixed_exterior=False):
    """State shape (2, n), ordered M, B."""
    M, B = y
    acquisition = (rho + sigma * fraction(B, M)**exponent) * M
    dM = -acquisition + birth * (M + (1-tau)*B) - death*M + L@M
    dB = acquisition + birth*tau*B - death*B + L@B
    dy = np.stack((dM, dB))
    if fixed_exterior:
        dy[:, -1] = 0
    return dy


def age_rhs(y, birth, death, tau, rho, sigma, L, maturation=0.056,
            ageing=0.021, fixed_exterior=False, legacy_mobility=False):
    """State shape (2, 3, n): language status, age group, region.

    Births enter the youngest group; only adults migrate and only
    seniors die. Rates are rescaled before calling this function.
    """
    M, B = y
    acquisition = (rho + sigma*fraction(B, M))*M
    dM, dB = -acquisition.copy(), acquisition.copy()
    dM[0] += birth*(M[1]+(1-tau)*B[1])-maturation*M[0]
    dB[0] += birth*tau*B[1]-maturation*B[0]
    dM[1] += maturation*M[0]-ageing*M[1]
    dB[1] += maturation*B[0]-ageing*B[1]
    if not legacy_mobility:
        dM[1] += L@M[1]
        dB[1] += L@B[1]
    dM[2] += ageing*M[1]-death*M[2]
    dB[2] += ageing*B[1]-death*B[2]
    dy = np.stack((dM, dB))
    if fixed_exterior:
        dy[:, :, -1] = 0
    return dy


def rk4_step(rhs, y, h):
    k1 = rhs(y)
    k2 = rhs(y+h*k1/2)
    k3 = rhs(y+h*k2/2)
    k4 = rhs(y+h*k3)
    return y+h*(k1+2*k2+2*k3+k4)/6


def integrate(rhs, initial, years, dt, sample_every=1.0):
    """Integrate with RK4 and store states at regular output times."""
    if not all(np.isfinite([years, dt, sample_every])) or min(years, dt, sample_every) <= 0:
        raise ValueError("Time parameters must be finite and positive")
    y = np.array(initial, dtype=float, copy=True)
    if not np.isfinite(y).all() or (y < 0).any():
        raise ValueError("Initial state must be finite and nonnegative")
    times = [0.0]
    states = [y.copy()]
    targets = np.r_[np.arange(sample_every, years, sample_every), years]
    t = 0.0
    for target in targets:
        while target-t > 1e-12*max(1.0, target):
            h = min(dt, target-t)
            y = rk4_step(rhs, y, h)
            if not np.isfinite(y).all() or (y < -1e-8).any():
                raise ValueError("Invalid numerical state; reduce the time step")
            t += h
        t = float(target)
        times.append(t)
        states.append(y.copy())
    return np.array(times), np.array(states)


def load_data(directory):
    p = Path(directory)
    demographics = np.loadtxt(p/"demographics.txt")
    weights = np.loadtxt(p/"mobility.txt")
    ages = np.loadtxt(p/"age_population.txt", usecols=(1,2,3))
    if demographics.shape != (33,4) or weights.shape != (34,34) or ages.shape != (33,3):
        raise ValueError("Unexpected regional data dimensions")
    if not np.isfinite(demographics).all() or not np.isfinite(ages).all() or (demographics < 0).any() or (ages <= 0).any() or (demographics[:,1] > 1).any():
        raise ValueError("Invalid demographic data")
    names = [line.split()[0].split("_",1)[1].replace("_"," ") for line in (p/"age_population.txt").read_text(encoding="utf-8").splitlines() if line.strip()]
    return demographics, weights, ages, names


def regional_setup(data, rho=0.0, sigma=0.01, migration=True, exponent=1.0):
    demographics, weights, _, _ = data
    N, x, b, d = demographics.T
    M = np.r_[N*(1-x), 1351591.0]
    B = np.r_[N*x, 0.0]
    L = mobility_generator(weights if migration else np.zeros_like(weights))
    birth, death = np.r_[b,0], np.r_[d,0]
    tau = np.r_[np.full(33,0.26),0]
    rhs = lambda y: regional_rhs(y,birth,death,tau,rho,sigma,L,exponent,True)
    return np.stack((M,B)), rhs


def age_setup(data, rho=0.01, sigma=0.015, migration=True, legacy_mobility=False):
    demographics, weights, ages, _ = data
    N, x, b, d = demographics.T
    B = np.array([0.1,0.3,0.6])[:,None]*(N*x)
    M = ages.T-B
    M = np.column_stack((M,[0,1351591.0,0]))
    B = np.column_stack((B,[0,0,0]))
    total = ages.sum(axis=1)
    adult_scale = np.r_[total/ages[:,1],1]
    birth = np.r_[b*adult_scale[:-1],0]
    death = np.r_[d*total/ages[:,2],0]
    tau = np.r_[np.full(33,0.26),0]
    L = mobility_generator(weights*adult_scale[None,:] if migration else np.zeros_like(weights))
    rho_age = np.array([rho,0,0])[:,None]
    rhs = lambda y: age_rhs(y,birth,death,tau,rho_age,sigma,L,
                            fixed_exterior=True,legacy_mobility=legacy_mobility)
    return np.stack((M,B)),rhs
