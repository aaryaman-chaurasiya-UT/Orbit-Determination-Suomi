'''
Orbit uncertainties for 1656 Suomi with Markov chain Monte Carlo (MCMC).

NEW WORK, December 2026. This file was written with Claude, after the Summer Science
Program. It is not part of the original 2025 SSP code and was not used for the 2025 results.

Method: random-walk Metropolis-Hastings over the asteroid's position and velocity at the
middle observation. For each trial orbit the RA and Dec are predicted at the three
observation times (two-body motion, light-travel time included) and compared with the
measured values, assuming independent Gaussian errors. The prior is flat in position and
velocity, limited to closed orbits (e < 1).

Usage, from the Algorithm folder:
    python orbit_mcmc.py                    uncertainties from every matched star
    python orbit_mcmc.py --sigmas original  the uncertainties in Observation/MonteCarlo.py
    python orbit_mcmc.py --check            also compare with plain Monte Carlo
'''
import argparse
import os

import numpy as np

from baby_od import conv_vectors_to_ecliptic, get_jd_from_ut
from mog_mcmc import mog
from odlib_LeeDiPaolo import (convert_dms_to_deg, convert_hms_to_deg,
                              parse_dec_string, parse_ra_string)

K = 0.0172020989484  # Gaussian gravitational constant
C = 173.145  # speed of light, AU/day (same value as mog_mcmc.py)
EPOCH = 2460874.75  # epoch of M0 (same value as baby_od.py)
NAMES = ['a (AU)', 'e', 'I (deg)', 'Omega (deg)', 'Womega (deg)', 'M0 (deg)']
OBS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        '..', 'Observation', '1942ECMOGGED.txt')

# One-sigma errors for the three nights, in arcseconds of RA (as a coordinate) and Dec.
SIGMAS = {
    # RMS of (field - index) over all matched stars: night 1 from corr.fits, night 3 from
    # corr2.fits. ASSUMPTION: there is no file for night 2, so it reuses night 1, the larger.
    'all-stars': ([0.484, 0.484, 0.248], [0.383, 0.383, 0.299]),
    # The values in Observation/MonteCarlo.py, including its factor of 15 on RA. See README.
    'original': ([0.3788657604218315*15, 0.07519353009683982*15, 0.019875680186487443*15],
                 [0.3336519673283078, 0.07916573787554171, 0.08989177283496019]),
}


def load_observations(path=OBS_FILE):
    '''Returns times (JD), measured angles (radians; three RAs then three Decs) and the
    Earth-Sun vectors (AU, ecliptic).'''
    times, ras, decs, suns = [], [], [], []
    with open(path) as file:
        for line in file:
            p = line.split()
            times.append(get_jd_from_ut(' '.join(p[:4])))
            ras.append(np.radians(convert_hms_to_deg(*parse_ra_string(p[4]))))
            decs.append(np.radians(convert_dms_to_deg(*parse_dec_string(p[5]))))
            suns.append(conv_vectors_to_ecliptic(np.array(p[6:9], dtype=float)))
    return np.array(times), np.array(ras + decs), np.array(suns)


def solve_gauss(angles):
    '''Method of Gauss: returns the state (AU, AU per Gaussian day; ecliptic) and its time.'''
    r, r_dot, t = mog(angles[:3], angles[3:], flag=2)
    return np.concatenate([r, r_dot/K]), t


def semi_major_axis(states):
    r = np.linalg.norm(states[:, :3], axis=1)
    return 1/(2/r - np.sum(states[:, 3:]**2, axis=1))


def propagate(states, dt):
    '''Two-body positions dt days after the state epoch. states: (n, 6); dt: (n,).'''
    r0, v0 = states[:, :3], states[:, 3:]
    r = np.linalg.norm(r0, axis=1)
    a = semi_major_axis(states)
    n = a**-1.5
    tau = K*dt
    s = np.sum(r0*v0, axis=1)/np.sqrt(a)
    c = 1 - r/a
    x = n*tau
    for _ in range(12):  # Newton's method for the change in eccentric anomaly
        x = x - (x - c*np.sin(x) + s*(1 - np.cos(x)) - n*tau)/(1 - c*np.cos(x) + s*np.sin(x))
    f = 1 - a/r*(1 - np.cos(x))
    g = tau + (np.sin(x) - x)/n
    return f[:, None]*r0 + g[:, None]*v0


def predict(states, epoch, times, suns):
    '''Predicted angles (radians), shape (n, 6): three RAs then three Decs.'''
    obliquity = np.radians(23.4383661095)  # same value as baby_od.py
    ras, decs = [], []
    for time, sun in zip(times, suns):
        delay = np.zeros(len(states))
        for _ in range(4):  # light-travel time
            rho = propagate(states, time - delay - epoch) + sun
            distance = np.linalg.norm(rho, axis=1)
            delay = distance/C
        y = rho[:, 1]*np.cos(obliquity) - rho[:, 2]*np.sin(obliquity)
        z = rho[:, 1]*np.sin(obliquity) + rho[:, 2]*np.cos(obliquity)
        ras.append(np.arctan2(y, rho[:, 0]) % (2*np.pi))
        decs.append(np.arcsin(z/distance))
    return np.array(ras + decs).T


def log_posterior(states, epoch, times, suns, angles, sigmas):
    '''Log posterior up to a constant; -inf for orbits that are not closed.'''
    result = np.full(len(states), -np.inf)
    ok = semi_major_axis(states) > 0
    if ok.any():
        miss = predict(states[ok], epoch, times, suns) - angles
        miss[:, :3] = (miss[:, :3] + np.pi) % (2*np.pi) - np.pi
        result[ok] = -0.5*np.sum((miss/sigmas)**2, axis=1)
    return result


def orbital_elements(states, epoch):
    '''a, e, I, Omega, Womega, M0 (angles in degrees), shape (n, 6).'''
    r, v = states[:, :3], states[:, 3:]
    rn = np.linalg.norm(r, axis=1)
    a = semi_major_axis(states)
    h = np.cross(r, v)
    hn = np.linalg.norm(h, axis=1)
    e_cos, e_sin = 1 - rn/a, np.sum(r*v, axis=1)/np.sqrt(a)
    e = np.hypot(e_cos, e_sin)
    ecc_anomaly = np.arctan2(e_sin, e_cos)
    node = np.arctan2(h[:, 0], -h[:, 1])
    e_vec = np.cross(v, h) - r/rn[:, None]
    along = e_vec[:, 0]*np.cos(node) + e_vec[:, 1]*np.sin(node)
    across = np.sum(np.cross(h/hn[:, None], np.stack(
        [np.cos(node), np.sin(node), 0*node], axis=1))*e_vec, axis=1)
    mean = ecc_anomaly - e_sin + K*a**-1.5*(EPOCH - epoch)
    return np.stack([a, e, np.degrees(np.arccos(h[:, 2]/hn)), np.degrees(node) % 360,
                     np.degrees(np.arctan2(across, along)) % 360, np.degrees(mean) % 360], axis=1)


def linear_covariance(state, epoch, times, suns, sigmas):
    '''Covariance of the state from a linearised fit; sets the size of the MCMC steps.'''
    step = 1e-6
    up = predict(state + step*np.eye(6), epoch, times, suns)
    down = predict(state - step*np.eye(6), epoch, times, suns)
    inverse = np.linalg.inv((up - down).T/(2*step))
    return inverse @ np.diag(sigmas**2) @ inverse.T


def run_mcmc(state, epoch, times, suns, angles, sigmas, chains, steps, burn, rng):
    '''Metropolis-Hastings. Returns samples (steps, chains, 6) and the acceptance rate.'''
    root = np.linalg.cholesky(linear_covariance(state, epoch, times, suns, sigmas))
    x = state + 2*rng.standard_normal((chains, 6)) @ root.T  # spread-out starting points
    logp = log_posterior(x, epoch, times, suns, angles, sigmas)
    scale = 2.38/np.sqrt(6)  # standard step size for a six-parameter random walk
    samples, accepted = np.empty((steps, chains, 6)), 0
    for i in range(-burn, steps):
        trial = x + scale*rng.standard_normal((chains, 6)) @ root.T
        trial_logp = log_posterior(trial, epoch, times, suns, angles, sigmas)
        accept = np.log(rng.random(chains)) < trial_logp - logp
        x = np.where(accept[:, None], trial, x)
        logp = np.where(accept, trial_logp, logp)
        if i >= 0:
            samples[i] = x
            accepted += accept.sum()
    return samples, accepted/(steps*chains)


def r_hat(samples):
    '''Split R-hat for each parameter; values near 1 mean the chains agree.'''
    half = len(samples)//2
    parts = np.concatenate([samples[:half], samples[half:2*half]], axis=1)
    within = parts.var(axis=0, ddof=1).mean(axis=0)
    between = parts.mean(axis=0).var(axis=0, ddof=1)
    return np.sqrt((half - 1)/half + between/within)


def monte_carlo(angles, sigmas, draws, rng):
    '''Plain Monte Carlo: redraw the measurements and solve each set with Gauss.'''
    rows = []
    for _ in range(draws):
        state, t = solve_gauss(rng.normal(angles, sigmas))
        rows.append(orbital_elements(state[None], t)[0])
    return np.array(rows)


def show(title, elements):
    low, middle, high = np.percentile(elements, [15.865, 50, 84.135], axis=0)
    print(f'\n{title}\n{"element":14}{"median":>12}{"+":>10}{"-":>10}')
    for name, lo, mid, hi in zip(NAMES, low, middle, high):
        print(f'{name:14}{mid:12.5f}{hi - mid:10.5f}{mid - lo:10.5f}')


def main():
    parser = argparse.ArgumentParser(description='MCMC orbit uncertainties for 1656 Suomi')
    parser.add_argument('--sigmas', choices=SIGMAS, default='all-stars')
    parser.add_argument('--chains', type=int, default=8)
    parser.add_argument('--steps', type=int, default=20000, help='steps kept per chain')
    parser.add_argument('--burn', type=int, default=2000, help='steps discarded per chain')
    parser.add_argument('--seed', type=int, default=1656)
    parser.add_argument('--check', action='store_true', help='compare with plain Monte Carlo')
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    times, angles, suns = load_observations()
    sigmas = np.radians(np.concatenate(SIGMAS[args.sigmas])/3600)
    state, epoch = solve_gauss(angles)
    samples, rate = run_mcmc(state, epoch, times, suns, angles, sigmas,
                             args.chains, args.steps, args.burn, rng)
    elements = orbital_elements(samples.reshape(-1, 6), epoch)
    print(f'uncertainties: {args.sigmas}; {args.chains} chains of {args.steps} steps')
    print(f'acceptance rate {rate:.2f}; largest R-hat {r_hat(samples).max():.4f} (want < 1.01)')
    show('MCMC: median and 68% range', elements)
    if args.check:
        show('Plain Monte Carlo (3000 draws)', monte_carlo(angles, sigmas, 3000, rng))


if __name__ == '__main__':
    main()
