# Orbit determination of asteroid 1656 Suomi (1942 EC)

Python code that works out the orbit of asteroid 1656 Suomi from three of our own position measurements, using the **Method of Gauss**. We wrote it at the [Summer Science Program](https://summerscience.org/) in Astrophysics at New Mexico State University in June and July 2025.

**Authors:** Aaryaman Chaurasiya and Gabriele Lee Di Paolo

## Run it

You need Python 3.10 or newer and NumPy 2.0 or newer.

```bash
pip install "numpy>=2.0"
cd Algorithm
python mog_mcmc.py
```

The script asks how to calculate the f and g functions. Type `0` for the third-order series, `1` for the fourth-order series or `2` for the closed-form functions. It then prints the orbital elements.

## Result

With option `2`:

| Element | Value |
|---|---|
| Semi-major axis, a | 1.8767 AU |
| Eccentricity, e | 0.1247 |
| Inclination, I | 25.107° |
| Longitude of ascending node, Omega | 175.311° |
| Argument of perihelion, Womega | 285.933° |
| Mean anomaly at the middle observation, M-m | 194.147° |
| Mean anomaly at JD 2460874.75, M0 | 198.029° |

## Uncertainties (new in December 2026)

`Algorithm/orbit_mcmc.py` estimates how uncertain each element is with Markov chain Monte Carlo (MCMC). **It is new work, written with Claude after the program. It is not part of the original 2025 code and was not used for the 2025 results.**

```bash
cd Algorithm
python orbit_mcmc.py --check
```

`--check` also runs a plain Monte Carlo for comparison. The whole run takes under a minute. MCMC medians and 68% ranges:

| Element | Value |
|---|---|
| a | 1.8767 ± 0.0003 AU |
| e | 0.1247 ± 0.0004 |
| I | 25.107 ± 0.014° |
| Omega | 175.31 ± 0.04° |
| Womega | 285.9 ± 0.3° |
| M0 | 198.0 ± 0.5° |

What these depend on:

- **Measurement errors:** the RMS over every matched star in `corr.fits` (June 23) and `corr2.fits` (July 13). There is no such file here for July 8, so that night is assumed to be as uncertain as June 23.
- **Not included:** the error in finding the asteroid's own center in each image, and the pull of the planets. The real uncertainties are probably larger.
- **Original values:** `Astrometry.py` uses only the first matched star, and `MonteCarlo.py` multiplies the RA errors by 15 although they are already in arcseconds. Both are left as they were. `--sigmas original` uses those values and gives wider ranges, such as ± 1.1° for Womega.

## Observations

These are the three observations in `Observation/1942ECMOGGED.txt`. `mog_mcmc.py` holds the same values, with the angles in radians.

| UT date and time | RA | Dec |
|---|---|---|
| 2025-06-23 07:34:00 | 20:02:17.60 | +19:22:16.3 |
| 2025-07-08 03:08:05 | 19:48:57.54 | +19:27:25.1 |
| 2025-07-13 07:06:10 | 19:43:26.49 | +19:04:09.4 |

The last three numbers on each line of that file are the Earth-to-Sun vector in AU, in equatorial coordinates.

## What is in here

**`Algorithm/`: from positions to an orbit**

| File | What it does |
|---|---|
| `mog_mcmc.py` | Main script: Method of Gauss with light-travel-time correction |
| `f_g_functions.py` | The f and g functions |
| `baby_od.py` | Turns a position and velocity into orbital elements |
| `orbit_mcmc.py` | New in December 2026: MCMC uncertainties for the orbit |
| `ephem_gen.py` | Predicts RA and Dec from orbital elements |
| `odlib_LeeDiPaolo.py` | Shared helper functions |

**`Observation/`: from images to positions, and uncertainties**

| File | What it does |
|---|---|
| `LSPR.py` | Least-squares plate reduction on a test star field; asks for an x and y pixel position |
| `Astrometry.py` | RMS error of a plate solution, from `corr2.fits` |
| `MonteCarlo.py` | Shifts each RA and Dec randomly within its measured uncertainty and prints the orbit each time (10 draws) |
| `mcmc.py` | Unfinished Metropolis-Hastings sampler; the sampler is commented out, so the script prints nothing |
| `newSAP.py` | Centroid and photometry; its image is too large for this repository, so it does not run from a fresh copy |
| `Photometry.py`, `ImageClipping.py` | Practice scripts on sample images |
| `odlib_chaurasiya.py` | Shared helper functions |

To run the scripts in `Observation/`:

```bash
pip install "numpy>=2.0" scipy matplotlib astropy photutils
cd Observation
python MonteCarlo.py
```
