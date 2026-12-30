import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import os
import sys
import odlib_chaurasiya as od
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Algorithm')) #the orbit code is in the Algorithm folder
import mog_mcmc as mg
import baby_od as bo

n_iterations = 10



raList = [5.245994310361089, 5.187812305304815, 5.163737669935118]
decList = [0.33809112309958933, 0.3395882277468556, 0.3328216831996098]



raSD = [np.radians(0.3788657604218315/3600 * 15), np.radians(0.07519353009683982/3600 * 15), np.radians(0.019875680186487443/3600 * 15)]
decSD = [np.radians(0.3336519673283078/3600), np.radians(0.07916573787554171/3600), np.radians(0.08989177283496019/3600)]


a = []
e = []
I = []
omega = []
Omega = []
Mm = []

mog_output = []

for i in range(n_iterations):
    ras = np.random.normal(raList, raSD)
    decs = np.random.normal(decList, decSD)
    mog_output = bo.get_baby_od(*mg.mog(ras, decs, flag=2)) #2 = closed-form f and g functions
    if mog_output[0] < 0:
        continue
    # a.append(orbital_elements[0])
    # e.append(orbital_elements[1])
    # I.append(orbital_elements[2])
    # omega.append(orbital_elements[3])
    # Omega.append(orbital_elements[4])
    # Mm.append(orbital_elements[5])
    print(mog_output)

