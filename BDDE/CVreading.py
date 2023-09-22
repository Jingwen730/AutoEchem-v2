import glob, os
import numpy as np
import pytentiostats as pstat
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter
mainpath='C:\Data\preliminary\DropSensBDD'
os.chdir(mainpath)
cv_data = glob.glob('*.txt')
for file in cv_data:
    data = pstat.LoadCV(file[:-4], folder=mainpath, model='chi760e')
    c_2_E = data.E[np.where(data.E == data.E[0])[0][-3]:np.where(data.E == data.E[0])[0][-1]]
    c_2_i = -data.i[np.where(data.E == data.E[0])[0][-3]:np.where(data.E == data.E[0])[0][-1]]
    c_2_i_a = c_2_i*1000/(np.pi*0.18**2)
    plt.figure(figsize=(4,3))
    plt.plot(c_2_E, c_2_i_a)
    plt.xlabel('$E$ vs Ag pseudo/ V', fontsize=18)
    plt.ylabel('$i$ / mA cm${^-}$${^2}$', fontsize=18)
    plt.title(file)
    plt.tight_layout()
    plt.savefig(f"{file[:-4]}.png", dpi=200)
    plt.show()