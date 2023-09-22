import os, glob
import shutil
import pandas as pd
import numpy as np
from matplotlib import pyplot as plt
from scipy.signal import savgol_filter

import pytentiostats as pstats
mainpath='C:\Data\preliminary\Autotest\\2mMFe_phen3_GC_0.1MR-Bbuffer\\2023-06-02\pH_2.24_Os_2.51mM_Buffer_0.1M_3ml-new_True'
os.chdir(mainpath)
model='chi760e'
dirs = glob.glob('*_V')
#os.mkdir('checkIRcomp')
for dir in dirs:
    os.chdir(f'{mainpath}/{dir}')
    file0 = glob.glob(f'*Ohm.txt')[0]
    file1 = glob.glob(f'*Ohm.txt')[-2]
    shutil.copy(f'{mainpath}/{dir}/{file0}',f'{mainpath}/checkIRcomp/{file0}')
    shutil.copy(f'{mainpath}/{dir}/{file1}',f'{mainpath}/checkIRcomp/{file1}')
    for file in [file0, file1]:
        data0=pstats.LoadCV(file[:-4], folder=f'{mainpath}/{dir}', model=model)
        c_2_E = data0.E[np.where(data0.E == data0.E[0])[0][-2]:np.where(data0.E == data0.E[0])[0][-1]]
        c_2_i = -data0.i[np.where(data0.E == data0.E[0])[0][-2]:np.where(data0.E == data0.E[0])[0][-1]]
        c_2_i1 = savgol_filter(c_2_i.reshape(-1), 101, 2) # looks like savgol filter can do a good enough job
        diffE = (c_2_E[c_2_i1.argmax()]-c_2_E[c_2_i1.argmin()])*1000
        plt.plot(c_2_E, c_2_i1, label=f'{round(diffE,1)} mV')
    plt.xlabel('$E$ vs Ag/AgCl / V', fontsize=18)
    plt.ylabel('$i$ / A', fontsize=18)
    plt.legend()
    plt.title(f"Scan rate: {int(int(file.split('mVs')[0].split('_')[-1])/1000)} V/s, Ru = {int(file1.split(' Ohm')[0].split('_')[-1])} Ohm")
    plt.tight_layout()
    plt.savefig(f'{mainpath}/checkIRcomp/{file1[:-4]}.png')
    plt.show()
