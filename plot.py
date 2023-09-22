from sklearn.linear_model import LinearRegression

import pytentiostats as pstat
import os, glob
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter

# 04232023 for preliminary results plotting
model = 'chi760e'
path = 'C:/chi'  # Folder where the chi760e.exe is located
child_filepath='C:\Data\preliminary\Autotest\\2mM_FeCN6_100mM_RBbuffer_rinsingwithB_False'
pstat.Setup(model=model, path_exe=path, folder=child_filepath)
os.chdir(child_filepath)
files = glob.glob('*.txt')
for file in files:
    if file.find('40000')==-1:
        rate= 0.1
    else:
        rate = 40
    if file.find('out')==-1:
        rinsing= 'with'
    else:
        rinsing = 'without'
    if file.find('KCl')==-1:
        spe='0.1 M R-B buffer'
    else:
        spe='1 M KCl'
    data = pstat.LoadCV(file[:-4], folder=child_filepath, model=model)
    c_2_E = data.E[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    c_2_i = -data.i[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    filteredc2i = savgol_filter(c_2_i.reshape(-1), 101, 2)
    st = int(len(c_2_E) / 2) + 150
    ed = st + 100
    lig1 = LinearRegression()
    e_c_p = c_2_E[filteredc2i.argmin()]
    e_a_p = c_2_E[filteredc2i.argmax()]
    lig1.fit(c_2_E[140:240].reshape(-1, 1), filteredc2i[140:240].reshape(-1, 1))
    pred1 = lig1.predict(c_2_E[:st].reshape(-1, 1))
    bk_c_i = lig1.predict(e_c_p.reshape(-1, 1))
    i_c = min(filteredc2i)*1000 - bk_c_i*1000
    lig2 = LinearRegression()
    lig2.fit(c_2_E[st:ed].reshape(-1, 1), filteredc2i[st:ed].reshape(-1, 1))
    pred2 = lig2.predict(c_2_E[st:].reshape(-1, 1))
    bk_a_i = lig2.predict(e_a_p.reshape(-1, 1))
    i_a = max(filteredc2i)*1000 - bk_a_i*1000
    plt.figure(figsize=(5,5))
    plt.plot(c_2_E, filteredc2i*1000)
    plt.scatter(c_2_E[filteredc2i.argmax()], filteredc2i[filteredc2i.argmax()]*1000,marker='x', c='r', s=60)
    plt.scatter(c_2_E[filteredc2i.argmin()], filteredc2i[filteredc2i.argmin()]*1000, marker='x', c='r',s=60)
    plt.plot(c_2_E[:st].reshape(-1, 1), pred1*1000,c='black',alpha=0.7, label='cathodic background')
    plt.plot(c_2_E[st:].reshape(-1, 1), pred2*1000,c='black',alpha=0.7, label='anodic background')
    plt.plot([e_a_p,e_a_p],[max(filteredc2i)*1000,bk_a_i*1000],c='red',alpha=0.7, label=f'ia={round(1000*i_a[0][0],3)} μA' )
    plt.plot([e_c_p,e_c_p],[min(filteredc2i)*1000,bk_c_i*1000],c='red',alpha=0.7, label=f'ic={round(1000*i_c[0][0],3)} μA')
    plt.legend()
    plt.xlabel('E vs Ag/AgCl (V)')
    plt.ylabel('i (mA)')
    plt.title(f'{file.split("mM")[0]} mM FeCN6 in {spe}\n{rate} V/s, rinsing {rinsing} complex\nPeak separation: {round((c_2_E[c_2_i.argmax()]-c_2_E[c_2_i.argmin()]),3)}V')
    plt.tight_layout()
    plt.savefig(f'{file[:-4]}.png', dpi=300)
    plt.show()

