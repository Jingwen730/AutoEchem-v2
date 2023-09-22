import os, glob
import pytentiostats as pstat
import pandas as pd
import numpy as np
import matplotlib
from matplotlib import pyplot as plt
from scipy.signal import find_peaks,savgol_filter
def find_CVpeaks(data:pstat.file.LoadCV, direction='anodic'):
    global p
    x = data.E[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    y = data.i[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    x_1 = x[:np.argmin(x)]
    x_2 = x[np.argmin(x):]
    filtered1 = savgol_filter(y.reshape(-1), 101, 2)  # looks like savgol filter can do a good enough job
    y_2 = filtered1[np.argmin(x):]
    y_1 = filtered1[:np.argmin(x)]
    assert direction in ['anodic','cathodic'], 'Please provide valid direction: anodic or athodic'
    if direction =='anodic':
        p, a = find_peaks(y_2, width=20,distance=100, prominence=abs(min(y_2)-max(y_2))/50)
        #plt.plot(x_2[p_a], y_2[p_a], 'x', label=sorted(x_2[p_a].tolist()))
        #plt.plot(x, y)
        try:
            E_p_1 = x_2[p[0]]
        except IndexError:
            E_p_1 =x_2[np.argmax(y_2)]
        return E_p_1
    elif direction =='cathodic':
        background_c = (y_1[0] - y_1[-1]) / (x_1[0] - x_1[-1]) * (x_1 - x_1[0]) + y_1[0]
        p, c = find_peaks(-y_1+background_c, width=20, prominence=abs(min(y_1)-max(y_1))/200)
        #plt.plot(x_1[p_c], y_1[p_c], 'x', label=sorted(x_1[p_c].tolist()))
        #plt.plot(x, y)
        try:
            E_p_1 = x_1[p[0]]
        except:
            E_p_1 = x_1[np.argmax(y_1)]

        return E_p_1

def quality_control(data:pstat.file.LoadCV,ax:plt.axis, label:str):
    ax.plot(data.E, data.i, label=label)
    E_p=find_CVpeaks(data)
    ax.plot([E_p,E_p], [data.i.max(), data.i.min()], label=f"{E_p}V")

#%% for back calculation of the peak difference
'''
mainpath='C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.1MR-Bbuffer_pH\\2023-09-20'
os.chdir(mainpath)
subdirs=[i for i in os.listdir() if os.path.isdir(i)]
summary_polishing = pd.DataFrame(columns=scan_rates)
for subdir in subdirs:
    os.chdir(f"{mainpath}/{subdir}")
    scan_rates = [i for i in os.listdir() if os.path.isdir(i)]
    polishings = np.array([])
    for scan_rate in scan_rates:
        os.chdir(f"{mainpath}/{subdir}/{scan_rate}")
        qcs_orig =glob.glob('*mVs*.txt')[0]
        qcs_final = glob.glob('*mVs*.txt')[-1]
        assert qcs_orig.split('_')[-1] ==qcs_final.split('_')[-1], f"Error in finding the matched quality control files, at {os.getcwd()}"
        cv_1 = pstat.LoadCV(qcs_orig[:-4],f"{mainpath}/{subdir}/{scan_rate}" ,'chi760e')
        cv_2 = pstat.LoadCV(qcs_final[:-4], f"{mainpath}/{subdir}/{scan_rate}", 'chi760e')
        p1 = find_CVpeaks(cv_1, 'anodic')
        p2 = find_CVpeaks(cv_2, 'anodic')
        fig, ax = plt.subplots()
        quality_control(cv_1, ax, 'first')
        quality_control(cv_2, ax, 'last')
        plt.xlabel('E vs Ag/AgCl (V)')
        plt.ylabel('i (A)')
        plt.legend()
        plt.tight_layout()
        plt.savefig('QC_revisited.png')
        plt.close(fig)
        diff_P = abs(p1-p2)

        if diff_P > 0.01:
            polishings = np.append(polishings, 1)
        else:
            polishings = np.append(polishings, 0)
    summary_polishing.loc[subdir.split('_')[1],:]= polishings

summary_polishing=summary_polishing.reset_index()
summary_polishing['index']=summary_polishing['index'].astype('float')
summary_polishing = summary_polishing.sort_values('index')
summary_polishing = summary_polishing[['index', '1_V', '10_V','20_V', '100_V', '200_V', '800_V']]
summary_polishing.to_csv(f'{mainpath}/sum_polish-10mV.csv', index=False)'''