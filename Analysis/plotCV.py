import pytentiostats as pstat
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import savgol_filter, find_peaks
def plot_CV_with_peaks(data:pstat.LoadCV, peaks,fig_idx, savepath, savename):
    plt.figure(fig_idx)
    plt.plot(data.E, data.i)
    plt.scatter(data.E[peaks], data.i[peaks], marker='x', color='red')
    plt.xlabel('$E$ vs Ag/AgCl / V')
    plt.ylabel('$i$ / A')
    plt.tight_layout()
    plt.savefig(savepath+ '/' + savename + '.png')
    plt.clf()
    plt.close()

def Peak_est_during_measurement(data:pstat.LoadCV, scan_rate, sens_cv, step:int=1):
    c_2_E = data.E[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    c_2_i = -data.i[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    E_c_p = c_2_E[c_2_i.argmin()]
    E_a_p = c_2_E[c_2_i.argmax()]
    delta_E = abs(E_a_p - E_c_p)
    filteredc2i = savgol_filter(c_2_i.reshape(-1), 101, 2)
    if step == 1:
        sensitive_threshold=[50, 10, 50, 50]
    else:
        sensitive_threshold=[30,30,30,30]
    if scan_rate > 3:
        width = 1
    else:
        width = 2
    if scan_rate > 100:
        peaks, _ = find_peaks(c_2_i.reshape(-1),
                              prominence=max(abs(np.min(filteredc2i) - np.max(filteredc2i)) / sensitive_threshold[0], sens_cv / sensitive_threshold[1]),
                              width=width)
    else:
        peaks, _ = find_peaks(c_2_i.reshape(-1),
                              prominence=max(abs(np.min(filteredc2i) - np.max(filteredc2i)) /sensitive_threshold[2], sens_cv / sensitive_threshold[3]),
                              width=width)

    print(f'Peak separation: {delta_E}')
    print(f'peaks: {len(peaks)}')

    return delta_E, peaks, E_c_p, E_a_p



