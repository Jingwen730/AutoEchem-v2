import glob
import os
from sklearn.linear_model import LinearRegression
import pytentiostats as pstat
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from decimal import Decimal
from Analysis.kobs import *
import matplotlib
from collections import defaultdict
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter
plt.rcParams["figure.figsize"] = (5, 4)
#%%

def find_peaks_highest_prominence(y, num=None):
    peaks, _ = find_peaks(y)
    # Calculate the prominences of the peaks
    prominences = peak_prominences(y, peaks)[0]
    # Create a list of peak indices sorted by prominence
    sorted_peak_indices = np.argsort(prominences)[::-1]
    # Select the two peaks with the largest prominences
    if num:
        top_peak_indices = sorted_peak_indices[:num]
    else:
        top_peak_indices = sorted_peak_indices
    # Get the prominence values of the top two peaks
    top_prominences = prominences[top_peak_indices]
    # Get the corresponding x-values for the top two peaks
    x_top_peaks = peaks[top_peak_indices]
    return x_top_peaks, top_prominences

# read the redox against scan rate for each pH
def find_redox(filename, filepath, event_num=2, sr=None):

    data = pstat.LoadCV(filename, folder=filepath, model='chi760e')
    voltage = data.E[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    current = data.i[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    x_1 = voltage[:np.argmin(voltage)]
    x_2 = voltage[np.argmin(voltage):]
    filtered1 = savgol_filter(current.reshape(-1), 101, 2)  # looks like savgol filter can do a good enough job
    y_2 = filtered1[np.argmin(voltage):]
    y_1 = filtered1[:np.argmin(voltage)]
    background_c = (y_1[0] - y_1[-1]) / (x_1[0] - x_1[-1]) * (x_1 - x_1[0]) + y_1[0]
    background_a = (y_2[0] - y_2[-1]) / (x_2[0] - x_2[-1]) * (x_2 - x_2[0]) + y_2[0]
    p_c, c = find_peaks_highest_prominence(-y_1)
    x_1_s = x_1[p_c]
    x_1_s = x_1_s[x_1_s>=x_1[p_c][0]]
    p_a, a = find_peaks_highest_prominence(y_2,event_num)
    #p_c, c = find_peaks(-y_1+background_c, width=20)#, prominence=abs(min(y_1)-max(y_1))/50)
    #p_a, a = find_peaks(y_2, width=20) #,distance=100) #, prominence=abs(min(y_2)-max(y_2))/50)
    p_c_i=y_1[p_c]
    p_a_i=y_2[p_a]
    x_1_elist=x_1_s[:2]
    #plt.plot(voltage, current)
    plt.plot(sorted(x_1_elist, reverse=True), y_1[np.where(np.isin(x_1, x_1_elist))], 'x') #, label=sorted(x_1[p_c].tolist()))
    if sr:
        plt.plot(voltage, filtered1 , label=f'{sr} V/s')
    else:
        plt.plot(voltage, filtered1 , label=f'{sr} V/s')
    plt.plot(x_2[p_a], y_2[p_a], 'x') #, label=sorted(x_2[p_a].tolist()))
    #plt.plot(x_2, y_2)
    plt.xlabel('E vs Ag/AgCl (V)')
    plt.ylabel('i (A)')
    print(x_1_elist)
    print(x_2[p_a])
    plt.legend()
    plt.tight_layout()

    if event_num==1:
            return x_1[p_c][0], x_2[p_a][0], abs(x_1[p_c][0]-x_2[p_a][0])
    elif event_num==2:
        if min(x_2[p_a])<max(x_1_elist) < max(x_2[p_a]):
            return min(x_1_elist), min(x_2[p_a]),abs(min(x_1_elist)-min(x_2[p_a])), max(x_1_elist), max(x_2[p_a]), abs(max(x_1_elist)-max(x_2[p_a]))
        else:
            return max(x_1_elist), min(x_2[p_a]), abs(max(x_1_elist) - min(x_2[p_a])), max(x_1_elist), max(x_2[p_a]), abs(
                max(x_1_elist) - max(x_2[p_a]))

    else:
        print('This script cannot deal with more than two events for now.')



def plot_linear_fitting(X, psi, line_X, line_y_ransac, slope, r_2, term, fitting_name):
    plt.figure()
    plt.scatter(X.to_numpy(), psi.to_numpy(), color="green", marker=".", s=50)
    plt.plot(line_X, line_y_ransac, color="red", linewidth=3,
             label=f'slope:{format(slope, ".3e")} ,R2: {r_2}\nkobs={format(slope / term, ".3e")} cm/s', alpha=0.5)
    plt.xlabel('Reciprocal of square root of scan rate (V^-0.5 s^0.5)')
    plt.ylabel('Psi')
    plt.xlim([0,5])
    plt.ylim([0, max(line_y_ransac)*1.1])
    plt.title(fitting_name)
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'{fitting_name}.jpg', dpi=200)
    plt.savefig(f'{fitting_name}.svg', format='svg', dpi=200)
    plt.clf()


def trumpet_plot(scan_rate, Ea, Ec, trumpet_name):
    plt.figure()

    plt.scatter(np.log10(scan_rate.to_numpy().astype('float64')), Ec)
    plt.scatter(np.log10(scan_rate.to_numpy().astype('float64')), Ea)
    plt.xlabel('Square root of scan rate (V^0.5 s^-0.5)')
    plt.ylabel('E vs Ag/AgCl (V)')
    plt.title(f'{trumpet_name}')
    plt.tight_layout()
    plt.savefig(f'{trumpet_name}.jpg', dpi=200)
    plt.savefig(f'{trumpet_name}.svg', format='svg', dpi=200)
    plt.clf()

#%%
columns=['pH','scan_rate', 'E_c_1', 'E_a_1', 'delE1','E_c_2', 'E_a_2', 'delE2']
df = pd.DataFrame(columns=columns)

filepath_main='C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.2MR-Bbuffer\\2023-09-15'
os.chdir(filepath_main)
paths =[i for i in os.listdir() if os.path.isdir(i)][:-1]
for filepath in paths:
    os.chdir(f"{filepath_main}/{filepath}")
    pH = float(filepath.split('pH_')[1].split('_')[0])
    sub_scans=[i for i in os.listdir() if os.path.isdir(i)]
    plt.figure()
    for sub_scan in sub_scans[:4]:
        pathway_now=f"{filepath_main}/{filepath}/{sub_scan}"
        os.chdir(pathway_now)
        txt_file = glob.glob("*Ohm*.txt")
        for file in txt_file:
            filename=file[:-4]
            find_redox(filename, pathway_now, 2)
            df.loc[len(df.index), ['pH', 'scan_rate']] = [pH, int(filename.split('mV')[0].split('_')[-1])/1000]
            try:
                df.loc[len(df.index)-1, columns[2:]] = find_redox(filename, pathway_now,2)
            except Exception as e:
                print(e)
                print('Manual inspection needed')
    plt.title(f'pH: {pH}')
    plt.savefig(f"{filepath_main}/pH{pH}-lastscan-new.png")
    plt.clf()
df = df.sort_values(by=['pH','scan_rate']).copy()
df.to_csv(f'{filepath_main}/sum-allpH_allv-1009-1.csv', index=False)
#df = pd.read_csv(f'{filepath_main}/sum-allpH_allv-0918.csv')

#%% deal with the summarized data
from sklearn.linear_model import  LinearRegression
df_slow = df.iloc[np.where(df.scan_rate==0.05)]
df_slow=df_slow.drop([37])
df_slow = df_slow.sort_values(by='pH')
pH=df_slow.pH
E1 = (df_slow.E_c_1+df_slow.E_a_1)/2
E2 = (df_slow.E_c_2+df_slow.E_a_2)/2
lig = LinearRegression()
lig.fit(pH.sort_values()[:-2].to_numpy().reshape(-1,1),E1[:-2].to_numpy().reshape(-1,1) )
E1_pred=lig.predict(pH.sort_values()[:-2].to_numpy().reshape(-1,1))
lig.coef_
plt.scatter(pH, E1, s=50, marker='x',label='Os(II)/(III)')
plt.plot(pH.sort_values()[:-2], E1_pred,c='black', label=f'slope: {round(abs(lig.coef_[0][0]*1000))}mV/pH', alpha=0.5)
lig.fit(pH.sort_values().to_numpy().reshape(-1,1),E2.to_numpy().reshape(-1,1) )
E2_pred=lig.predict(pH.sort_values().to_numpy().reshape(-1,1))
lig.coef_
plt.scatter(pH, E2, s=50, marker='x',label='Os(III)/(IV)')
plt.plot(pH.sort_values(), E2_pred,c='black', label=f'slope: {round(abs(lig.coef_[0][0]*1000))}mV/pH',alpha=0.5)
plt.ylim([-0.2, 0.8])
plt.xlim([1, 12])
plt.xlabel('pH')
plt.ylabel('Redox potential vs Ag/AgCl (V)')
plt.legend()
plt.title('Variation of the apparent standard potential with pH')
plt.tight_layout()
plt.savefig(f'{filepath_main}/E-pH.png',dpi=200)
plt.savefig(f'{filepath_main}/E-pH.svg', format='svg',dpi=200)
plt.show()




#%% Empirical linear fitting for kinetics
# test
# linear_fitting(df['scan_rate'], df['delE2'], 5e-6, df['E_a_2'],df['E_c_2'],'Os-iiitoiv-linear-fitting-pH1.3', 'Os-iiitoiv-trumpet-plot-pH1.3')
def linear_fitting(scan_rate, delta_E, D, Ea, Ec, fitting_name, trumpet_name):
    X = (scan_rate) ** -0.5
    n=1
    F=98485
    R=8.314
    T=298.15
    paperDr=D
    paperDo=D
    alpha=0.5
    psi1 = (-0.6288 + 0.0021 * n * delta_E* 1000) / (1 - 0.017 * n* delta_E* 1000)
    psi2 = 2.18 * ((1 - 0.5) / np.pi) ** 0.5 * np.exp(-(1 - 0.5) ** 2 * (F / (R * T)) * n *delta_E.to_numpy().astype('float64'))
    psi = np.maximum(psi1, psi2)
    plt.plot(X, psi, '.')
    lig = LinearRegression(fit_intercept=False)
    lig.fit(X.to_numpy().reshape(-1, 1), psi.to_numpy().reshape(-1, 1))
    r_2 = round(lig.score(X.to_numpy().reshape(-1, 1), psi.to_numpy().reshape(-1, 1)),4)
    slope = lig.coef_[0][0]
    line_X = np.linspace(0, 1.2 * X.max(), 10)[:, np.newaxis]
    line_y_ransac = lig.predict(line_X)
    term = ((paperDr / paperDo) ** (0.5 - 0.5 * alpha)) * (
            np.pi * paperDr * n * F / (R * T)) ** -0.5
    plot_linear_fitting(X, psi, line_X, line_y_ransac, slope, r_2, term, fitting_name)
    trumpet_plot(scan_rate, Ea, Ec, trumpet_name)
    return slope/term
k_list=[]
os.chdir(filepath_main)
for pH_test in np.unique(df.pH)[:9]:
    df_selected_pH = df[df.pH==pH_test]

    k=linear_fitting(scan_rate=df_selected_pH.scan_rate,delta_E=df_selected_pH.delE2, D=5e-6, Ea=df_selected_pH.E_a_2,
                   Ec=df_selected_pH.E_c_2, fitting_name=f'Os-iiitoiv-linear-fitting-pH-{pH_test}', trumpet_name=f'Os-iiitoiv-trumpet_plot-pH-{pH_test}')
    k_list = np.append(k_list, k)

plt.scatter(np.unique(df.pH)[:9], np.log10(k_list),s=50)
plt.xlabel('pH')
plt.ylabel('log10(kobs/(cm/s))')
plt.title('kinetics vs pH using emprical linear fitting')
plt.ylim([-5, -2.5])
plt.savefig('lin_fitting-0918-through0.png',dpi=300)
plt.savefig('lin_fitting-0918-through0.svg',format='svg',dpi=300)
plt.show()
#%% visualization of the shift of CV shapes at 0.05 V/s
plt.figure(figsize=(8,5))
os.chdir(filepath_main)
paths =[i for i in os.listdir() if os.path.isdir(i)]
colors = plt.cm.rainbow(np.linspace(0,1,len(paths)))
pH_list= [float(i.split('pH_')[1].split('_')[0]) for i in paths]
pH_list.sort()
for filepath in paths:
    os.chdir(f"{filepath_main}/{filepath}")
    pH = float(filepath.split('pH_')[1].split('_')[0])
    color_idx=[i for i,x in enumerate(pH_list) if x==pH]
    sub_scans=[i for i in os.listdir() if os.path.isdir(i)]
    sub_scan=sub_scans[0]
    pathway_now=f"{filepath_main}/{filepath}/{sub_scan}"
    os.chdir(pathway_now)
    txt_file = glob.glob("*Ohm*.txt")
    data = pstat.LoadCV(txt_file[0][:-4], folder=f"{filepath_main}/{filepath}/{sub_scan}", model='chi760e')
    x = data.E[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
    y = data.i[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]

    w=savgol_filter(y.reshape(-1), 101, 3)
    plt.plot(x, w, label=pH, color=colors[color_idx])
plt.legend()
plt.xlabel('E vs Ag/AgCl (V)')
plt.ylabel('i (A)')
plt.title('Variation of cyclic voltammograms with pH')
plt.tight_layout()
plt.savefig(f'{filepath_main}/CV-pH-thermo1.png', dpi=300)
plt.savefig(f'{filepath_main}/CV-pH-thermo1.svg',format='svg', dpi=300)
plt.show()
#%%


X = (df.scan_rate) ** -0.5
n = 1
F = 98485
R = 8.314
T = 298.15
delta_E=df.delE2
alpha = 0.5
psi1 = (-0.6288 + 0.0021 * n * delta_E * 1000) / (1 - 0.017 * n * delta_E * 1000)
psi2 = 2.18 * ((1 - 0.5) / np.pi) ** 0.5 * np.exp(
    -(1 - 0.5) ** 2 * (F / (R * T)) * n * delta_E.to_numpy().astype('float64'))
psi = np.maximum(psi1, psi2)
df['psi2'] = psi
plt.figure(figsize=(6,4))
df_acid=df[df.pH<8].copy()
for pH in np.unique(df_acid.pH):
    plt.scatter((df_acid[df_acid.pH==pH].scan_rate) ** -0.5, df_acid[df_acid.pH==pH].psi2, label=pH)
plt.legend(bbox_to_anchor=(1.05, 1.0), loc='upper left')
plt.xlabel('Reciprocal of square root of scan rate (V^-0.5 s^0.5)')
plt.ylabel('Psi')
plt.title('Variation of kinetics with pH')
plt.tight_layout()
plt.savefig(f'{filepath_main}/kobs-pHall.png', dpi=300)
plt.savefig(f'{filepath_main}/kobs-pHall.svg',format='svg', dpi=300)
plt.show()

#%% trumpet_fitting using softpotato's simulation cheatsheet, and then find the closest k based on residuals and MSE, etc
df_Es_cheatsheet = pd.read_csv(f'C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.2MR-Bbuffer\\2023-09-15\\trumpet_fitting/cheatsheet-delE2.csv')
k_list1=[]
for pH in df.pH.unique()[:7]:
    df_selected_pH = df[df.pH==pH].copy()
    residuals = np.zeros(len(df_Es_cheatsheet))
    mse =  np.zeros(len(df_Es_cheatsheet))
    for idx in  range(len(df_Es_cheatsheet)):
        #ea2_list=df_selected_pH.E_a_2.to_numpy()-(df_selected_pH.E_a_2.iloc[0]+df_selected_pH.E_c_2.iloc[0])/2 # half trumpet plot
        #df_selected_pH.delE2.to_numpy()
        residuals[idx] = sum([abs(df_selected_pH.delE2.iloc[i]- df_Es_cheatsheet.iloc[idx,i]) for i in range(4)])
        mse[idx] = np.sum((df_selected_pH.delE2.to_numpy()-df_Es_cheatsheet.iloc[idx, :4])**2) / len(df_selected_pH.delE2.to_numpy())
    k_opt = (df_Es_cheatsheet.iloc[residuals.argmin(), 4] + df_Es_cheatsheet.iloc[mse.argmin(), 4])/2
    k_list1=np.append(k_list1, k_opt)

#plt.scatter(df.pH.unique()[:9], np.log10(k_list), label='Linear fitting', marker='.',s=100)
plt.scatter(df.pH.unique()[:7],np.log10(k_list1), label='Trumpet fitting', marker='x', s=100)
plt.legend()
plt.xlabel('pH')
plt.ylabel('log10(kobs/(cm/s))')
plt.title('kinetics vs pH')
plt.ylim([-5, -2.5])
plt.savefig('wholetrumpet-1009.png',dpi=300)
plt.savefig('wholetrumpet-1009.svg',format='svg',dpi=300)
plt.show()
#%%
df_summ = pd.DataFrame({'pH':df.pH.unique()[:7], 'k_trump':k_list1})
df_summ.to_csv(f'{filepath_main}/summary_k_vs_pH-1009-wholetrumpet.csv', index=False)

#%% comparing with previous results
#new method
df_trial2_whole=pd.read_csv(('C:\Data\preliminary\Os complex\parent\\1.4mMOs_1mmGC_0.1MR-Bbuffer_pH\\2023-10-06\summary_k_vs_pH-1009-wholetrumpet.csv'))
df_trial2_half=pd.read_csv(('C:\Data\preliminary\Os complex\parent\\1.4mMOs_1mmGC_0.1MR-Bbuffer_pH\\2023-10-06\summary_k_vs_pH-1009-halftrumpet.csv'))
df_trial1_whole=pd.read_csv('C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.2MR-Bbuffer\\2023-09-15\summary_k_vs_pH-1009-wholetrumpet.csv')
df_trial1_half =pd.read_csv('C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.2MR-Bbuffer\\2023-09-15\summary_k_vs_pH-1009-halftrumpet.csv')
# old method
df_sum1=pd.read_csv(('C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.2MR-Bbuffer\\2023-09-15\summary_k_vs_pH.csv'))
df_cyrille=pd.read_csv("G:\Other computers\My Laptop for COMSOL\Jingwen\PCET\Cyrille's data\Kobs-pH--redox2.csv")
plt.figure(figsize=(5, 4.5))
plt.scatter(df_trial2_half.pH, np.log10(df_trial2_half.k_trump.to_numpy()), label='10052023trial2, half trumpet', marker='x',s=50)
plt.scatter(df_trial1_half.pH, np.log10(df_trial1_half.k_trump.to_numpy()), label='09152023trial1, half trumpet', marker='x',s=50)
#plt.scatter(df_trial2_whole.pH, np.log10(df_trial2_whole.k_trump.to_numpy()), label='10052023trial2, full trumpet', marker='.',s=100)
#plt.scatter(df_trial1_whole.pH, np.log10(df_trial1_whole.k_trump.to_numpy()), label='09152023trial1, full trumpet', marker='.',s=100)
#plt.scatter(df_sum1.pH.unique(),np.log10(df_sum1.k_trump.to_numpy()), label='09152023trial1', marker='o', s=50)
plt.scatter(df_cyrille.pH,df_cyrille.logkobs, label='Cyrille', marker='x', s=50)
plt.plot([3,7], [-3 ,-5])
plt.legend()
plt.xlabel('pH')
plt.ylabel('log10(kobs/(cm/s))')
plt.title('kinetics vs pH')
plt.ylim([-5, -2.5])
plt.xlim([2, 7])
plt.tight_layout()
plt.savefig('comparing_all_results_halftrump.png',dpi=300)
plt.savefig('comparing_all_results_halftrump.svg',format='svg',dpi=300)
plt.show()