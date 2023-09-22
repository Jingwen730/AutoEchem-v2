import glob, os
import shutil

import numpy as np
import pytentiostats as pstat
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter

#%%
# find peaks to examine any peaks
mainpath='C:/Data/IRcomp/12162022-Pt'
os.chdir(mainpath)
lists=[d for d in os.listdir(os.getcwd()) if os.path.isdir(d)]

for list in lists[1:]:
    child_filepath=f'C:\Data\IRcomp\\01162023-Pt-Ferro-1MKCl-trial1\IRcomp_3_V'
    os.chdir(child_filepath)
    cv_data = glob.glob('*mVs*.txt')
    for filename in cv_data:#'FeCN6_Pt_017_1000mVs_154 Ohm.txt'
        print(filename)
        sr=int(filename.split('mVs')[0].split('_')[-1])
        data = pstat.LoadCV(filename[:-4], folder=child_filepath, model='chi760e')
        c_2_E = data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        c_2_i = -data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        E_c_p = c_2_E[c_2_i.argmin()]
        E_a_p = c_2_E[c_2_i.argmax()]
        voltage = data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        current = -data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        filteredc2i = savgol_filter(c_2_i.reshape(-1), 101, 2)
        peaks, _ = find_peaks(-data.i.reshape(-1), prominence=max(abs(np.min(filteredc2i)-np.max(filteredc2i))/200, 1e-4/5)) #,width=2)
        prominences = peak_prominences(data.i.reshape(-1), peaks)[0]
        print(len(peaks))
        plt.figure(figsize=(4,3))
        plt.plot(c_2_E, c_2_i, label='data')

        plt.plot(data.E[peaks], -data.i[peaks], 'x', label='noise')
        plt.legend()
        plt.xlabel('$E$ / V vs Ag/AgCl')
        plt.ylabel('$i$ / A')
        plt.title(f'{round(sr/1000,1)} V/s Ru={filename.split("Ohm")[0].split("_")[-1]} Ohm')
        plt.tight_layout()
        plt.legend()
        #plt.savefig(f'C:\Data\IRcomp\\12162022-Pt\IR corrected\\findpeak-{sr}_prominence-0.2sensitivity.jpg', dpi=200)
        plt.show()
'''        plt.plot(voltage, current)
        plt.show()
        from scipy.fft import fft, fftfreq
        # Number of sample points
        N = len(voltage)
        # sample spacing
        T = 1/sr
        x = np.linspace(0.0, N * T, N, endpoint=True)  # time
        y = current.reshape(-1)
        y = np.sin(50.0 * 2.0 * np.pi * x) + 0.5 * np.sin(80.0 * 2.0 * np.pi * x)  # signal
        yf = fft(y)
        xf = fftfreq(N, T)[:N // 2]
        import matplotlib.pyplot as plt
        plt.plot(xf, 2.0 / N * np.abs(yf[0:N // 2]))
        plt.xlabel('Frequency (Hz)')
        plt.title(filename[:-4])
        plt.grid()
        plt.show()'''


#%% read peak currents for further kobs analysis
from scipy.signal import butter, sosfiltfilt
x=data.E
y=-data.i
sos=butter(50, 50, 'lp', fs=1000, output='sos')
filtered=sosfiltfilt(sos, y.reshape(-1))
plt.plot(x, y, label='raw data')
plt.plot(x, filtered, label='Low-pass filtered')
plt.title('Demo data from Zobell in PBS\nat 20V/s and 53 Ohm', fontsize=18)
plt.xlabel('$E$ / V vs Ag/AgCl', fontsize=18)
plt.ylabel('$i$ / A', fontsize=18)
plt.tight_layout()
plt.legend()
plt.savefig('demo of freqfilter.jpg', dpi=200)
plt.show()

# combine finding oscillations and cleaning noise


# read peak separations from cleaned data, and calculate kobs further
#%%

#%% FFT to examine any peaks, save for later
# Load the cyclic voltammetry data
from scipy.fft import fft, fftfreq
# Number of sample points
N = 600
# sample spacing
T = 1.0 / 800.0
x = np.linspace(0.0, N*T, N, endpoint=False)   # time
y = np.sin(50.0 * 2.0*np.pi*x) + 0.5*np.sin(80.0 * 2.0*np.pi*x)  # signal
yf = fft(y)
xf = fftfreq(N, T)[:N//2]
import matplotlib.pyplot as plt
plt.plot(xf, 2.0/N * np.abs(yf[0:N//2]))
plt.grid()
plt.show()
#%% find the well compensated CV profiles

import shutil
def remove_file(old_path, new_path, file):
    # print(old_path)
    # print(new_path)
    # print(filelist)
    src = os.path.join(old_path, file)
    dst = os.path.join(new_path, file)
    print('src:', src)
    print('dst:', dst)
    shutil.copy(src, dst)


mainpath='C:/Data/IRcomp/01062023-Pt-Ferro-1MKCl-trial2'
os.chdir(mainpath)
try:
    os.mkdir('IR corrected')
except:
    print('The txt path has existed.')
lists = [d for d in os.listdir(os.getcwd()) if os.path.isdir(d)]
for list in lists[1:]:
    child_filepath=f'{mainpath}/{list}'
    os.chdir(child_filepath)
    file = glob.glob('*mVs*.txt')[-2]
    old_path = os.getcwd()
    new_path = os.path.join(mainpath, 'IR corrected')
    remove_file(old_path, new_path, file)

#%% removing noise
from scipy.signal import butter, sosfiltfilt
mainpath='C:/Data/IRcomp/01132023-Pt-Ferro-1MKCl-trial2/manualSelection'
os.chdir(mainpath)
cv_ = glob.glob('*mVs*.txt')
fig, axs = plt.subplots(2,4, layout="constrained",figsize=(16,10))
fig.suptitle(f"Zobell solution in 0.1 M PBS buffer \nCV vs scan rates ", fontsize=20)
tables = pd.DataFrame(index=['E_c_p', 'E_a_p', 'deltaE', 'i_c_p', 'i_a_p'])
wholedata=pd.DataFrame()
for k, ax in enumerate(axs.flat):
    try:
        cv_data=cv_[k]
        data = pstat.LoadCV(cv_data[:-4], folder=mainpath, model='chi760e')
        x=data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        y=-data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        df=pd.DataFrame({f'{int(cv_data.split("mV")[0].split("_")[-1])/1000} V/s':x.reshape(-1), 'i':y.reshape(-1)})
        wholedata = pd.concat([wholedata, df], axis=1)
        peaks, _ = find_peaks(y.reshape(-1), prominence=1e-5)
        sos = butter(50, 50, 'lp', fs=1000, output='sos')
        filtered = sosfiltfilt(sos, y.reshape(-1))
        filtered1 = savgol_filter(y.reshape(-1), 101, 2)  # looks like savgol filter can do a good enough job
        ax.plot(x, y, label='Raw', alpha=0.7)
        #ax.plot(x[peaks], y[peaks], 'x', alpha=0.9, label='Noise')
        ax.plot(x, filtered, label='FFT-Filtered', alpha=0.8)
        ax.plot(x, filtered1, label='Savgol-Filtered', alpha=0.8)
        ax.set_xlabel('$E$ vs Ag/AgCl / V', fontsize=16)
        ax.set_ylabel('$i$ / A', fontsize=16)
        ax.legend()
        ax.set_title(f'v={int(cv_data.split("mV")[0].split("_")[-1])/1000} V/s\nRu={cv_data.split(".")[0].split("_")[-1]}', fontsize=18)
        print(len(peaks))
    except:
        print('Not enough data')

plt.savefig(mainpath + '/cycle2-v-2filters.jpg', dpi=200)
plt.show()
wholedata.to_csv(f'{mainpath}/cycle2-orig-data.csv', index=False)
#%% get features
import numpy as np
import pandas as pd
import matplotlib
from scipy.signal import savgol_filter
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression
#matplotlib.use('TkAgg')

class DATA_PROCESSOR:

    def __init__(self, filename, Concentration):
        self.F = 96485
        self.C = Concentration # mol cm-3
        self.R = 8.314
        self.T = 298.15
        self.n = 1
        self.A = np.pi * (0.2) ** 2 / 4  # platinum working electrode disk (Tokai) 2 mm in diameter,
        self.filename = filename
        self.file = self.read_file()
        self.peak_info = self.find_peaks()
        self.reg = LinearRegression()
        self.Dr, self.Do = self.get_D()

    def read_file(self):
        df = pd.read_csv(self.filename)
        return df

    def find_peaks(self):
        df = self.file.copy()
        scan_rates = []
        e_as = []
        e_cs = []
        i_as = []
        i_cs = []
        for i in range(int(len(df.columns) / 2)):
            scan_rate = float(df.columns[2 * i].replace(' V', 'V').split('V')[0])  # the unit is V/s
            df1= df.iloc[:, 2 * i:2 * i+2 ].dropna(axis=0, how='any').reset_index(drop=True)
            voltage = df1.iloc[:, 0]
            current = df1.iloc[:, 1]
            w = savgol_filter(-current, 101, 2)
            i_a_p = np.argmax(w)
            i_c_p = np.argmin(w)
            e_a_p = voltage[i_a_p]
            e_c_p = voltage[i_c_p]
            st=int(len(df1)/2)+150
            ed=st+100
            scan_rates = np.append(scan_rates, scan_rate)
            lig1=LinearRegression()
            lig1.fit(voltage[50:150].to_numpy().reshape(-1,1), w[50:150].reshape(-1,1))
            pred1=lig1.predict(voltage[:st].to_numpy().reshape(-1,1))
            bk_c_i=lig1.predict(e_c_p.reshape(-1,1))
            i_c = w[i_c_p]-bk_c_i
            lig2 = LinearRegression()
            lig2.fit(voltage[st:ed].to_numpy().reshape(-1, 1),w[st:ed].reshape(-1, 1))
            pred2=lig2.predict(voltage[st:].to_numpy().reshape(-1,1))
            bk_a_i = lig2.predict(e_a_p.reshape(-1,1))
            i_a = w[i_a_p]-bk_a_i
            e_as = np.append(e_as, e_a_p)
            e_cs = np.append(e_cs, e_c_p)
            i_as = np.append(i_as, i_a)
            i_cs = np.append(i_cs, i_c)
            plt.figure(figsize=(6,6))
            plt.plot(voltage, w)
            plt.plot(voltage[st:ed].to_numpy().reshape(-1, 1),w[st:ed].reshape(-1, 1), 'x')
            plt.plot(voltage[50:150].to_numpy().reshape(-1, 1), w[50:150].reshape(-1, 1), 'x')
            plt.plot(voltage[:st].to_numpy().reshape(-1, 1), pred1,label='cathodic background')
            plt.plot(voltage[st:].to_numpy().reshape(-1, 1),pred2, label='anodic background')
            plt.legend()
            plt.xlabel('$E$ vs Ag/AgCl / V',fontsize=18)
            plt.ylabel('$i$ / A', fontsize=18)
            plt.title(f'Background current correction \n at {scan_rate} V/s', fontsize=20)
            plt.tight_layout()
            plt.savefig(f'bk-correct-{scan_rate}_Vs.jpg', dpi=200)
            plt.clf()
            plt.close()

        data = pd.DataFrame(
            {'scan_rate': scan_rates, 'E_a': e_as, 'E_c': e_cs, 'diff_E': abs(e_as - e_cs), 'I_a': i_as, 'I_c': i_cs})
        psi = (-0.6288 + 0.0021 * 1 * data['diff_E'] * 1000) / (1 - 0.017 * 1 * data['diff_E'] * 1000)
        data.loc[:, 'psi'] = psi
        return data

    def get_D(self):
        """Using Randle Sevick equation: i=0.4463*n*F*A*c*(n*F*v*D/(RT))**0.5, Units: i:A, A: cm2, D: cm2/s, C: mol/cm3, v: V/s"""
        X = (self.peak_info['scan_rate']) ** 0.5
        y_a = self.peak_info['I_a']
        y_c = self.peak_info['I_c']
        self.reg.fit(X.to_numpy().reshape(-1, 1), y_a.to_numpy().reshape(-1, 1))
        slope_r = self.reg.coef_[0][0]
        D_r = (slope_r / (0.4463 * self.n * self.F * self.A * self.C)) ** 2 * self.R * self.T / (self.n * self.F)
        self.reg.fit(X.to_numpy().reshape(-1, 1), y_c.to_numpy().reshape(-1, 1))
        slope_o = self.reg.coef_[0][0]
        D_o = (slope_o / (0.4463 * self.n * self.F * self.A * self.C)) ** 2 * self.R * self.T / (self.n * self.F)

        return D_r, D_o

    def get_kapp(self, assumption='diff'):
        '''assumption=['same', 'paper', 'diff'], if same, we will assume Dr=Do=the value of Dr,
        if paper, we will use the value of D = 5e-6 cm2/s from PCP 2009, Constenin,
        if different, we will use Do and Dr get from R-S equation'''
        vs = (self.peak_info['scan_rate']) ** -0.5
        if assumption == 'same':
            term = ((self.Dr / self.Dr) ** 0.25) * (np.pi * self.Dr * self.n * self.F / (self.R * self.T)) ** -0.5
        elif assumption == 'paper':
            D = 7.3e-6
            term = (( D / D) ** 0.25) * (np.pi * D * self.n * self.F / (self.R * self.T)) ** -0.5
        else:
            term = ((self.Dr / self.Do) ** 0.25) * (np.pi * self.Dr * self.n * self.F / (self.R * self.T)) ** -0.5
        y = self.peak_info['psi']
        self.reg.fit(vs[3:].to_numpy().reshape(-1, 1), y[3:].to_numpy().reshape(-1,1))
        slope = self.reg.coef_[0][0]
        if slope<0:
            self.reg.fit(vs.to_numpy().reshape(-1, 1)[1:, :], y.to_numpy().reshape(-1, 1)[1:, :])
        k0 = self.reg.coef_[0][0] / term
        return k0

    def visualization_smoothing(self, note='pH1_05'):
        df = self.file.copy()
        fig, axs = plt.subplots(1, 2, figsize=(12, 6), sharey='all')
        for i in range(int(len(df.columns) / 2)):
            scan_rate = float(df.columns[2 * i].replace(' V', 'V').split('V')[0])  # the unit is V/s
            df1= df.iloc[:, 2 * i:2 * i+2 ].dropna(axis=0, how='any').reset_index(drop=True)
            voltage = df1.iloc[:, 0]
            current = df1.iloc[:, 1]
            w = savgol_filter(current, 101, 2)
            axs[0].plot(voltage, current, label=f'{round(scan_rate,2)} V/s')
            axs[1].plot(voltage, w, label=f'{round(scan_rate,2)} V/s')
        axs[0].set(title='Raw CV data')
        axs[1].set(title='Smoothed by Savitzky-Golay method')
        axs[0].set_xlabel('Potential vs SCE (V)')
        axs[1].set_xlabel('Potential vs SCE (V)')
        axs[0].set_ylabel('Current/sqrt(v) (A s^1/2 V^-1/2)')
        axs[0].legend()
        axs[1].legend()
        axs[0].invert_yaxis()
        axs[1].invert_yaxis()
        fig.suptitle('Raw and Smoothed CV data')
        plt.tight_layout()
        plt.savefig(f'Smoothed-data-{note}.jpg', dpi=200)
        plt.clf()

    def visualization_Randle_S(self, note):
        df = self.file.copy()
        X = (self.peak_info['scan_rate']) ** 0.5
        y_a = self.peak_info['I_a']
        y_c = self.peak_info['I_c']
        for y in [y_a, y_c]:
            X_test = np.linspace(np.min(X) * 0.9, np.max(X) * 1.1, 100)
            self.reg.fit(X.to_numpy().reshape(-1, 1), y.to_numpy().reshape(-1, 1))
            r_2 = round(self.reg.score(X.to_numpy().reshape(-1, 1), y.to_numpy().reshape(-1, 1)), 4)
            y_pred = self.reg.predict(X_test.reshape(-1, 1))
            slope = self.reg.coef_[0][0]
            d = (slope / (0.4463 * self.n * self.F * self.A * self.C)) ** 2 * self.R * self.T / (self.n * self.F)
            d = format(d, ".3e")
            plt.scatter(X, y, color="black")
            plt.plot(X_test, y_pred, linewidth=3, label=f'D: {d} cm2/s, R2: {r_2}')
        plt.xlabel('Square root of scan rate (V^0.5 s^-0.5)')
        plt.ylabel('Peak Current (A)')
        plt.legend()
        plt.tight_layout()
        plt.savefig(f'R-S-equation-{note}.jpg', dpi=200)
        plt.clf()

    def visualization_psi(self, note):
        X = (self.peak_info['scan_rate']) ** -0.5
        y = self.peak_info['psi']
        self.reg.fit(X.to_numpy().reshape(-1, 1), y.to_numpy().reshape(-1,1))
        X_test = np.linspace(np.min(X) * 0.9, np.max(X) * 1.1, 100)
        r_2 = round(self.reg.score(X.to_numpy().reshape(-1, 1), y.to_numpy().reshape(-1,1)), 4)
        y_pred = self.reg.predict(X_test.reshape(-1, 1))
        slope = self.reg.coef_[0][0]
        plt.scatter(X, y, color="black")
        plt.plot(X_test, y_pred, linewidth=3, label=f'slope:{format(slope, ".3e")} ,R2: {r_2}')
        if slope<0:
            self.reg.fit(X.to_numpy().reshape(-1, 1)[1:, :], y.to_numpy().reshape(-1, 1)[1:, :])
            y_pred1 = self.reg.predict(X_test.reshape(-1, 1))
            slope1 = self.reg.coef_[0][0]
            r_21= round(self.reg.score(X.to_numpy().reshape(-1, 1)[1:, :], y.to_numpy().reshape(-1,1)[1:, :]), 4)
            plt.plot(X_test, y_pred1, linewidth=3, label=f'slope:{format(slope1, ".3e")} ,R2: {r_21}')
        plt.xlabel('Reciprocal of square root of scan rate (V^-0.5 s^0.5)')
        plt.ylabel('Psi')
        plt.legend()
        plt.tight_layout()
        plt.savefig(f'k_app-{note}.jpg', dpi=200)
        plt.clf()


#%%
import numpy as np
import pandas as pd
import matplotlib
from scipy.signal import savgol_filter
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression
#matplotlib.use('TkAgg')
import glob, os
os.chdir('C:/Data/IRcomp/01132023-Pt-Ferro-1MKCl-trial2/manualSelection')
files=glob.glob('cycle2-orig-data.csv')
for k in ['same', 'paper', 'diff']:
    df2 = pd.DataFrame(columns=['pH', 'kapp', 'Do', 'Dr', 'note'])
    for file in files:
        #pH = float(file.split('pH')[-1].split('.')[0].replace('_', '.'))
        pH=7.45
        data = DATA_PROCESSOR(file,0.00002)
        #data.visualization_smoothing(note=f'{file[:-4]}-1128')
        data.visualization_Randle_S(note=f'{file[:-4]}-1217-2')
        data.visualization_psi(note=f'{file[:-4]}-1217-2')
        D_o = data.Do
        D_r = data.Dr
        kapp = data.get_kapp(assumption=k)
        data.peak_info.to_csv(f'{file[-4]}-peakFeature-2.csv', index=False)
        df2.loc[len(df2.index)] = [pH, kapp, D_o, D_r, k]
    df2.to_csv(f'KappvspH_{k}_D-1217-4.csv')
df2.loc[:,'logkapp'] = np.log10(df2['kapp'])
plt.scatter(df2['pH'], df2['logkapp'], alpha=0.8, c='red',s=20)
plt.xlabel("pH", fontsize=16)
plt.xlim([0,14])
plt.ylim([-3,0.5])
plt.ylabel('log10_kapp',fontsize=16)
plt.show()

#%% trumpet plot:

plt.figure(figsize=(4,4))
plt.scatter(np.log10(data.peak_info.scan_rate), data.peak_info.E_a, label='Anodic', s=24)
plt.scatter(np.log10(data.peak_info.scan_rate), data.peak_info.E_c, label='Cathodic', s=24)

plt.title('Trumpet plot', fontsize=18)
plt.xlabel('log(Scan rate (V/s))', fontsize=16)
plt.ylabel('Peak potentials vs Ag/AgCl (V)',fontsize=16)
plt.tight_layout()
plt.legend()
plt.savefig('Zobell Trumpet Plot.jpg', dpi=200)
plt.show()

import numpy as np
def trunc(values, decs=0):
    return np.trunc(values*10**decs)/(10**decs)
table1=trunc(data.peak_info.iloc[:,:4].to_numpy(), 3)
fig, ax = plt.subplots(figsize=(8,8))
# hide axes
fig.patch.set_visible(False)
ax.axis('off')
ax.axis('tight')
ax.table(cellText=table1,rowLabels=data.peak_info.index.to_numpy(),colLabels=data.peak_info.columns.to_numpy(),loc='center')
plt.savefig('Trumpet-table.jpg', dpi=400)
plt.show()

#%% manually remove outliers
df = pd.read_csv('C:\Data\IRcomp\\01062023-Pt-Ferro-1MKCl-trial2\IR corrected\peakFeature-2.csv')
X = (df['scan_rate']) ** -0.5
y = df['psi']
reg = LinearRegression()
position=3
reg.fit(X.to_numpy().reshape(-1, 1)[position:, :], y.to_numpy().reshape(-1, 1)[position:, :])
X_test = np.linspace(np.min(X) * 0.9, np.max(X) * 1.1, 100)
r_2 = round(reg.score(X.to_numpy().reshape(-1, 1)[position:, :], y.to_numpy().reshape(-1, 1)[position:, :]), 4)
y_pred = reg.predict(X_test.reshape(-1, 1))
slope = reg.coef_[0][0]
plt.figure(figsize=[5,4])
plt.scatter(X[position:], y[position:], s=50, facecolors='none', edgecolors='r')
plt.scatter(X[:position], y[:position], s=50, facecolors='none', edgecolors='black',label='Outlier')
plt.plot(X_test, y_pred, linewidth=3, label=f'slope:{format(slope, ".3e")} ,R2: {r_2}')
plt.xlabel('Reciprocal of square root of scan rate (V^-0.5 s^0.5)')
plt.ylabel('Psi',fontsize=16)
plt.legend(fontsize=13)
plt.tight_layout()
plt.savefig('C:\Data\IRcomp\\01062023-Pt-Ferro-1MKCl-trial2\IR corrected\kineticrate.jpg', dpi=200)
plt.show()
#%%
