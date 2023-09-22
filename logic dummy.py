import random
import pytentiostats as pstat
import numpy as np
import random
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter
from scipy.signal import butter, sosfiltfilt


#%% # post-analysis alla gathered txt files
import glob, os, shutil

def fdtitle(string1, filename):
    flag = 0
    index = 0
    file1 = open(filename, "r")
    # Loop through the file line by line
    for line in file1:
        index += 1
        # checking string is present in line or not
        if string1 in line:
            flag = 1
            break
        # checking condition for string found or not
    if flag == 0:
        file1.close()
        print('String', string1, 'Not Found')
    else:
        file1.close()
        return index


def fdcompR(file):
    scan_idx=fdtitle('Comp R',file)
    with open(file, 'r') as fp:
        x = fp.readlines()[scan_idx-1]
        a = float(x.split()[-1])
    CompR = a
    return CompR

def remove_file(old_path, new_path, file):
    # print(old_path)
    # print(new_path)
    # print(filelist)
    src = os.path.join(old_path, file)
    dst = os.path.join(new_path, file)
    #print('src:', src)
    print('dst:', dst)
    shutil.copy(src, dst)
mainpath='C:\Data\preliminary\Autotest\\2mM_FeCN6_1M_KCl_Pt_rinsingwithB_False\\2023-04-20\\2023-04-20T13_09_40-pH_6.84'
records = pd.read_csv(f'{mainpath}/Records_of_optimal_Ru.csv')
os.chdir(mainpath)
os.mkdir('IR corrected')
for i in range(len(records)):
    os.chdir(mainpath)
    sc =records['Scan rates'].iloc[i]
    Ru_index = records['Ru_idx'].iloc[i]
    try:
        oldpath=glob.glob(f'*_{sc}_*')[0]
    except:
        oldpath = glob.glob(f'*_{int(sc)}_*')[0]
    os.chdir(oldpath)
    try:
        file_opt = glob.glob(f'*{i}{str(int(Ru_index)).zfill(3)}*.txt')[0]
    except:
        file_opt = glob.glob(f'*{str(int(Ru_index)).zfill(3)}*.txt')[0]
    remove_file(f'{mainpath}/{oldpath}', f'{mainpath}/IR corrected',file_opt)
    # plot single cv under different scan rates, should be ignored in the data processing
    '''os.chdir(mainpath)
    lists=[d for d in os.listdir(os.getcwd()) if os.path.isdir(d)]
    for list in lists[1:]:
        child_filepath=f'{mainpath}/{list}'
        os.chdir(child_filepath)
        sc = float(list.split('_V')[0].split('_')[-1])
        cv_data = glob.glob('*mVs*.txt')
        plt.figure(figsize=(6,6))
        #tables = pd.DataFrame(index=['E_c_p', 'E_a_p', 'deltaE', 'Oscillation'])
        #fig, axs = plt.subplots(2,5, layout="constrained", figsize=(14, 8))
        fig, axs = plt.subplots(2, 6, layout="constrained",figsize=(14,8))
        fig.suptitle(f"1 mM Ru(bpy)3Cl2 in 0.1 M H2SO4 \nCV at {list.split('_')[-2]} V/s", fontsize=20)
        for k, ax in enumerate(axs.flat):
            try:
                for i in range(len(cv_data)):
                    file = cv_data[i]
                    R = fdcompR(file)
                    data = pstat.LoadCV(file[:-4], folder=child_filepath, model='chi760e')
                    #c_2_E = data.E
                    #c_2_i = -data.i
                    c_2_E=data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
                    c_2_i=-data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
                    c_2_i1 = savgol_filter(c_2_i.reshape(-1), 101, 2).reshape(1, -1) # looks like savgol filter can do a good enough job
                    if sc > 10:
                        width = 1
                    else:
                        width = 2
                    if sc > 3:
                        sens_cv=1e-4
                    else:
                        sens_cv=1e-5
                    peaks, _ = find_peaks(c_2_i.reshape(-1),
                                          prominence=max(abs(np.min(c_2_i1) - np.max(c_2_i1)) / 200, sens_cv / 5),width=width)
                    E_c_p=c_2_E[c_2_i1.argmin()]
                    E_a_p=c_2_E[c_2_i1.argmax()]
                    delta_E= abs(E_a_p-E_c_p)
                    if len(peaks)>10:
                        osci=True
                    else:
                       osci=False
                    #tables.loc['E_c_p', k] = round(E_c_p, 3)
                    #tables.loc['E_a_p', k] = round(E_a_p, 3)
                    ##tables.loc['deltaE', k] = round(delta_E, 3)
                    #tables.loc['Oscillation',k] = osci
                    #tables.rename(columns={k: f'{R} Ohm'}, inplace=True)
                    #plt.figure(figsize=[4,3.5])
                    #plt.plot(c_2_E,c_2_i*1000)
                    #plt.plot(c_2_E[peaks], c_2_i[peaks]*1000, 'x', label='peak', c='r')
                    #plt.xlabel('$E$ vs Ag/AgCl / V ',fontsize=14)
                    #plt.ylabel('$i$ / mA', fontsize=14)
                    #ax.set_xlim(0.0, 0.05)
                    #ax.set_ylim(c_2_i[np.where(c_2_E==0.0)[0][0]][0]*0.1, c_2_i[np.where(c_2_E==0.55)[0][0]][0]*1.5)
                    #ax.set_xticks(fontsize=16)
                    #ax.set_yticks(fontsize=16)
                    plt.title(f'Ru={R} Ohm',fontsize=20)
                    #plt.legend()
                    plt.tight_layout()
                    plt.savefig(f'fullCycle-{file[:-4]}.png', dpi=200)
                    plt.show()
            except:
                ax.axes.xaxis.set_visible(False)
                ax.axes.yaxis.set_visible(False)
                print('Not enough data')
        #the_table = plt.table(cellText=tables.to_numpy(),rowLabels=tables.index.to_numpy(),colLabels=tables.columns.to_numpy(),loc='top')
    
        # Adjust layout to make room for the table:
        plt.subplots_adjust(left=0.2, bottom=0.2)
        plt.tight_layout()
        #plt.legend()
        plt.savefig(mainpath+ '/' +list + 'all-1.jpg', dpi=200)
        plt.show()
        plt.clf()
        #fig, ax = plt.subplots()
        # hide axes
        #fig.patch.set_visible(False)
        #ax.axis('off')
        #ax.axis('tight')
        #ax.table(cellText=tables.to_numpy(),rowLabels=tables.index.to_numpy(),colLabels=tables.columns.to_numpy(),loc='center')
        #plt.savefig(mainpath + '/' + list + '_table-1.jpg', dpi=400)
        plt.show()
        plt.clf()
        plt.close()
    '''
    # analyze the optimally compensated Ru
    # removing noise
os.chdir(f'{mainpath}/IR corrected')
cv_ = glob.glob('*mVs*.txt')
fig, axs = plt.subplots(2,4, layout="constrained",figsize=(16,10))
fig.suptitle(f"10 mM Ru(NH3)6Cl2 in 1 M KCl \nCV vs scan rates ", fontsize=20)
tables = pd.DataFrame(index=['E_c_p', 'E_a_p', 'deltaE', 'i_c_p', 'i_a_p'])
wholedata=pd.DataFrame()
whole_filt_data = pd.DataFrame()
for k, ax in enumerate(axs.flat):
    try:
        cv_data=cv_[k]
        data = pstat.LoadCV(cv_data[:-4], folder=os.getcwd(), model='chi760e')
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
        #ax.plot(x, filtered, label='FFT-Filtered', alpha=0.8)
        df1=pd.DataFrame({f'{int(cv_data.split("mV")[0].split("_")[-1])/1000} V/s':x.reshape(-1), 'i':filtered1.reshape(-1)})
        whole_filt_data = pd.concat([whole_filt_data, df1], axis=1)
        ax.plot(x, filtered1, label='Savgol-Filtered', alpha=0.8)
        ax.set_xlabel('$E$ vs Ag/AgCl / V', fontsize=16)
        ax.set_ylabel('$i$ / A', fontsize=16)
        ax.legend()
        ax.set_title(f'v={int(cv_data.split("mV")[0].split("_")[-1])/1000} V/s\nRu={cv_data.split(".")[0].split("_")[-1]}', fontsize=18)
        print(len(peaks))
    except:
        print('Not enough data')

plt.savefig('cycle2-v-2filters-1.jpg', dpi=200)
plt.show()
wholedata.to_csv(f'cycle2-orig-data-1.csv', index=False)
whole_filt_data.to_csv(f'cycle2-filted-data-1.csv', index=False)
#%% get features
import numpy as np
import pandas as pd
import matplotlib
from scipy.signal import savgol_filter
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression
#matplotlib.use('TkAgg')

class DATA_PROCESSOR:

    def __init__(self, filename, Concentration,d, st_point, alpha=0.5, paper_D = 6e-6):
        self.F = 96485
        self.C = Concentration # mol cm-3
        self.R = 8.314
        self.T = 298.15
        self.n = 1
        self.st_point = st_point
        self.A = np.pi * (d) ** 2 / 4  # platinum working electrode disk (Tokai) 2 mm in diameter, Glassy Carbon is 3 mm
        self.filename = filename
        self.file = self.read_file()
        self.peak_info = self.find_peaks()
        self.alpha = alpha
        self.reg = LinearRegression()
        self.Dr, self.Do = self.get_D()
        self.paperD = paper_D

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
            w = savgol_filter(current, 101, 2)
            i_a_p = np.argmax(w)
            i_c_p = np.argmin(w)
            i_a_p_ori = np.argmax(current)
            i_c_p_ori = np.argmin(current)
            e_a_p = voltage[i_a_p]
            e_c_p = voltage[i_c_p]
            e_a_p_orig = voltage[i_a_p_ori]
            e_c_p_orig = voltage[i_c_p_ori]
            if 0.04< abs(e_a_p_orig-e_c_p_orig) < abs(e_a_p-e_c_p):
                e_a_p = e_a_p_orig
                e_c_p = e_c_p_orig
            st=int(len(df1)/2)+self.st_point
            ed=st+60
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
            plt.figure(figsize=(4,4))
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
        #data = pd.read_csv('peakFeature-0125.csv')
        psi = (-0.6288 + 0.0021 * 1 * data['diff_E'] * 1000) / (1 - 0.017 * 1 * data['diff_E'] * 1000)
        data.loc[:, 'psi'] = psi
        data = data.sort_values('scan_rate')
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

    def get_kapp(self, assumption='diff', position=0):
        '''assumption=['same', 'paper', 'diff'], if same, we will assume Dr=Do=the value of Dr,
        if paper, we will use the value of D = 5e-6 cm2/s from PCP 2009, Constenin,
        if different, we will use Do and Dr get from R-S equation'''
        vs = (self.peak_info['scan_rate']) ** -0.5
        if assumption == 'same':
            term = ((self.Dr / self.Dr) ** (0.5-0.5*self.alpha)) * (np.pi * self.Dr * self.n * self.F / (self.R * self.T)) ** -0.5
        elif assumption == 'paper':
            D = self.paperD
            term = (( D / D) ** (0.5-0.5*self.alpha)) * (np.pi * D * self.n * self.F / (self.R * self.T)) ** -0.5
        else:
            term = ((self.Dr / self.Do) ** (0.5-0.5*self.alpha)) * (np.pi * self.Dr * self.n * self.F / (self.R * self.T)) ** -0.5
        y = self.peak_info['psi']
        self.reg.fit(vs[position:].to_numpy().reshape(-1, 1), y[position:].to_numpy().reshape(-1,1))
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

    def visualization_psi(self, note, position=0):

        X = (self.peak_info['scan_rate']) ** -0.5
        y = self.peak_info['psi']
        self.reg.fit(X.to_numpy().reshape(-1, 1)[position:, :], y.to_numpy().reshape(-1,1)[position:, :])
        X_test = np.linspace(np.min(X) * 0.9, np.max(X) * 1.1, 100)
        r_2 = round(self.reg.score(X.to_numpy().reshape(-1, 1)[position:, :], y.to_numpy().reshape(-1,1)[position:, :]), 4)
        y_pred = self.reg.predict(X_test.reshape(-1, 1))
        slope = self.reg.coef_[0][0]
        plt.scatter(X, y, color="black")
        plt.plot(X_test, y_pred, linewidth=3, label=f'slope:{format(slope, ".3e")} ,R2: {r_2}')
        plt.xlabel('Reciprocal of square root of scan rate (V^-0.5 s^0.5)')
        plt.ylabel('Psi')
        plt.legend()
        plt.tight_layout()
        plt.savefig(f'k_app-{note}-{position}.jpg', dpi=200)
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
os.chdir(f'{mainpath}\IR corrected')
files=glob.glob('cycle2-orig-data-1.csv')
df2 = pd.DataFrame(columns=['Condition', 'pH', 'kapp', 'Do', 'Dr', 'note'])
for k in ['same', 'paper', 'diff']:
    for file in files:
        #pH = float(file.split('pH')[-1].split('.')[0].replace('_', '.'))
        pH=1.0
        data = DATA_PROCESSOR(file,1e-6,d=0.3, st_point=50, alpha=0.5, paper_D=6.1e-6)
        #data.visualization_smoothing(note=f'{file[:-4]}-1128')
        data.visualization_Randle_S(note=f'{file[:-4]}-0.4-0319')
        data.visualization_psi(note=f'{file[:-4]}-0.4-0319-rmv-1',position=1)
        D_o = data.Do
        D_r = data.Dr
        kapp = data.get_kapp(assumption=k, position=1)
        data.peak_info.to_csv(f'{file[:-4]}-peakFeature-0319-1.csv', index=False)
        df2.loc[len(df2.index)] = [k, pH, kapp, D_o, D_r, k]
df2.to_csv(f'KappvspH-0319-1-0.5-1.csv')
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


#%% for BDDE
cv_ = glob.glob('BDD*buffer*.txt')
for i in range(len(cv_)):
        plt.figure(figsize=(4,4))
        cv_data = cv_[i]
        data = pstat.LoadCV(cv_data[:-4], folder=os.getcwd(), model='chi760e')
        x = data.E[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
        y = -data.i[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
        y_dens = y / (np.pi*0.36*0.36)
        # ax.plot(x[peaks], y[peaks], 'x', alpha=0.9, label='Noise')
        # ax.plot(x, filtered, label='FFT-Filtered', alpha=0.8)
        Ohm = int(cv_data.split('Ohm')[0].split('-')[-1])
        x_c = x.reshape(-1, 1)-y*Ohm
        plt.plot(x_c, y, alpha=0.8)
        plt.xlabel('$E$ vs Ag pseudo (V)', fontsize=16)
        plt.ylabel('$i$ (A/cm2)', fontsize=16)
        plt.ylim(-0.0001, 0.0005)
        plt.tight_layout()

        plt.savefig(f'{cv_data[:-4]}.png', dpi=200)
        plt.show()
