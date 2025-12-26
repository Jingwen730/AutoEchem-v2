import glob, os
import shutil
from sklearn.linear_model import LinearRegression, RANSACRegressor
import numpy as np
import pytentiostats as pstat
import pandas as pd
import matplotlib.pyplot as plt
from decimal import Decimal
import matplotlib
from collections import defaultdict

plt.rcParams["figure.figsize"] = (5, 4)
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter


# %% # post-analysis alla gathered txt files

def maximizeTheFirstArray(A, B, n):
    temp1 = A.copy()
    temp2 = B.copy()
    temp1.sort(reverse=True)
    temp2.sort(reverse=True)
    m = defaultdict(int)
    i = 0
    j = 0
    while (len(m) < n):
        if (temp1[i] >= temp2[j]):
            m[temp1[i]] += 1
            i += 1
        else:
            m[temp2[j]] += 1
            j += 1
    res = []
    for i in range(n):
        if (A[i] in m):
            res.append(A[i])
    for i in range(n):
        if (B[i] in m and m[B[i]] == 1):
            res.append(B[i])
    return res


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
    scan_idx = fdtitle('Comp R', file)
    with open(file, 'r') as fp:
        x = fp.readlines()[scan_idx - 1]
        a = float(x.split()[-1])
    CompR = a
    return CompR


def remove_file(old_path, new_path, file):
    # print(old_path)
    # print(new_path)
    # print(filelist)
    src = os.path.join(old_path, file)
    dst = os.path.join(new_path, file)
    # print('src:', src)
    print('dst:', dst)
    shutil.copy(src, dst)


def find_corrected_files(sub_file_path):
    records_ru = pd.read_csv(f'{sub_file_path}/Records_of_optimal_Ru.csv')
    os.chdir(sub_file_path)
    try:
        os.mkdir('IR corrected')
    except FileExistsError:
        print('Filepath already exists')
    for i in range(len(records_ru)):
        os.chdir(sub_file_path)
        sc = records_ru['Scan rates'].iloc[i]
        Ru_index = records_ru['Ru_idx'].iloc[i]
        try:
            oldpath = glob.glob(f'{sc}_*')[0]
        except:
            oldpath = glob.glob(f'{int(sc)}_*')[0]
        os.chdir(oldpath)
        try:
            file_opt = glob.glob(f'*{i}{str(int(Ru_index)).zfill(3)}*.txt')[0]
        except:
            file_opt = glob.glob(f'*{str(int(Ru_index)).zfill(3)}*.txt')[0]
        remove_file(f'{sub_file_path}/{oldpath}', f'{sub_file_path}/IR corrected', file_opt)


def visualization_corrected_files(sub_file_path):
    os.chdir(f'{sub_file_path}/IR corrected')
    cv_ = glob.glob('*mVs*.txt')

    fig, axs = plt.subplots(2, int(np.ceil(len(cv_)/2)), layout="constrained", figsize=(18, 10))
    fig.suptitle("CV vs scan rates", fontsize=20)
    wholedata = pd.DataFrame()
    whole_filt_data = pd.DataFrame()
    for k, ax in enumerate(axs.flat):
        try:
            cv_data = cv_[k]
            data = pstat.LoadCV(cv_data[:-4], folder=os.getcwd(), model='chi760e')
            x = data.E[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
            y = data.i[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
            x_1 = x[:np.argmin(x)]
            x_2 = x[np.argmin(x):]
            df = pd.DataFrame(
                {f'{int(cv_data.split("mV")[0].split("_")[-1]) / 1000} V/s': x.reshape(-1), 'i': y.reshape(-1)})
            wholedata = pd.concat([wholedata, df], axis=1)
            filtered1 = savgol_filter(y.reshape(-1), 101, 2)  # looks like savgol filter can do a good enough job
            y_2 = filtered1[np.argmin(x):]
            y_1 = filtered1[:np.argmin(x)]
            p_c, c = find_peaks(y_1, distance=10)
            p_a, a = find_peaks(-y_2, distance=10)
            p_c_idx = int(np.where(y_1 == y_1[p_c].max())[0].mean())
            p_a_idx = int(np.where(y_2 == y_2[p_a].min())[0].mean())
            E_c_p = x_1[p_c_idx]
            E_a_p = x_2[p_a_idx]
            DeltaE = abs(E_a_p - E_c_p)
            ax.plot(x, y, label='Raw', alpha=0.7)
            # ax.plot(x[peaks], y[peaks], 'x', alpha=0.9, label='Noise')
            # ax.plot(x, filtered, label='FFT-Filtered', alpha=0.8)
            df1 = pd.DataFrame(
                {f'{int(cv_data.split("mV")[0].split("_")[-1]) / 1000} V/s': x.reshape(-1),
                 'i': filtered1.reshape(-1)})
            whole_filt_data = pd.concat([whole_filt_data, df1], axis=1)
            ax.plot(x, filtered1, label='Savgol-Filtered', alpha=0.8)
            ax.scatter(x_1[p_c_idx], y_1[p_c_idx])
            ax.scatter(x_2[p_a_idx], y_2[p_a_idx])
            ax.set_xlabel('$E$ vs Ag/AgCl / V', fontsize=16)
            ax.set_ylabel('$i$ / A', fontsize=16)
            ax.legend()
            ax.set_title(
                f'v={int(cv_data.split("mV")[0].split("_")[-1]) / 1000} V/s\nRu={cv_data.split(".")[0].split("_")[-1]}',
                fontsize=18)
        except:
            ax.set_axis_off()
            print('Not enough data')
    plt.savefig('cycle2-v-2filters-1.jpg', dpi=200)
    plt.savefig('cycle2-v-2filters-1.svg', format='svg',dpi=200)
    plt.show()
    wholedata.to_csv(f'cycle2-orig-data-1.csv', index=False)
    whole_filt_data.to_csv(f'cycle2-filted-data-1.csv', index=False)
    return wholedata


class DATA_PROCESSOR:

    def __init__(self, dffile, Concentration_mM, diameter_mm=3, alpha=0.5, paper_Dr=6.1e-6, paper_Do=5.1e-6, st_a=50,
                 st_c=50, event_num=1):
        self.F = 96485
        self.C = Concentration_mM * 0.000001  # converting mM into mol cm-3
        self.R = 8.314
        self.T = 298.15
        self.n = 1
        self.st_a = st_a
        self.st_c = st_c
        self.A = np.pi * (
                diameter_mm / 10) ** 2 / 4  # platinum working electrode disk (Tokai) 2 mm in diameter, Glassy Carbon is 3 mm
        self.file = dffile
        self.peak_info = self.find_peaks()
        self.alpha=alpha
        self.reg = RANSACRegressor(estimator=LinearRegression(fit_intercept=False), residual_threshold=10)
        self.Dr, self.Do = self.get_D()
        self.paperDr = paper_Dr
        self.paperDo = paper_Do
        self.event_num=event_num

    def find_peaks(self):
        df = self.file.copy()
        scan_rates = []
        e_as = []
        e_cs = []
        i_as = []
        i_cs = []
        e_diff = []
        for i in range(int(len(df.columns) / 2)):
            scan_rate = float(df.columns[2 * i].replace(' V', 'V').split('V')[0])  # the unit is V/s
            df1 = df.iloc[:, 2 * i:2 * i + 2].dropna(axis=0, how='any').reset_index(drop=True)
            voltage = df1.iloc[:, 0].to_numpy()
            current = df1.iloc[:, 1]
            w = savgol_filter(current, 101, 2)
            w = savgol_filter(w, 101, 2)
            x_1 = voltage[:np.argmin(voltage)]
            x_2 = voltage[np.argmin(voltage):]
            y_2 = w[np.argmin(voltage):]
            y_1 = w[:np.argmin(voltage)]
            p_c, c = find_peaks(-y_1, distance=10)
            p_a, a = find_peaks(y_2, distance=10)
            p_c_idx = int(np.where(y_1 == y_1[p_c].min())[0].mean())
            p_a_idx = int(np.where(y_2 == y_2[p_a].max())[0].mean())
            e_c_p = x_1[p_c_idx]
            e_a_p_orig = voltage[np.argmax(-current)]
            e_c_p_orig = voltage[np.argmin(-current)]
            print(abs(e_c_p_orig - e_a_p_orig))
            e_a_p = x_2[p_a_idx]
            i_c_p = y_1[p_c_idx]
            i_a_p = y_2[p_a_idx]
            print(abs(e_a_p - e_c_p))
            if 0.06 < abs(e_c_p_orig - e_a_p_orig) < abs(e_a_p - e_c_p):
                DeltaE = abs(e_c_p_orig - e_a_p_orig)
                e_c_p, e_a_p=e_a_p_orig,e_c_p_orig
            else:

                DeltaE = abs(e_a_p - e_c_p)

            st = int(len(df1) / 2) + self.st_a
            ed = st + 100
            scan_rates = np.append(scan_rates, scan_rate)
            lig1 = LinearRegression()
            lig1.fit(voltage[self.st_c:self.st_c + 100].reshape(-1, 1),
                     w[self.st_c:self.st_c + 100].reshape(-1, 1))
            pred1 = lig1.predict(voltage[:st].reshape(-1, 1))
            bk_c_i = lig1.predict(e_c_p.reshape(-1, 1))
            i_c = w[p_c_idx] - bk_c_i
            lig2 = LinearRegression()
            lig2.fit(voltage[st:ed].reshape(-1, 1), w[st:ed].reshape(-1, 1))
            pred2 = lig2.predict(voltage[st:].reshape(-1, 1))
            bk_a_i = lig2.predict(e_a_p.reshape(-1, 1))
            i_a = w[p_a_idx] - bk_a_i
            e_as = np.append(e_as, e_a_p)
            e_cs = np.append(e_cs, e_c_p)
            e_diff = np.append(e_diff, max(DeltaE, 0.059))
            i_as = np.append(i_as, i_a)
            i_cs = np.append(i_cs, i_c)
            plt.figure(figsize=(4, 4))
            plt.plot(voltage, w)
            plt.plot(voltage[st:ed].reshape(-1, 1), w[st:ed].reshape(-1, 1), 'x')
            plt.plot(voltage[self.st_c:self.st_c + 100].reshape(-1, 1),
                     w[self.st_c:self.st_c + 100].reshape(-1, 1), 'x')
            plt.plot(voltage[:st].reshape(-1, 1), pred1, label='cathodic background')
            plt.plot(voltage[st:].reshape(-1, 1), pred2, label='anodic background')
            plt.legend()
            plt.xlabel('$E$ vs Ag/AgCl / V', fontsize=18)
            plt.ylabel('$i$ / A', fontsize=18)
            plt.title(f'Background current correction \n at {scan_rate} V/s', fontsize=20)
            plt.tight_layout()
            plt.savefig(f'bkg-correct-{scan_rate}_Vs.jpg', dpi=200)
            plt.clf()
            plt.close()

        data = pd.DataFrame(
            {'scan_rate': scan_rates, 'E_a': e_as, 'E_c': e_cs, 'diff_E': e_diff, 'I_a': i_as, 'I_c': i_cs})

        psi1 = (-0.6288 + 0.0021 * self.n * data['diff_E'] * 1000) / (1 - 0.017 * self.n * data['diff_E'] * 1000)
        psi2 = 2.18 * ((1 - 0.5) / np.pi) ** 0.5 * np.exp(-(1 - 0.5) ** 2 * (self.F / (self.R * self.T)) * self.n * data['diff_E'])
        psi = np.maximum(psi1, psi2)
        data.loc[:, 'psi'] = psi
        data = data.sort_values('scan_rate')
        data.to_csv('Peak_feature.csv', index=False)
        return data

    def get_D(self):
        """Using Randle Sevick equation: i=0.4463*n*F*A*c*(n*F*v*D/(RT))**0.5, Units: i:A, A: cm2, D: cm2/s, C: mol/cm3, v: V/s"""
        X = (self.peak_info['scan_rate']) ** 0.5
        y_a = self.peak_info['I_a']
        y_c = self.peak_info['I_c']
        X_test = np.linspace(np.min(X) * 0.9, np.max(X) * 1.1, 100)
        reg1 = RANSACRegressor()
        reg1.fit(X.to_numpy().reshape(-1, 1), y_a.to_numpy().reshape(-1, 1))
        inlier_mask = reg1.inlier_mask_
        slope_r = reg1.estimator_.coef_[0][0]
        y_pred_a = reg1.predict(X_test.reshape(-1, 1))
        r_2_a = round(reg1.score(X.to_numpy().reshape(-1, 1)[inlier_mask], y_a.to_numpy().reshape(-1, 1)[inlier_mask]),
                      4)
        D_r = (slope_r / (0.4463 * self.n * self.F * self.A * self.C)) ** 2 * self.R * self.T / (self.n * self.F)
        reg1.fit(X.to_numpy().reshape(-1, 1), y_c.to_numpy().reshape(-1, 1))
        inlier_mask = reg1.inlier_mask_
        slope_o = reg1.estimator_.coef_[0][0]
        y_pred_c = reg1.predict(X_test.reshape(-1, 1))
        D_o = (slope_o / (0.4463 * self.n * self.F * self.A * self.C)) ** 2 * self.R * self.T / (self.n * self.F)
        r_2_c = round(reg1.score(X.to_numpy().reshape(-1, 1)[inlier_mask], y_c.to_numpy().reshape(-1, 1)[inlier_mask]),
                      4)
        plt.figure()
        plt.scatter(X, y_c, color="black")
        plt.scatter(X, -y_a, color="black")
        plt.plot(X_test, -y_pred_a, linewidth=3, label=f'D: {Decimal(D_r):.2E} cm2/s, R2: {r_2_a}')
        plt.plot(X_test, y_pred_c, linewidth=3, label=f'D: {Decimal(D_o):.2E} cm2/s, R2: {r_2_c}')
        plt.xlabel('Square root of scan rate (V^0.5 s^-0.5)')
        plt.ylabel('Peak Current (A)')
        plt.legend()
        plt.tight_layout()
        plt.savefig(f'R-S-equation.jpg', dpi=200)
        plt.savefig(f'R-S-equation.svg', format='svg', dpi=200)

        plt.clf()
        return D_r, D_o

    def get_kapp(self, assumption='diff', st_p=0, ed_p=None):
        '''assumption=['same', 'paper', 'diff'], if same, we will assume Dr=Do=the value of Dr,
        if paper, we will use the value of D = 5e-6 cm2/s from PCP 2009, Constenin,
        if different, we will use Do and Dr get from R-S equation'''
        X = (self.peak_info['scan_rate']) ** -0.5
        if assumption == 'same':
            term = ((self.Dr / self.Dr) ** (0.5 - 0.5 * self.alpha)) * (
                    np.pi * self.Dr * self.n * self.F / (self.R * self.T)) ** -0.5
        elif assumption == 'paper':
            term = ((self.paperDr / self.paperDo) ** (0.5 - 0.5 * self.alpha)) * (
                    np.pi * self.paperDr * self.n * self.F / (self.R * self.T)) ** -0.5
        else:
            term = ((self.Dr / self.Do) ** (0.5 - 0.5 * self.alpha)) * (
                    np.pi * self.Dr * self.n * self.F / (self.R * self.T)) ** -0.5
        y = self.peak_info['psi']
        self.reg.fit(X[st_p:ed_p].to_numpy().reshape(-1, 1), y[st_p:ed_p].to_numpy().reshape(-1, 1))
        inlier_mask = self.reg.inlier_mask_
        outlier_mask = np.logical_not(inlier_mask)

        # Predict data of estimated models
        r_2 = round(self.reg.score(X.to_numpy().reshape(-1, 1)[inlier_mask], y.to_numpy().reshape(-1, 1)[inlier_mask]),
                    4)
        slope = self.reg.estimator_.coef_[0][0]
        line_X = np.linspace(0, 1.2 * X.max(), 10)[:, np.newaxis]
        line_y_ransac = self.reg.predict(line_X)
        plt.figure()
        plt.scatter(X.to_numpy()[inlier_mask], y.to_numpy()[inlier_mask], color="green", marker=".", label="Inliers",
                    s=50)
        plt.scatter(X.to_numpy()[outlier_mask], y.to_numpy()[outlier_mask], color="black", marker=".", label="Outliers",
                    s=50)
        plt.plot(line_X, line_y_ransac, color="red", linewidth=3, label=f'slope:{format(slope, ".3e")} ,R2: {r_2}',
                 alpha=0.5)
        plt.xlabel('Reciprocal of square root of scan rate (V^-0.5 s^0.5)')
        plt.ylabel('Psi')
        plt.legend()
        plt.tight_layout()
        plt.savefig(f'k_obs_fitting_lin-nointercept.jpg', dpi=200)
        plt.savefig(f'k_obs_fitting_lin-nointercept.svg',format='svg', dpi=200)
        plt.clf()
        k0 = slope / term

        return k0, slope, r_2


def get_kobs(sub_file_path, c_Os):
    wholedata = visualization_corrected_files(sub_file_path)
    data = DATA_PROCESSOR(wholedata, c_Os, diameter_mm=3, st_c=50, st_a=50)
    k0, slope, r_2 = data.get_kapp(assumption='diff')
    return k0, slope, r_2
