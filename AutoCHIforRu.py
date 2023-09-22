
import warnings
import numpy as np
import pytentiostats as pstat
import pandas as pd
from ika.magnetic_stirrer import MagneticStirrer
import time, os
import datetime
import matplotlib.pyplot as plt
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter
np.errstate(divide='ignore')
warnings.simplefilter(action='ignore', category=(FutureWarning, UserWarning))

mainpath = 'C:/Data/IRcomp/04202023-0.5mMOsbpy2Cl2-01MTBAP-CH3CN_trial1'


# port_plt = 'COM4'
# plate = MagneticStirrer(device_port=port_plt)


def stirring(plate=None, stirring_time=30):
    print('Stirring at 800 rpm for 30 s')
    plate.start_stirring()
    plate.target_stir_rate = 400
    time.sleep(stirring_time)
    plate.stop_stirring()
    print('Finished stirring\n')
    time.sleep(5)


main_filepath = mainpath
try:
    os.mkdir(main_filepath)
except:
    print(main_filepath + ' already exists.')
datetime_str = (str)(datetime.datetime.now().isoformat(timespec='seconds'))
datetime_str = datetime_str.replace(" ", "_")
datetime_str = datetime_str.replace(":", "_")
scan_rates =[40]
#scan_rates =[0.1, 0.3, 1, 3, 10, 20, 30, 40] # 0.1,0.3,1,3,10,20,40,
#scan_rates.reverse()
sens_cvs=[1e-3]
#sens_cvs = [1e-5, 1e-5, 1e-4, 1e-4, 1e-3,1e-3,1e-3, 1e-3] # [1e-3, 1e-3]  # <1, 10e-4, >1, 10e-3
#sens_cvs.reverse()
Ru_optimal = []
Ru_opt_index = []
note = 'IRcomp'
for k in range(len(scan_rates)):
    scan_rate = scan_rates[k]
    adding = f'{note}_{scan_rate}_V'

    child_filepath = os.path.join(main_filepath, adding) + '/'
    try:
        os.mkdir(child_filepath)
    except:
        print(child_filepath + ' already exists.')
    model = 'chi760e'
    path = 'C:/chi'  # Folder where the chi760e.exe is located
    pstat.Setup(model=model, path_exe=path, folder=child_filepath)

    # CV in loops
    filename = 'OsBpy2Cl2_GC'  # define anything you want to include in the title
    Eini_cv = 0.3  # V, initial potential vs Ag/AgCl
    Ev1_cv = -0.3 # V, first vertex potential
    Ev2_cv = 0.3  # V, second vertex potential
    Efin_cv = Eini_cv  # V, final potential
    nSweeps_cv = 6  # number of sweeps
    dE_cv = 0.001  # V, potential increment
    sens_cv = sens_cvs[k]  # V/A, current sensitivity

    print('Parameters for this experiment: \n')
    print(f'Scan rates: {scan_rate}  in (V/s)')

    # stirring
    # stirring(plate, stirring_time=30)

    # OCP
    print('Measuring OCP')
    ocp = pstat.OCP(ttot=10, dt=0.01)
    ocp.run()
    ocp_data = pstat.LoadOCP('OCP', folder=child_filepath, model=model)
    print('Finished measuring OCP\n')
    print('Waiting 5 s')
    time.sleep(5)
    print('Finished waiting\n')

    # EIS measurement
    print('Measuring EIS at OCP and get Ru')
    Eini = np.mean(ocp_data.E)  # which is used in EIS
    eis = pstat.EIS(Eini=Eini, fl=1e3, fh=1e6, amp=0.005, fileName='EIS', header='EIS for Ru')
    eis.run()
    time.sleep(5)
    eis_data = pstat.LoadEIS('EIS', folder=child_filepath, model=model)
    Ru = eis_data.rZ[np.argmax(eis_data.iZ)]  # get the Ru for IR compensation
    print('Finished measuring EIS at OCP and get Ru\n')
    print('Waiting 5 s')
    time.sleep(5)
    print('Finished waiting\n')
    Ru_list = np.arange(3, 60, 3) * Ru  # next time change it to starting from 9
    # Ru_list = np.append(Ru_list, Ru)
    Ru_list = np.append(Ru, Ru_list)
    # CV measurement
    tables = pd.DataFrame(columns=['Ru', 'E_c_p', 'E_a_p', 'deltaE', 'Oscillation', 'Step'])
    # step one
    peak_sep = []
    for j in range(len(Ru_list)):
        step = 1
        osci = 0
        print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {Ru_list[j]}_Ohm')
        fileName = f'{filename}_{k}{str(j).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru_list[j])} Ohm'
        header = f'CVof{filename}_{scan_rate}Vs_{Ru_list[j]}_Ohm'
        cv = pstat.CV(Eini=Eini_cv, Ev1=Ev1_cv, Ev2=Ev2_cv, Efin=Efin_cv, nSweeps=nSweeps_cv, dE=dE_cv, sr=scan_rate,
                      sens=sens_cv, fileName=fileName, header=header)
        cv.ircomp(Ru=Ru_list[j])  # Ru get from EIS
        cv.run()
        data = pstat.LoadCV(fileName, folder=child_filepath, model=model)
        c_2_E = data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        c_2_i = -data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        E_c_p = c_2_E[c_2_i.argmin()]
        E_a_p = c_2_E[c_2_i.argmax()]
        delta_E = abs(E_a_p - E_c_p)
        filteredc2i = savgol_filter(c_2_i.reshape(-1), 101, 2)
        if scan_rate > 10:
            width=1
        else:
            width=2
        peaks, _ = find_peaks(-data.i.reshape(-1), prominence=max(abs(np.min(filteredc2i)-np.max(filteredc2i))/200, sens_cv/10), width=width)
        print(f'Peak separation: {delta_E}')
        print(f'peaks: {len(peaks)}')
        peak_sep = np.append(peak_sep, delta_E)
        plt.figure(j)
        plt.plot(data.E, -data.i)
        plt.xlabel('$E$ / V')
        plt.ylabel('$i$ / A')
        # plt.show()
        plt.savefig(child_filepath + '/' + fileName + '.png')
        plt.clf()
        plt.close()
        print('Finished measuring CV')
        print('Waiting 5 s')
        time.sleep(5)
        print('Finished waiting\n')
        # stirring
        # stirring(plate, stirring_time=30)
        if len(peaks) > 9:
            print(f'Oscillation happens! Should zoom in the Ru range to find a optimal compensate value')
            print(len(peaks))
            osci = 1
            tables.loc[len(tables.index)] = [Ru_list[j]] + [E_c_p] + [E_a_p] + [abs(E_c_p-E_a_p)] + [osci] + [step]
            break
        tables.loc[len(tables.index)] = [Ru_list[j]] + [E_c_p] + [E_a_p] + [abs(E_c_p-E_a_p)] + [osci] + [step]
    starting = Ru_list[j-1]
    ending = Ru_list[j]
    next_Ru = (starting + ending) / 2
    #step two
    for i in range(j+1, 100):
        # THE NEXT Ru to be measured
        step=2
        old_Ru = next_Ru
        print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {next_Ru}_Ohm')
        fileName = f'{filename}_{k}{str(i).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(next_Ru)} Ohm'
        #print(fileName)
        header = f'CVof{filename}_{scan_rate}Vs_{next_Ru}_Ohm'
        cv = pstat.CV(Eini=Eini_cv, Ev1=Ev1_cv, Ev2=Ev2_cv, Efin=Efin_cv, nSweeps=nSweeps_cv, dE=dE_cv, sr=scan_rate,
                      sens=sens_cv, fileName=fileName, header=header)
        cv.ircomp(Ru=next_Ru)  # Ru get from EIS
        cv.run()
        data = pstat.LoadCV(fileName, folder=child_filepath, model=model)
        c_2_E = data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        c_2_i = -data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        E_c_p = c_2_E[c_2_i.argmin()]
        E_a_p = c_2_E[c_2_i.argmax()]
        delta_E = abs(E_a_p - E_c_p)
        filteredc2i = savgol_filter(c_2_i.reshape(-1), 101, 2)
        if scan_rate > 10:
            width = 1
        else:
            width = 2
        peaks, _ = find_peaks(-data.i.reshape(-1),
                              prominence=max(abs(np.min(filteredc2i) - np.max(filteredc2i)) / 200, sens_cv / 5),
                              width=width)

        print(f'Peak separation: {delta_E}')
        peak_sep = np.append(peak_sep, delta_E)
        plt.figure(j)
        plt.plot(data.E, -data.i)
        plt.xlabel('$E$ / V')
        plt.ylabel('$i$ / A')
        # plt.show()
        plt.savefig(child_filepath + '/' + fileName + '.png')
        plt.clf()
        plt.close()
        print('Finished measuring CV')
        print('Waiting 5 s')
        time.sleep(5)
        print('Finished waiting\n')
        # stirring
        # stirring(plate, stirring_time=30)
        if len(peaks) > 9:
            print(f'Oscillation happens! Should zoom in the Ru range to find a optimal compensate value')
            oscillation = 1
            ending = next_Ru
        else:
            oscillation = 0
            starting = next_Ru
        tables.loc[len(tables.index)] = [old_Ru] + [E_c_p] + [E_a_p] + [abs(E_c_p - E_a_p)] + [oscillation] + [step]
        next_Ru = (ending+starting) / 2
        print(next_Ru)
        if (np.sum(tables.Oscillation[j:]) >=1)&(np.abs(tables['Ru'].iloc[-2] - tables['Ru'].iloc[-1]) <= max(2, Ru/20)) | (i > j + 10):
            break
    try: print(f"The optimal Ru for IR compensation is: {tables[tables.Oscillation==1]['Ru'].iloc[-1]}")
    except: print(f"The optimal Ru for IR compensation is: {tables['Ru'].iloc[-1]}")
    Ru_optimal = np.append(Ru_optimal,tables[tables.Oscillation==1]['Ru'].iloc[-1])
    Ru_opt_index = np.append(Ru_opt_index, tables[tables.Oscillation==1].index[-1])
    tables.to_csv(f"{child_filepath}/summaryofconditions.csv", index=True)
    print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {Ru}_Ohm')
    fileName = f'{filename}_{k}{str(i + 1).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru)} Ohm'
    header = f'CVof{filename}_{scan_rate}Vs_{Ru}_Ohm'
    cv = pstat.CV(Eini=Eini_cv, Ev1=Ev1_cv, Ev2=Ev2_cv, Efin=Efin_cv, nSweeps=nSweeps_cv, dE=dE_cv, sr=scan_rate,
                  sens=sens_cv, fileName=fileName, header=header)
    cv.ircomp(Ru=Ru)  # Ru get from EIS
    cv.run()
    data = pstat.LoadCV(fileName, folder=child_filepath, model=model)
    c_2_E = data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
    c_2_i = -data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
    E_c_p = c_2_E[c_2_i.argmin()]
    E_a_p = c_2_E[c_2_i.argmax()]
    delta_E = abs(E_a_p - E_c_p)
    peaks, _ = find_peaks(-data.i.reshape(-1), prominence=sens_cv / 5)
    print(f'Peak separation: {delta_E}')
    peak_sep = np.append(peak_sep, delta_E)
    plt.figure(j)
    plt.plot(data.E, -data.i)
    plt.xlabel('$E$ / V')
    plt.ylabel('$i$ / A')
    # plt.show()
    plt.savefig(child_filepath + '/' + fileName + '.png')
    plt.clf()
    plt.close()
    print('Finished measuring CV')
    print('Waiting 5 s')
    time.sleep(5)
    diff = abs(peak_sep[0] - peak_sep[-1])
    print(f'Quality control: The difference between two peak separation is: {diff}')
    if diff > 10 / 1000:
        try:
            # Raise an error manually
            raise Exception('Repolishing or reactivating is needed.')
        except Exception as e:
            # Print the error message and pause the script
            print(e)
            #input("Press enter to continue: ")

        de = int(1000 * abs(peak_sep[0] - peak_sep[-1]))
        caname = f'CA_{scan_rate}_Vs_{de}mV'
        caheader = f'CAof{filename}_{scan_rate}Vs'
        ca = pstat.CA(Estep=-1, Ehigh=-1, Elow=-1.01, ttot=60, sens=1e-3, fileName=caname, header=caheader, tstep=1)
        ca.run()

records = pd.DataFrame({'Scan rates':scan_rates,'Ru_comp': Ru_optimal, 'Ru_idx': Ru_opt_index})
records.to_csv(f'{mainpath}/Records_of_optimal_Ru.csv', index=False)
