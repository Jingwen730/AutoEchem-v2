"""a proof of concept experiment using Ru(bpy)3 in 0.1 M R-B buffer (not yet determined)
# objects of this experiment:
Done 1. make target solutions,
Done 2. calibrate the actual concentration
Done 3. count/record the volume/concentration change, and polishing or not at different scan rates or pH
Done 4. read and record the pH
Done 5. do the CV measurement with IR correction
Done 6. calculate the kobs at a certain pH
Done 7. set a function to determine whether to remake solutions
# unfinished part:
pH titration module
Done: change the stock solution and inject using two valves
Done: read pH, calculate volume and concentrations
determine if a new solution needs to be made
# for further functions:
for concentrated buffer, determine how to get the middle pH
"""
import glob
from alicat import FlowController
from Hardwaretesting.MFC import control_MFC
from Hardwaretesting.stir import stirring
import warnings
from tqdm import tqdm
import numpy as np
import pytentiostats as pstat
import pandas as pd
from ika.magnetic_stirrer import MagneticStirrer
import time, os, serial
import datetime
import matplotlib.pyplot as plt
from pHmeter.pHmeter import *
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter
from Analysis.kobs import *
import matplotlib
plt.rcParams["figure.figsize"] = (4,3)
np.errstate(divide='ignore')
warnings.simplefilter(action='ignore', category=(FutureWarning, UserWarning))
#%%
# define hardwares using USB COM address
flow_controller = FlowController(port='COM5')
plate = MagneticStirrer(device_port='COM8')

#%%

def bubbling_N2(flow_controller,new_solution=True):

    control_MFC(flow_controller,'open')
    if new_solution==True:
        for _ in tqdm(range(1200)):
            time.sleep(1)  #bubbling for 20 min
    else:
        for _ in tqdm(range(360)):
            time.sleep(1)  #bubbling for 6 min
    control_MFC(flow_controller, 'close')


def cv_at_one_pH(c_Os,  c_buffer, pH, Realv, assigned_rates=None,new_solution=False):
    # pH = 6.84
    if assigned_rates==None:
        assigned_rates=[1, 1.5, 3,6,10,40]
    #records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [Realv, c_Os, c_buffer, pH]
    # write pH into the child_folder name
    sub_file_path = f'{main_filepath}/pH_{pH}_Os_{round(c_Os,2)}mM_Buffer_{round(c_buffer, 3)}M_{round(Realv,2)}ml-new_{new_solution}'
    try:
        os.mkdir(sub_file_path)
    except:
        print(sub_file_path + ' already exists.')
    scan_rates =  assigned_rates # can be defined
    Ru_optimal = []
    Ru_opt_index = []
    note = f'pH_{pH}_Fephen3_{round(c_Os,2)}mM_Buffer_{round(c_buffer, 3)}M_{Realv}ml'  # can be defined
    polishing_any=[]
    for k in range(len(scan_rates)):
        scan_rate = scan_rates[k]
        adding = f'{scan_rate}_V'
        child_filepath = os.path.join(sub_file_path, adding) + '/'
        try:
            os.mkdir(child_filepath)
        except:
            print(child_filepath + ' already exists.')
        model = 'chi760e'
        path = 'C:/chi'  # Folder where the chi760e.exe is located
        pstat.Setup(model=model, path_exe=path, folder=child_filepath)
        # CV in loops
        filename = 'Anthracene'  # define anything you want to include in the title
        Eini_cv = -1.0  # V, initial potential vs Ag/AgCl
        Ev1_cv = -2.0 # V, first vertex potential
        Ev2_cv = -1.0 # V, second vertex potential
        Efin_cv = Eini_cv  # V, final potential
        nSweeps_cv = 6  # number of sweeps
        dE_cv = 0.001  # V, potential increment
        if scan_rate >=100:
            sens_cv = 1e-4
        elif scan_rate>=10:
            sens_cv = 1e-4
        else:
            sens_cv = 1e-5  # V/A, current sensitivity
        print('Parameters for this experiment: \n')
        print(f'Scan rates: {scan_rate}  in (V/s)')
        stirring(plate, stirring_time=30)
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
        #Eini=0.4
        eis = pstat.EIS(Eini=Eini, fl=5e5, fh=1e6, amp=0.005, fileName='EIS', header='EIS for Ru')
        eis.run()
        time.sleep(5)
        eis_data = pstat.LoadEIS('EIS', folder=child_filepath, model=model)
        Ru = eis_data.rZ[np.argmax(eis_data.iZ)]  # get the Ru for IR compensation
        print('Finished measuring EIS at OCP and get Ru\n')
        print('Waiting 5 s')
        time.sleep(5)
        print('Finished waiting\n')
        Ru_list = np.arange(1.1, 4.0, 0.3) * Ru  # next time change it to starting from 9
        #Ru_list = np.append(Ru*10,Ru_list)
        Ru_list = np.append(Ru, Ru_list)
        # CV measurement
        tables = pd.DataFrame(columns=['Ru', 'E_c_p', 'E_a_p', 'deltaEopp;[-', 'Oscillation', 'Step'])
        # step one
        peak_sep = []
        for j in range(len(Ru_list)):
            step = 1
            osci = 0
            print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {Ru_list[j]}_Ohm')
            fileName = f'{filename}_{k}{str(j).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru_list[j])} Ohm'
            header = f'CVof{filename}_{scan_rate}Vs_{Ru_list[j]}_Ohm'
            stirring(plate, 200, 10)
            cv = pstat.CV(Eini=Eini_cv, Ev1=Ev1_cv, Ev2=Ev2_cv, Efin=Efin_cv, nSweeps=nSweeps_cv, dE=dE_cv, sr=scan_rate,
                          sens=sens_cv, fileName=fileName, header=header)
            cv.ircomp(Ru=Ru_list[j])  # Ru get from EIS
            cv.run()
            data = pstat.LoadCV(fileName, folder=child_filepath, model=model)
            c_2_E = data.E[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
            c_2_i = -data.i[np.where(data.E == data.E[0])[0][-2]:np.where(data.E == data.E[0])[0][-1]]
            E_c_p = c_2_E[c_2_i.argmin()]
            E_a_p = c_2_E[c_2_i.argmax()]
            delta_E = abs(E_a_p - E_c_p)
            filteredc2i = savgol_filter(c_2_i.reshape(-1), 101, 2)
            if scan_rate > 3:
                width=1
            else:
                width=2
            if scan_rate > 100:
                peaks, _ = find_peaks(c_2_i.reshape(-1), prominence=max(abs(np.min(filteredc2i)-np.max(filteredc2i))/50, sens_cv/10), width=width)
            else:
                peaks, _ = find_peaks(c_2_i.reshape(-1),
                                      prominence=max(abs(np.min(filteredc2i) - np.max(filteredc2i)) / 100, sens_cv / 20),
                                      width=width)

            print(f'Peak separation: {delta_E}')
            print(f'peaks: {len(peaks)}')
            peak_sep = np.append(peak_sep, delta_E)
            plt.figure(j)
            plt.plot(data.E, -data.i)
            plt.scatter(data.E[peaks],-data.i[peaks],marker='x',color='red')
            plt.xlabel('$E$ vs Ag/AgCl / V')
            plt.ylabel('$i$ / A')
            plt.tight_layout()
            plt.savefig(child_filepath + '/' + fileName + '.png')
            plt.clf()
            plt.close()
            print('Finished measuring CV')
            print('Waiting 5 s')
            time.sleep(5)
            print('Finished waiting\n')
            # stirring
            # stirring(plate, stirring_time=30)
            if len(peaks) > 9 + 5*int(scan_rate/1000):
                print(f'Oscillation happens! Should zoom in the Ru range to find a optimal compensate value')
                print(len(peaks))
                osci = 1
                tables.loc[len(tables.index)] = [Ru_list[j]] + [E_c_p] + [E_a_p] + [abs(E_c_p-E_a_p)] + [osci] + [step]
                break
            elif c_2_i.max() > 9.9 * sens_cv:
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
            stirring(plate, 200, 10)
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
            if scan_rate > 3:
                width=1
            else:
                width=2
            if scan_rate > 100:
                peaks, _ = find_peaks(c_2_i.reshape(-1), prominence=max(abs(np.min(filteredc2i)-np.max(filteredc2i))/50, sens_cv/10), width=width)
            else:
                peaks, _ = find_peaks(c_2_i.reshape(-1),
                                      prominence=max(abs(np.min(filteredc2i) - np.max(filteredc2i)) / 100, sens_cv / 20),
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
            elif c_2_i.max() > 9.9*sens_cv:
                print(f'Oscillation happens! Should zoom in the Ru range to find a optimal compensate value')
                oscillation = 1
                ending = next_Ru
            else:
                oscillation = 0
                starting = next_Ru
            tables.loc[len(tables.index)] = [old_Ru] + [E_c_p] + [E_a_p] + [abs(E_c_p - E_a_p)] + [oscillation] + [step]
            next_Ru = (ending+starting) / 2
            print(next_Ru)
            if (np.sum(tables.Oscillation[j:]) >=1)&(np.abs(tables['Ru'].iloc[-2] - tables['Ru'].iloc[-1]) <= max(1, Ru/100)) | (i > j + 6):
                break
        try: print(f"The optimal Ru for IR compensation is: {tables[tables.Oscillation==0]['Ru'].iloc[-1]}")
        except: print(f"The optimal Ru for IR compensation is: {tables['Ru'].iloc[-1]}")
        try:
            Ru_optimal = np.append(Ru_optimal,tables[tables.Oscillation==0]['Ru'].iloc[-1])
            Ru_opt_index = np.append(Ru_opt_index, tables[tables.Oscillation == 0].index[-1])
        except:
            Ru_optimal = np.append(Ru_optimal, tables['Ru'].iloc[-1])
            Ru_opt_index = np.append(Ru_opt_index, tables.index[-1])
        print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {Ru}_Ohm')
        fileName = f'{filename}_{k}{str(i + 1).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru)} Ohm'
        header = f'CVof{filename}_{scan_rate}Vs_{Ru}_Ohm'

        stirring(plate, 200, 10)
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
        peaks, _ = find_peaks(-data.i.reshape(-1), prominence=1e-5 / 15)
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
        polishing=False
        if diff > 10 / 1000:
            try:
                # Raise an error manually
                raise Exception('Repolishing or reactivating is needed.')
            except Exception as e:
                # Print the error message and pause the script, for the robotic arms
                print(e)
                polishing = True
                #input("Press enter to continue: ")
                de = int(1000 * abs(peak_sep[0] - peak_sep[-1]))
                caname = f'CA_{scan_rate}_Vs_{de}mV'
                caheader = f'CAof{filename}_{scan_rate}Vs'
                ca = pstat.CA(Estep=1, Ehigh=1, Elow=1.01, ttot=60, sens=1e-3, fileName=caname, header=caheader, tstep=1)
                ca.run()
        polishing_any.append(polishing)
        tables.to_csv(f"{child_filepath}/Sum_polishing_{polishing}.csv", index=True)
    recording_ir = pd.DataFrame({'Scan rates':scan_rates,'Ru_comp': Ru_optimal, 'Ru_idx': Ru_opt_index})
    recording_ir.to_csv(f'{sub_file_path}/Records_of_optimal_Ru.csv', index=False)
    return recording_ir, sub_file_path, polishing_any
    # one function including post-analysis of the collected data and return the kobs value


def kobs_analysis(sub_file_path, c_Os, assumption, paper_Dr, paper_Do,dmm=1):
    find_corrected_files(sub_file_path)
    wholedata = visualization_corrected_files(sub_file_path)
    data = DATA_PROCESSOR(wholedata, c_Os, diameter_mm=dmm, st_c=50, st_a=50, paper_Dr=paper_Dr, paper_Do=paper_Do)
    k0, slope, r_2 = data.get_kapp(assumption=assumption)
    pd.DataFrame.from_records([{'k0':k0, 'slope':slope, 'r2':r_2}]).to_csv(f'Fitting_results_{assumption}.csv')
    return k0, slope, r_2


def make_new_or_not(c_Os, realV):
    if c_Os<=0.4 or realV>=8:
        make_new=True
    else:
        make_new=False
    return make_new



#%% experiment process:

conditions =f'1mMArthracene0.1MTBATFB' # including the complex name, the buffer type and the working electode
#conditions = input("Please name the filepath you want to save the data: \nNote: please at least include the complex, the buffer and the working electode")
mainpath = f'C:/Data/preliminary/Autotest/{conditions}'
try:
    os.mkdir(mainpath)
except:
    print(mainpath + ' already exists.')
main_filepath = f'{mainpath}/{datetime.date.today().strftime("%Y-%m-%d")}'
try:
    os.mkdir(main_filepath)
except:
    print(main_filepath + ' already exists.')
datetime_str = str(datetime.datetime.now().isoformat(timespec='seconds')).replace(" ", "_").replace(":", "_")
# from here need to read pH and do experiments, define single experiment under a known pH and do multiple CVs, saved in child path
scan_rates=[10,20,40,80,100,200,400,800,1000]
columns1=np.append(['Volume', 'Complex_mM', 'Buffer_M', 'pH', 'kobs','r2'], scan_rates)
records_total = pd.DataFrame(columns=columns1)

#%%make the new solution
bubbling_N2(flow_controller, new_solution=True)
records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [1, 0.1, 7, 3.5]

_,subfile, polishings=cv_at_one_pH(1.2, 0.14, 7, 3.5, new_solution=True,assigned_rates=scan_rates)
records_total.loc[records_total.index[-1],scan_rates] = polishings
k0, slope, r_2=kobs_analysis(subfile, 1, 'diff',2.61e-5, 2.61e-5, dmm=1)
records_total.loc[records_total.index[-1], ['kobs','r2']] = [k0, r_2]



records_total.to_csv(f'{main_filepath}/records_allpH-1.csv',index=True)
records_t=records_total.dropna()
records_t.to_csv(f'{main_filepath}/records_allpH-1-1.csv',index=True)


