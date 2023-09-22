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

from ismatec.peristaltic_pump import RegloICCFourChannel, ChannelStatus
from ika.magnetic_stirrer import MagneticStirrer
from alicat import FlowController
import MXII_valve as mxii
from Hardwaretesting.MFC import control_MFC
from Hardwaretesting.pump import *  # it is making copies from this file, remember to check and change the port number
from Hardwaretesting.stir import stirring
from Hardwaretesting.Valves import changing_port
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
valve_switch = mxii.MX_valve('COM7', ports=2, name='Switching', verbose=True)
valve_select = mxii.MX_valve('COM4', ports=6, name='Selection', verbose=True)

# pump is already defined in pump.py
print('Filling the pump tubing ...')
initialize_pump()

pumping_waste_out()
global real_flow_rates_mlpers
real_flow_rates_mlpers=calibrate()  # in ml/s
switching_position = {'loading':1, 'injection':2}
time.sleep(5)
changing_port(valve_switch, switching_position['loading'])  # in the bubbling mode, preparing for the pH titration
time.sleep(5)
stock_solution_channels = {'diluted_acid':1,'concentrated_acid':2,'diluted_base':3,'concentrated_base':4,'water':6}
time.sleep(5)
changing_port(valve_select, stock_solution_channels['water'])
rinsing_coefficient = 0.73
#A, pH0 = pH_calibration(pH_ser)
A=1
pH0=2
#%%

def making_new_solution(c_Os_tgt, c_buffer_tgt,real_fr_mlpers, fl_time=10, initial=True):
    flow_rate = calculate_flow_rate(c_complex=c_Os_tgt, c_buffer=c_buffer_tgt)
    fl = flow_rate_setting(flow_rate)
    if initial:
        rinsing_cleaning(with_B=False, initial=initial, repeats=None, flow_rate=None)
    rinsing_cleaning(with_B=False, initial=False, repeats=2, flow_rate=fl)
    Realv, c_Os, c_buffer = making_solution(flow_rate=fl,cali_rate=real_fr_mlpers, flow_time=fl_time)
    return Realv, c_Os, c_buffer


def pH_titration(number_of_drops, stock_solution_type): # to be optimized to use acid/base as little as possible
    stock_solution_channels = {'diluted_acid':1,'concentrated_acid':2,'diluted_base':3,'concentrated_base':4,'water':6}
    changing_port(valve_select,stock_solution_channels[stock_solution_type])
    changing_port(valve_switch,switching_position['loading'])
    flow_controller.set_pressure(160)
    icc1.set_mode_pump_rpm(3, 100)
    icc1.start(3)
    time.sleep(20)
    icc1.stop(3)
    pHs = []
    for i in range(number_of_drops):
        icc1.set_mode_pump_rpm(3, 20)
        icc1.start(3)
        time.sleep(5)
        changing_port(valve_switch, switching_position['injection'])
        print(f'Injecting {stock_solution_type}')
        icc1.start(3)
        time.sleep(10)
        changing_port(valve_switch,switching_position['loading'])
        time.sleep(3)
        icc1.stop(3)
        stirring(plate, 200,10)
        pH_old = pH_reading(pH_ser)
        pH = correct_pH(pH_old)
        print(pH)
        pHs.append(pH)

    stirring(plate,200, 10)
    return pHs


def flushing_pH_tubing(): #cleaning after adding acid or base
    print('Flushing tubing with water')
    changing_port(valve_select, stock_solution_channels['water'])
    icc1.set_mode_pump_rpm(3, 100)
    icc1.start(3)
    changing_port(valve_switch, switching_position['loading'])
    time.sleep(30)
    icc1.stop(3)
    print('Flushing finished.')

def after_titration(number_of_drops, c_Os_before, c_buffer_before, volume_before, v_one_drop=0.0476):
    volume_after=volume_before+number_of_drops*v_one_drop
    c_Os_after = c_Os_before*volume_before/volume_after
    c_buffer_after = c_buffer_before*volume_before/volume_after
    return volume_after, c_Os_after, c_buffer_after


def remake_solutions(c_Os, c_buffer, real_flow_rate_mlpers=None,flow_time=10,stock_type=None,n_drops=1,V_before=None, new_solution=False):
    if new_solution==True:
    # making solutions and get the exact volume, concentration, etc, write it into the foldername and a pd dataframe
        Realv, c_Os, c_buffer = making_new_solution(c_Os_tgt=c_Os,c_buffer_tgt=c_buffer,real_fr_mlpers=real_flow_rate_mlpers, fl_time=flow_time)
    else:
        assert V_before!=None, "Please provide the volume before titration"
        _=pH_titration(n_drops, stock_type)

    # calculate the c_Os, c_buffer, real_V
        Realv, c_Os, c_buffer = after_titration(number_of_drops=n_drops, c_Os_before=c_Os, c_buffer_before=c_buffer, volume_before=V_before, v_one_drop=0.0476)
        flushing_pH_tubing()
    stirring(plate, 200, 10)
    pH_old = pH_reading(pH_ser)
    pH = correct_pH(pH_old)
    return Realv, c_Os, c_buffer, pH


def bubbling_N2(flow_controller,new_solution=True):

    control_MFC(flow_controller,'open')
    if new_solution==True:
        for _ in tqdm(range(1200)):
            time.sleep(1)  #bubbling for 20 min
    else:
        for _ in tqdm(range(300)):
            time.sleep(1)  #bubbling for 6 min
    control_MFC(flow_controller, 'close')


def cv_at_one_pH(c_Os,  c_buffer, pH, Realv, assigned_rates=None,new_solution=False):
    # pH = 6.84
    if assigned_rates==None:
        assigned_rates=[1]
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
        filename = 'Fephen3'  # define anything you want to include in the title
        Eini_cv = 1.2  # V, initial potential vs Ag/AgCl
        Ev1_cv = 1.2 # V, first vertex potential
        Ev2_cv = 0.6 # V, second vertex potential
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
        #Eini = np.mean(ocp_data.E)  # which is used in EIS
        Eini=0.22
        eis = pstat.EIS(Eini=Eini, fl=5e5, fh=1e6, amp=0.005, fileName='EIS', header='EIS for Ru')
        eis.run()
        time.sleep(5)
        eis_data = pstat.LoadEIS('EIS', folder=child_filepath, model=model)
        Ru = eis_data.rZ[np.argmax(eis_data.iZ)]  # get the Ru for IR compensation
        print('Finished measuring EIS at OCP and get Ru\n')
        print('Waiting 5 s')
        time.sleep(5)
        print('Finished waiting\n')
        Ru_list = np.arange(10, 60, 3) * Ru  # next time change it to starting from 9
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
                width = 1 # old version is 1
            else:
                width = 2
            peaks, _ = find_peaks(-data.i.reshape(-1),
                                  prominence=max(abs(np.min(filteredc2i) - np.max(filteredc2i)) / 100, sens_cv/ 100),
                                  width=width)

            print(f'Peak separation: {delta_E}')
            peak_sep = np.append(peak_sep, delta_E)
            plt.figure(j)
            plt.plot(data.E, -data.i)
            plt.scatter(data.E[peaks],-data.i[peaks],marker='x',color='red')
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
        plt.scatter(data.E[peaks], -data.i[peaks], marker='x', color='red')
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
                input("Press enter to continue: ")
                #de = int(1000 * abs(peak_sep[0] - peak_sep[-1]))
                #caname = f'CA_{scan_rate}_Vs_{de}mV'
                #caheader = f'CAof{filename}_{scan_rate}Vs'
                #ca = pstat.CA(Estep=0.6, Ehigh=0.6, Elow=0.61, ttot=20, sens=1e-3, fileName=caname, header=caheader, tstep=1)
                #ca.run()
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


def titrated_to_pH(pH_target, stock_solution_type, c_Os=2, c_buffer=1, V_before=2):
    pH_list = []
    pH_old = pH_reading(pH_ser)
    pH = correct_pH(pH_old)
    print(pH)
    pH_list.append(pH)
    count = 0
    while pH < pH_target:
        count +=1
        pH_titration(1, stock_solution_type)
        stirring(plate, 200 ,10)
        pH_old = pH_reading(pH_ser)
        pH = correct_pH(pH_old)
        pH_list.append(pH)
        print(pH)
    print(f'{count} drops added.')
    flushing_pH_tubing()
    Realv, c_Os, c_buffer = after_titration(number_of_drops=count, c_Os_before=c_Os, c_buffer_before=c_buffer,
                                            volume_before=V_before, v_one_drop=0.0476)
    return Realv, c_Os, c_buffer, pH_list


def pH_near_pKa(c_b_target, pH_target, stock_solution_type, flow_time=7):
    Realv, _, c_buffer = making_new_solution(0,c_b_target,real_flow_rates_mlpers, fl_time=flow_time, initial=True)
    Realv, _, c_buffer, pHs_ = titrated_to_pH(pH_target, stock_solution_type, c_Os=0, c_buffer=c_buffer, V_before=Realv)
    return Realv, _, c_buffer, pHs_[-1]


def add_Os_to_buffer(Realv, c_Os_target, c_buffer_target, c_Os_stock=5):
    V_Os_expected = c_Os_target * Realv / (c_Os_stock-c_Os_target)
    fl_cl1_t = V_Os_expected / real_flow_rates_mlpers[1]
    icc2.start(1)
    time.sleep(fl_cl1_t)
    icc2.stop(1)
    total_v = Realv + V_Os_expected
    real_c_Os = c_Os_target*rinsing_coefficient
    real_c_buffer = c_buffer_target * Realv / total_v
    pH_old = pH_reading(pH_ser)
    pH = correct_pH(pH_old)
    return real_c_Os, real_c_buffer, total_v, pH




#%% experiment process:

conditions =f'2mMFephen3_1mmGC_0.1MR-Bbuffer' # including the complex name, the buffer type and the working electode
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
scan_rates=[1] #,6,10,40,100,250,400]
columns1=np.append(['Volume', 'Complex_mM', 'Buffer_M', 'pH', 'kobs','r2'], scan_rates)
records_total = pd.DataFrame(columns=columns1)

#%%make the new solution
Realv, c_Os, c_buffer, _=remake_solutions(2, 0.1, real_flow_rates_mlpers, flow_time=15,new_solution=True)
c_Os = c_Os * rinsing_coefficient
bubbling_N2(flow_controller, new_solution=True)
pH_old = pH_reading(pH_ser)
pH = correct_pH(pH_old)
records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [Realv, c_Os, c_buffer, round(pH,2)]

_,subfile, polishings=cv_at_one_pH(round(c_Os,2), round(c_buffer,2), round(pH,2), round(Realv,2), new_solution=True,assigned_rates=scan_rates)
records_total.loc[records_total.index[-1],scan_rates] = polishings
k0, slope, r_2=kobs_analysis(subfile, c_Os, 'paper',6.1e-6, 5.1e-6, dmm=1)
records_total.loc[records_total.index[-1], ['kobs','r2']] = [k0, r_2]

#%% doing the pH titration in one solution
while pH<7:
    if make_new_or_not(c_Os, Realv) == False:
        #Realv, c_Os, c_buffer, pH_ = remake_solutions(c_Os, c_buffer, flow_time=10, V_before=Realv,
        #                                             stock_type='diluted_base', new_solution=False, n_drops=1)
        Realv, c_Os, c_buffer, pHs_ = titrated_to_pH(pH+1, 'diluted_base', c_Os=c_Os, c_buffer=c_buffer,
                                                  V_before=Realv)
        pH = pHs_[-1]
        records_total.loc[len(records_total.index), ['Volume', 'Complex_mM', 'Buffer_M', 'pH']] = [Realv, c_Os, c_buffer,
                                                                                                   pH]
        time.sleep(10)
        bubbling_N2(flow_controller, new_solution=False)
        _, subfile, polishings = cv_at_one_pH(round(c_Os,2), round(c_buffer,2), round(pH,2), round(Realv,2), new_solution=False,assigned_rates=scan_rates)
        records_total.loc[records_total.index[-1], scan_rates] = polishings
        k0, slope, r_2 = kobs_analysis(subfile, c_Os, 'paper',6.1e-6, 5.1e-6,dmm=1)
        records_total.loc[records_total.index[-1], ['kobs', 'r2']] = [k0, r_2]
    else:
        print("New solution needs to be made")
        Realv, c_Os, c_buffer, pH=remake_solutions(2, 0.1, real_flow_rates_mlpers,new_solution=True)
        c_Os = c_Os * rinsing_coefficient
        records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [Realv, c_Os, c_buffer, pH]
        bubbling_N2(flow_controller,new_solution=True)
        _,subfile, polishings=cv_at_one_pH(round(c_Os,2), round(c_buffer,2), round(pH,2), round(Realv,2), new_solution=False,assigned_rates=scan_rates)
        records_total.loc[records_total.index[-1], scan_rates] = polishings
        k0, slope, r_2=kobs_analysis(subfile, c_Os, 'paper',6.1e-6, 5.1e-6,dmm=1)
        records_total.loc[records_total.index[-1], ['kobs','r2']] = [k0, r_2]


records_total.to_csv(f'{main_filepath}/records_allpH-1.csv',index=True)
records_t=records_total.dropna()
records_t.to_csv(f'{main_filepath}/records_allpH-1-1.csv',index=True)

#%% could be used as a proof-of-concept for Fe(phen)3SO4, fining screening from the lowest to the highest pH
os.chdir('C:\Data\preliminary\Autotest\\2mMFe_phen3_GC_0.1MR-Bbuffer\\2023-05-29')
records_total = pd.DataFrame(columns=['Volume', 'Complex_mM', 'Buffer_M', 'pH', 'kobs','r2', 1,3,10])
#records_total1=pd.read_csv('records_allpH.csv').dropna().iloc[:-1]
for dir in os.listdir():
    Realv+=0.047
    pH=float(dir.split('pH_')[-1].split('_')[0])
    c_Os=2.5*3/Realv
    k0, slope, r_2 = kobs_analysis(f'C:\Data\preliminary\Autotest\\2mMFe_phen3_GC_0.1MR-Bbuffer\\2023-05-29\\{dir}', c_Os, 'paper', 4.9e-6, 4.9e-6)
    records_total.loc[len(records_total.index), ['pH','kobs', 'r2']] = [pH,k0, r_2]

records_3pts = records_total.copy()
plt.scatter(records_3pts.pH, np.log10(records_3pts.kobs.tolist()))
plt.show()
#%% for visualization
import numpy as np
import matplotlib.pyplot as plt

def _get_perp_line(current_seg, out_of_page, linewidth):
    perp = np.cross(current_seg, out_of_page)[0:2]
    perp_unit = _get_unit_vector(perp)
    current_seg_perp_line = perp_unit*linewidth
    return current_seg_perp_line

def _get_unit_vector(vector):
    vector_size = (vector[0]**2 + vector[1]**2)**0.5
    vector_unit = vector / vector_size
    return vector_unit[0:2]

def colored_line(x, y,ax, z=None, line_width=0.01, MAP='jet', figsize=(5,4),):
    # use pcolormesh to make interpolated rectangles
    num_pts = len(x)
    [xs, ys, zs] = [
        np.zeros((num_pts,2)),
        np.zeros((num_pts,2)),
        np.zeros((num_pts,2))
    ]

    dist = 0
    out_of_page = [0, 0, 1]
    for i in range(num_pts):
        # set the colors and the x,y locations of the source line
        xs[i][0] = x[i]
        ys[i][0] = y[i]
        if i > 0:
            x_delta =  x[i] - x[i-1]
            y_delta =  y[i] - y[i-1]
            seg_length = (x_delta**2 + y_delta**2)**0.5
            dist += seg_length
            zs[i] = [dist, dist]

        # define the offset perpendicular points
        if i == num_pts - 1:
            current_seg = [x[i]-x[i-1], y[i]-y[i-1], 0]
        else:
            current_seg = [x[i+1]-x[i], y[i+1]-y[i], 0]
        current_seg_perp = _get_perp_line(
            current_seg, out_of_page, line_width)
        if i == 0 or i == num_pts - 1:
            xs[i][1] = xs[i][0] + current_seg_perp[0]
            ys[i][1] = ys[i][0] + current_seg_perp[1]
            continue
        current_pt = [x[i], y[i]]
        current_seg_unit = _get_unit_vector(current_seg)
        previous_seg = [x[i]-x[i-1], y[i]-y[i-1], 0]
        previous_seg_perp = _get_perp_line(
            previous_seg, out_of_page, line_width)
        previous_seg_unit = _get_unit_vector(previous_seg)
        # current_pt + previous_seg_perp + scalar * previous_seg_unit =
        # current_pt + current_seg_perp - scalar * current_seg_unit =
        scalar = (
            (current_seg_perp - previous_seg_perp) /
            (previous_seg_unit + current_seg_unit)
        )
        new_pt = current_pt + previous_seg_perp + scalar[0] * previous_seg_unit
        xs[i][1] = new_pt[0]
        ys[i][1] = new_pt[1]

    #fig, ax = plt.subplots(figsize=figsize)
    cm = plt.get_cmap(MAP)
    ax.pcolormesh(xs, ys, zs, shading='gouraud', cmap=cm)
    #plt.axis('scaled')
    #plt.show()
#%%
bigpath='C:\Data\preliminary\Autotest\\2mMFe_phen3_GC_0.1MR-Bbuffer'
os.chdir(bigpath)
rec=pd.read_csv('summary-pH-kbs-auto-1repeats-acid.csv')
fig, ax = plt.subplots(figsize=(4.5,3.5))
for date in rec['Date'].unique()[:]:
    records_total = rec[rec['Date']==date].copy()
    pH_all = records_total['pH'].to_numpy()
    kobs_all = np.log10(records_total['kobs'].to_numpy())
    polishings = np.where(records_total.iloc[:,7:]==True)[0]
    colored_line(pH_all, kobs_all, ax, line_width=0.001)
    plt.scatter(pH_all, kobs_all, label=f'{date}')
    #plt.scatter(pH_all[polishings], kobs_all[polishings]+0.1, marker='x', color='red')
#plt.scatter(pH_all[polishings], kobs_all[polishings] + 0.1, marker='x', color='red',label='reactivation')

#plt.ylim([np.log10(rec['kobs'].min()) - 0.2*(np.log10(rec['kobs'].max())-np.log10(rec['kobs'].min())),np.log10(rec['kobs'].max()) + 0.2* (np.log10(rec['kobs'].max())-np.log10(rec['kobs'].min()))])
plt.xlim([rec['pH'].min() - 0.2*(rec['pH'].max()-rec['pH'].min()),rec['pH'].max() + 0.2* (rec['pH'].max()-rec['pH'].min())])
plt.ylim([-2,0])
plt.xlabel('pH')
plt.ylabel('log10($k_{obs}$/(cm/s))')
plt.locator_params(axis='y', nbins=5)
plt.legend()
plt.tight_layout()
plt.savefig(f'{bigpath}/kinetic-pH-acid-0703-1.jpg',dpi=300)
plt.savefig(f'{bigpath}/kinetic-pH-acid-0703-1.svg', format='svg',dpi=300)

#plt.show()

#%% peak separation of a certain scan rate against pH
df_sum = pd.DataFrame([])
for date in ['2023-05-26','2023-05-27','2023-05-29']:
    main_filepath=f'C:\Data\preliminary\Autotest\\2mMFe_phen3_GC_0.1MR-Bbuffer\\{date}'
    os.chdir(main_filepath)
    directories=[d for d in os.listdir(os.getcwd()) if os.path.isdir(d)]

    for dir in directories:
        pH = float(dir.split('pH_')[-1].split('_')[0])
        sum1=pd.read_csv(f"{main_filepath}/{dir}/IR corrected/Peak_feature.csv")
        pHs = np.ones(len(sum1)) * pH
        sum1 = pd.concat([sum1, pd.DataFrame({'pH':pHs}).reset_index(drop=True)], axis=1)
        sum1 = pd.concat([sum1, pd.DataFrame({'date':int(''.join(date.split('-')))*np.ones(len(sum1))}).reset_index(drop=True)], axis=1)
        df_sum = pd.concat([df_sum.reset_index(drop=True), sum1.reset_index(drop=True)], axis=0)
        #df_sum = pd.concat([df_sum.reset_index(drop=True), ], axis=0, ignore_index=True)
        df_sum = df_sum.reset_index(drop=True)
df_sum = df_sum[df_sum.pH < 8].copy()
df_sum=df_sum.drop([6,7,8,9,10])
#%%
for sr in df_sum['scan_rate'].unique()[:6]:
    fig,ax = plt.subplots(figsize=(4.5, 2.5))
    for date1 in df_sum['date'].unique():
        df_sum1=df_sum[df_sum['date']==date1].copy()
        df_scan = df_sum1[df_sum1['scan_rate'] == sr].sort_values(by='pH')
        pH_all=df_scan['pH'].to_numpy()
        colored_line(pH_all, (1000 * df_scan['diff_E']).to_numpy(), ax, line_width=0.001, figsize=(4.5,2.5))
        plt.scatter(pH_all, df_scan['diff_E'] * 1000, label=f"{int(date1)}")
    #plt.plot(df_scan['pH'], df_scan['diff_E']*1000)
    plt.xlabel('pH')
    plt.ylabel('Peak separation (mV)')
    plt.ylim([1000*(df_sum['diff_E'].min() - 0.2 * (df_sum['diff_E'].max() - df_sum['diff_E'].min())), 1000*(df_sum['diff_E'].max() + 0.2 * (df_sum['diff_E'].max() -df_sum['diff_E'].min()))])
    plt.xlim([2,8.1])
    plt.title(f'{round(sr, 1)} V/s')
    plt.legend(bbox_to_anchor=[1.01,1.05])
    plt.tight_layout()
    plt.savefig(f'{bigpath}/ACIDdeltaE-pH-{sr}Vs.jpg',dpi=300)
    plt.show()

# redox potential of a certain scan rate against pH
for sr in df_sum['scan_rate'].unique()[:6]:
    fig,ax = plt.subplots(figsize=(4.5,2.5))
    for date1 in df_sum['date'].unique():
        df_sum1=df_sum[df_sum['date']==date1].copy()
        df_scan = df_sum1[df_sum1['scan_rate'] == sr].sort_values(by='pH')
        redox_p = (df_scan['E_a'] + df_scan['E_c']) / 2
        pH_all=df_scan['pH'].to_numpy()
        colored_line(pH_all, (1000 * redox_p).to_numpy(), ax, line_width=0.001, figsize=(4.5,2.5))
        plt.scatter(pH_all, redox_p * 1000, label=f"{int(date1)}")
    #plt.plot(df_scan['pH'], df_scan['diff_E']*1000)
    plt.xlabel('pH')
    plt.ylabel('Redox potential vs Ag/AgCl (V)')
    plt.ylim([850,950])
    #plt.ylim([1000*(redox_p.min() - 0.5 * (redox_p.max() - redox_p.min())), 1000*(redox_p.max() + 0.5 * (redox_p.max() -redox_p.min()))])
    plt.xlim([2,8.1])
    plt.title(f'{round(sr, 1)} V/s')
    plt.legend(bbox_to_anchor=[1.01,1.05])
    plt.tight_layout()
    plt.savefig(f'{bigpath}/ACIDhalfE-pH-{sr}Vs.jpg',dpi=300)
    plt.show()
