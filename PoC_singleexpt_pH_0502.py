"""a proof of concept experiment using Ferricyanide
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

# define hardwares using USB COM address
flow_controller = FlowController(port='COM5')
plate = MagneticStirrer(device_port='COM8')
valve_switch = mxii.MX_valve('COM7', ports=2, name='Switching', verbose=True)
valve_select = mxii.MX_valve('COM4', ports=6, name='Selection', verbose=True)
pH_ser = serial.Serial('COM6', 9600)
# pump is already defined in pump.py
initialize_pump()
global real_flow_rates_mlpers
real_flow_rates_mlpers=calibrate()  # in ml/s
switching_position = {'loading':1, 'injection':2}
changing_port(valve_switch, switching_position['loading'])  # in the bubbling mode, preparing for the pH titration
stock_solution_channels = {'diluted_acid':1,'concentrated_acid':2,'diluted_base':3,'concentrated_base':4,'water':6}
changing_port(valve_select, stock_solution_channels['water'])
rinsing_coefficient = 0.73
#A, pH0 = pH_calibration(pH_ser)
A=1
pH0=2
#%%

def making_new_solution(c_Os_tgt, c_buffer_tgt,real_fr_mlpers, fl_time=10, initial=True):
    flow_rate = calculate_flow_rate(c_complex=c_Os_tgt, c_buffer_stock=2, c_buffer=c_buffer_tgt)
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
    flow_controller.set_pressure(0)
    icc1.set_mode_pump_rpm(3, 20)

    pHs = []
    for i in range(number_of_drops):
        icc1.start(3)
        time.sleep(5)
        changing_port(valve_switch, switching_position['injection'])
        print(f'Injecting {stock_solution_type}')
        time.sleep(5)
        changing_port(valve_switch,switching_position['loading'])
        time.sleep(1)
        icc1.stop(3)
        stirring(plate, 200,10)
        pH = pH_reading(pH_ser)
        print(pH)
        pHs.append(pH)

    stirring(plate,200, 10)
    return pHs


def flushing_pH_tubing(): #cleaning after adding acid or base
    print('Flushing tubing with water')
    changing_port(valve_select, stock_solution_channels['water'])
    icc1.set_mode_pump_rpm(3, 50)
    icc1.start(3)
    changing_port(valve_switch, switching_position['loading'])
    time.sleep(10)
    icc1.stop(3)
    print('Flushing finished.')

def after_titration(number_of_drops, c_Os_before, c_buffer_before, volume_before, v_one_drop=0.0212):
    volume_after=volume_before+number_of_drops*v_one_drop
    c_Os_after = c_Os_before*volume_before/volume_after
    c_buffer_after = c_buffer_before*volume_before/volume_after
    return volume_after, c_Os_after, c_buffer_after


def remake_solutions(c_Os, c_buffer, real_flow_rate_mlpers,flow_time=10,stock_type=None,n_drops=1,V_before=None, new_solution=False):
    if new_solution==True:
    # making solutions and get the exact volume, concentration, etc, write it into the foldername and a pd dataframe
        Realv, c_Os, c_buffer = making_new_solution(c_Os_tgt=c_Os,c_buffer_tgt=c_buffer,real_fr_mlpers=real_flow_rate_mlpers, fl_time=flow_time)
    else:
        assert V_before!=None, "Please provide the volume before titration"
        pH_titration(n_drops, stock_type)

    # calculate the c_Os, c_buffer, real_V
        Realv, c_Os, c_buffer = after_titration(number_of_drops=n_drops, c_Os_before=c_Os, c_buffer_before=c_buffer, volume_before=V_before, v_one_drop=0.0212)
    stirring(plate)
    pH = pH_reading(pH_ser)
    return Realv, c_Os, c_buffer, pH


def bubbling_N2(flow_controller,new_solution=True):

    control_MFC(flow_controller,'open')
    if new_solution==True:
        for _ in tqdm(range(1200)):
            time.sleep(1)  #bubbling for 20 min
    else:
        for _ in tqdm(range(300)):
            time.sleep(1)  #bubbling for 5 min
    control_MFC(flow_controller, 'close')


def cv_at_one_pH(c_Os, c_buffer, pH, Realv, new_solution=False):
    # pH = 6.84
    records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [Realv, c_Os, c_buffer, pH]
    # write pH into the child_folder name
    sub_file_path = f'{main_filepath}/{datetime_str}-pH_{pH}_Os_{round(c_Os,2)}mM_Buffer_{round(c_buffer, 3)}M_{Realv}ml'
    try:
        os.mkdir(sub_file_path)
    except:
        print(sub_file_path + ' already exists.')

    scan_rates = [1, 3, 10, 20, 40]  # can be defined
    sens_cvs = [1e-5, 1e-4, 1e-4, 1e-3, 1e-3]  # can be defined
    Ru_optimal = []
    Ru_opt_index = []
    note = f'pH_{pH}_Os_{round(c_Os,2)}mM_Buffer_{round(c_buffer, 3)}M_{Realv}ml'  # can be defined
    polishing_any=[]
    for k in range(len(scan_rates)):
        scan_rate = scan_rates[k]
        adding = f'{note}_{scan_rate}_V'
        child_filepath = os.path.join(sub_file_path, adding) + '/'
        try:
            os.mkdir(child_filepath)
        except:
            print(child_filepath + ' already exists.')
        model = 'chi760e'
        path = 'C:/chi'  # Folder where the chi760e.exe is located
        pstat.Setup(model=model, path_exe=path, folder=child_filepath)
        # CV in loops
        filename = 'Ferricyanide'  # define anything you want to include in the title
        Eini_cv = 0.65  # V, initial potential vs Ag/AgCl
        Ev1_cv = -0.15 # V, first vertex potential
        Ev2_cv = 0.65 # V, second vertex potential
        Efin_cv = Eini_cv  # V, final potential
        nSweeps_cv = 6  # number of sweeps
        dE_cv = 0.001  # V, potential increment
        sens_cv = sens_cvs[k]  # V/A, current sensitivity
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
        eis = pstat.EIS(Eini=Eini, fl=1e3, fh=1e6, amp=0.005, fileName='EIS', header='EIS for Ru')
        eis.run()
        time.sleep(5)
        eis_data = pstat.LoadEIS('EIS', folder=child_filepath, model=model)
        Ru = eis_data.rZ[np.argmax(eis_data.iZ)]  # get the Ru for IR compensation
        print('Finished measuring EIS at OCP and get Ru\n')
        print('Waiting 5 s')
        time.sleep(5)
        print('Finished waiting\n')
        Ru_list = np.arange(6, 60, 3) * Ru  # next time change it to starting from 9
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
            stirring(plate, 200,20)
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
            stirring(plate, 200,20)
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
            if (np.sum(tables.Oscillation[j:]) >=1)&(np.abs(tables['Ru'].iloc[-2] - tables['Ru'].iloc[-1]) <= max(1, Ru/20)) | (i > j + 10):
                break
        try: print(f"The optimal Ru for IR compensation is: {tables[tables.Oscillation==1]['Ru'].iloc[-1]}")
        except: print(f"The optimal Ru for IR compensation is: {tables['Ru'].iloc[-1]}")
        Ru_optimal = np.append(Ru_optimal,tables[tables.Oscillation==1]['Ru'].iloc[-1])
        Ru_opt_index = np.append(Ru_opt_index, tables[tables.Oscillation==1].index[-1])
        print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {Ru}_Ohm')
        fileName = f'{filename}_{k}{str(i + 1).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru)} Ohm'
        header = f'CVof{filename}_{scan_rate}Vs_{Ru}_Ohm'
        stirring(plate, 200, 20)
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

            de = int(1000 * abs(peak_sep[0] - peak_sep[-1]))
            caname = f'CA_{scan_rate}_Vs_{de}mV'
            caheader = f'CAof{filename}_{scan_rate}Vs'
            ca = pstat.CA(Estep=-1, Ehigh=-1, Elow=-1.01, ttot=60, sens=1e-3, fileName=caname, header=caheader, tstep=1)
            ca.run()
        polishing_any.append(polishing)
        tables.to_csv(f"{child_filepath}/Sum_polishing_{polishing}.csv", index=True)
    recording_ir = pd.DataFrame({'Scan rates':scan_rates,'Ru_comp': Ru_optimal, 'Ru_idx': Ru_opt_index})
    recording_ir.to_csv(f'{sub_file_path}/Records_of_optimal_Ru.csv', index=False)
    return recording_ir, sub_file_path, polishing_any
    # one function including post-analysis of the collected data and return the kobs value


def kobs_analysis(sub_file_path, c_Os, assumption):
    find_corrected_files(sub_file_path)
    wholedata = visualization_corrected_files(sub_file_path)
    data = DATA_PROCESSOR(wholedata, c_Os, diameter_mm=3, st_c=50, st_a=50)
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
    pH = pH_reading(pH_ser)
    pH_list.append(pH)
    count = 0
    while pH < pH_target:
        count +=1
        pH_titration(1, stock_solution_type)
        stirring(plate, 200 ,10)
        pH = pH_reading(pH_ser)
        pH_list.append(pH)
        print(pH)
    print(f'{count} drops added.')
    flushing_pH_tubing()
    Realv, c_Os, c_buffer = after_titration(number_of_drops=count, c_Os_before=c_Os, c_buffer_before=c_buffer,
                                            volume_before=V_before, v_one_drop=0.0212)
    return Realv, c_Os, c_buffer, pH_list


def pH_near_pKa(pH_target, stock_solution_type, flow_time=7):
    Realv, _, c_buffer = making_new_solution(0,2,real_flow_rates_mlpers, fl_time=flow_time, initial=True)
    Realv, _, c_buffer = titrated_to_pH(pH_target, stock_solution_type, c_Os=0, c_buffer=c_buffer, V_before=Realv)
    return Realv, _, c_buffer

#%% experiment process:

conditions =f'2mMFerricyanide_Pt_1MKCl' # including the complex name, the buffer type and the working electode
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
records_total = pd.DataFrame(columns=['Volume', 'Complex_mM', 'Buffer_M', 'pH', 'kobs','r2', 1,3,10,20,40])
Realv, c_Os, c_buffer, pH=remake_solutions(0, 1, real_flow_rates_mlpers,new_solution=True)
c_Os = c_Os * rinsing_coefficient
records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [Realv, c_Os, c_buffer, pH]
bubbling_N2(flow_controller,True)
_,subfile, polishings=cv_at_one_pH(c_Os, c_buffer, pH, Realv, new_solution=False)
records_total.loc[records_total.index[-1], [1,3,10,20,40]] = polishings

k0, slope, r_2=kobs_analysis(subfile, c_Os, 'paper')
records_total.loc[records_total.index[-1], ['kobs','r2']] = [k0, r_2]

records_total.to_csv(f'{mainpath}/records_allpH.csv',index=False)
#%%
#pH titration module
#Done: change the stock solution and inject using two valves
#Done: read pH, calculate volume and concentrations
#determine if a new solution needs to be made

Realv, c_Os, c_buffer, pH = remake_solutions(0,2, real_flow_rates_mlpers,flow_time=10, V_before=0,stock_type='diluted_base',new_solution=True, n_drops=1)
make_new_or_not(c_Os, Realv)
# titrate to a desired pH:
Realv, c_Os, c_buffer, pH_change = titrated_to_pH(4, 'diluted_base', 0, c_buffer, Realv)
n_drop=1
pH_titration(n_drop,'diluted_base')  # bugs under for loop. change the n_drops instead of using for loop for pH_titration
stirring(plate,200, 10)
pH = pH_reading(pH_ser)
flushing_pH_tubing()
print(pH)
#if make_new_or_not(c_Os,Realv)==False:
Realv, c_Os, c_buffer,pH=remake_solutions(c_Os, c_buffer, real_flow_rates_mlpers,V_before=Realv,stock_type='diluted_base',new_solution=False)
#else:
#    Realv, c_Os, c_buffer, pH = remake_solutions(2.5 ,1, real_flow_rates_mlpers, new_solution=True)

print(Realv)


# make concentrated buffer: titrate first, and then record the volume. And then pump some complex into this solution until say 1 mM reached.
# To dilute it, need to pump the concentrated out first, record the volume, and then pump some water+complex into this solution



#%% could be used as a proof-of-concept for Ru(bpy)3Cl2, fining screening from the lowest to the highest pH
