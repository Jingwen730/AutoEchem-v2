"""a proof of concept experiment using Ru(bpy)3 in 0.1 M R-B buffer (not yet determined)
# objects of this experiment:
Done 1. make target solutions,
Done 2. calibrate the actual concentration
Done 3. count/record the volume/concentration change, and polishing or not at different scan rates or pH
Done 4. read and record the pH
Done 5. do the CV measurement with IR correction
Done 6. calculate the kobs at a certain pH
Done 7. set a function to determine whether to remake solutions
Done 8. pH titration module
Done 9. change the stock solution and inject using two valves
Done 10. read pH, calculate volume and concentrations
Done 11. determine if a new solution needs to be made
# for further functions:
for concentrated buffer, determine how to get the middle pH
"""

from alicat import FlowController
import MXII_valve as mxii

from Hardwaretesting.MFC import control_MFC
from Hardwaretesting.pump import *  # it is making copies from this file, remember to check and change the port number
from Hardwaretesting.stir import stirring
from Hardwaretesting.Valves import changing_port
import warnings
from tqdm import tqdm
from Analysis.plotCV import *
from ika.magnetic_stirrer import MagneticStirrer
import datetime
from pHmeter.pHmeter import *
from Analysis.kobs import *

plt.rcParams["figure.figsize"] = (4,3)
np.errstate(divide='ignore')
warnings.simplefilter(action='ignore', category=(FutureWarning, UserWarning))
from qualityctrl_correction import find_CVpeaks

#%%
# define hardwares using USB COM address
flow_controller = FlowController(port='COM5')
plate = MagneticStirrer(device_port='COM8')
valve_switch = mxii.MX_valve('COM7', ports=2, name='Switching', verbose=True)
valve_select = mxii.MX_valve('COM4', ports=6, name='Selection', verbose=True)

# pump is already defined in pump.py
print('Filling the pump tubing ...')
#initialize_pump()

#pumping_waste_out()
global real_flow_rates_mlpers
#real_flow_rates_mlpers=calibrate()  # in ml/s
switching_position = {'loading':1, 'injection':2}
time.sleep(5)
changing_port(valve_switch, switching_position['loading'])  # in the bubbling mode, preparing for the pH titration
time.sleep(5)
stock_solution_channels = {'diluted_acid':1,'concentrated_acid':2,'diluted_base':3,'concentrated_base':4,'water':6}
time.sleep(5)
changing_port(valve_select, stock_solution_channels['water'])
rinsing_coefficient = 0.73

#%%

def making_new_solution(c_Os_tgt, c_buffer_tgt,real_fr_mlpers, fl_time=10, initial=True):
    flow_rate = calculate_flow_rate(c_complex=c_Os_tgt, c_buffer=c_buffer_tgt)
    fl = flow_rate_setting(flow_rate)
    if initial:
        rinsing_cleaning(with_B=False, initial=initial, repeats=None, flow_rate=None)
    rinsing_cleaning(with_B=False, initial=False, repeats=2, flow_rate=fl)
    Realv, c_Os, c_buffer = making_solution(flow_rate=fl,cali_rate=real_fr_mlpers, flow_time=fl_time)
    return Realv, c_Os, c_buffer


def pH_titration(number_of_drops, stock_solution_type, initial_rpm=20): # to be optimized to use acid/base as little as possible
    stock_solution_channels = {'diluted_acid':1,'concentrated_acid':2,'diluted_base':3,'concentrated_base':4,'water':6}
    changing_port(valve_select,stock_solution_channels[stock_solution_type])
    changing_port(valve_switch,switching_position['loading'])
    flow_controller.set_pressure(160)
    icc1.set_mode_pump_rpm(3, initial_rpm)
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
        stirring(plate, 200,30)
        pH_old = pH_reading(pH_ser)
        pH = correct_pH(pH_old)
        print(pH)
        pHs.append(pH)

    stirring(plate,200, 30)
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
        for _ in tqdm(range(360)):
            time.sleep(1)  #bubbling for 6 min
    control_MFC(flow_controller, 'close')


<<<<<<< Updated upstream
def cv_at_one_pH(c_Os,  c_buffer, pH, Realv, assigned_rates=None,new_solution=False, Ru_assigned=None, pos_feedback=True, Eini_assigned=None):
=======

def run_eis(filepath, Eini):
    print('Measuring EIS at OCP and get Ru')
    eis = pstat.EIS(Eini=Eini, fl=5e5, fh=1e6, amp=0.005, fileName='EIS', header='EIS for Ru')
    eis.run()
    time.sleep(5)
    eis_data = pstat.LoadEIS('EIS', folder=filepath, model=model)
    Ru = eis_data.rZ[np.argmax(eis_data.iZ)]  # get the Ru for IR compensation
    print(f'Finished measuring EIS at OCP and get Ru: {round(Ru,2)} Ohm\n')
    print('Waiting 5 s')
    time.sleep(5)
    print('Finished waiting\n')
    return Ru

def run_cv(E_window_a, E_window_length, scan_rate, filetitle, scan_rate_idx, Ru_test_idx, Ru_test):
     # define anything you want to include in the title
    Eini_cv = E_window_a  # V, initial potential vs Ag/AgCl
    Ev1_cv = Eini_cv  # V, first vertex potential
    Ev2_cv = Eini_cv - E_window_length  # V, second vertex potential
    Efin_cv = Eini_cv  # V, final potential
    nSweeps_cv = 6  # number of sweeps
    dE_cv = 0.001  # V, potential increment
    if scan_rate >= 100:
        sens_cv = 1e-4
    elif scan_rate >= 10:
        sens_cv = 1e-5
    elif scan_rate >= 1:
        sens_cv = 1e-6  # V/A, current sensitivity
    else:
        sens_cv = 1e-6
    fileName = f'{filetitle}_{scan_rate_idx}{str(Ru_test_idx).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru_test)} Ohm_{time.strftime("%Y-%m-%d %H:%M:%S", time.localtime()).replace(":","_")}'
    header = f'CVof{filetitle}_{scan_rate}Vs_{Ru_test}_Ohm'

    cv = pstat.CV(Eini=Eini_cv, Ev1=Ev1_cv, Ev2=Ev2_cv, Efin=Efin_cv, nSweeps=nSweeps_cv, dE=dE_cv, sr=scan_rate,
                  sens=sens_cv, fileName=fileName, header=header)
    stirring(plate, 400, 30)
    cv.ircomp(Ru=Ru_test)  # Ru get from EIS
    cv.run()
    return fileName, sens_cv


def cv_at_one_pH(c_Os,  c_buffer, pH, Realv, assigned_rates=None,new_solution=False, Ru_assigned=None, pos_feedback=True, Eini_assigned=None, E_window_len=0.7):
>>>>>>> Stashed changes
    # pH = 6.84
    if assigned_rates==None:
        assigned_rates=[1, 1.5, 3,6,10,40]
    #records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [Realv, c_Os, c_buffer, pH]
    # write pH into the child_folder name
    sub_file_path = f'{main_filepath}/pH_{str(pH).zfill(4)}_Os_{round(c_Os,3)}mM_Buffer_{round(c_buffer, 3)}M_{round(Realv,2)}ml-new_{new_solution}'
    try:
        os.mkdir(sub_file_path)
    except:
        print(sub_file_path + ' already exists.')
    scan_rates =  assigned_rates # can be defined
    Ru_optimal = []
    Ru_opt_index = []
    note = f'pH_{pH}_Os_{round(c_Os,2)}mM_Buffer_{round(c_buffer, 3)}M_{Realv}ml'  # can be defined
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
        filename = 'Os_parent'  # define anything you want to include in the title
        Eini_cv = Eini_assigned # V, initial potential vs Ag/AgCl
        Ev1_cv = Eini_cv # V, first vertex potential
        Ev2_cv = Eini_cv-0.7# V, second vertex potential
        Efin_cv = Eini_cv  # V, final potential
        nSweeps_cv = 6  # number of sweeps
        dE_cv = 0.001  # V, potential increment
        if scan_rate >=100:
            sens_cv = 1e-4
        elif scan_rate>=10:
            sens_cv = 1e-5
        elif scan_rate>=1:
            sens_cv = 1e-6  # V/A, current sensitivity
        else:
            sens_cv = 1e-7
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
        #Eini=0.22
        eis = pstat.EIS(Eini=Eini, fl=5e5, fh=1e6, amp=0.005, fileName='EIS', header='EIS for Ru')
        eis.run()
        time.sleep(5)
        eis_data = pstat.LoadEIS('EIS', folder=child_filepath, model=model)
        Ru = eis_data.rZ[np.argmax(eis_data.iZ)]  # get the Ru for IR compensation
        print('Finished measuring EIS at OCP and get Ru\n')
        print('Waiting 5 s')
        time.sleep(5)
        print('Finished waiting\n')
        if Ru_assigned == None:
            Ru_list = np.arange(10, 60, 10) * Ru  # next time change it to starting from 9
            #Ru_list = np.append(Ru*10,Ru_list)
            Ru_list = np.append(Ru*1.5, Ru_list)
            Ru_list = np.append(Ru, Ru_list)
        else:
            Ru_list = sorted([Ru, Ru*2, Ru_assigned*0.8, Ru_assigned, Ru_assigned*1.2])
        # CV measurement
        if pos_feedback==True:
            tables = pd.DataFrame(columns=['Ru', 'E_c_p', 'E_a_p', 'deltaE', 'Oscillation', 'Step'])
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
                delta_E, peaks, E_c_p, E_a_p = Peak_est_during_measurement(data, scan_rate, sens_cv)
                peak_sep = np.append(peak_sep, delta_E)
                plot_CV_with_peaks(data, peaks, j,child_filepath, fileName)
                print('Finished measuring CV')
                print('Waiting 5 s')
                time.sleep(5)
                print('Finished waiting\n')
                # stirring
                # stirring(plate, stirring_time=30)
                if len(peaks) > 30 or np.max(data.i) >= 10*sens_cv:
                    print(f'Oscillation happens! Should zoom in the Ru range to find a optimal compensate value')
                    print(len(peaks))
                    osci = 1
                    tables.loc[len(tables.index)] = [Ru_list[j]] + [E_c_p] + [E_a_p] + [abs(E_c_p-E_a_p)] + [osci] + [step]
                    break
                tables.loc[len(tables.index)] = [Ru_list[j]] + [E_c_p] + [E_a_p] + [abs(E_c_p-E_a_p)] + [osci] + [step]
            if j >0:
                starting = Ru_list[j-1]
                ending = Ru_list[j]
                next_Ru = (starting + ending) / 2
            else:
                next_Ru = Ru_list[0]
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
                delta_E, peaks,E_c_p, E_a_p=Peak_est_during_measurement(data,scan_rate, sens_cv, step=2)
                plot_CV_with_peaks(data,peaks,i, child_filepath, fileName)
                peak_sep = np.append(peak_sep, delta_E)
                print('Finished measuring CV')
                print('Waiting 5 s')
                time.sleep(5)
                print('Finished waiting\n')
                # stirring
                # stirring(plate, stirring_time=30)
                if len(peaks) > 15:
                    print(f'Oscillation happens! Should zoom in the Ru range to find a optimal compensate value')
                    oscillation = 1
                    ending = next_Ru
                else:
                    oscillation = 0
                    starting = next_Ru
                tables.loc[len(tables.index)] = [old_Ru] + [E_c_p] + [E_a_p] + [abs(E_c_p - E_a_p)] + [oscillation] + [step]
                next_Ru = (ending+starting) / 2
                print("Next Ru to try:"+round(next_Ru, 3) +"Ohm")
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
            print(f'Quality Control:\nMeasuring CV at {scan_rate} V/s with compensated Ru = {Ru}_Ohm')
            fileName = f'{filename}_{k}{str(i + 1).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru)} Ohm'
            fileName_orig = f'{filename}_{k}{str(0).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru)} Ohm'
            header = f'CVof{filename}_{scan_rate}Vs_{Ru}_Ohm'
            stirring(plate, 200, 10)
            cv = pstat.CV(Eini=Eini_cv, Ev1=Ev1_cv, Ev2=Ev2_cv, Efin=Efin_cv, nSweeps=nSweeps_cv, dE=dE_cv, sr=scan_rate,
                          sens=sens_cv, fileName=fileName, header=header)
            cv.ircomp(Ru=Ru)  # Ru get from EIS
            cv.run()
            data = pstat.LoadCV(fileName, folder=child_filepath, model=model)
            p_1 = find_CVpeaks(data)
            data_orig=pstat.LoadCV(fileName_orig, folder=child_filepath, model=model)
            p_2 = find_CVpeaks(data_orig)
            diff = abs(p_1-p_2)
            delta_E, peaks, E_c_p, E_a_p=Peak_est_during_measurement(data,scan_rate, sens_cv, 1)
            print(f'Peak separation: {delta_E}')
            peak_sep = np.append(peak_sep, delta_E)
            plot_CV_with_peaks(data,peaks,i+1, child_filepath, fileName)
            print('Finished measuring CV')
            print('Waiting 5 s')
            time.sleep(5)
            print(f'Quality control: The difference between two peak separation is: {diff}')
            polishing=False
            if diff > 10 / 1000:
                try:
                    # Raise an error manually
                    raise Exception('Repolishing or reactivating is needed.')
                except Exception as e:
                    # Print the error message and pause the script, for the robotic arms
                    print(e)
                    message = f'You need to polish the electrode! pH: {pH}, scan rate: {scan_rate} V/s'
                    os.system(f'python slack-bot.py -m "{message}"')
                    polishing = True
                    #input("Press enter to continue: ")
                    #de = int(1000 * abs(peak_sep[0] - peak_sep[-1]))
                    #caname = f'CA_{scan_rate}_Vs_{de}mV'
                    #caheader = f'CAof{filename}_{scan_rate}Vs'
                    #ca = pstat.CA(Estep=0.6, Ehigh=0.6, Elow=0.61, ttot=20, sens=1e-3, fileName=caname, header=caheader, tstep=1)
                    #ca.run()
            polishing_any.append(polishing)
            tables.to_csv(f"{child_filepath}/Sum_polishing_{polishing}.csv", index=True)
            recording_ir = pd.DataFrame({'Scan rates': scan_rates, 'Ru_comp': Ru_optimal, 'Ru_idx': Ru_opt_index})
            recording_ir.to_csv(f'{sub_file_path}/Records_of_optimal_Ru.csv', index=False)
            return recording_ir, sub_file_path, polishing_any

        else:
            Ru_for_test=Ru_list[0]
            Ru_optimal = np.append(Ru_optimal, Ru_for_test)
            Ru_opt_index = np.append(Ru_opt_index, 0)
            j=0
            print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {Ru_for_test}_Ohm')
            fileName = f'{filename}_{k}{str(j).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru_for_test)} Ohm'
            header = f'CVof{filename}_{scan_rate}Vs_{Ru_for_test}_Ohm'
            stirring(plate, 200, 10)
            cv = pstat.CV(Eini=Eini_cv, Ev1=Ev1_cv, Ev2=Ev2_cv, Efin=Efin_cv, nSweeps=nSweeps_cv, dE=dE_cv,
                          sr=scan_rate,
                          sens=sens_cv, fileName=fileName, header=header)
            cv.ircomp(Ru=Ru_for_test)  # Ru get from EIS
            cv.run()
            data = pstat.LoadCV(fileName, folder=child_filepath, model=model)
            delta_E, peaks =Peak_est_during_measurement(data,scan_rate, sens_cv)
            plot_CV_with_peaks(data, peaks,j,child_filepath, fileName)
            print('Finished measuring CV')
            print('Waiting 5 s')
            time.sleep(5)
            print('Finished waiting\n')
            print('Not applicable to slow scans')
            return pd.DataFrame({'Scan rates': scan_rates, 'Ru_comp': Ru_for_test * np.ones(len(scan_rates)),
                                 'Ru_idx': 0}), sub_file_path, polishing_any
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
        control_MFC(flow_controller,'open')
        pH_titration(1, stock_solution_type)
        stirring(plate, 200 ,30)
        control_MFC(flow_controller,'close')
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

<<<<<<< Updated upstream
conditions =f'1mMOs_1mmGC_0.1MR-Bbuffer_pH' # including the complex name, the buffer type and the working electode
=======
conditions =f'0.368mM4MeOs_1mmGC_0.1MR-Bbuffer_pH' # including the complex name, the buffer type and the working electode
>>>>>>> Stashed changes
#conditions = input("Please name the filepath you want to save the data: \nNote: please at least include the complex, the buffer and the working electode")
mainpath = f'C:/Data/preliminary/Os complex/parent/{conditions}'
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
<<<<<<< Updated upstream
scan_rates=[1,10,20,100,200,800] #[1, 100, 200, 400, 800]
=======
scan_rates=[1,10,20,100,200,500,800] #[1, 100, 200, 400, 800]
scan_rates_2_rdx=[0.05] #,0.1,0.15,0.2]
>>>>>>> Stashed changes
Eini_cv_pH2=0.65
columns1=np.append(['Volume', 'Complex_mM', 'Buffer_M', 'pH', 'kobs','r2'], scan_rates)
records_total = pd.DataFrame(columns=columns1)

#%%make the new solution
Realv, c_Os, c_buffer, _=remake_solutions(2, 0.1, real_flow_rates_mlpers, flow_time=15,new_solution=True)
c_Os = c_Os * rinsing_coefficient
bubbling_N2(flow_controller, new_solution=True)
pH_old = pH_reading(pH_ser)
pH = correct_pH(pH_old)
records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [Realv, c_Os, c_buffer, round(pH,2)]

<<<<<<< Updated upstream
_,subfile, polishings=cv_at_one_pH(round(c_Os,2), round(c_buffer,2), round(pH,2), round(Realv,2), new_solution=True,assigned_rates=scan_rates, Ru_assigned=None,pos_feedback=True, Eini_assigned=round(Eini_cv_pH2-0.059*(pH-1.77),2))
records_total.loc[records_total.index[-1],scan_rates] = polishings
=======
#_,subfile, polishings=cv_at_one_pH(round(c_Os,2), round(c_buffer,2), round(pH,2), round(Realv,2), new_solution=True,assigned_rates=scan_rates, Ru_assigned=None,pos_feedback=True, Eini_assigned=get_estimated_E0(Eini_cv_pH2, pH), E_window_len=0.7)
#records_total.loc[records_total.index[-1],scan_rates] = polishings

>>>>>>> Stashed changes
#k0, slope, r_2=kobs_analysis(subfile, c_Os, 'paper',5e-6, 5e-6, dmm=1)
#records_total.loc[records_total.index[-1], ['kobs','r2']] = [k0, r_2]

#%% doing the pH titration in one solution, high-throughput fashion
while pH<12:
    if make_new_or_not(c_Os, Realv) == False:
        #Realv, c_Os, c_buffer, pH_ = remake_solutions(c_Os, c_buffer, flow_time=10, V_before=Realv,
        #                                             stock_type='diluted_base', new_solution=False, n_drops=1)
        Realv, c_Os, c_buffer, pHs_ = titrated_to_pH(pH+0.1, 'diluted_base', c_Os=c_Os, c_buffer=c_buffer,
                                                  V_before=Realv)
        pH = pHs_[-1]
        records_total.loc[len(records_total.index), ['Volume', 'Complex_mM', 'Buffer_M', 'pH']] = [Realv, c_Os, c_buffer,
                                                                                                   pH]
        time.sleep(10)
        #bubbling_N2(flow_controller, new_solution=False)
        pH_old = pH_reading(pH_ser)
        pH = correct_pH(pH_old)
<<<<<<< Updated upstream
        _,subfile, polishings=cv_at_one_pH(round(c_Os,2), round(c_buffer,2), round(pH,2), round(Realv,2), new_solution=True,assigned_rates=scan_rates, Ru_assigned=None,pos_feedback=True, Eini_assigned=round(Eini_cv_pH2-0.059*(pH-1.77),2))
        records_total.loc[records_total.index[-1], scan_rates] = polishings
        k0, slope, r_2 = kobs_analysis(subfile, c_Os, 'paper',6.1e-6, 5.1e-6,dmm=1)
        records_total.loc[records_total.index[-1], ['kobs', 'r2']] = [k0, r_2]
=======
        _, subfile, polishings = cv_at_one_pH(round(c_Os, 2), round(c_buffer, 2), round(pH, 2), round(Realv, 2),
                                              new_solution=True, assigned_rates=scan_rates_2_rdx, Ru_assigned=None,
                                              pos_feedback=False,
                                              Eini_assigned=get_estimated_E0(Eini_cv_pH2_2rdx, pH, 2), E_window_len=1.0)

        #_, subfile, polishings = cv_at_one_pH(round(c_Os, 2), round(c_buffer, 2), round(pH, 2), round(Realv, 2),
        #                                      new_solution=True, assigned_rates=scan_rates, Ru_assigned=None,
        #                                      pos_feedback=True, Eini_assigned=get_estimated_E0(Eini_cv_pH2, pH),
        #                                      E_window_len=0.7)
        #records_total.loc[records_total.index[-1], scan_rates] = polishings
        #k0, slope, r_2 = kobs_analysis(subfile, c_Os, 'paper',6.1e-6, 5.1e-6,dmm=1)
        #records_total.loc[records_total.index[-1], ['kobs', 'r2']] = [k0, r_2]
>>>>>>> Stashed changes
    else:
        print("New solution needs to be made")
        Realv, c_Os, c_buffer, pH=remake_solutions(2, 0.1, real_flow_rates_mlpers,new_solution=True)
        c_Os = c_Os * rinsing_coefficient
        records_total.loc[len(records_total.index), ['Volume','Complex_mM','Buffer_M','pH']] = [Realv, c_Os, c_buffer, pH]
        bubbling_N2(flow_controller,new_solution=True)
        _,subfile, polishings=cv_at_one_pH(round(c_Os,2), round(c_buffer,2), round(pH,2), round(Realv,2), new_solution=False,assigned_rates=scan_rates)
        records_total.loc[records_total.index[-1], scan_rates] = polishings
        k0, slope, r_2=kobs_analysis(subfile, c_Os, 'paper',5e-6, 5e-6,dmm=1)
        records_total.loc[records_total.index[-1], ['kobs','r2']] = [k0, r_2]


records_total.to_csv(f'{main_filepath}/records_allpH.csv',index=True)

