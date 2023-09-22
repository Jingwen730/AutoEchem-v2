import warnings
import numpy as np
import pytentiostats as pstat
from ika.magnetic_stirrer import MagneticStirrer
import time,os
import datetime
import matplotlib.pyplot as plt
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences

np.errstate(divide='ignore')
warnings.simplefilter(action='ignore', category=(FutureWarning, UserWarning))

mainpath = 'C:/Data/IRcomp/Fast-kin-0601'

#port_plt = 'COM4'
#plate = MagneticStirrer(device_port=port_plt)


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
scan_rates= [0.1,0.2,0.5,2,5,10,20,50,100,200,500,1000]
#scan_rates.reverse()
sens_cvs = [1e-5,1e-5,1e-5,1e-5,1e-5,1e-5,1e-5,1e-4,1e-4,1e-4,1e-3,1e-3]
note='IRcomp'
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
    filename = 'Anthracene'  # define anything you want to include in the title
    Eini_cv = -1.5  # V, initial potential
    Ev1_cv = -1.5 # V, first vertex potential
    Ev2_cv = -2.2  # V, second vertex potential
    Efin_cv = Eini_cv  # V, final potential
    nSweeps_cv = 6  # number of sweeps
    dE_cv = 0.001  # V, potential increment
    sens_cv =sens_cvs[k]  # V/A, current sensitivity

    print('Parameters for this experiment: \n')
    print(f'Scan rates: {scan_rate}  in (V/s)')

    # stirring
    #stirring(plate, stirring_time=30)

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
    eis = pstat.EIS(Eini=Eini, fl=1e-5, fh=1e6, amp=0.005, fileName='EIS', header='EIS for Ru')
    eis.run()
    time.sleep(5)
    eis_data = pstat.LoadEIS('EIS', folder=child_filepath, model=model)
    Ru = eis_data.rZ[np.argmax(eis_data.iZ)]  # get the Ru for IR compensation
    print('Finished measuring EIS at OCP and get Ru\n')
    print('Waiting 5 s')
    time.sleep(5)
    print('Finished waiting\n')
    Ru_list = np.arange(3, 30, 3) * Ru # next time change it to starting from 9
    #Ru_list = np.append(Ru_list, Ru)
    Ru_list = np.append(Ru, Ru_list)
    # CV measurement
    peak_sep=[]
    osci=0

    for j in range(len(Ru_list)):
        print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {Ru_list[j]}_Ohm')
        fileName = f'{filename}_{str(j).zfill(3)}_{int(1000*scan_rate)}mVs_{round(Ru_list[j])} Ohm'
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
        peaks, _ = find_peaks(-data.i.reshape(-1), prominence=sens_cv/10)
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
        #stirring(plate, stirring_time=30)
        if len(peaks)>30:
            print(f'Oscillation happens! Should zoom in the Ru range to find a optimal compensate value')
            print(len(peaks))
            osci=1
            break

    print(f'Measuring CV at {scan_rate} V/s with compensated Ru = {Ru}_Ohm')
    fileName = f'{filename}_{str(j+1).zfill(3)}_{int(1000 * scan_rate)}mVs_{round(Ru)} Ohm'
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
    peaks, _ = find_peaks(-data.i.reshape(-1), prominence=sens_cv / 10)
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
    diff=abs(peak_sep[0]-peak_sep[-1])
    print(f'Quality control: The difference between two peak separation is: {diff}')
    if diff>10/1000:
        print('Repolishing or reactivating is needed.')
    de=int(1000*abs(peak_sep[0]-peak_sep[-1]))
    caname = f'CA_{scan_rate}_Vs_{de}mV'
    caheader= f'CAof{filename}_{scan_rate}Vs'
    ca=pstat.CA(Estep=1, Ehigh=1, Elow=1.01, ttot=60, sens=1e-3,fileName=caname, header=caheader,tstep=1)
    ca.run()

