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
print(pH_reading(pH_ser))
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
#real_flow_rates_mlpers=calibrate()  # in ml/s
switching_position = {'loading':1, 'injection':2}
time.sleep(5)
changing_port(valve_switch, switching_position['loading'])  # in the bubbling mode, preparing for the pH titration
time.sleep(5)
stock_solution_channels = {'diluted_acid':1,'concentrated_acid':2,'diluted_base':3,'concentrated_base':4,'water':6}
time.sleep(5)
changing_port(valve_select, stock_solution_channels['water'])
rinsing_coefficient = 0.73

#%% test for pH titration module with a empty buffer solution
# 0.2M B-R buffer, initial pH=2.24, volume=4ml
Realv=4
c_Os=0
c_buffer=2
Realv, c_Os, c_buffer, pHs_ = titrated_to_pH(12, 'diluted_base', c_Os=c_Os, c_buffer=c_buffer,
                                             V_before=Realv)
print(pHs_)

