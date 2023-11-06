import time

import serial
import numpy as np
pH_ser = serial.Serial('COM6', 9600)
relay_ser = serial.Serial('COM10', 9600)
from sklearn.linear_model import LinearRegression
#ser = serial.Serial('COM6', 9600)  # establish serial communication

original_cali_pt = [7,0.003, 4,0.174]
orig_slope= (original_cali_pt[1] - original_cali_pt[3]) / (original_cali_pt[0] - original_cali_pt[2])
orig_intercept = original_cali_pt[1] - original_cali_pt[0] * orig_slope

def close_circuit(relay_ser):
    relay_ser.write(b'O')
    print('Relay is On')
    time.sleep(1)


def open_circuit(relay_ser):
    relay_ser.write(b'C')
    print('Relay is Off')
    time.sleep(1)

def pH_calibration(ser):
    close_circuit(relay_ser)
    input('Put the electrode into pH 7 standard solution. Press enter to continue:')
    time.sleep(5)
    pH7=pH_reading(ser, 60)
    corrected_V7 = (pH7 * orig_slope + orig_intercept)
    print(pH7)
    input('Put the electrode into pH 4 standard solution. Press enter to continue:')
    time.sleep(5)
    pH4=pH_reading(ser, 60)
    corrected_V4 = (pH4 * orig_slope + orig_intercept)
    print(pH4)
    input('Put the electrode into pH 10 standard solution. Press enter to continue:')
    time.sleep(5)
    pH10=pH_reading(ser, 60)
    corrected_V10 = (pH10 * orig_slope + orig_intercept)
    print(pH10)
    ling=LinearRegression()
    ling.fit(np.array([4, 7, 10]).reshape(-1,1), np.array([corrected_V4,corrected_V7,corrected_V10]).reshape(-1,1))
    print('pH calibration is done.')
    open_circuit(relay_ser)
    return  ling.coef_[0][0], ling.intercept_[0]


def correct_pH(readed_pH):
    actual_pH = (orig_slope*readed_pH+orig_intercept-actual_intercept) / actual_slope
    return actual_pH

def V_reading(ser, time=40):
    close_circuit(relay_ser)
    V = []
    for i in range(time):
        ser.write(b'V')
        try:
            phval=ser.readline().decode()
            phval1=float(phval.split('\r')[0])
        except:
            phval1=np.nan
        V.append(phval1)
    V_median = np.nanmedian(V)
    open_circuit(relay_ser)
    return V_median


def pH_reading_discard(ser, A, pH0):
    V =V_reading(ser)
    return A*V+pH0

def pH_reading(ser, time=40):
    close_circuit(relay_ser)
    P = []
    for i in range(time):
        ser.write(b'P')
        try:
            phval=ser.readline().decode()
            phval1=float(phval.split('\r')[0])
        except:
            phval1=np.nan
        P.append(phval1)
    P_median = np.nanmedian(P)
    open_circuit(relay_ser)
    return P_median
time.sleep(5)
#actual_slope, actual_intercept = pH_calibration(pH_ser)
<<<<<<< Updated upstream
actual_slope = -0.056335  #-0.0552
actual_intercept = 0.379865  #0.3963
=======
#actual_slope = -0.056335  #-0.0552
#actual_intercept = 0.379865  #0.3963
actual_slope = orig_slope
actual_intercept=orig_intercept
>>>>>>> Stashed changes
