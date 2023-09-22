import pandas as pd
import serial
import numpy as np
import time
def pH_reading(ser):

    ph = []
    for i in range(40):
        ser.write(b'P')
        try:
            phval=ser.readline().decode()
            phval1=float(phval.split('\r')[0])
        except:
            phval1=np.nan
        ph.append(phval1)
    pH_median = np.nanmedian(ph)
    print(f'PH:{pH_median}')
    return pH_median
#%%
import pandas as pd
df=pd.DataFrame({'Number': range(24), "pH":pH_record})
import matplotlib.pyplot as plt
plt.plot(df.Number, df.pH)
plt.show()

df.to_csv('C:\Data\preliminary\pHmeter\Titration-anyleaf-0_1M_RB_buffer\\Acid.csv', index=False)

ser.close()

#%%
import os, glob
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score
import matplotlib.pyplot as plt
filepath = 'C:\Data\preliminary\pHmeter\\03102023Titration-manual-0_1M_RB_buffer'
os.chdir(filepath)
titrations = glob.glob('*.csv')
for file in titrations:
    if file =='Base.csv':
        type = 'NaOH'
    else:
        type = 'HCl'
    df = pd.read_csv(file)
    df.loc[:,'V_uL'] = df.loc[:,'Number']*20
    plt.figure(figsize=(4,3))
    plt.scatter(df['V_uL'], df['pH'], c='black', s=20)
    lin = LinearRegression()
    lin.fit(df['V_uL'].to_numpy().reshape(-1,1), df['pH'].to_numpy().reshape(-1,1))
    pH_pred = lin.predict(np.linspace(0, 501, 100).reshape(-1,1))
    r2 = r2_score(df['pH'].to_numpy().reshape(-1,1), lin.predict(df['V_uL'].to_numpy().reshape(-1,1)))
    plt.plot(np.linspace(0, 501, 100), pH_pred, label=f'pH = {round(lin.coef_[0][0],3)}*V[μL]+{round(lin.intercept_[0],3)}\nR^2={round(r2,4)}')
    plt.legend()
    #plt.xlabel('V_NaOH /uL')
    plt.xlabel(f'V_{type} /uL')
    plt.ylabel('pH')
    plt.title(f'Titration curve of 0.1 M Britton-Robinson \nbuffer using 2 M {type}')
    plt.tight_layout()
    plt.savefig(f'titration-0_1M-RB-2M{type}.png', dpi=200)
    plt.show()

#%% calibration pH values
point_1_pH = 7.01
point_1_V = 0.01  # V
point_2_pH = 4.01
point_2_V = 0.18 #V
temp = 20
slope = -0.1984*(temp+273)
predicted_V = (point_2_pH-point_1_pH) * slope + point_1_V


'''
trash
from Arduino import Arduino
import time
from anyleaf import PhSensor, CalPt, CalSlot, OnBoard, OffBoard

board = Arduino(port='COM6') # plugged in via USB, serial com at rate 115200
board.pinMode(13, "OUTPUT")

while True:
    board.digitalWrite(13, "LOW")
    time.sleep(1)
    board.digitalWrite(13, "HIGH")
    time.sleep(1)
'''