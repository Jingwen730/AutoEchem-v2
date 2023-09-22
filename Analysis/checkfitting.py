import glob, os
import shutil
from sklearn.linear_model import LinearRegression, RANSACRegressor
import numpy as np
import pytentiostats as pstat
import pandas as pd
import matplotlib.pyplot as plt
from decimal import Decimal
import matplotlib
import numpy as np
alpha=0.5
F=96485
R=8.314
T=298.15
n=1
diff_E = np.linspace(59,400,(400-59+1))
psi1 = (-0.6288 + 0.0021 * 1 * diff_E ) / (1 - 0.017 * 1 * diff_E)
psi2 = 2.18 * ((1-alpha)/np.pi)**0.5 * np.exp(-(1-alpha)**2*(F/(R*T))*n*diff_E/1000)
diff_E_table=[61,63,64,65,66,68,72,84,92,105,121,141,212]
diff_E_psi = [20,7,6,5,4,3,2,1,0.75,0.5,0.35,0.25,0.1]
plt.figure(figsize=(4,3))
plt.scatter(diff_E_table, diff_E_psi, c='r', label='Nicholson')
plt.plot(diff_E, psi1, label='Eq2')
plt.plot(diff_E, psi2, label='Eq3')
plt.xlabel('Peak separation (mV)')
plt.ylabel('Psi')
#plt.xlim([100,400])
plt.ylim([-0.05,1])
plt.legend()
plt.tight_layout()
plt.savefig('Analysis/kobs_linear_fitting-2methods-zoomedin.png')
plt.show()
