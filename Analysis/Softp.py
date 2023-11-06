import numpy as np
import pandas as pd
import softpotato as sp
import matplotlib.pyplot as plt
import matplotlib
from sklearn.linear_model import LinearRegression
#matplotlib.use('Tkagg')
from scipy.stats import linregress

#%% visualization of soft potato simulation and make a table of k and corresponding peak separations
df = pd.read_csv('C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.2MR-Bbuffer\\2023-09-15\sum-allpH_allv-0918.csv')
disc = sp.calculate.MicroDisc(a=1e-4)
a=0.01*np.pi
n=1
<<<<<<< Updated upstream
Do=5e-6
Dr=5e-6
cR=0
E0=0.673
cO=7e-7
alpha=0.5
noise=0
k0a=np.logspace(-4, -3, 50)
scan_rates = [0.0001,0.001, 0.01,0.05, 0.07,0.09,0.1,0.15,0.2]
diff_Ess = np.zeros((len(k0a),4))
residuals = []
costs=[]
=======
Do=2.6e-5
Dr=2.6e-5
cR=0
E0=0.673
cO=1e-6
alpha=0.5
noise=0
k0a=np.logspace(0,0.8, 200)
scan_rates = [10, 20, 40, 80, 100, 200, 400, 800, 1000]
diff_Ea = np.zeros((len(k0a),len(scan_rates)))
diff_Ec = np.zeros((len(k0a),len(scan_rates)))

>>>>>>> Stashed changes
for mm in range(len(k0a)):
    k0=k0a[mm]
    #df_selected_pH=df[df.pH==pH]
    alli = np.zeros((1200, len(scan_rates)))
    diff_Es = np.zeros((len(scan_rates)))
    E1 = np.zeros((len(scan_rates)))
    E2 = np.zeros((len(scan_rates)))
    for i in range(len(scan_rates)):
        wf = sp.technique.Sweep(0.3,0.9, scan_rates[i], 0.001, 4)
        sim = sp.simulate.E(wf, n, a, E0, cO, cR, Do, Dr, k0, alpha)
        #sim = sp.simulate.E(n=n,DO=Do,DR=Dr,cOb=cO, cRb=cR,E0=E0,ks=k0,alpha=alpha)
        sim.run()
        e1=wf.E[np.where(wf.E==0.3)[0][2]:]
        i1=sim.i[np.where(wf.E==0.3)[0][2]:]
        diff_E = abs(e1[i1.argmax()]-e1[i1.argmin()])
        alli[:,i] = i1
        diff_Es[i] = diff_E
        E1[i] = e1[i1.argmax()]
        E2[i] = e1[i1.argmin()]
<<<<<<< Updated upstream
diff_Ess[mm] = diff_Es[[3,6,7,8]]
df_Es_cheaksheet = pd.DataFrame(diff_Ess)
df_Es_cheaksheet.columns = [0.05, 0.1, 0.15, 0.2]
=======
    diff_Ea[mm,:] = E1-E2
    #diff_Ec[mm,:] = E2-E0
df_Es_cheaksheet = pd.DataFrame(diff_Ea)
df_Es_cheaksheet.columns = scan_rates
#df_Es_cheaksheet = pd.DataFrame(np.append(diff_Ea, diff_Ec,axis=1))
#df_Es_cheaksheet.columns = np.append(scan_rates, scan_rates)
>>>>>>> Stashed changes
df_Es_cheaksheet['k'] = k0a
df_Es_cheaksheet.to_csv('trumpet_fitting/cheatsheet-delE2.csv', index=False)
    #    plt.plot(wf.E[np.where(wf.E==0.3)[0][2]:], sim.i[np.where(wf.E==0.3)[0][2]:], label=f'{scan_rates[i]}V/s, {round(diff_E*1000)} mV')
    #plt.legend(bbox_to_anchor=(1.05, 1.0), loc='upper left')
    #plt.xlabel("E / V")
    #plt.ylabel("i / A")
    #plt.title(f'Simulation of Os(iii-iv)CVs with log10(kobs)={round(np.log10(k0),3)}')
    #plt.tight_layout()
    #plt.savefig(f'trumpet_fitting/Os_iii-iv_log10kobs{round(np.log10(k0),2)}.png')
    #plt.show()
    #residual=sum([abs(df_selected_pH.delE2.to_numpy()[i] - diff_Es[[3,6,7,8]][i]) for i in range(4)])
    #cost= mean_squared_error(diff_Es[[3,6,7,8]],df_selected_pH.delE2.to_numpy())
    #residuals=np.append(residuals,residual)
    #costs=np.append(costs, cost)
#print(f'optimal k for fitting with pH {pH}: k={k0a[np.argmin(costs)]}, log10={np.log10(k0a[np.argmin(costs)])}')
#%% Trumpet plot visualization
plt.figure()
plt.plot(np.log10(scan_rates), E2)
plt.plot(np.log10(scan_rates), E1)
#plt.scatter(np.log10(scan_rates), E2)
#plt.scatter(np.log10(scan_rates), E1)
plt.xlabel("log(v(V/s))")
plt.ylabel("E / V")
plt.title('Trumpet plot')
plt.tight_layout()
plt.show()

#%% linear fitting (old version)
plt.figure()
psi1 = (-0.6288 + 0.0021 * n * diff_Es * 1000) / (1 - 0.017 *n * diff_Es * 1000)
plt.scatter(np.array(scan_rates)**-0.5, psi1)
lig = LinearRegression()
lig.fit(np.array(scan_rates[1:]).reshape(-1,1)**-0.5, psi1[1:].reshape(-1,1))
x1, x2=plt.xlim()
line_X = np.linspace(0,x2,100)
line_y = lig.predict(line_X.reshape(-1,1))
term = ((Dr / Do) ** (0.5 - 0.5 *alpha)) * (np.pi * Dr *n * 96485/ (8.314*298.15)) ** -0.5
kobs = lig.coef_[0][0] / term
plt.plot(line_X, line_y, color="red", linewidth=2, alpha=0.5)
plt.title('k_obs=6.8 cm/s')
plt.xlabel('Reciprocal of square root of scan rate (V^-0.5 s^0.5)')
plt.ylabel('Psi')
plt.tight_layout()
plt.show()

filename ='C:\Data\preliminary\Autotest\\1mMArthracene0.1MTBATFB\\2023-06-08\pH_7_Os_1.2mM_Buffer_0.14M_3.5ml-new_True\IR corrected\Peak_feature.csv'
file1 = pd.read_csv(filename)

plt.figure()
plt.scatter(np.log10(file1.scan_rate), file1.E_a)
plt.scatter(np.log10(file1.scan_rate), file1.E_c)
plt.xlabel("log(v(V/s))")
plt.xlim([0,4])
plt.ylabel("E / V")
plt.title('Trumpet plot')
plt.tight_layout()
plt.savefig('Trumpet plot.png')
plt.show()


#%% find the closest k0 based on residuals and MSE for each pH

#%% TBD bayesian optimization to find local minimum of k0 for fitting
def mean_squared_error(y_predicted, y_true):
    cost = np.sum((y_true-y_predicted)**2) / len(y_true)
    return cost


df_fast_peak=pd.read_csv('C:\Data\preliminary\Autotest\\1mMArthracene0.1MTBATFB\\2023-06-07\pH_7_Os_1.2mM_Buffer_0.14M_3ml-new_True\IR corrected\Peak_feature-1.csv')
plt.scatter(np.log10(df_fast_peak.scan_rate), df_fast_peak.E_a)
plt.scatter(np.log10(df_fast_peak.scan_rate), df_fast_peak.E_c)
plt.show()
diff_list=df_fast_peak.diff_E
residuals = []
costs=[]
for mm in range(len(k0a)):
    residual=sum([abs(diff_list[i] - diff_Ea[mm][i]) for i in range(len(scan_rates)-1)])
    cost= mean_squared_error(diff_Ea[mm][:-1],diff_list[:-1])
    residuals=np.append(residuals,residual)
    costs=np.append(costs, cost)