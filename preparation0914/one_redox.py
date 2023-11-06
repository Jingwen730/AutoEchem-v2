import os
import pytentiostats as pstat
import softpotato as sp
import matplotlib.pyplot as plt
import pandas as pd
from test_cyrille import bo_kobs,soft_potato_for_potentials, plot_trumpet_fitting, comparing_softp_measurement
from Analysis.kobs import *
from preparation0914.two_redox import trumpet_plot,find_redox,find_corrected_files,find_peaks_highest_prominence
mainpath='C:\Data\preliminary\Os complex\parent\\1.27mMOs_1mmGC_0.1MR-Bbuffer_pH\\2023-10-20'
os.chdir(mainpath)
subpaths=[i for i in os.listdir() if os.path.isdir(i)]
colors = plt.cm.rainbow(np.linspace(0,1,len(subpaths)))
scan_rates=np.array([1,10,20,100,200,500,800])
# generate the peak features (though with some outliers)
for subpath in subpaths:
    find_corrected_files(f"{mainpath}/{subpath}/")
    os.chdir(f"{mainpath}/{subpath}/IR corrected")
    files=glob.glob('*.txt')
    E_c_l = np.array([])
    E_a_l = np.array([])
    delE = np.array([])
    plt.figure()
    for idx in range(len(files)-1):
        file=files[idx]
        scan_rate=int(file.split('mVs')[0].split('_')[-1])/1000
        E_c_1, E_a_1, delE1 = find_redox(file[:-4], f"{mainpath}/{subpath}/IR corrected", 1, sr=scan_rate)
        E_c_l=np.append(E_c_l,E_c_1)
        E_a_l = np.append(E_a_l, E_a_1)
        delE = np.append(delE, delE1)
    plt.savefig('CVs.png')
    plt.show()
    df_peaks_new=pd.DataFrame({'scan_rate':scan_rates[:-1], 'E_a_1':E_a_l, 'E_c_1':E_c_l, 'delE':delE})
    df_peaks_new.to_csv('peak_feature_method-1010.csv',index=False)
    trumpet_plot(df_peaks_new.scan_rate,df_peaks_new.E_a_1, df_peaks_new.E_c_1, 'trumpet-1010')
    # the results are not ideal. probably I need to refine the peak finding methods
    logk0, E_optimal = bo_kobs(df_peaks_new.scan_rate, E_a_l-(E_a_l[0]+E_c_l[0])/2, 'half')
    plot_trumpet_fitting(df_peaks_new.scan_rate,E_a_l-(E_a_l[0]+E_c_l[0])/2, E_optimal, logk0,'1022-wo800')

#%% use the trumpet cheatsheet

df_Es_cheatsheet = pd.read_csv(f'C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.1MR-Bbuffer_pH\\2023-09-20\\trumpet-fitting/cheatsheet-delE1a_then_E1c-to0.5.csv')
k_list1=[]
pH_list1=[]
df_trumpet=pd.DataFrame()
plt.figure()
for idx in range(len(subpaths)):
    subpath=subpaths[idx]
    os.chdir(f"{mainpath}/{subpath}/IR corrected")
    df_selected_pH=pd.read_csv('peak_feature_method-1010.csv')
    if len(df_selected_pH)>3:
        df_selected_pH=df_selected_pH.iloc[:3,:]
    df_selected_pH['pH'] = float(subpath.split('_')[1])
    df_trumpet=pd.concat([df_trumpet,df_selected_pH],ignore_index=True)
    print(df_selected_pH.E_a_1.max()-df_selected_pH.E_a_1.min())
    E0 =(df_selected_pH['E_a_1'].iloc[0]+df_selected_pH['E_c_1'].iloc[0])/2
    #plt.scatter(np.log10(np.array(scan_rates)),df_selected_pH['E_a_1']-E0, label=f"pH={float(subpath.split('_')[1])}",s=15,marker='x',c=colors[idx])
#plt.legend(bbox_to_anchor=(1.01, 1.0), loc='upper left')
#plt.xlabel('log(v)')
#plt.ylabel('Ea-E0 (V)')
#plt.title('Trumpet plot of Os(II)/(III)')
#plt.tight_layout()
#plt.savefig(f"{mainpath}/summary-trumpetvspH.png")
#plt.savefig(f"{mainpath}/summary-trumpetvspH.svg", format='svg',dpi=300)
#plt.show()
    residuals = np.zeros(len(df_Es_cheatsheet))
    mse =  np.zeros(len(df_Es_cheatsheet))
    for idx in range(len(df_Es_cheatsheet)):
        residuals[idx] = sum([abs(df_selected_pH.E_a_1.to_numpy()[i]-E0 - df_Es_cheatsheet[[str(i) for i in df_selected_pH.scan_rate.tolist()]].iloc[idx,i]) for i in range(len(df_selected_pH))])
        mse[idx] = np.sum((df_selected_pH.E_a_1.to_numpy()-E0-df_Es_cheatsheet[[str(i) for i in df_selected_pH.scan_rate.tolist()]].iloc[idx, :])**2) / len(df_selected_pH)
    k_opt = (df_Es_cheatsheet.iloc[residuals.argmin(), -1] + df_Es_cheatsheet.iloc[mse.argmin(), -1])/2
    k_list1=np.append(k_list1, k_opt)
    pH_list1=np.append(pH_list1, float(subpath.split('_')[1]))
    plt.scatter(float(subpath.split('_')[1]), np.log10(k_opt), c='blue')


# I manually updated the peak featues in the csv file. And then I am going to use the cheatsheet and peak difference to predict k again
df_manual_pk = pd.read_csv(f'{mainpath}/peak_feature_all-manual2-1.csv').iloc[:,1:]
k_list=[]
df_Es_cheatsheet_diffE=pd.DataFrame(columns=[1, 10, 20, 100, 200, 800, 'k'])
for i in range(6):
    df_Es_cheatsheet_diffE.iloc[:,i]= df_Es_cheatsheet.iloc[:,i] - df_Es_cheatsheet.iloc[:,i+6]
df_Es_cheatsheet_diffE['k']=df_Es_cheatsheet['k']
df_Es_cheatsheet_diffE.to_csv(f'{mainpath}/trumpet-fitting/cheatsheet-delE-to0.5.csv')
for pH in df_manual_pk.pH.unique():
    t=df_manual_pk[df_manual_pk['pH']==pH]
    residuals = np.zeros(len(df_Es_cheatsheet))
    mse =  np.zeros(len(df_Es_cheatsheet))
    for idx in range(len(df_Es_cheatsheet)):
        residuals[idx] = sum([abs(t.delE.to_numpy()[i] - df_Es_cheatsheet_diffE.iloc[idx,i]) for i in range(6)])
        mse[idx] = np.sum((t.delE.to_numpy()-df_Es_cheatsheet_diffE.iloc[idx, :6])**2) / 6
    k_opt = (df_Es_cheatsheet.iloc[residuals.argmin(), -1] + df_Es_cheatsheet.iloc[mse.argmin(), -1])/2
    k_list = np.append(k_list, k_opt)

# comparing with previous results, cyrille's data, and my analysis against cyrille's data
df_rmvoutlier_trial2=pd.read_csv('C:\Data\preliminary\Os complex\parent\\1.4mMOs_1mmGC_0.1MR-Bbuffer_pH\\2023-10-07\sum-all-1010-rmwoutlier.csv')
df_manual_pk=pd.read_csv('C:\Data\preliminary\Os complex\parent\\1mMOs_1mmGC_0.1MR-Bbuffer_pH\\2023-09-20\sum-manual1-ph-k-1003.csv')
plt.figure(figsize=(6,4))
plt.scatter(df_manual_pk.pH.unique(), np.log10(df_manual_pk.k_list.to_numpy()),marker='x', label='Trial1')
plt.scatter(df_rmvoutlier_trial2.pH, np.log10(df_rmvoutlier_trial2.k_list.to_numpy()),marker='x', label='Trial2')
plt.plot([2,4],[0, -1],c='blue')
plt.plot([9,10],[-1, 0],c='blue',label='Laviron model')
df_cyrille1=pd.read_csv("G:\Other computers\My Laptop for COMSOL\Jingwen\PCET\Cyrille's data\Kobs-pH--redox1.csv")
plt.scatter(df_cyrille1.iloc[:,0], df_cyrille1.iloc[:,1],label='CyrillePNAS')
df_cyrille2_half_trumpet=pd.read_csv("G:\Other computers\My Laptop for COMSOL\Jingwen\PCET\Cyrille's data\kvspH-redox1-half-trumpet.csv")
plt.scatter(df_cyrille2_half_trumpet.iloc[:,0],df_cyrille2_half_trumpet.iloc[:,1],marker='o',label='Cyrille-Half Trumpet')
plt.xlabel('pH')
plt.ylabel('log(kobs)')
plt.legend(bbox_to_anchor=(1.01, 1.0), loc='upper left')
plt.tight_layout()
plt.savefig(f'{mainpath}/sum-manual2-1-ph-k-1010.png')
plt.savefig(f'{mainpath}/sum-manual2-1-ph-k-1010.svg')
plt.show()
df_manual_ph_k=pd.DataFrame({'pH':df_manual_pk.pH.unique(),'k_list':k_list})
df_manual_ph_k.to_csv(f'{mainpath}/sum-manual1-ph-k-1003.csv')