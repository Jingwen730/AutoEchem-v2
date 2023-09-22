import matplotlib
import pandas as pd

from Analysis.kobs import *

matplotlib.rcParams['font.sans-serif'] = "Arial"
matplotlib.rcParams['font.family'] = "sans-serif"
matplotlib.rcParams['font.size'] = 14
plt.rcParams["figure.figsize"] = (4,3)

def kobs_analysis(subpath, c_Os, assumption, paper_Dr, paper_Do,dmm=1):
    os.chdir(subpath)
    wholedata=pd.read_csv('cycle2-orig-data-1.csv')
    #wholedata = visualization_corrected_files(subpath)
    data = DATA_PROCESSOR(wholedata, c_Os, diameter_mm=dmm, st_c=100, st_a=50, paper_Dr=paper_Dr, paper_Do=paper_Do)
    k0, slope, r_2 = data.get_kapp(assumption=assumption)
    pd.DataFrame.from_records([{'k0':k0, 'slope':slope, 'r2':r_2}]).to_csv(f'Fitting_results_{assumption}.csv')
    return k0, slope, r_2

subpath = 'C:\Data\preliminary\Autotest\\1mMArthracene0.1MTBATFB\\2023-06-07\pH_7_Os_1.2mM_Buffer_0.14M_3ml-new_True\IR corrected - Copy (4)'
kobs_analysis(subpath, 1, 'paper', 2.23e-5,1.86e-5,1)

# trumpet plot
sum_df = pd.read_csv('C:\Data\preliminary\Autotest\\1mMArthracene0.1MTBATFB\\2023-06-07\pH_7_Os_1.2mM_Buffer_0.14M_3ml-new_True\IR corrected\\Peak_feature.csv')
plt.scatter(np.log10(sum_df.scan_rate), sum_df.E_a)
plt.scatter(np.log10(sum_df.scan_rate), sum_df.E_c)
plt.xlim([0,4])
plt.savefig('Trumpet-plot.svg', format='svg',dpi=200)
plt.show()
sum_df1 = pd.read_csv('C:\Data\preliminary\Autotest\\1mMArthracene0.1MTBATFB\\2023-06-07\pH_7_Os_1.2mM_Buffer_0.14M_3ml-new_True\IR corrected\\cycle2-filted-data-1.csv')
E_a_list = []
E_c_list = []
scan_rate = [10,20,800,1000,40,80,100,200,400]
for i in range(9):
    t = sum_df1.iloc[:,2*i:2*i+2]
    E_a = t.iloc[t.iloc[:,1].argmax(),0]
    E_c = t.iloc[t.iloc[:,1].argmin(),0]
    print((E_a, E_c))
    E_c_list = np.append(E_c_list, E_c)
    E_a_list = np.append(E_a_list, E_a)

plt.scatter(np.log10(scan_rate), E_c_list)
plt.scatter(np.log10(scan_rate), E_a_list)
plt.show()