import os, glob
import numpy as np
import pandas as pd
import matplotlib
from matplotlib import pyplot as plt
from scipy.signal import savgol_filter, find_peaks
#%%
mainpath='G:\Other computers\My Laptop for COMSOL\Jingwen\PCET\Algorithm test\dummy'
os.chdir(mainpath)
all_ph_file=glob.glob('pH*.csv').sort()
plt.figure()
for filename in all_ph_file:
    df=pd.read_csv(filename)
    df = df.dropna(axis=1,how='all').dropna(axis=0,how='all')
    df_potential = pd.DataFrame(columns=df.columns[::2])
    for i in range(len(df.columns)//2):
        voltage=df.iloc[:,i*2]
        cur=-df.iloc[:,2*i+1]
        w=savgol_filter(cur,101,3)
        #if voltage[0]<voltage[100]:
        x_2 = voltage[:np.argmax(voltage)].to_numpy()
        x_1 = voltage[np.argmax(voltage):].to_numpy()
        y_2 = w[:np.argmax(voltage)]
        y_1 = w[np.argmax(voltage):]
        #else:
        #    x_1 = voltage[:np.argmin(voltage)].to_numpy()
        #    x_2 = voltage[np.argmin(voltage):].to_numpy()
        #    y_2 = w[np.argmin(voltage):]
        #    y_1 = w[:np.argmin(voltage)]
        background_c = (y_1[0] - y_1[-1]) / (x_1[0] - x_1[-1]) * (x_1 - x_1[0]) + y_1[0]

        p_c, c = find_peaks(-y_1 + background_c, width=20, prominence=abs(min(y_1) - max(y_1)) / 50)
        if len(p_c) == 0:
            p_c, c = find_peaks(-y_1, width=10)  # , distance=100, prominence=abs(min(y_2) - max(y_2)) / 50)
        p_a, a = find_peaks(y_2, width=20, distance=100, prominence=abs(min(y_2) - max(y_2)) / 50)

        if len(p_a)==0:
            p_a, a = find_peaks(y_2, width=10) #, distance=100, prominence=abs(min(y_2) - max(y_2)) / 50)
        try:
            #plt.plot(x_1[p_c[c['prominences'].argmax()]], y_1[p_c[c['prominences'].argmax()]], 'x')#, label=x_1[p_c[c['prominences'].argmax()]])
            df_potential.loc['Ea', f'{df.columns[2 * i]}'] = x_2[p_a[a['prominences'].argmax()]]
        except:
            print('')
        try:
            #plt.plot(x_2[p_a[a['prominences'].argmax()]], y_2[p_a[a['prominences'].argmax()]], 'x')#, label=x_2[p_a[a['prominences'].argmax()]])
            df_potential.loc['Ec', f'{df.columns[2 * i]}'] = x_1[p_c[c['prominences'].argmax()]]
        except:
            print('')
        #plt.plot(voltage, w,label=df.columns[2*i])
    # trumpet plot
    scan_rates= np.array([float(i.split('V')[0]) for i in df_potential.columns.tolist()])
    plt.scatter(np.log10(scan_rates), df_potential.loc['Ea'], label=filename[:-4])
    #plt.scatter(np.log10(scan_rates), df_potential.loc['Ec'], label='Cathodic')
    plt.legend()
    plt.xlabel('log(v)')
    plt.ylabel('E vs SCE (V)')
    plt.title(filename[:-4])
    plt.tight_layout()
    df_potential.to_csv(f'10042023-potentialshift/trumpet-{filename[:-4]}.csv',index=False)
    plt.savefig(f'10042023-plot/trumpet-{filename[:-4]}.png', dpi=300)
    plt.savefig(f'10042023-plot/trumpet-{filename[:-4]}.svg', dpi=300)
    plt.show()

#%%

#%% softp for Cyriile's data
import softpotato as sp
from sklearn.linear_model import LinearRegression
sr_to_simulate=np.array([0.1,10,50,100,200,500,800])
disc = sp.calculate.MicroDisc(a=1e-4)
a=0.05**2*np.pi
n=1
Do=5e-6
Dr=5e-6
cR=0
E0=0
cO=5e-7
alpha=0.5
noise=0
k0 = k0a[mm]
# df_selected_pH=df[df.pH==pH]
def soft_potato_for_potentials(k_obs_guess, scan_rates, trumpet_plot='half'):
    """

    :param k_obs_guess:
    :param scan_rates:
    :param trumpet_plot: half (Ea only) or full trumpet plot
    :return: list of potential infos for comparison and optmization
    """
    diff_Es = np.zeros((len(scan_rates)))
    E1 = np.zeros((len(scan_rates)))
    E2 = np.zeros((len(scan_rates)))
    for i in range(len(scan_rates)):
        wf = sp.technique.Sweep(-0.5, 0.5, scan_rates[i], 0.001, 4)
        sim = sp.simulate.E(wf, n, a, E0, cO, cR, Do, Dr, k_obs_guess, alpha)
    # sim = sp.simulate.E(n=n,DO=Do,DR=Dr,cOb=cO, cRb=cR,E0=E0,ks=k0,alpha=alpha)
        sim.run()
        e1 = wf.E[np.where(wf.E == wf.E.min())[0][2]:]
        i1 = sim.i[np.where(wf.E == wf.E.min())[0][2]:]
        diff_Es[i] = abs(e1[i1.argmax()] - e1[i1.argmin()])
        E1[i] = e1[i1.argmax()]
        E2[i] = e1[i1.argmin()]
    if trumpet_plot=='half':
        return E1
    elif trumpet_plot=='full':
        return diff_Es

def comparing_softp_measurement(E_softp, E_measured):
    """

    :param E_softp: ndarray
    :param E_measured: ndarry
    :return: rsme
    """
    return np.sqrt(np.sum((E_measured- E_softp) ** 2) / len(E_measured))


kobs=0.15
E_softpo=soft_potato_for_potentials(kobs, scan_rates, 'half')
error=comparing_softp_measurement(E_softp,E_measured)

#%%
import numpy as np
from argparse import Namespace
from dragonfly import load_config
from dragonfly.exd import domains
from dragonfly.exd.experiment_caller import CPFunctionCaller, CPMultiFunctionCaller
from dragonfly.opt.gp_bandit import CPGPBandit
from dragonfly.opt.multiobjective_gp_bandit import CPMultiObjectiveGPBandit
from dragonfly.exd.worker_manager import SyntheticWorkerManager

#%% Bayesian opt framework
# Define variables
def plot_trumpet_fitting(scan_rates, E_measure, E_optimal, logk0, filename):
    plt.figure()
    plt.scatter(np.log10(scan_rates), E_measure)
    plt.plot(np.log10(scan_rates), E_optimal,label=f"logkobs:{logk0}")
    plt.legend()
    plt.xlabel('log(v)')
    plt.ylabel('Ea-E0 vs SCE (V)')
    plt.tight_layout()
    plt.savefig(f'fitting-{filename}.png')
    plt.show()

def bo_kobs(scan_rates, E_measure, condition):
    variables = [   {'name': 'logkobs', 'type': 'float',  'min': -3, 'max': 1}, # continuous
                    ]

    # Create domain from variables
    config_params = {'domain': variables}
    config = load_config(config_params)
    # User settings
    num_init = 8 # number of initialization experiments
    num_total = 40 # number of total experiments to perform
    batch_size = 1 # number of new experiments you want to query at each iteration

    # Specify algorithm settings
    options = Namespace(
        build_new_model_every = batch_size,           # set to batch size
        init_capital = num_init-1,                    # number of initialization experiments (-1 is included since Dragonfly generates n+1 expts)
        gpb_hp_tune_criterion = 'ml-post_sampling',   # Criterion for tuning GP hyperparameters. Options: 'ml-post_sampling' (algorithm default), 'ml', 'post_sampling'.
        )

    # Create optimizer object
    func_caller = CPFunctionCaller(None, config.domain, domain_orderings=config.domain_orderings)
    opt = CPGPBandit(func_caller, 'default', ask_tell_mode=True, options=options)

    # ------------ Initialization phase ------------

    opt.initialise() # this generates initialization points
    init_expts = opt.ask(num_init) # get all initialization points

    # Note: To provide your own initialization data to the algorithm,
    # execute the above 2 lines (which clear the initial experiments generated by the algorithm)
    # and return as many data points as you want in the for loop below.

    # Run each experiment
    init_expts = sorted(init_expts)
    for x in init_expts: # x is a list of conditions
        E_list=soft_potato_for_potentials(10**x[0], scan_rates, condition)
        y = -comparing_softp_measurement(E_list, E_measure) # simulate reaction
        opt.tell([(x, y)]) # return result to algorithm
        opt.step_idx += 1 # increment experiment number
        print("expt #:", opt.step_idx, ", x:", x, ", y:", y)

    # Update model using results
    opt._build_new_model() # key line! update model using prior results
    opt._set_next_gp() # key line! set next GP

    # refinement
    while opt.step_idx < num_total:

        # Get a new batch of experiments
        batch = []
        for i in range(batch_size):
            x = opt.ask()
            batch.append(x)

        # Run each experiment
        for x in batch:
            E_list = soft_potato_for_potentials(10**x[0], scan_rates, condition)
            y = -comparing_softp_measurement(E_list, E_measure)  # simulate reaction
            opt.tell([(x, y)])
            opt.step_idx += 1
            print("expt #:", opt.step_idx, ", x:", x, ", y:", y)

        # Update model
        opt._build_new_model()
        opt._set_next_gp()
    print('Max experiments reached')

    optimal_logkobs=opt.curr_opt_point[0][0]
    E_optimal=soft_potato_for_potentials(10**optimal_logkobs, scan_rates, condition)
    return optimal_logkobs, E_optimal


#%% Now analyze Cyrille's data

mainpath='G:\Other computers\My Laptop for COMSOL\Jingwen\PCET\Algorithm test\dummy\\10042023-potentialshift'
os.chdir(mainpath)
all_potentials=sorted(glob.glob('*csv'))
colors = plt.cm.rainbow(np.linspace(0,1,len(all_potentials)))
pH_list=[]
logk_list=[]
for idxfile in range(len(all_potentials)):
    file=all_potentials[idxfile]
    pH=float(file[10:-4])
    pH_list=np.append(pH_list, pH)
    df_trumpet=pd.read_csv(file)
    if df_trumpet.values[0][0]>1:
        df_trumpet=df_trumpet.apply(lambda x: x/1000)
    scan_rates = np.array([float(i.split('V')[0]) for i in df_trumpet.columns.tolist()])
    E_measured_a=df_trumpet.iloc[0]-df_trumpet.iloc[:,0].mean()
    logk0, E_optimal=bo_kobs(scan_rates, E_measured_a, 'half')
    logk_list=np.append(logk_list, logk0)
    plot_trumpet_fitting(scan_rates, E_measured_a, E_optimal, logk0, file[:-4])