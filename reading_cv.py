import glob, os
import numpy as np
import pytentiostats as pstat
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import find_peaks, find_peaks_cwt, peak_prominences, savgol_filter

mainpath='C:\Data\preliminary\Autotest\\2mMFe_phen3_GC_0.1MR-Bbuffer\\2023-05-29\pH_2.36_Os_2.5mM_Buffer_0.1M_3ml-new_True\\400_V'
os.chdir(mainpath)
lists=[d for d in os.listdir(os.getcwd()) if os.path.isdir(d)]
for list in lists[1:]:
    child_filepath=f'{mainpath}/{list}'
    os.chdir(child_filepath)
    cv_data = glob.glob('*mVs*_*.txt')
    #plt.figure(figsize=(6,6))
    tables = pd.DataFrame(index=['E_c_p', 'E_a_p', 'deltaE', 'Oscillation'])
    fig, axs = plt.subplots(3,6, layout="constrained", figsize=(16, 8))
   #fig, axs = plt.subplots(2, 6, layout="constrained",figsize=(14,8))
    fig.suptitle(f"Zobell solution in 0.1 M PBS buffer \nCV at {list.split('_')[-2]} V/s", fontsize=20)
    for k, ax in enumerate(axs.flat):
        try:
            file = cv_data[k]
            data = pstat.LoadCV(file[:-4], folder=child_filepath, model='chi760e')
            peaks, _ = find_peaks(-data.i.reshape(-1), prominence=1e-5)
            c_2_E=data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
            c_2_i=-data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
            c_2_i1 = savgol_filter(c_2_i.reshape(-1), 101, 2).reshape(1, -1) # looks like savgol filter can do a good enough job
            E_c_p=c_2_E[c_2_i1.argmin()]
            E_a_p=c_2_E[c_2_i1.argmax()]
            delta_E= abs(E_a_p-E_c_p)
            if len(peaks)>10:
                osci=True
            else:
                osci=False
            tables.loc['E_c_p', k] = round(E_c_p, 3)
            tables.loc['E_a_p', k] = round(E_a_p, 3)
            tables.loc['deltaE', k] = round(delta_E, 3)
            tables.loc['Oscillation',k] = osci
            tables.rename(columns={k: f'{file.split(".")[0].split("_")[-1].replace("Ohm", " Ohm")}'}, inplace=True)
            ax.plot(c_2_E,c_2_i, label=f'Ru={file.split(".")[0].split("_")[-1].replace("Ohm", " Ohm")}')
            ax.set_xlabel('$E$ / V',fontsize=18)
            ax.set_ylabel('$i$ / A', fontsize=18)
            #ax.set_xlim(0.0, 0.05)
            #ax.set_ylim(c_2_i[np.where(c_2_E==0.0)[0][0]][0]*0.1, c_2_i[np.where(c_2_E==0.55)[0][0]][0]*1.5)
            #ax.set_xticks(fontsize=16)
            #ax.set_yticks(fontsize=16)
            ax.set_title(f'Ru={file.split(".")[0].split("_")[-1].replace("Ohm", " Ohm")}',fontsize=20)
        except:
            ax.axes.xaxis.set_visible(False)
            ax.axes.yaxis.set_visible(False)
            print('Not enough data')
    #the_table = plt.table(cellText=tables.to_numpy(),rowLabels=tables.index.to_numpy(),colLabels=tables.columns.to_numpy(),loc='top')

    # Adjust layout to make room for the table:
    plt.subplots_adjust(left=0.2, bottom=0.2)
    plt.tight_layout()
    #plt.legend()
    plt.savefig(mainpath+ '/' +list + 'all-1.jpg', dpi=200)
    plt.show()
    plt.clf()
    fig, ax = plt.subplots()
    # hide axes
    fig.patch.set_visible(False)
    ax.axis('off')
    ax.axis('tight')
    ax.table(cellText=tables.to_numpy(),rowLabels=tables.index.to_numpy(),colLabels=tables.columns.to_numpy(),loc='center')
    plt.savefig(mainpath + '/' + list + '_table-1.jpg', dpi=400)
    plt.show()
    plt.clf()
    plt.close()
# plot zoomed in:
for list in lists[1:]:
    child_filepath=f'{mainpath}/{list}'
    os.chdir(child_filepath)
    cv_data = glob.glob('*mVs*.txt')
    #plt.figure(figsize=(6,6))
    #tables = pd.DataFrame(index=['E_c_p', 'E_a_p', 'deltaE'])
    fig, axs = plt.subplots(3, 7, layout="constrained", figsize=(16,8))
    #fig, axs = plt.subplots(2,6, layout="constrained",figsize=(14,8))
    fig.suptitle(f"Zobell solution in 0.1 M PBS buffer \nCV at {list.split('_')[-2]} V/s - Zoomed in", fontsize=20)
    for k, ax in enumerate(axs.flat):
        try:
            file = cv_data[k]
            data = pstat.LoadCV(file[:-4], folder=child_filepath, model='chi760e')
            c_2_E=data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
            c_2_i=-data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
            ax.plot(c_2_E[:50],c_2_i[:50], label=f'Ru={file.split(".")[0].split("_")[-1].replace("Ohm", " Ohm")}')
            ax.set_xlabel('$E$ / V',fontsize=18)
            ax.set_ylabel('$i$ / A', fontsize=18)
            #ax.set_xlim(0.0, 0.05)
            #ax.set_ylim(c_2_i[np.where(c_2_E==0.0)[0][0]][0]*0.1, c_2_i[np.where(c_2_E==0.55)[0][0]][0]*1.5)
            #ax.set_xticks(fontsize=16)
            #ax.set_yticks(fontsize=16)
            ax.set_title(f'Ru={file.split(".")[0].split("_")[-1].replace("Ohm", " Ohm")}',fontsize=20)
        except:
            ax.axes.xaxis.set_visible(False)
            ax.axes.yaxis.set_visible(False)
            print('Not enough data')
    #the_table = plt.table(cellText=tables.to_numpy(),rowLabels=tables.index.to_numpy(),colLabels=tables.columns.to_numpy(),loc='top')

    # Adjust layout to make room for the table:
    #plt.subplots_adjust(left=0.2, bottom=0.2)
    #plt.tight_layout()
    #plt.legend()
    plt.savefig(mainpath+ '/' +list + 'zoomedin-1.jpg', dpi=200)
    plt.show()
    #fig, ax = plt.subplots()
    # hide axes
    #fig.patch.set_visible(False)
    #ax.axis('off')
    #ax.axis('tight')
    #ax.table(cellText=tables.to_numpy(),rowLabels=tables.index.to_numpy(),colLabels=tables.columns.to_numpy(),loc='center')
    #plt.savefig(mainpath + '/' + list + '_table.jpg', dpi=400)
    #plt.show()
    #plt.close()
# plot together
for list in lists[1:]:
    child_filepath=f'{mainpath}/{list}'
    os.chdir(child_filepath)
    cv_data = glob.glob('*mVs*.txt')
    fig=plt.figure(figsize=(6,6))
    tables = pd.DataFrame(index=['E_c_p', 'E_a_p', 'deltaE'])
    fig.suptitle(f"Zobell solution in 0.1 M PBS buffer \nCV at {list.split('_')[-2]} V/s", fontsize=20)
    for k in range(len(cv_data)):
        file = cv_data[k]
        data = pstat.LoadCV(file[:-4], folder=child_filepath, model='chi760e')
        c_2_E=data.E[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        c_2_i=-data.i[np.where(data.E == data.E[0])[0][1]:np.where(data.E == data.E[0])[0][2]]
        E_c_p=c_2_E[c_2_i.argmin()]
        E_a_p=c_2_E[c_2_i.argmax()]
        delta_E= abs(E_a_p-E_c_p)
        tables.loc['E_c_p', k] = round(E_c_p, 3)
        tables.loc['E_a_p', k] = round(E_a_p, 3)
        tables.loc['deltaE', k] = round(delta_E, 3)
        tables.rename(columns={k: f'{file.split(".")[0].split("_")[-1].replace("Ohm", " Ohm")}'}, inplace=True)
        plt.plot(c_2_E,c_2_i, label=f'Ru={file.split(".")[0].split("_")[-1].replace("Ohm", " Ohm")}',alpha=0.5)
        plt.xlabel('$E$ / V',fontsize=18)
        plt.ylabel('$i$ / A', fontsize=18)
        #ax.set_xlim(0.55, 0.6)
        #ax.set_ylim(c_2_i[np.where(c_2_E==0.55)[0][0]][0]*0.1, c_2_i[np.where(c_2_E==0.6)[0][0]][0]*1.5)
        #ax.set_xticks(fontsize=16)
        #ax.set_yticks(fontsize=16)
        #ax.set_title(f'Ru={file.split(".")[0].split("_")[-1]}',fontsize=20)
        #
    #the_table = plt.table(cellText=tables.to_numpy(),rowLabels=tables.index.to_numpy(),colLabels=tables.columns.to_numpy(),loc='top')

    # Adjust layout to make room for the table:
    plt.subplots_adjust(left=0.2, bottom=0.2)
    plt.tight_layout()
    plt.legend()
    plt.savefig(mainpath+ '/' +list + 'stacked.jpg', dpi=200)
    plt.show()
# plt eis
for list in lists[1:]:
    child_filepath=f'{mainpath}/{list}'
    os.chdir(child_filepath)
    eis_data = glob.glob('*EIS.txt')[0]
    EIS = pstat.LoadEIS(eis_data[:-4], folder=child_filepath, model='chi760e')
    plt.figure(figsize=(6,6))
    plt.plot(EIS.rZ, -EIS.iZ)
    plt.xlim([0, 1000])
    plt.ylim([0, 1000])
    plt.xlabel('Real Z (Ohm)', fontsize=20)
    plt.ylabel('-Img Z (Ohm)', fontsize=20)
    plt.title('Nyquist plot',fontsize=22)
    plt.xticks(fontsize=16)
    plt.yticks(fontsize=16)
    plt.tight_layout()
    plt.savefig(f'Nyquist.jpg', dpi=200)
    plt.show()

for list in lists:
    child_filepath = f'{mainpath}/{list}'
    os.chdir(child_filepath)
    cv_data = glob.glob('*mVs*.txt')




#%% making gif
import numpy as np
import matplotlib.pyplot as plt
import imageio.v2 as imageio
mainpath = 'C:/Data/IRcomp/01062023-Pt-Ferro-1MKCl-trial2'
os.chdir(mainpath)
lists=[d for d in os.listdir(os.getcwd()) if os.path.isdir(d)]
# Build GIF
for list in lists[1:]:
    os.chdir(f'{mainpath}/{list}')
    png_list=glob.glob('fullCycle*.png')
    #png_list = ['1.png', '2.png', '3.png', '4.png']  # Order of images
    with imageio.get_writer('mygif.gif', mode='I', fps=2) as writer:
        for filename in png_list:
            image = imageio.imread(filename)
            writer.append_data(image)

filenames = []

for file in png_list:
    filename = os.fsdecode(file)
    if filename.endswith('.png'):
        filenames.append(filename)

filenames.sort() # this iteration technique has no built in order, so sort the frames

images = list(map(lambda filename: imageio.imread(filename), filenames))
imageio.mimsave(os.path.join('my_very_own_gif.gif'), images, duration = 0.04) # modify the frame duration as needed