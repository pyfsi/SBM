from utils import os, np, plt, re, pd, sps
from openfoam_io import get_int, get_vector_array

# regex patterns
cofr_pattern = r"# CofR.*"
delimiter = r'[\s\n]+'

## USER INPUT
NFFT = 1 << 14 # number of interpolation points for FFT
F_SAMPLING = None        # sampling frequency for Welch algorithm
PSD_XRANGE = [1e-3, 500] # in Hz
PSD_WINDOW = [1.0, 2.0] # in s
KEYTYPE=["total_x", "total_z"]
PSD_ALGO = "welch" # either "welch" or "periodogram"

#
VARIABLE_MAP = {
    "force": "Force [N]",
    "moment": "Moment [Nm]",
    "U": "Velocity [m/s]"
    }
COLUMN_NAMES = ["time", "total_x", "total_y", "total_z",
                "pressure_x", "pressure_y", "pressure_z",
                "viscous_x", "viscous_y", "viscous_z",
                "NaN" # required, dropped later
                ]

def get_label_name(var_name, key):
    LABEL_NAMES = {"total_x": f"Total {var_name} in x [N]",
               "total_y": f"Total {var_name} in y [N]",
               "total_z": f"Total {var_name} in z [N]",
               "pressure_x": f"Pressure {var_name} in x [N]",
               "pressure_y": f"Pressure {var_name} in y [N]",
               "pressure_z": f"Pressure {var_name} in z [N]",
               "viscous_x": f"Viscous {var_name} in x [N]",
               "viscous_y": f"Viscous {var_name} in y [N]",
               "viscous_z": f"Viscous {var_name} in z [N]",}

    return LABEL_NAMES[key]

def read_cofr_location(probes_path):
    files = os.listdir(probes_path)

    cofr_loc = None
    # read first probe data file to get probe location
    for file_i in files[0]:
        fi_path = os.path.join(probes_path, file_i)
        for line in open(fi_path, "r"):
            if re.search(cofr_pattern, line):
                cofr_loc = get_vector_array(line)[0]
            else:
                break

    return cofr_loc

def read_data(probes_path) -> dict:
    files = os.listdir(probes_path)

    force_data = {}
    for file_i in files:
        fi_path = os.path.join(probes_path, file_i)

        delim = r"\s+"
        data = pd.read_csv(fi_path,
                           header=3, # number of header text in both forces.dat and moment.dat
                           delimiter=delim,
                           names=COLUMN_NAMES,
                           )

        # drop column which contain only NaNs
        data = data.drop("NaN", axis=1)
        force_data[file_i[:-4]] = data

    return force_data

def plot_data(data: dict, var_name: str, key_type=None, marker=None,
              psd_xrange=[None, None], psd_window=None,):
    '''
    Plot data[var_name].

    :param data:        dictionary containing data.
    :param var_name:    variable name. must be in data.keys()
    :param key_type:    list of keyword to filter columns. Use None to plot all columns.
    '''
    fig, (ax0, ax1) = plt.subplots(2, 1, layout='constrained')

    # time variables
    time = data[var_name]["time"]
    dt = time[1] - time[0] # assume const timestep

    # get keys that match key_type
    force_keys = data[var_name].keys()[1:]
    target_keys = force_keys
    if key_type:
        target_keys = []
        for key in force_keys:
            for match in key_type:
                if match in key:
                    target_keys.append(key)

    target_keys = list(set(target_keys))
    target_keys.sort()

    for key in target_keys:
        var = data[var_name][key]

        if psd_window:
            x = time[psd_window]
            y = var[psd_window]
        else:
            x = time
            y = var

        # convert to numpy array
        x = x.to_numpy()
        y = y.to_numpy()

        n=len(target_keys)
        if n%3==0:
            ncols = 3
        elif n<6:
            ncols = n
        else:
            ncols = 3

        # time space plot
        label_name = get_label_name(var_name, key)
        ax0.plot(x, y, label=label_name, marker=marker)
        ax0.set_ylabel(VARIABLE_MAP[var_name])
        ax0.set_xlabel("Time [s]")
        ax0.set_xlim(np.min(x), np.max(x))
        # ax0.legend()
        ax0.legend(bbox_to_anchor=(0., 1.02, 1., 0.102), loc='lower left',
                      ncols=ncols, mode="expand", borderaxespad=0.)
        ax0.grid(True)

        # PSD
        fs = 1/dt
        if F_SAMPLING:
            fs = F_SAMPLING

        match PSD_ALGO:
            case "welch":
                freq, pxx = sps.welch(y, fs=fs, nfft=NFFT,)
            case "periodogram":
                freq, pxx = sps.periodogram(y, fs=fs, nfft=NFFT,)
            case _:
                print(f"Selected algorithm for PSD calculation, {PSD_ALGO}, not defined. Using Welch algorithm.")
                freq, pxx = sps.welch(y, fs=fs, nfft=NFFT,)

        ax1.semilogy(freq, pxx)
        ax1.set_ylabel("PSD [m*m/Hz]")
        ax1.set_xlabel("Frequency [Hz]")
        psd_min, psd_max = psd_xrange[0], psd_xrange[1]
        ax1.set_xlim(psd_min, psd_max)
        plt.xticks(np.arange(psd_min, psd_max, round(0.1*(psd_max-psd_min))))
        ax1.grid(True)

if __name__=="__main__":
    # get paths
    case_path = os.getcwd()
    probes_path = os.path.join(case_path, "postProcessing", "forces", "0")

    force_data = read_data(probes_path)
    time = force_data["force"]["time"]
    dt = time[1] - time[0] # assume const timestep
    psd_window = slice(int(PSD_WINDOW[0]//dt), int(PSD_WINDOW[1]//dt))

    # plot force data. Use key_type to filter which forces to plot.
    types = ["force", "moment"]
    for t in types:
        plot_data(force_data, var_name=t, key_type=KEYTYPE, marker=None,
                psd_xrange=PSD_XRANGE, psd_window=psd_window,)
        save_path = os.path.join(case_path, f"plot_{t}.png")
        plt.savefig(save_path, transparent=True)

    plt.show()

    print("plot_forces script ended successfully.")
