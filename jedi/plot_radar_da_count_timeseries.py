"""
Plot timeseries of radar DA observation counts

Shawn Murdzek
"""

# --------------------------------------------------------------------------------------------------
# Import Modules
# --------------------------------------------------------------------------------------------------

import sys
import argparse
import yaml
import datetime as dt
import glob
import pandas as pd
import matplotlib.pyplot as plt


# --------------------------------------------------------------------------------------------------
# Main Program
# --------------------------------------------------------------------------------------------------

def parse_in_args(argv):
    """
    Parse command-line arguments from sys.argv[0]
    """

    parser = argparse.ArgumentParser(description='Script that plots radar DA obs counts from one \
                                                  or more simulations')

    # Positional arguments
    parser.add_argument('in_yaml',
                        help='Input YAML file with simulation information',
                        type=str)

    # Optional arguments
    parser.add_argument('--out_file',
                        dest='out_file',
                        default='radar_da_ob_counts.png',
                        help='Output figure file name',
                        type=str)

    return parser.parse_args(argv)


def read_radar_da_ob_counts(sim_info):
    """
    Read in radar DA counts from various simulations
    """

    cts_dict = {}
    for s in sim_info.keys():
        df_list = []
        txt_files = glob.glob(f"{sim_info[s]['path']}/rrfs.*/*/pyDAmonitor/det/web/obs_count_radar.txt")

        # Check to see if we found any text files
        if len(txt_files) == 0:
            print(f"WARN: No obs_count_radar.txt files found for {s}")
            continue

        # Extract obs counts
        for f in txt_files:
            df = pd.read_csv(f, sep='\s+')
            date = dt.datetime.strptime(f.split('/')[-6], 'rrfs.%Y%m%d')
            datetime = date + dt.timedelta(hours=int(f.split('/')[-5]))
            df['datetime'] = datetime
            df_list.append(df)

        cts_dict[s] = pd.concat(df_list)
        cts_dict[s].sort_values('datetime', axis=0, inplace=True)

    return cts_dict


def plot_ob_counts(cts_dict, sim_info, fields=['n_ioda', 'nobs']):
    """
    Make timeseries plots of observation counts
    """

    fig, axes = plt.subplots(nrows=len(fields), ncols=1, figsize=(8, 3+3*len(fields)), sharex=True,
                             constrained_layout=True)
    for f, ax in zip(fields, axes):
        for s in sim_info.keys():
            ax.plot(cts_dict[s]['datetime'], cts_dict[s][f], label=s, **sim_info[s]['plot_params'])
    
        # Add annotations
        ax.grid()
        ax.set_ylabel(f, size=14)

    # Additional annotations
    axes[0].legend(fontsize=14)
    axes[-1].tick_params(axis='x', labelrotation=45)
    plt.suptitle('jedivar radar DA statistics', size=18)

    return fig


if __name__ == '__main__':

    start = dt.datetime.now()
    print('\nplot_radar_da_count_timeseries.py')
    print(f"Time = {start.strftime('%Y%m%d %H:%M:%S')}")

    # Parse command-line arguments
    in_param = parse_in_args(sys.argv[1:])

    # Read in YAML file
    with open(in_param.in_yaml, 'r') as fptr:
        sim_info = yaml.safe_load(fptr)

    # Extract ob counts
    cts_dict = read_radar_da_ob_counts(sim_info)

    # Make plot
    fig = plot_ob_counts(cts_dict, sim_info)
    plt.savefig(in_param.out_file)
    plt.close()

    print('\nProgram Finished!')
    print(f"Elapsed time = {(dt.datetime.now() - start).total_seconds()} s")


"""
End plot_radar_da_count_timeseries.py
"""
