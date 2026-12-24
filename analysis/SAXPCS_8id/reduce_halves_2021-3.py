"""Write the FirstHalf_ and LastHalf_ files of data_2021-3/: the group averages
of the half-acquisition correlations.

BEAMLINE-ONLY: reads /gdata.  run_halves_correlations_2021-3.sh correlated the
first and the last 50,000 frames of every acquisition of the 28.50 C
experiment.  This script averages each half in the seven groups of acquisitions
at the target temperature.  The frame ranges and the two outlier cuts are those
of the full-acquisition averages in data_2021-3/ (average_ranges.py), and the
cuts are applied to each half on its own.

    python reduce_halves_2021-3.py part1      # the first 50,000 frames
    python reduce_halves_2021-3.py part2      # the last 50,000 frames
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import average_ranges as ar          # noqa: E402  the reduction behind every group average

NEXUS = '/gdata/s8id-dmdtn/2021-3/babnigg202110_nexus'
DATA = os.path.join(HERE, 'data_2021-3')
RUN = 'H0404_D7_285C10p'              # the 28.50 C experiment
# first and last acquisition of each group at the target temperature, as in the
# file names of data_2021-3/ (t_w = 0 is at acquisition 860)
RANGES = [(860, 959), (960, 1059), (1060, 1159), (1160, 1259), (1260, 1359),
          (1360, 1459), (1460, 1522)]
PREFIX = {'part1': 'FirstHalf', 'part2': 'LastHalf'}

part = sys.argv[1]                    # part1 or part2

# average_ranges.py gives the average of a half the file name of the
# full-acquisition average.  It is therefore written to a folder of its own,
# never straight into data_2021-3/, and moved there under a name that starts
# with FirstHalf_ or LastHalf_.
own_folder = os.path.join(DATA, PREFIX[part])
os.makedirs(own_folder)

# average_ranges.py reads these two module variables
ar.prefix = os.path.join(NEXUS, f'reprocess_results_{part}')
ar.out_dir = own_folder
ar.process_group(RUN, RANGES)

for name in sorted(os.listdir(own_folder)):
    os.replace(os.path.join(own_folder, name), os.path.join(DATA, f'{PREFIX[part]}_{name}'))
os.rmdir(own_folder)
