"""SI Fig. S5 (file Figure_Calibration.pdf): the ion-chamber calibration
behind every absolute intensity.

(a) the transmission of the air path across the attenuation series, and its
mean; (b) the photon flux F measured by the PIN diode against the upstream
ion-chamber readout Up_IC, with the linear fit whose slope and intercept are
CAL_A and CAL_B.

Reads no data file: everything plotted is a constant of abs_xsec.py, the same
numbers abs_xsec_coef() uses.  The calibration was recorded in a separate
beamtime on the same ion chambers.
"""

import os
import sys

import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from common.figure_style import (DOUBLE_COL, MS, MEW, LW_THIN, LW_DATA,      # noqa: E402
                                 apply_style, add_minor_grid, label_panels, save_fig)
from abs_xsec import (AIR_TRANS_SERIES, AIR_TRANSMISSION, AIR_TRANS_STD,  # noqa: E402
                      CAL_UPIC, CAL_PHOTONS, CAL_A, CAL_B,
                      calibration_summary)

FIG_SIZE = (DOUBLE_COL, 2.90)



def power_of_ten(value):
    """A positive number as 'm.mm\\times10^{e}', three significant digits, for a math label."""
    exponent = int(np.floor(np.log10(value)))
    mantissa = value / 10 ** exponent
    return rf'{mantissa:.2f}\times10^{{{exponent}}}'


print(calibration_summary())

apply_style()
fig, (axt, axc) = plt.subplots(1, 2, figsize=FIG_SIZE)

# (a) air-path transmission, over the eight points the mean is taken over
axt.plot(np.arange(len(AIR_TRANS_SERIES)), AIR_TRANS_SERIES, 'ko:',
         ms=MS, mew=MEW, lw=LW_THIN)
axt.axhline(AIR_TRANSMISSION, color='b', ls='-', lw=LW_DATA,
            label=f'mean = {AIR_TRANSMISSION:.4f} $\\pm$ {AIR_TRANS_STD:.4f}')
axt.set_xlabel('Measurement #')
axt.set_ylabel('Transmission of air')
add_minor_grid(axt)
axt.legend(loc='lower left', borderaxespad=0.4)

# (b) PIN-diode photon flux against the upstream ion-chamber readout, over the
# eight points.  The axis is in 10^9 photons/s; the legend gives the fit in
# photons/s.
axc.plot(CAL_UPIC, CAL_PHOTONS / 1e9, 'ko', ms=MS, mew=MEW, label='measured')
up_line = np.linspace(0, CAL_UPIC.max() * 1.05, 100)
slope = power_of_ten(CAL_A)
offset = power_of_ten(abs(CAL_B))
if CAL_B < 0:
    sign = '-'
else:
    sign = '+'
axc.plot(up_line, (CAL_A * up_line + CAL_B) / 1e9, 'b-', lw=LW_DATA,
         label=rf'fit: ${slope}\cdot$Up_IC ${sign}\,{offset}$')
axc.set_xlabel('Upstream ion-chamber readout, Up_IC')
axc.set_ylabel(r'Photon flux, $F$ ($10^{9}$ photons s$^{-1}$)')
add_minor_grid(axc)
axc.legend(loc='upper left')

label_panels([axt, axc])
fig.tight_layout()
save_fig(fig, os.path.join(HERE, 'Figure_Calibration.pdf'))
