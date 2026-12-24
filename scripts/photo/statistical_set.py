# Hákon Örn Árnason
# Build a statistical summary (means and standard deviations per parameter
# combination) from the dataset compiled by PE_Main_script.py.
#
# Usage: python statistical_set.py <main dataset.csv> <output.csv>

import ast
import sys
import numpy as np
import pandas as pd
from scipy.constants import pi, e, hbar, m_e, epsilon_0

if len(sys.argv) != 3:
    raise SystemExit('Usage: python statistical_set.py <main dataset.csv> <output.csv>')

# Read main data set from file
Main_dataset = pd.read_csv(sys.argv[1])
output_csv = sys.argv[2]

# Set pulse width multiplier if used
pulse_width_multiplier = 16

# Area in m^2 that the emitters of a run emit from, from the text in the columns
# Emitter_dim [nm] and Emitter_type. It follows mod_photo_emission.f90.
def Emitter_Area(emitter_dim, emitter_type, gap, volt):
    dims  = np.array(ast.literal_eval(emitter_dim), dtype=float).reshape(-1, 3) * 1E-9
    types = np.atleast_1d(ast.literal_eval(str(emitter_type)))
    area  = 0.0
    for dim, kind in zip(dims, types, strict=True):
        if kind == 1:   # Circle, the first number is the radius
            area += pi * dim[0]**2
        elif kind == 2: # Rectangle
            area += dim[0] * dim[1]
        elif kind == 4: # Ring, the outer radius and the thickness
            thickness = dim[2] if dim[2] != 0 else np.sqrt(e * gap / (pi * epsilon_0 * volt))
            area += pi * (dim[0]**2 - (dim[0] - thickness)**2)
        else:           # The size of the spots (type 3) is in another file
            print('NOTE: unknown emitter area for emitter type', kind, 'norm_Q and norm_I are left empty')
            return np.nan
    return area

# Create new dataset for statistical work from Main_dataset
statistical_set = pd.DataFrame({
    'Voltage'       : [],
    'Pulse_width'   : [],
    'B_mean'        : [],
    'B_std'         : [],
    'Q_mean'        : [],
    'Q_std'         : [],
    'Amplitude'     : [],
    'norm_tp'       : [],
    'norm_Q'        : [],
    'norm_I'        : [],
    'Ex_mean'       : [],
    'Ex_std'        : [],
    'Ey_mean'       : [],
    'Ey_std'        : [],
    'R_mean'        : [],
    'R_std'         : [],
    'P_mean'        : [],
    'P_std'         : [],
    'Emitter'       : [],
    'Emitter_type'  : [],
    'Gap'           : [],
    'Time_step'     : [],
    })

# The gap in nm is the last number of the box
Main_dataset['Gap'] = [float(ast.literal_eval(box)[2]) for box in Main_dataset['Box_dim']]

# One row for each set of runs that have all of these in common. Add 'WF_Column' for checkerboards.
# dropna=False keeps the runs without a pulse in the laser file
group_columns = ['Voltage', 'Emitter_dim', 'Emitter_type', 'Amplitude', 'Pulse_width', 'Gap', 'Time_step']
for (volt, emit, emit_type, amp, pw, gap_nm, time_step), pw_set in Main_dataset.groupby(group_columns, dropna=False):
    gap      = gap_nm * 1E-9     # m
    delta_t  = time_step * 1E-12 # s
    area     = Emitter_Area(emit, emit_type, gap, volt)
    # sqrt(qV/2m) * sigma * FWHM (pwm) * delta_t * 1 / D
    norm_tp  = pw * np.sqrt( (volt * e ) / (2 * m_e) ) * pulse_width_multiplier * delta_t / gap
    mean_B   = pw_set['Brightness'  ].mean()
    std_B    = pw_set['Brightness'  ].std()
    mean_Q   = pw_set['Total_charge'].mean()
    std_Q    = pw_set['Total_charge'].std()
    mean_R   = pw_set['Max_ramo'    ].mean()
    std_R    = pw_set['Max_ramo'    ].std()
    mean_Ex  = pw_set['Emittance_x' ].mean()
    std_Ex   = pw_set['Emittance_x' ].std()
    mean_Ey  = pw_set['Emittance_y' ].mean()
    std_Ey   = pw_set['Emittance_y' ].std()
    mean_P   = pw_set['Pulse_ratio' ].mean()
    std_P    = pw_set['Pulse_ratio' ].std()
    # Normalized charge
    norm_Q   = (mean_Q * gap) / (area * epsilon_0 * volt)
    # Normalized current
    norm_I   = np.sqrt(( 2 * m_e ) / e) * (( mean_R * gap**2 ) / ( epsilon_0 * area * volt**(3/2) ))
    # wrkfnct  = np.unique(pw_set['WF_Column'].values) # Workfunction values if based on checkerboard
    emitter  = np.unique(pw_set['Emitter_dim'].values) # Emitter_dim
    #P_start  = pw_set['Outpulse_start']
    add_series_set = pd.DataFrame({
        'Voltage'       : [volt     ],
        'Pulse_width'   : [pw       ],
        'B_mean'        : [mean_B   ],
        'B_std'         : [std_B    ],
        'Q_mean'        : [mean_Q   ],
        'Q_std'         : [std_Q    ],
        'Amplitude'     : [amp      ],
        'norm_tp'       : [norm_tp  ],
        'norm_Q'        : [norm_Q   ],
        'norm_I'        : [norm_I   ],
        'Ex_mean'       : [mean_Ex  ],
        'Ex_std'        : [std_Ex   ],
        'Ey_mean'       : [mean_Ey  ],
        'Ey_std'        : [std_Ey   ],
        'R_mean'        : [mean_R   ],
        'R_std'         : [std_R    ],
        'P_mean'        : [mean_P   ],
        'P_std'         : [std_P    ],
        'Emitter'       : [emitter  ],
        'Emitter_type'  : [emit_type],
        'Gap'           : [gap_nm   ],
        'Time_step'     : [time_step],
        #'WF_col'        : [wrkfnct  ],
        #'P_start'       : [P_start  ],
        })
    # Add calculated set to statistical set
    statistical_set = pd.concat([statistical_set, add_series_set])

# To save statistical set as a separate file
statistical_set.to_csv(output_csv)
print('Wrote', output_csv)
