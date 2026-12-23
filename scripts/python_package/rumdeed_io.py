# Shared reader module for RUMDEED output files.
# Kristinn Torfason
#
# This module is the single place that encodes the layout of the files
# written by the Fortran code. If an output format changes in src/, update
# the corresponding dtype or column list here and all scripts follow.
#
# Format sources in the Fortran code:
#   position.bin            -> Write_Position in src/mod_pair.F90
#   ramo_current.dt         -> Write_Ramo_Current in src/mod_pair.F90
#   ramo_current.bin        -> Write_Ramo_Current in src/mod_pair.F90
#                              (only written when write_ramo_sec = .true.)
#   density_absorb_top.bin  -> Mark_Particles_Remove in src/mod_pair.F90
#   density_absorb_bot.bin  -> Mark_Particles_Remove in src/mod_pair.F90
#   density_emit.bin        -> Add_Particle in src/mod_pair.F90
#                              (all emitted particles, includes section and species)
#   density_emit_*.bin      -> Add_Particle in src/mod_pair.F90
#                              (one file per species, no section)
#   planes-N.bin            -> Check_Planes in src/mod_verlet.F90
#   init.bin                -> Write_Initial_Variables in src/main.F90
#
# It also reads two of the input files:
#   work                    -> Read_work_function in src/mod_work_function.F90
#   laser                   -> Read_laser_parameters in src/mod_photo_emission.f90

import numpy as np
import pandas as pd
import os.path as path

# ----------------------------------------------------------------
# Integer size. The Fortran code writes default integers, which are 4 bytes,
# except in POLARSO=yes builds: those use ILP64 (8-byte default integers), so
# every integer field in the binary files is int64. The readers below detect
# the size from init.bin in the same directory (72 bytes with int32, 88 with
# int64), or take it from the int_size argument (4 or 8).
def _make_dtypes(int_type):
    i = np.dtype(int_type)
    dtypes = {}

    # init.bin: 7 float64 followed by 4 integers
    dtypes['init'] = np.dtype([('epsilon_r', np.float64),
                               ('m_eeff', np.float64),
                               ('m_ieff', np.float64),
                               ('length_scale', np.float64),
                               ('time_scale', np.float64),
                               ('vel_scale', np.float64),
                               ('cur_scale', np.float64),
                               ('MAX_PARTICLES', i),
                               ('MAX_EMITTERS', i),
                               ('MAX_SECTIONS', i),
                               ('MAX_LIFE_TIME', i)])

    # density_absorb_top.bin and planes-N.bin (52 bytes per record with int32)
    # x, y are in units of length_scale, velocities are in m/s
    dtypes['absorb_top'] = np.dtype([('x', np.float64),
                                     ('y', np.float64),
                                     ('vx', np.float64),
                                     ('vy', np.float64),
                                     ('vz', np.float64),
                                     ('emit', i),
                                     ('sec', i),
                                     ('id', i)])
    dtypes['planes'] = dtypes['absorb_top']

    # density_absorb_bot.bin (28 bytes per record with int32), x, y in units of length_scale
    dtypes['absorb_bot'] = np.dtype([('x', np.float64),
                                     ('y', np.float64),
                                     ('emit', i),
                                     ('sec', i),
                                     ('id', i)])

    # density_emit.bin, every emitted particle (40 bytes per record with int32)
    # x, y, z in units of length_scale; species: 1 = electron, 2 = ion, 3 = atom
    dtypes['emit'] = np.dtype([('x', np.float64),
                               ('y', np.float64),
                               ('z', np.float64),
                               ('emit', i),
                               ('sec', i),
                               ('id', i),
                               ('species', i)])

    # density_emit_elec.bin / density_emit_ion.bin / density_emit_atom.bin
    # (32 bytes per record with int32), x, y, z in units of length_scale
    dtypes['emit_species'] = np.dtype([('x', np.float64),
                                       ('y', np.float64),
                                       ('z', np.float64),
                                       ('emit', i),
                                       ('id', i)])

    # position.bin per particle record: x, y, z in meters (not scaled)
    dtypes['position'] = np.dtype([('x', np.float64),
                                   ('y', np.float64),
                                   ('z', np.float64),
                                   ('emit', i),
                                   ('sec', i),
                                   ('id', i)])
    dtypes['int'] = i
    return dtypes


DTYPES = {4: _make_dtypes(np.int32), 8: _make_dtypes(np.int64)}

# The int32 layouts under their old names, for scripts that use them directly
INIT_DTYPE = DTYPES[4]['init']
DENSITY_ABSORB_TOP_DTYPE = DTYPES[4]['absorb_top']
PLANES_DTYPE = DTYPES[4]['planes']
DENSITY_ABSORB_BOT_DTYPE = DTYPES[4]['absorb_bot']
DENSITY_EMIT_DTYPE = DTYPES[4]['emit']
DENSITY_EMIT_SPECIES_DTYPE = DTYPES[4]['emit_species']
POSITION_PARTICLE_DTYPE = DTYPES[4]['position']


# Return the integer size (4 or 8 bytes) of an init.bin file from its length
def _init_int_size(filename):
    size = path.getsize(filename)
    for n in (4, 8):
        if size == DTYPES[n]['init'].itemsize:
            return n
    raise SystemExit('{:s} is {:d} bytes, expected {:d} (int32) or {:d} (int64)'
                     .format(filename, size, DTYPES[4]['init'].itemsize,
                             DTYPES[8]['init'].itemsize))


# Return the integer size (4 or 8 bytes) of the output in directory outdir,
# from the size of its init.bin. Without an init.bin, assume 4.
def detect_int_size(outdir='out'):
    filename = path.join(outdir, 'init.bin')
    if not path.exists(filename):
        return 4
    return _init_int_size(filename)


# The dtype dictionary for a file: int_size if given, else detected from the
# init.bin next to the file.
def _dtypes_for(filename, int_size):
    if int_size is None:
        int_size = detect_int_size(path.dirname(filename) or '.')
    if int_size not in DTYPES:
        raise ValueError('int_size must be 4 or 8, got {}'.format(int_size))
    return DTYPES[int_size]


# ramo_current.dt columns, 11 fixed plus one ramo current per species
# (nrSpecies = 3: electrons, ions, atoms)
RAMO_COLUMNS = ['time', 'step', 'current', 'volt', 'nrPart', 'nrElec', 'nrIon',
                'avg_mob', 'avg_part_speed', 'avg_elec_speed', 'avg_ion_speed',
                'ramo_elec', 'ramo_ion', 'ramo_atom']

# ----------------------------------------------------------------
# Read init.bin and return the system parameters as a dictionary
def read_init(filename='out/init.bin'):
    # init.bin tells its own integer size through its length
    dtype = DTYPES[_init_int_size(filename)]['init']
    data = np.fromfile(filename, dtype=dtype, count=1)
    return dict(zip(dtype.names, data[0]))


# ----------------------------------------------------------------
# Read ramo_current.dt into a pandas dataframe indexed by time step
def read_ramo_current(filename='out/ramo_current.dt'):
    return pd.read_csv(filepath_or_buffer=filename, index_col=1, sep=r'\s+',
                       header=None, names=RAMO_COLUMNS)


# ----------------------------------------------------------------
# Memory map a binary file of fixed size records and return a dataframe.
# An empty file (e.g. no particles absorbed yet) gives an empty dataframe.
def _read_records(filename, dtype):
    size = path.getsize(filename)
    if size == 0:
        return pd.DataFrame(np.empty(0, dtype=dtype))
    if size % dtype.itemsize != 0:
        raise SystemExit('{:s} is {:d} bytes, not a whole number of {:d}-byte records. '
                         'Wrong integer size (POLARSO builds write 8-byte integers)?'
                         .format(filename, size, dtype.itemsize))
    data_mem = np.memmap(filename, dtype=dtype, mode='r', order='F')
    return pd.DataFrame.from_records(data=data_mem, columns=dtype.names)


# Read density_absorb_top.bin (or a file with the same layout)
def read_density_absorb_top(filename='out/density_absorb_top.bin', int_size=None):
    return _read_records(filename, _dtypes_for(filename, int_size)['absorb_top'])


# Read density_absorb_bot.bin
def read_density_absorb_bot(filename='out/density_absorb_bot.bin', int_size=None):
    return _read_records(filename, _dtypes_for(filename, int_size)['absorb_bot'])


# Read density_emit.bin (all emitted particles with section and species)
def read_density_emit(filename='out/density_emit.bin', int_size=None):
    return _read_records(filename, _dtypes_for(filename, int_size)['emit'])


# Read one of the density_emit_elec/ion/atom.bin files
def read_density_emit_species(filename='out/density_emit_elec.bin', int_size=None):
    return _read_records(filename, _dtypes_for(filename, int_size)['emit_species'])


# Read a planes-N.bin file (same record layout as density_absorb_top.bin)
def read_plane(filename, int_size=None):
    return _read_records(filename, _dtypes_for(filename, int_size)['planes'])


# ----------------------------------------------------------------
# Read ramo_current.bin, the Ramo current broken down into sections and
# emitters. Layout of the returned array is [Section, Emitter, time step].
# max_sections and max_emitters come from init.bin, steps is the number of
# lines in ramo_current.dt (see read_ramo_sections_auto below).
def read_ramo_sections(filename, max_sections, max_emitters, steps):
    # The file is only written when write_ramo_sec = .true. in the input
    # namelist. Check the size so we fail with a clear message instead of
    # an obscure memmap error.
    expected_size = max_sections * max_emitters * steps * 8 # float64
    actual_size = path.getsize(filename)
    if actual_size != expected_size:
        raise SystemExit('{:s} is {:d} bytes but expected {:d} '
                         '(MAX_SECTIONS={:d} x MAX_EMITTERS={:d} x steps={:d} x 8). '
                         'Was the simulation run with write_ramo_sec = .true. in the input file?'
                         .format(filename, actual_size, expected_size,
                                 max_sections, max_emitters, steps))

    return np.memmap(filename, dtype=np.float64, mode='r', order='F',
                     shape=(max_sections, max_emitters, steps))


# Convenience version that pulls the dimensions from init.bin and
# ramo_current.dt in the same output directory.
def read_ramo_sections_auto(outdir='out'):
    sys_params = read_init(path.join(outdir, 'init.bin'))
    steps = read_ramo_current(path.join(outdir, 'ramo_current.dt'))['time'].count()
    return read_ramo_sections(path.join(outdir, 'ramo_current.bin'),
                              int(sys_params['MAX_SECTIONS']),
                              int(sys_params['MAX_EMITTERS']), steps)


# ----------------------------------------------------------------
# position.bin readers. The file starts with two integers, the total number
# of time steps and the output interval N_steps. Then for every recorded
# step: step and nrPart as integers followed by nrPart particle records.
# The integer size is detected from the init.bin next to the file unless
# int_size is given.

# Read the header from an open file object. Returns (None, None) for an
# empty file (no positions were written).
def read_position_header(f, int_size=None):
    dtypes = _dtypes_for(f.name, int_size)
    header = np.fromfile(f, count=2, dtype=dtypes['int'])
    if header.size < 2:
        return None, None
    max_steps, N_steps = header
    return max_steps, N_steps


# Read one time step from an open file object.
# Returns (step, particles) where particles is a structured array with
# fields x, y, z (meters), emit, sec, id. Returns (None, None) at EOF.
def read_position_step(f, int_size=None):
    dtypes = _dtypes_for(f.name, int_size)
    header = np.fromfile(f, count=2, dtype=dtypes['int'])
    if header.size < 2:
        return None, None
    step, nrPart = header
    particles = np.fromfile(f, count=nrPart, dtype=dtypes['position'])
    return step, particles


# Iterate over all time steps in a position.bin file.
# Yields (step, particles) tuples, see read_position_step.
def iter_position(filename='out/position.bin', int_size=None):
    if int_size is None:
        int_size = detect_int_size(path.dirname(filename) or '.')
    with open(filename, 'rb') as f:
        max_steps, N_steps = read_position_header(f, int_size)
        if max_steps is None:
            return
        while True:
            step, particles = read_position_step(f, int_size)
            if step is None:
                return
            yield step, particles


# ----------------------------------------------------------------
# Input files. Fortran reads them with list-directed reads (FMT=*): every read
# starts on a new line, continues on the next lines until it has all its values,
# and ignores the rest of the last line. The values of one read can therefore
# be on one line or on several lines.
class _ListReader:
    def __init__(self, filename):
        self.filename = filename
        with open(filename) as f:
            self.lines = iter(f.read().splitlines())

    # Read count values, like one Fortran read statement
    def read(self, count):
        values = []
        while len(values) < count:
            line = next(self.lines, None)
            if line is None:
                raise ValueError('{:s} ends before all its values are read'.format(self.filename))
            for text in line.replace(',', ' ').split()[:count - len(values)]:
                values.append(float(text.lower().replace('d', 'e')))
        return values


# Read the work function file. Returns a dictionary with the type of the model.
# The checkerboard model (type 1) also has rows, columns and matrix, the work
# function in eV as matrix[row, column].
def read_work(filename='work'):
    f = _ListReader(filename)
    work = {'type': int(f.read(1)[0])}
    if work['type'] == 1:
        rows, columns = (int(n) for n in f.read(2))
        work['rows'] = rows
        work['columns'] = columns
        work['matrix'] = np.array([f.read(columns) for _ in range(rows)])
    return work


# Read the laser file. Returns a dictionary with the three modes, the photon
# energy and its standard deviation in eV, and the center and width (in time
# steps) and the amplitude of the Gaussian pulse. The simulation only reads the
# pulse if gauss_mode is 1, otherwise the file may leave it out (gives NaN).
def read_laser(filename='laser'):
    f = _ListReader(filename)
    gauss_mode, laser_mode, photon_mode = (int(n) for n in f.read(3))
    energy, variation = f.read(2)
    try:
        center, width, amplitude = f.read(3)
    except ValueError:
        if gauss_mode == 1:
            raise
        center = width = amplitude = np.nan
    return {'gauss_mode': gauss_mode, 'laser_mode': laser_mode, 'photon_mode': photon_mode,
            'energy': energy, 'variation': variation,
            'center': center, 'width': width, 'amplitude': amplitude}
