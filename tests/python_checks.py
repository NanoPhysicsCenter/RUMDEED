#!/usr/bin/env python3
# Check the Python analysis scripts in scripts/ and tests/simple_MD.py.
# Needs numpy, scipy, pandas and f90nml, but no RUMDEED executable.
#
# Usage: python3 tests/python_checks.py

import os
import os.path as path
import subprocess
import sys
import tempfile
import unittest
import warnings

import f90nml
import numpy as np
import pandas as pd

root = path.join(path.dirname(path.abspath(__file__)), '..')
sys.path.insert(0, path.join(root, 'scripts', 'python_package'))
sys.path.insert(0, path.join(root, 'tests'))
import rumdeed_io
import simple_MD
import Vacuum


def write(filename, text):
    os.makedirs(path.dirname(filename), exist_ok=True)
    with open(filename, 'w') as f:
        f.write(text)


class FowlerNordheim(unittest.TestCase):
    def setUp(self):
        warnings.simplefilter('error') # A numpy warning means that a limit is not handled

    def test_zero_field(self):
        for zero in (0, 0.0, -0.0):
            self.assertEqual(Vacuum.t_y(zero, 4.7), 1.0)
            self.assertEqual(Vacuum.v_y(zero, 4.7), 1.0)
            self.assertEqual(Vacuum.J_FN(zero, 4.7), 0.0)

    def test_values(self):
        # The formulas written out, for a field of 5 V/nm
        l = Vacuum.l_const*5.0E9/4.7**2
        t = 1.0 + l*(1.0/9.0 - 1.0/18.0*np.log(l))
        v = 1.0 - l + 1.0/6.0*l*np.log(l)
        J = Vacuum.a_FN/(4.7*t**2)*5.0E9**2*np.exp(v*Vacuum.b_FN*4.7**1.5/5.0E9)
        for F in (5.0E9, -5.0E9):
            self.assertAlmostEqual(Vacuum.t_y(F, 4.7)/t, 1.0, places=12)
            self.assertAlmostEqual(Vacuum.v_y(F, 4.7)/v, 1.0, places=12)
            self.assertAlmostEqual(Vacuum.J_FN(F, 4.7)/J, 1.0, places=12)

    # Above l = 1 the barrier is below the Fermi level, and l stays at 1
    def test_high_field(self):
        F_max = 4.7**2/Vacuum.l_const
        for F in (F_max, 1.5*F_max, -10.0*F_max):
            self.assertAlmostEqual(Vacuum.t_y(F, 4.7), 10.0/9.0, places=12)
            self.assertAlmostEqual(Vacuum.v_y(F, 4.7), 0.0, places=12)
            self.assertAlmostEqual(Vacuum.J_FN(F, 4.7)/(Vacuum.a_FN/(4.7*(10.0/9.0)**2)*F**2), 1.0, places=12)
        np.testing.assert_allclose(Vacuum.v_y(np.array([0.0, 2.0*F_max]), 4.7), [1.0, 0.0], atol=1.0E-12)

    def test_arrays(self):
        F = np.array([-5.0E9, 0.0, 1.0E9, 5.0E9])
        expected = [Vacuum.J_FN(f, 4.7) for f in F]
        np.testing.assert_allclose(Vacuum.J_FN(F, 4.7), expected, rtol=1.0E-12)
        series = Vacuum.J_FN(pd.Series(F), 4.7)
        self.assertIsInstance(series, pd.Series)
        np.testing.assert_allclose(series, expected, rtol=1.0E-12)


class Entropy(unittest.TestCase):
    # Two squares of 2 x 5 share one edge, and p = 1/2 for both types gives H = edge/r_mean
    def test_edge_lengths(self):
        self.assertAlmostEqual(Vacuum.Calc_Entropy(np.array([[4.6], [4.7]]), 2.0, 5.0, 4.6, 4.7, 1.0), 2.0)
        self.assertAlmostEqual(Vacuum.Calc_Entropy(np.array([[4.6, 4.7]]), 2.0, 5.0, 4.6, 4.7, 1.0), 5.0)

    # 2 rows and 3 columns: 3 horizontal edges and 4 vertical ones
    def test_checkerboard(self):
        Mat = np.array([[4.6, 4.7, 4.6], [4.7, 4.6, 4.7]])
        self.assertAlmostEqual(Vacuum.Calc_Entropy(Mat, 2.0, 5.0, 4.6, 4.7, 1.0), 3*2.0 + 4*5.0)


class InputFiles(unittest.TestCase):
    def read(self, reader, text):
        with tempfile.TemporaryDirectory() as tmp:
            filename = path.join(tmp, 'file')
            write(filename, text)
            return reader(filename)

    def test_examples(self):
        work = rumdeed_io.read_work(path.join(root, 'Examples', 'Photo', 'work'))
        self.assertEqual((work['type'], work['rows'], work['columns']), (1, 1, 1))
        np.testing.assert_array_equal(work['matrix'], [[2.5]])
        laser = rumdeed_io.read_laser(path.join(root, 'Examples', 'Photo', 'laser'))
        self.assertEqual(list(laser.values()), [2, 2, 2, 4.7, 0.02, 10000, 1000, 5])

    def test_line_breaks(self):
        one_line = self.read(rumdeed_io.read_laser, '1 1 2 comment\n4.8d0, 2.0D-2\n200 50 5\n')
        many_lines = self.read(rumdeed_io.read_laser, '1 1 2\n4.800\n0.020\n\n200.000\n50.000\n5.000\n')
        self.assertEqual(one_line, many_lines)

    def test_missing_pulse(self):
        self.assertTrue(np.isnan(self.read(rumdeed_io.read_laser, '2 1 2\n4.8 0.02\n')['width']))
        with self.assertRaises(ValueError):
            self.read(rumdeed_io.read_laser, '1 1 2\n4.8 0.02\n')

    def test_rows_and_columns(self):
        work = self.read(rumdeed_io.read_work, '1\n2 3\n1 2 3\n4 5 6\n')
        np.testing.assert_array_equal(work['matrix'], [[1, 2, 3], [4, 5, 6]])


# Run PE_Main_script.py on a small made up run directory
class PhotoAnalysis(unittest.TestCase):
    def analyze(self, work, laser, with_id=True, absorbed=True):
        with tempfile.TemporaryDirectory() as tmp:
            run = path.join(tmp, 'runs', 'one')
            write(path.join(run, 'input'), '&INPUT\n V_S = 100.0, BOX_DIM = 0.0, 0.0, 1000.0,\n'
                  ' TIME_STEP = 1.0d-4, STEPS = 3, EMISSION_MODE = 1,\n'
                  ' EMITTERS_DIM(1:3, 1) = 500.0, 500.0, 0.0,\n EMITTERS_TYPE(1) = 2\n/\n')
            write(path.join(run, 'work'), work)
            write(path.join(run, 'laser'), laser)
            write(path.join(run, 'out', 'emitted.dt'), '1E-4 1 2 2 2 2 -1\n2E-4 2 3 5 5 3 -1\n3E-4 3 0 5 5 0 -1\n')
            write(path.join(run, 'out', 'absorbed_top.dt'), '1E-4 1 0 0 0 0\n2E-4 2 1 1 0 1\n3E-4 3 3 3 0 3\n')
            if not absorbed: # A single time step without absorption
                write(path.join(run, 'out', 'absorbed_top.dt'), '1E-4 1 0 0 0 0\n')
            write(path.join(run, 'out', 'ramo_current.dt'),
                  ''.join('{0}E-4 {0} 1E-3 100 5 5 0 1 1 1 0 1E-3 0 0\n'.format(i) for i in (1, 2, 3)))
            dtype = rumdeed_io.DENSITY_ABSORB_TOP_DTYPE
            records = np.zeros(4, dtype=dtype)
            records['x'] = [1, 2, 3, 5]
            records['y'] = [2, 1, 5, 3]
            records['vx'] = [1, 3, 2, 4]
            records['vy'] = [4, 1, 3, 2]
            records['vz'] = 1.0E3
            if not with_id: # The layout before 2022
                records = np.array([r.item()[:-1] for r in records], dtype=np.dtype(dtype.descr[:-1]))
            records.tofile(path.join(run, 'out', 'density_absorb_top.bin'))

            output = path.join(tmp, 'out.csv')
            process = subprocess.run([sys.executable, path.join(root, 'scripts', 'photo', 'PE_Main_script.py'),
                                      path.join(tmp, 'runs'), output], capture_output=True, text=True)
            self.assertEqual(process.returncode, 0, process.stderr)

            # statistical_set.py must be able to read the file
            summary = path.join(tmp, 'summary.csv')
            process = subprocess.run([sys.executable, path.join(root, 'scripts', 'photo', 'statistical_set.py'),
                                      output, summary], capture_output=True, text=True)
            self.assertEqual(process.returncode, 0, process.stderr)
            self.assertEqual(pd.read_csv(summary)[['Gap', 'Time_step']].values.tolist(), [[1000.0, 1.0E-4]])
            return pd.read_csv(output).iloc[0]

    def test_example_format(self):
        row = self.analyze('1\n1 1\n2.50\n', '2 2 2\n4.7 0.02\n10000 1000 5\n')
        self.assertEqual((row['WF_Row'], row['WF_Column'], row['WF_Emitter']), (1, 1, 2.5))
        self.assertTrue(np.isnan(row['WF_Blocker']))
        self.assertEqual((row['Laser_energy'], row['Laser_var']), (4.7, 0.02))
        self.assertEqual((row['Pulse_center'], row['Pulse_width'], row['Amplitude']), (10000, 1000, 5))
        self.assertAlmostEqual(row['Total_charge_emit']/Vacuum.e, 5.0)
        self.assertAlmostEqual(row['Total_charge']/Vacuum.e, 4.0)

    # The format written by Serial_run_script.py, one value on each line
    def test_serial_format(self):
        row = self.analyze('1\n2 1\n4.7\n6.7\n', '1 1 2\n4.8\n0.02\n200\n50\n5\n')
        self.assertEqual((row['WF_Row'], row['WF_Column']), (2, 1))
        self.assertEqual((row['WF_Emitter'], row['WF_Blocker']), (4.7, 6.7))
        self.assertEqual((row['Pulse_center'], row['Pulse_width'], row['Amplitude']), (200, 50, 5))
        # Absorption from step 2 to step 3, and a laser pulse of 16 widths
        self.assertAlmostEqual(row['Pulse_ratio'], 1.0/(16*50))

    def test_old_density_file(self):
        files = ('1\n1 1\n2.50\n', '2 2 2\n4.7 0.02\n10000 1000 5\n')
        new, old = self.analyze(*files), self.analyze(*files, with_id=False)
        self.assertEqual(new['Emittance_x'], old['Emittance_x'])
        self.assertEqual(new['Emittance_y'], old['Emittance_y'])

    def test_nothing_absorbed(self):
        files = ('1\n1 1\n2.50\n', '2 2 2\n4.7 0.02\n10000 1000 5\n')
        self.assertEqual(self.analyze(*files)['Outpulse_end'], 3.0E-4)
        row = self.analyze(*files, absorbed=False)
        self.assertEqual(row['Total_charge'], 0.0)
        self.assertTrue(np.isnan(row['Outpulse_start']) and np.isnan(row['Outpulse_end']))


# Run statistical_set.py on a made up dataset
class PhotoStatistics(unittest.TestCase):
    def summarize(self, runs):
        columns = ['Voltage', 'Box_dim', 'Time_step', 'Emitter_dim', 'Emitter_type', 'Pulse_width', 'Total_charge']
        data = pd.DataFrame(runs, columns=columns)
        data['Amplitude'] = 5.0
        data['Max_ramo'] = 1.0E-6
        for name in ('Brightness', 'Emittance_x', 'Emittance_y', 'Pulse_ratio'):
            data[name] = 1.0
        with tempfile.TemporaryDirectory() as tmp:
            data.to_csv(path.join(tmp, 'main.csv'))
            process = subprocess.run([sys.executable, path.join(root, 'scripts', 'photo', 'statistical_set.py'),
                                      path.join(tmp, 'main.csv'), path.join(tmp, 'out.csv')],
                                     capture_output=True, text=True)
            self.assertEqual(process.returncode, 0, process.stderr)
            return pd.read_csv(path.join(tmp, 'out.csv'))

    def check(self, row, gap, time_step, area):
        speed = np.sqrt(Vacuum.e*100.0/(2.0*Vacuum.m_e))
        self.assertAlmostEqual(row['norm_tp']/(speed*16*50*time_step/gap), 1.0)
        self.assertAlmostEqual(row['norm_Q']/(1.0E-16*gap/(Vacuum.epsilon_0*area*100.0)), 1.0)
        # The Child-Langmuir current is 8/9 in the units of norm_I
        J_CL = 4.0/9.0*Vacuum.epsilon_0*np.sqrt(2.0*Vacuum.e/Vacuum.m_e)*100.0**1.5/gap**2
        self.assertAlmostEqual(row['norm_I']/(8.0/9.0*1.0E-6/(J_CL*area)), 1.0)

    def test_run_values(self):
        circle, square = '[[250.0, 250.0, 0.0]]', '[[500.0, 500.0, 0.0]]'
        ring, two = '[[250.0, 250.0, 50.0]]', '[[100.0, 200.0, 0.0], [50.0, 50.0, 0.0]]'
        box = '[0.0, 0.0, {}]'.format
        out = self.summarize([
            [100.0, box(2500.0),  2.5E-4,  square, '[2]',    50.0, 1.0E-16],
            [100.0, box(10000.0), 0.25E-4, square, '[2]',    50.0, 0.5E-16],
            [100.0, box(10000.0), 0.25E-4, square, '[2]',    50.0, 1.5E-16],
            [100.0, box(2500.0),  2.5E-4,  circle, '[1]',    50.0, 1.0E-16],
            [100.0, box(2500.0),  2.5E-4,  ring,   '[4]',    50.0, 1.0E-16],
            [100.0, box(2500.0),  2.5E-4,  two,    '[2, 1]', 50.0, 1.0E-16]])
        self.assertEqual(len(out), 5) # Only the two runs with equal parameters are averaged
        for emitter, gap, time_step, area in ((square, 2500.0, 2.5E-4, 500.0**2), (square, 10000.0, 0.25E-4, 500.0**2),
                                              (circle, 2500.0, 2.5E-4, np.pi*250.0**2),
                                              (ring, 2500.0, 2.5E-4, np.pi*(250.0**2 - 200.0**2)),
                                              (two, 2500.0, 2.5E-4, 100.0*200.0 + np.pi*50.0**2)):
            rows = out[out['Emitter'].str.contains(emitter, regex=False) & (out['Gap'] == gap)]
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows.iloc[0]['Time_step'], time_step)
            self.check(rows.iloc[0], gap*1.0E-9, time_step*1.0E-12, area*1.0E-18)

    # No area for spots and no pulse width, the averages must still be there
    def test_missing_values(self):
        out = self.summarize([[100.0, '[0.0, 0.0, 1000.0]', 1.0E-4, '[[500.0, 500.0, 0.0]]', '[3]', np.nan, 2.0E-16]])
        self.assertEqual(out['Q_mean'].tolist(), [2.0E-16])
        self.assertTrue(out[['norm_tp', 'norm_Q', 'norm_I']].isna().all(axis=None))


# Run Serial_run_script.py with a stand-in for RUMDEED.out that does nothing
class PhotoSeries(unittest.TestCase):
    def test_pulse_is_on(self):
        with tempfile.TemporaryDirectory() as tmp:
            program = path.join(tmp, 'RUMDEED.out')
            write(program, '#!/bin/sh\nexit 0\n')
            os.chmod(program, 0o755)
            process = subprocess.run([sys.executable, path.join(root, 'scripts', 'photo', 'Serial_run_script.py'), tmp],
                                     capture_output=True, text=True)
            self.assertEqual(process.returncode, 0, process.stderr)
            runs = [d for d in os.listdir(tmp) if path.isdir(path.join(tmp, d))]
            self.assertGreater(len(runs), 0)
            for run in runs:
                laser = rumdeed_io.read_laser(path.join(tmp, run, 'laser'))
                self.assertEqual(laser['gauss_mode'], 1)
                # The run covers the whole pulse, 8 widths on each side of the center
                steps = f90nml.read(path.join(tmp, run, 'input'))['input']['steps']
                self.assertGreaterEqual(laser['center'], 8*laser['width'])
                self.assertGreaterEqual(steps - laser['center'], 8*laser['width'])
                self.assertIn('{}Sigma_{}Amp'.format(laser['width'], laser['amplitude']), run)


class SimpleMD(unittest.TestCase):
    # Two electrons at rest repel along the line between them
    def test_two_particles(self):
        acc = simple_MD.Calculate_Accelerations(np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0E-9]]))
        a = simple_MD.pre_factor/(simple_MD.m*1.0E-9**2)
        np.testing.assert_allclose(acc, [[0.0, 0.0, -a], [0.0, 0.0, a]], rtol=1.0E-12)

    # Total energy is conserved, with an error that falls as dt^2
    def test_energy(self):
        def energy(pos, vel):
            r = np.sqrt(np.sum((pos[:, np.newaxis] - pos)**2, axis=2))
            return 0.5*simple_MD.m*np.sum(vel**2) + np.sum(simple_MD.pre_factor/r[np.triu_indices(len(r), 1)])

        def error(steps):
            pos = np.array([[x, y, z] for x in (0, 1) for y in (0, 1.1) for z in (0, 1.2)])*1.0E-8
            vel = np.zeros_like(pos)
            acc = simple_MD.Calculate_Accelerations(pos)
            start = energy(pos, vel)
            for _ in range(steps):
                pos, vel, acc = simple_MD.Step(pos, vel, acc, 1.0E-13/steps)
            self.assertGreater(np.sum(vel**2)*0.5*simple_MD.m, 0.1*start)
            return abs(energy(pos, vel)/start - 1.0)

        self.assertLess(error(200), 1.0E-4)
        self.assertAlmostEqual(error(100)/error(200), 4.0, delta=0.4)


if __name__ == '__main__':
    unittest.main()
