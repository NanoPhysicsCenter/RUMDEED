#!/usr/bin/python3

# Test harness: build RUMDEED with different compiler/toolchain combinations
# and run the test suite with each binary. Exits non-zero if any build or any
# run fails (audit issue M-8: the Vacuum_Process.wait() return codes used to
# be discarded, so `make test` printed success even when the run failed).

import os
import subprocess
import sys
import shutil

class bcolors:
    HEADER = '\033[95m'
    OKBLUE = '\033[94m'
    OKGREEN = '\033[92m'
    WARNING = '\033[93m'
    FAIL = '\033[91m'
    ENDC = '\033[0m'
    BOLD = '\033[1m'
    UNDERLINE = '\033[4m'

failed = False

# -------------------------------------------------------------------
# Intel OneAPI SERIAL
""" os.chdir('../build/')
print('Compiling using Intel OneAPI Serial')
make_process = subprocess.Popen(["make", "clean", "all", "CC=icx", "FC=ifx", "TESTING_MODE=1", "OPENMP=no"], shell=False, stderr=subprocess.STDOUT, stdout=subprocess.DEVNULL)
if make_process.wait() != 0:
    print(bcolors.FAIL + 'Intel OneAPI Serial FAILED' + bcolors.ENDC)
else:
    print(bcolors.OKGREEN + 'Intel OneAPI Serial compiled' + bcolors.ENDC)
    os.chdir('../tests/')
    shutil.rmtree('run_intel/serial', ignore_errors=True)
    os.makedirs('run_intel/serial/pos', exist_ok=True)
    os.chdir('run_intel/serial')
    shutil.copy('../../../build/RUMDEED.out', './RUMDEED.out')
    shutil.copy('../../input', './input')
    shutil.copy('../../work', './work')
    Vacuum_Process = subprocess.Popen("./RUMDEED.out", shell=True, stderr=subprocess.STDOUT)
    if Vacuum_Process.wait() != 0:
        failed = True
        print(bcolors.FAIL + 'Intel OneAPI Serial run FAILED' + bcolors.ENDC)
    os.chdir('../../')

print('') """
# -------------------------------------------------------------------

# -------------------------------------------------------------------
# Intel OneAPI OpenMP
""" os.chdir('../build/')
print('Compiling using Intel OneAPI with OpenMP')
make_process = subprocess.Popen(["make", "clean", "all", "CC=icx", "FC=ifx", "TESTING_MODE=1", "OPENMP=yes"], shell=False, stderr=subprocess.STDOUT, stdout=subprocess.DEVNULL)
if make_process.wait() != 0:
    print(bcolors.FAIL + 'Intel OneAPI OpenMP FAILED' + bcolors.ENDC)
else:
    print(bcolors.OKGREEN + 'Intel OneAPI OpenMP compiled' + bcolors.ENDC)
    os.chdir('../tests/')
    shutil.rmtree('run_intel/openmp', ignore_errors=True)
    os.makedirs('run_intel/openmp/pos', exist_ok=True)
    os.chdir('run_intel/openmp')
    shutil.copy('../../../build/RUMDEED.out', './RUMDEED.out')
    shutil.copy('../../input', './input')
    shutil.copy('../../work', './work')
    Vacuum_Process = subprocess.Popen("./RUMDEED.out", shell=True, stderr=subprocess.STDOUT)
    if Vacuum_Process.wait() != 0:
        failed = True
        print(bcolors.FAIL + 'Intel OneAPI OpenMP run FAILED' + bcolors.ENDC)
    os.chdir('../../')

print('') """
# -------------------------------------------------------------------

# -------------------------------------------------------------------
# GNU SERIAL
os.chdir('../build/')
print('Compiling using GNU Serial')
make_process = subprocess.Popen(["make", "clean", "all", "CC=gcc", "FC=gfortran", "TESTING_MODE=1", "OPENMP=no"], shell=False, stderr=subprocess.STDOUT, stdout=subprocess.DEVNULL)
if make_process.wait() != 0:
    failed = True
    print(bcolors.FAIL + 'GNU SERIAL FAILED' + bcolors.ENDC)
else:
    print(bcolors.OKGREEN + 'GNU SERIAL compiled' + bcolors.ENDC)
    os.chdir('../tests/')
    shutil.rmtree('run_gnu/serial', ignore_errors=True)
    os.makedirs('run_gnu/serial/pos', exist_ok=True)
    os.makedirs('run_gnu/serial/accel', exist_ok=True)
    os.chdir('run_gnu/serial')
    shutil.copy('../../../build/RUMDEED.out', './RUMDEED.out')
    shutil.copy('../../input', './input')
    shutil.copy('../../work', './work')
    Vacuum_Process = subprocess.Popen("./RUMDEED.out", shell=True, stderr=subprocess.STDOUT)
    if Vacuum_Process.wait() != 0:
        failed = True
        print(bcolors.FAIL + 'GNU SERIAL run FAILED' + bcolors.ENDC)
    # Bad input must exit non-zero, disabled planes must not crash
    check_process = subprocess.Popen(["../../input_checks.sh", "./RUMDEED.out"], shell=False, stderr=subprocess.STDOUT)
    if check_process.wait() != 0:
        failed = True
        print(bcolors.FAIL + 'GNU SERIAL input checks FAILED' + bcolors.ENDC)
    os.chdir('../../')

print('')
# -------------------------------------------------------------------

# -------------------------------------------------------------------
# GNU OpenMP
os.chdir('../build/')
print('Compiling using GNU OpenMP')
make_process = subprocess.Popen(["make", "clean", "all", "CC=gcc", "FC=gfortran", "TESTING_MODE=1", "OPENMP=yes"], shell=False, stderr=subprocess.STDOUT, stdout=subprocess.DEVNULL)
if make_process.wait() != 0:
    failed = True
    print(bcolors.FAIL + 'GNU OpenMP FAILED' + bcolors.ENDC)
else:
    print(bcolors.OKGREEN + 'GNU OpenMP compiled' + bcolors.ENDC)
    os.chdir('../tests/')
    shutil.rmtree('run_gnu/openmp', ignore_errors=True)
    os.makedirs('run_gnu/openmp/pos', exist_ok=True)
    os.makedirs('run_gnu/openmp/accel', exist_ok=True)
    os.chdir('run_gnu/openmp')
    shutil.copy('../../../build/RUMDEED.out', './RUMDEED.out')
    shutil.copy('../../input', './input')
    shutil.copy('../../work', './work')
    Vacuum_Process = subprocess.Popen("./RUMDEED.out", shell=True, stderr=subprocess.STDOUT)
    if Vacuum_Process.wait() != 0:
        failed = True
        print(bcolors.FAIL + 'GNU OpenMP run FAILED' + bcolors.ENDC)
    # Bad input must exit non-zero, disabled planes must not crash
    check_process = subprocess.Popen(["../../input_checks.sh", "./RUMDEED.out"], shell=False, stderr=subprocess.STDOUT)
    if check_process.wait() != 0:
        failed = True
        print(bcolors.FAIL + 'GNU OpenMP input checks FAILED' + bcolors.ENDC)
    os.chdir('../../')

print('')
# -------------------------------------------------------------------

# -------------------------------------------------------------------
# Clean up
os.chdir('../build/')
print('Cleaining up')
make_process = subprocess.Popen(["make", "clean"], shell=False, stderr=subprocess.STDOUT, stdout=subprocess.DEVNULL)
if make_process.wait() != 0:
    failed = True
    print(bcolors.FAIL + 'make clean FAILED' + bcolors.ENDC)

if failed:
    print(bcolors.FAIL + bcolors.BOLD + 'SOME BUILDS OR RUNS FAILED' + bcolors.ENDC)
    sys.exit(1)
print(bcolors.OKGREEN + bcolors.BOLD + 'ALL BUILDS AND RUNS PASSED' + bcolors.ENDC)
