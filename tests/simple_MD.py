#!/usr/bin/env python3
#-------------------------------------#
#  Simple Molecular Dynamics          #
#  Using Verlet Algorithm             #
#  Kristinn Torfason                  #
#  08.09.23                           #
#-------------------------------------#

import numpy as np

# Parameters
time_scale = 1.0E-12  # Time scale 1 ps
length_scale = 1.0E-9 # Length scale 1 nm

dt = 0.5*time_scale   # Time step

N = 1000              # Number of particles
steps = 1000          # Number of steps

d = 100.0*length_scale # Gap spacing in z direction
L = 500.0*length_scale # Box length in x and y direction

# Constants
m = 9.1093837015E-31  # Mass of particles
q = 1.602176634E-19   # Charge of particles
epsilon_0 = 8.8541878128E-12 # Permittivity of free space
pre_factor = q**2/(4 * np.pi * epsilon_0) # Pre-factor for acceleration

# The positions, velocities and accelerations are arrays with one row per
# particle and the columns x, y and z.

# Initialize positions
def Initialize(N):
    pos = np.empty((N, 3))
    pos[:, 0:2] = L*(2*np.random.rand(N, 2) - 1) # Random positions between -L and L
    pos[:, 2] = d*np.random.rand(N) # Random positions between 0 and d

    return pos

# Calculate accelerations using Coulomb's law
def Calculate_Accelerations(pos):
    acc = np.empty_like(pos)

    # Calculate acceleration for each particle
    for i in range(len(pos)):
        diff = pos[i] - pos # Vectors from all particles to particle i
        r = np.sqrt(np.sum(diff**2, axis=1)) # Distance between particles
        r[i] = np.inf # Don't calculate acceleration of particle on itself

        acc[i] = np.sum(pre_factor*diff/(m*r[:, np.newaxis]**3), axis=0)

    return acc

# Do one time step with the velocity Verlet algorithm
def Step(pos, vel, acc, dt):
    pos = pos + vel*dt + 0.5*acc*dt**2
    acc_new = Calculate_Accelerations(pos)
    vel = vel + 0.5*(acc + acc_new)*dt

    return pos, vel, acc_new

#-------------------------------------#
#  Main program                       #
#-------------------------------------#
def main():
    pos = Initialize(N)
    vel = np.zeros_like(pos)
    acc = Calculate_Accelerations(pos)

    for i in range(steps):
        pos, vel, acc = Step(pos, vel, acc, dt)

        # Print progress
        print('Step: ', i + 1, ' of ', steps)

if __name__ == '__main__':
    main()
