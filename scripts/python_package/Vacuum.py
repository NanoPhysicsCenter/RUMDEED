import numpy as np
import pandas as pd
from scipy.constants import pi, m_e, hbar, e, epsilon_0
from scipy.special import xlogy

# ----------------------------------------------------------------
# Calculate the Entropy of a Matrix
# See:
# Wang, C. and Zhao, H., 2018. Spatial Heterogeneity Analysis: Introducing a New Form of Spatial Entropy. Entropy, 20(6), p.398.
#
# Mat: The matrix, with Mat[j, i] the square in row j (y-direction) and column i (x-direction)
# x_len: Length of squares in x-direction
# y_len: Length of squares in y-direction
# w_1: Value of work function for type 1 of squares
# w_2: Value of work function for type 2 of squares
# r_mean: The distance measure used in the entropy formula
def Calc_Entropy(Mat, x_len, y_len, w_1, w_2, r_mean):
    edge_length = 0

    y_num = Mat.shape[0]
    x_num = Mat.shape[1]

    n_1 = 0
    n_2 = 0

    for i in range(x_num):
        for j in range(y_num):
            # Count all edges and calculate the edge length
            w = Mat[j, i]

            if (np.abs(w - w_1) < 1.0E-6):
                n_1 = n_1 + 1
            if (np.abs(w - w_2) < 1.0E-6):
                n_2 = n_2 + 1


            # Squares above and below share a horizontal edge of length x_len,
            # squares to the left and right a vertical edge of length y_len.

            # Above
            j_n = j - 1
            i_n = i
            if (j_n >= 0):
                w_n = Mat[j_n, i_n]
                if (np.abs(w_n - w) > 1.0E-6):
                    edge_length = edge_length + 1.0*x_len
            # Below
            j_n = j + 1
            i_n = i
            if (j_n <= (y_num-1)):
                w_n = Mat[j_n, i_n]
                if (np.abs(w_n - w) > 1.0E-6):
                    edge_length = edge_length + 1.0*x_len
            # Left
            j_n = j
            i_n = i - 1
            if (i_n >= 0):
                w_n = Mat[j_n, i_n]
                if (np.abs(w_n - w) > 1.0E-6):
                    edge_length = edge_length + 1.0*y_len

            # Right
            j_n = j 
            i_n = i + 1
            if (i_n <= (x_num-1)):
                w_n = Mat[j_n, i_n]
                if (np.abs(w_n - w) > 1.0E-6):
                    edge_length = edge_length + 1.0*y_len

    if (n_1 + n_2) == 0:
        raise ValueError('Calc_Entropy: no cell of the matrix has the work function w_1 or w_2')

    d = r_mean
    p_1 = n_1 / (n_1 + n_2)
    p_2 = n_2 / (n_1 + n_2)

    edge_length = edge_length / 2.0 # Divide with two because we double count 

    # -p*log2(p), taken as 0 for p = 0 (a matrix with a single work function
    # value), where log(0) would give nan
    def plog2(p):
        return 0.0 if p == 0 else -p*np.log(p)/np.log(2)

    H_s = edge_length/d*plog2(p_1) + edge_length/d*plog2(p_2)
    return H_s

# ----------------------------------------------------------------
# Calculates the emittance
# Input is a pandas dataframe that has columns called x and x'.
# It returns the Emittance, sigma_w, sigma_wp and theta
# emittance [units of x * x'] [nm-mrad]
# sigma_w is the semi-major axis of the ellipse [units of x]
# sigma_wp is the semi-minor axis of the ellipse [units of x']
# theta is the rotation of the ellipse [deg]
# See http://uspas.fnal.gov/materials/10MIT/Emittance.pdf
# or J. Buon, "Beam phase space and emittance".
# See also USPAS notes Barletta, Spentzouris, Harms
# https://uspas.fnal.gov/materials/10MIT/MIT-Fund.shtml
# https://uspas.fnal.gov/materials/10MIT/Emittance.pdf
def Calc_Emittance(df_emitt, x, xp):
    sigma_x = df_emitt[x].std(ddof=0) # \sigma_x, ddof=0 means use N as normalization
    sigma_xp = df_emitt[xp].std(ddof=0) # \sigma_{x^\prime}
    N = df_emitt[x].count()
    cov_xxp = df_emitt[x].cov(df_emitt[xp])*(N-1)/N # Covariance with N as normalization, Pandas uses N-1

    emittance = np.sqrt(sigma_x**2*sigma_xp**2 - cov_xxp**2)
    
    sigma_w  = np.sqrt( 0.5*(sigma_x**2 + sigma_xp**2 + np.sqrt( (sigma_x**2 - sigma_xp**2)**2 + (2.0*cov_xxp)**2 )) )
    sigma_wp = np.sqrt( 0.5*(sigma_x**2 + sigma_xp**2 - np.sqrt( (sigma_x**2 - sigma_xp**2)**2 + (2.0*cov_xxp)**2 )) )
    
    theta = 0.5*np.arctan2(2.0*cov_xxp, (sigma_x**2 - sigma_xp**2)) # in rad
    theta = theta * 180/np.pi # Convert from rad to deg
    
    #emittance = sigma_w*sigma_wp
    
    return emittance, sigma_w, sigma_wp, theta


#------------------------------------------------------------------------------------------
a_FN = e**2/(16.0*pi**2*hbar) # A eV V^{-2}
b_FN = -4.0/(3.0*hbar) * np.sqrt(2.0*m_e*e) # eV^{-3/2} V m^{-1}
l_const = e / (4.0*pi*epsilon_0) # eV^{2} V^{-1} m

# The Schottky-Nordheim barrier functions t(y) and v(y)
# F the field in V/m, only its magnitude matters
# w_theta the work function in eV
# Both are 1 in the limit of zero field. xlogy(l, l) is l*log(l), with the limit 0 for l = 0.
# l is limited to 1, as in the Fortran code: above it the barrier is below the Fermi level.
def t_y(F, w_theta):
    l = np.minimum(l_const * np.abs(F) / w_theta**2, 1.0) # l = y^2, y = 3.79E-4 * sqrt(F_old) / w_theta
    t_y = 1.0 + l/9.0 - xlogy(l, l)/18.0
    return t_y

def v_y(F, w_theta):
    l = np.minimum(l_const * np.abs(F) / w_theta**2, 1.0) # l = y^2, y = 3.79E-4 * sqrt(F_old) / w_theta
    v_y = 1.0 - l + xlogy(l, l)/6.0
    return v_y

# ----------------------------------------------------------------
# Calculates the Fowler-Nordheim current density
# F the field in V/m, only its magnitude matters. No field gives no current.
# w_theta the work function in eV
def J_FN(F_, w_theta):
    F = np.abs(F_)
    with np.errstate(divide='ignore'): # F = 0 gives exp(-inf) = 0
        D = np.exp(np.divide(v_y(F, w_theta)*b_FN*w_theta**(3/2), F))
    J = a_FN/(w_theta*t_y(F, w_theta)**2)*F**2 * D
    return J
