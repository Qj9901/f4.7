######################################################
#
#    calc_miller2010.py
#
#    C Leland Ellison
#    10.11.22
#
#    Purpose
#    Calculate magnetic diffusion analytic solutions
#    from
#        DS Miller, Exact Magnetic Diffusion Solutions
#        for MHD code verification, NECDC 2010
#        https://www.osti.gov/servlets/purl/1027976
#
#    Presently, just "Solution 2" for current driven
#    wire with constant conductivity.
#
#
#
######################################################

import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sp


def b_soln2(r, t, i_tot, rw, d_magdiff):

    n_max = 100 # Number of bessel functions to keep
    jn_1 = 1
    jn_0 = 0
    yn = sp.jn_zeros(jn_1, n_max)
    b = rw*d_magdiff**0.5

    prefactor = (2.*r*i_tot)/rw**2.
    series_sum = 1.0
    for i in range(n_max):
        yi = yn[i]
        j1_yi = sp.jv(jn_1, r*yi/rw)
        j0_yi = sp.jv(jn_0, yi)
        series_sum = series_sum + 2.*rw/(r*yi)*j1_yi/j0_yi*np.exp(-t*(yi/b)**2.)
    
    return prefactor*series_sum
    

def plot_miller_fig4():
    # Problem parameters
    rw         = 1.0   # Wire radius [cm]
    sigma_bdiv = 1.0   # conductivity [mOhm^-1 cm^-1]
    cv         = 1.0   # specific heat [Terg / g / keV]
    rho        = 8.93  # mass density [g / cm^3]
    temp0      = 1e-3  # initial temp [keV]
    i_tot      = 1.0   # Current [megaAbAmps "=" decamegaamps]
    tmax       = 5.0   # Simulation time [us]

    r_vals = [0.2,  0.5, 0.9, 0.95]
    t = np.arange(0, tmax, tmax/100.)

    # Derived quantities
    d_miller = 4.*np.pi*sigma_bdiv # 1./D_magdiff
    
    plt.figure()

    for ri in r_vals:
        b_rt = b_soln2(ri, t, i_tot, rw, d_miller)

        plt.plot(t, b_rt, label='r='+str(ri))
        
    plt.xlabel('t[us]')
    plt.ylabel('B[MG]')
    plt.legend(loc='best')
    plt.tight_layout()
    plt.show()

def plot_alwire_soln():

    # Problem parameters
    rw        = 0.343        # Wire radius [cm]
    r_max     = 1.          # Outer boundary [cm]
    eta_si    = 2.79e-8      # resistivity [ohm-m]
    eta_bdiv  = eta_si*1e5   # resistivity [mOhm-cm]
    i_tot     = 0.1          # Current [megaAbAmps "=" decamegaamps]
    tmax      = 20.        # Simulation time [us]
    Npts = 1000
    h = r_max/Npts

    r_vals_w = np.arange(h, rw, h)  # r just for the wire
    r_vals_full = np.arange(h, r_max, h)
    t = np.linspace(tmax/5., tmax, 5)

    # Derived quantities
    d_miller = 4.*np.pi/eta_bdiv
    print("D_bdiv [cm^2 / us]:", 1./d_miller)
    print("D_magdiff [cm^2 / s]:", 1e6/d_miller)

    b_rt_full = np.zeros(len(r_vals_full))
        
    
    plt.figure()
    t = [tmax]

    for ti in t:
        b_rt_w = b_soln2(r_vals_w, ti, i_tot, rw, d_miller)

        b_rt_full[:len(b_rt_w)] = b_rt_w
        b_rt_full[len(b_rt_w):] = b_rt_w[-1]*rw**2/r_vals_w[-1]/r_vals_full[len(b_rt_w):]
        # b_rt_full[len(b_rt_w):] = b_rt_w[-1]*rw/r_vals_full[len(b_rt_w):]
        
        plt.plot(r_vals_full, b_rt_full, label='t='+str(ti)+'us')
        
    plt.xlabel('R[cm]')
    plt.ylabel('B[MG]')
    plt.legend(loc='best')
    plt.tight_layout()
    plt.show()
    # write solution at 100us to text file for unit test
    fname = 'alwire-analytic_20us.dat'
    b_flashUnits = 1.e6*b_rt_full/np.sqrt(4.*np.pi) #use flash units of G/sqrt(4pi)
    np.savetxt(fname,np.transpose([r_vals_full,b_flashUnits]))

def main():

    #plot_miller_fig4()
    plot_alwire_soln()

if __name__ == "__main__":

    main()
