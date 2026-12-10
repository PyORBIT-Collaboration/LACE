import time, math
from LACE import LACE

#general LACE configuration parameters

dE12 = 3 / 8        # atomic energy between 1 -> 2 levels (in atomic units) calculates as 0.5 * (1 - 1/n**2) for 1 -> n energy
lambda_laser = 532e-9   # wavelength of laser beam (meter)
mu_dipole = 128 * math.sqrt(2) / 243    # atomic dipole transition of atom from 1 -> 2 state (in atomic units)
Tkin = 1.3e9    # H0 beam energy (electron-Volt)

lace = LACE(Tkin, mu_dipole, dE12,  lambda_laser)    # definition of angle of interaction between H0 beam and laser

# ---------definition of laser parameters
Ppeak = 1.0e6       #peak power of laser pulse (Watt)
sigma_x = 0.5e-3    #horizontal rms laser beam size in terms of power density               (meter)
sigma_y = 0.5e-3    #vertical rms laser beam size in terms of power density                 (meter)
alpha_x = 0.78e-3   #horizontal angular divergence of laser beam d (sigma_x) / dz           (radian)
alpha_y = 0.78e-3   #vertical angular divergence of laser beam d (sigma_y) / dz             (radian)
sigma_z = 299792458 * 20e-12    #longitudinal rms laser beam size in terms of power density (meters)

lace.setLaserParameters(Ppeak,sigma_x, sigma_y, sigma_z, alpha_x, alpha_y)

# ------------particle phase space parameters
x = 0.0007      # m
xp = 0.0007     # rad
y = 0.0007      # m
yp = 0.0007     # rad
z = -0.0007     # m
dE = 0.3e6      # energy eV

eff = lace.getStrippingEfficiency(x, xp, y, yp, z, dE)

# ---------execution speed test---------------
#start_time = time.perf_counter()
#for i in range(1000000):
#    eff = lac.getStrippingEfficiency(x, xp, y, yp, z, dE)
#end_time = time.perf_counter()
#execution_time = end_time - start_time
#print(f"Calculation for c++ boost took {execution_time:.6f} seconds")

print("lace efficiency = ", eff)


