
import time, math
from LACE import LACE
from BunchGenerator import generate_gaussian_bunch

#general LACE configuration parameters

dE12 = 3 / 8        # atomic energy between 1 -> 2 levels (in atomic units) calculates as 0.5 * (1 - 1/n**2) for 1 -> n energy
mu_dipole = 128 * math.sqrt(2) / 243    # atomic dipole transition of atom from 1 -> 2 state (in atomic units)

#dE12 = 5 / 72
#mu_dipole = 110592 * math.sqrt(3) / 78125

lambda_laser = 532e-9   # wavelength of laser beam (meter)
Tkin = 1.3e9    # H0 beam energy (electron-Volt)

lace = LACE(Tkin, mu_dipole, dE12,  lambda_laser)    # definition of angle of interaction between H0 beam and laser

# definition of laser parameters
Ppeak = 1.0e6       #peak power of laser pulse (Watt)


sigma_x = 0.5e-3    #horizontal rms laser beam size in terms of power density               (meter)
sigma_y = 0.5e-3    #vertical rms laser beam size in terms of power density                 (meter)
alpha_x = 0.8e-3   #horizontal angular divergence of laser beam d (sigma_x) / dz           (radian)
alpha_y = 0.8e-3   #vertical angular divergence of laser beam d (sigma_y) / dz             (radian)
sigma_z = 299792458 * 2000e-12    #longitudinal rms laser beam size in terms of power density (meters)


lace.setLaserParameters(Ppeak,sigma_x, sigma_y, sigma_z, alpha_x, alpha_y)




N_PARTICLES = 100000     #number of particles


SIGMA_X = 0.0012    # rms sigma of horizontal beam size
EMIT_X = 0.4e-6  # 0.4 mm-mrad RMS emittance
ALPHA_X = 0.0
BETA_X = SIGMA_X ** 2 / EMIT_X  # meters

SIGMA_Y = 0.00021    # rms sigma of vertical beam size
EMIT_Y = 0.4e-6  # 0.4 mm-mrad RMS emittance
ALPHA_Y = 0.0
BETA_Y = SIGMA_Y ** 2 / EMIT_Y  # meters

ALPHA_Z = 0.3
#SIGMA_Z = 299792458 * 20e-12    # longitudinal rms beam size
SIGMA_Z = 0.005    # longitudinal rms beam size (meters)
SIGMA_DPP = 0.0003          # relative longitudinal momentum spread of the beam
SIGMA_DE = SIGMA_DPP * (lace.mass + lace.Tkin) * lace.beta ** 2     # longitudinal rms energy spread in eV
EMIT_Z = SIGMA_DE * SIGMA_Z / math.sqrt(1 + ALPHA_Z ** 2)   # 0.4 m_eV longitudinal RMS emittance
BETA_Z = SIGMA_Z * math.sqrt(1 + ALPHA_Z ** 2) / SIGMA_DE   # meters / eV



#Generate pure Gaussian beam with uncorrelated x-y-z emmitances
x_xp = generate_gaussian_bunch(N_PARTICLES, EMIT_X, ALPHA_X, BETA_X)
y_yp = generate_gaussian_bunch(N_PARTICLES, EMIT_Y, ALPHA_Y, BETA_Y)
z_dE = generate_gaussian_bunch(N_PARTICLES, EMIT_Z, ALPHA_Z, BETA_Z)




#add dispersion into x- emittance after bunch drifts for z_drift along z - axis

eff = 0

z_drift = 144.309784    #meters
Dx = 2.0                #meters
Dxp = -2.0
z2 = 0
for i in range(N_PARTICLES):

    x, xp = x_xp[i]
    y, yp = y_yp[i]
    z, dE = z_dE[i]

    #add 144.309784 meters drift to longitudinal beam

    E = lace.Tkin + lace.mass
    dpp = (dE / E) / lace.beta ** 2
    z += z_drift * dpp / lace.gamma ** 2
    x += Dx * dpp
    xp += Dxp * dpp
    z2 += z * z


    eff += lace.getStrippingEfficiency(x, xp, y, yp, z, dE)

eff /= N_PARTICLES

print("Total LACE efficiency for",N_PARTICLES,"particles = ",eff)
print("RMS Beam size after drift = ",math.sqrt(z2 / N_PARTICLES))


