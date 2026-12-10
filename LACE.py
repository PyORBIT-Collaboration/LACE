import cppyy, os, math
#from scipy.special import erfc
import sys





current_dir = os.path.dirname(os.path.abspath(__file__))
os.environ["EXTRA_CLING_ARGS"] = "-O3 -ffast-math -march=native"
cppyy.add_include_path(current_dir)


cppyy.include("rk45_lace.cpp")

#mycpp = cppyy.gbl.Car




class LACE:

    def __init__(self, Tkin, mu_dipole, dE, lambda_laser):

        self.lambda_laser = lambda_laser #laser wavelength (meters)
        self.Tkin = Tkin    #beam energy (eV)
        self.mu_dipole = mu_dipole # dipole momentum of atom between two levels of excitation (atomic units)
        self.dE = dE
        #dE    #excitation energy of atom between levels (atomic units)

        a0 = 5.29177210544e-11    # atomic unit of length (Bohr radius) in meters
        self.ta = 2.4188843265864e-17   # atomic unit of time (seconds)
        self.Ea = 5.14220675112e11      # atomic units of electric field (V/m)


        self.eps0 = 8.8541878188e-12   # electric permittivity
        self.c = 299792458              # speed of light (m/s)
        self.mass = 0.9393014e9         # mass of hydrogen atom (eV)

        alpha_f = a0 / (self.c * self.ta)  # fine structure constant


        E = self.mass + self.Tkin
        P = math.sqrt(E**2 - self.mass**2)
        self.beta = P / E
        self.gamma = E / self.mass

        self.v0 = self.c * self.beta # resonance speed of particle

        lambda0 = 2 * math.pi * a0 / (dE * alpha_f) #resonant wavelength at the particles rest frame
        inc_angle = math.acos((lambda_laser/(lambda0 * self.gamma) - 1.0)/self.beta) # incidence angle between particle and laser beam
        print("inc_angle = ", inc_angle * 180 / math.pi)

        self.phi = inc_angle + math.pi  # angle of rotation of laser from z = {0,0,1} counterclockwise in x - plane

        self.k = 2 * math.pi / lambda_laser # wave vector k of laser beam

    def setLaserParameters(self, Ppeak, sigma_x, sigma_y, sigma_z, alpha_x, alpha_y):

        self.sigma_z = sigma_z # longitudinal rms z size of laser pulse at the interaction point (meters)

        k2 = self.k**2

        self.fx = - (4 * k2 * alpha_x * sigma_x**3) / (1 + 4 * k2 * alpha_x**2 * sigma_x**2)
        self.wx = 2 * sigma_x / math.sqrt(1 + 4 * k2 * alpha_x**2 * sigma_x**2)
        self.fy = - (4 * k2 * alpha_y * sigma_y**3) / (1 + 4 * k2 * alpha_y**2 * sigma_y**2)
        self.wy = 2 * sigma_y / math.sqrt(1 + 4 * k2 * alpha_y**2 * sigma_y**2)


        self.E0 = 2 * math.sqrt(Ppeak/(math.pi * self.c * self.wx * self.wy * self.eps0 * math.sqrt((1 + 4*self.fx**2/(k2*self.wx**4)) * (1 + 4*self.fy**2/(k2*self.wy**4)))))
        #print("E0 = ", self.E0)


    # phase space coordinates of bunch in (m, rad, and eV for dE)
    def getStrippingEfficiency(self, x, xp, y, yp, z, dE):


        vx = self.v0 * xp
        vy = self.v0 * yp
        vz = self.c * math.sqrt((self.mass + self.Tkin + dE)**2 - self.mass**2) / (self.mass + self.Tkin + dE)

        gamma_p = 1.0 / math.sqrt(1 - (vx * vx + vy * vy + vz * vz) / self.c ** 2 )


        sz2 =  2 * self.sigma_z**2

        div_x = 4 * self.fx**2 + self.k**2 * self.wx**4
        div_y = 4 * self.fy**2 + self.k**2 * self.wy**4

        cx = self.k**2 * self.wx**2 / div_x
        cy = self.k**2 * self.wy**2 / div_y

        c0 = (
            -(cy * y**2)
            -((0.5 * (x**2 + z**2) * (0.5 + (cx * sz2))
            - (0.5 - (cx * sz2)) * (0.5 * (x**2 - z**2) * math.cos(2 * self.phi) - x * z * math.sin(2 * self.phi)))/sz2)
            )


        c1 = (
            - ((2 * cx * vx * x) + vz * z / sz2) * math.cos(self.phi) ** 2
            - ((2 * cx * vz * z) + vx * x / sz2) * math.sin(self.phi) ** 2
            + (self.c * x * math.sin(self.phi)) / sz2
            + math.cos(self.phi) * (z * self.c - (vz * x + vx * z) * math.sin(self.phi)) / sz2
            +  (-(2 * cy * vy * y) + cx * (vz * x + vx * z) * math.sin(2 * self.phi))
            )

        c2 = (
            - ((cx * vx**2) + vz**2 / (2 * sz2)) * math.cos(self.phi) ** 2
            - ((cx * vz**2) + vx**2 / (2 * sz2)) * math.sin(self.phi) ** 2
            - self.c**2 / (2 * sz2)
            + self.c * vx * math.sin(self.phi) / sz2
            + vz * math.cos(self.phi) * (self.c - vx * math.sin(self.phi)) / sz2
            - cy * vy**2
            + cx * vx * vz * math.sin(2 * self.phi)
            )

        #print("ccc")
        #print(sz2)
        #print(c0)
        #print(c1)
        #print(c2)



        E0_lab = self.E0 * math.exp(c0 - c1**2 / (4 * c2))   # amplitude of electric field in laboratory frame (V/m)

        sigma_t_lab = 1.0/math.sqrt(-2 * c2)                 # rms sigma of laser pulse time in laboratory frame (seconds)


        t0_lab = - c1 / (2 * c2)                             # time position of peak power of laser pulse in laboratory frame (seconds)

        #print("Elab = ", E0_lab)
        #print("Elab exp = ", self.E0 * math.exp(c0 + c1*t0_lab + c2*t0_lab**2))



        dw_part = self.ta * self.k * gamma_p * (
            self.c - (vz * math. cos(self.phi) + vx * math.sin(self.phi))
            + 4 * self.fy * vy * (t0_lab * vy + y) / div_y
            + 4 * self.fx * (vx * math.cos(self.phi) - vz * math.sin(self.phi)) * ((t0_lab * vx + x) * math.cos(self.phi) - (t0_lab * vz + z) * math.sin(self.phi)) / div_x
        )   - self.dE




        Gamma_lab = 4 * self.k * (self.fy * vy**2 /  div_y + self.fx * (vx * math.cos(self.phi) - vz * math.sin(self.phi)) ** 2 / div_x)

        Gamma_part = Gamma_lab * (gamma_p * self.ta) ** 2       # Gamma = d^2(phase)/dt^2 =  factor in particles rest frame in atomic units

        sigma_t_part = sigma_t_lab / (self.ta * self.gamma)     # laser rms sigma in particles rest frame in atomic units
        E0_part = E0_lab * self.gamma * (1 + self.beta * math.cos(self.phi - math.pi)) / self.Ea    # laser maximum of amplitude in particles rest frame in atomic units
        Am = 0.5 * E0_part * self.mu_dipole

        #print("E0_part ** 2 = ", E0_part ** 2)
        #print("t0_lab  = ", t0_lab)

        #print ("Gamma_lab = ",Gamma_lab)
        #print ("sigma_t_lab (E-field) = ",sigma_t_lab)

        #print("sigma_t_lab * vz = ", sigma_t_lab * vz)

        #print()
        #print ("Am = ",Am)
        #print ("Gamma_part = ",Gamma_part)
        #print ("sigma_t_part (E-field) = ",sigma_t_part)


        #2.19013e+06 lab frame x=0 pyorbit

        #1.87673e+06 lab frame x=0.001 pyorbit
        #1672947.9457926508 lab frame LACE calculator x=0.001
        #print(Am)
        lace_efficiency = cppyy.gbl.LACE_cpp(Am, dw_part, Gamma_part, sigma_t_part)


        return lace_efficiency



