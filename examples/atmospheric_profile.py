from tools.nc_parcels import nc_parcels
import numpy as np
import math 
import scipy.optimize as opt

#Atmsopheric profile parameters
PSH = 8000
surf_press = 1e5
cp = 1004.0
rd = 287.04
k = cp/rd
qv_bl = 0.01
theta_bl = 300
theta_v_bl = theta_bl*(1+0.622*qv_bl)
lapse_v = 5e-3
BL_height = 1000
RH_FT = 0.8
# Set up domain grid
nx = 640
nz = 250
# Set the origin
origin = np.array((0.0, 0.0))
# Set the extent
extent = np.array((12800,5000))
#Set the domin centre
centre = np.array((6400,3000))
# Set the number of parcels per grid cell
n_par_res = 3
# Parcels per dimension
parcels_per_dim = np.array([n_par_res*nx,n_par_res*nz])
# Space between parcels
dx_parcel = extent/parcels_per_dim
tuple_ncells = (np.int32(nx),np.int32(nz))
num_parcel = parcels_per_dim[0]*parcels_per_dim[1]
#Initialise arrays for parcel properties
position = np.zeros((num_parcel, 2))
theta = np.zeros(num_parcel)
qv = np.zeros(num_parcel)
volume = np.ones(num_parcel)*dx_parcel[0]*dx_parcel[1]
vorticity = np.zeros(num_parcel)
b_diag = dx_parcel[0] * dx_parcel[1] / np.pi
B = np.zeros((num_parcel, 3))
B[:, 0] = b_diag   # xx
B[:, 2] = b_diag   # yy
# Mixed layer properties
theta_z = np.zeros(parcels_per_dim[1])
qv_z = np.zeros(parcels_per_dim[1])

def solve_theta_qv(theta_v, press, RH,
                   surf_press=1e5,
                   rd=287.04,
                   cp=1004.0,
                   theta_guess=300.0,
                   tol=1e-6,
                   max_iter=20):

    exner = (press / surf_press)**(rd / cp)

    theta = theta_guess

    for _ in range(max_iter):

        # Temperature
        T = exner * theta

        # Bolton saturation vapour pressure (Pa)
        es = 611.2 * np.exp(
            17.67 * (T - 273.15) / (T - 29.65)
        )

        # des / dtheta
        des = (
            es
            * 17.67 * 243.5
            / (T - 29.65)**2
            * exner
        )

        # Saturation mixing ratio
        qvs = 0.622 * es / (press - es)

        # dqvs / dtheta
        dqvs = (
            0.622
            * press
            / (press - es)**2
            * des
        )

        # Residual
        f = (
            theta * (1.0 + 0.61 * RH * qvs)
            - theta_v
        )

        # Jacobian
        df = (
            1.0
            + 0.61 * RH * qvs
            + theta * (0.61 * RH * dqvs)
        )

        dtheta = -f / df
        theta += dtheta

        if abs(dtheta) < tol:
            qv = RH * qvs
            return theta, qv

    raise RuntimeError("Newton iteration failed to converge")
# Initialise netcdf file for parcels
ncp = nc_parcels()
ncp.open('tester_profile.nc')
ncp.add_box(origin=origin, ncells=tuple_ncells, extent=extent)



for j in range(parcels_per_dim[1]):
    pos = dx_parcel[1] * np.array(j+0.5)
    
    press = surf_press*math.exp(-pos/PSH)

    # virtual potential temperature
    theta_v = theta_v_bl + lapse_v*(pos-BL_height)

    # Initial guess for theta
    theta_guess = theta_v
    if pos < 1000:
        theta_z[j] = theta_bl
        qv_z[j] = qv_bl
    else:
            theta_z[j], qv_z[j] = solve_theta_qv(theta_v, press, RH_FT, theta_guess=theta_guess)

iparcel = 0
for i in range(parcels_per_dim[0]):
    for j in range(parcels_per_dim[1]):

        pos = origin + dx_parcel*np.array([i+0.5, j+0.5])

        position[iparcel,:] = pos
        theta[iparcel] = theta_z[j]
        qv[iparcel] = qv_z[j]

        iparcel += 1
# write all provided datasets
print(position[0])

print(num_parcel)

print(iparcel)

print(num_parcel - iparcel)
ncp.add_dataset('theta', theta, unit='K')
ncp.add_dataset('vorticity', vorticity, unit='s^-1')
ncp.add_dataset('qv', qv, unit='kg kg^-1')
ncp.add_dataset("volume", volume)
ncp.add_dataset('x_position', position[:,0])
ncp.add_dataset('z_position', position[:,1])
ncp.add_dataset('B11', B[:, 0], unit='m^2')
ncp.add_dataset('B12', B[:, 1], unit='m^2')
ncp.add_dataset('B22', B[:, 2], unit='m^2')

