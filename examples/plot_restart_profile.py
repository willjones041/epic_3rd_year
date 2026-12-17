import xarray as xr
import numpy as np 
import matplotlib.pyplot as plt
ds = xr.open_dataset('tester_profile.nc')
#plot the potential temperature profile
plt.figure()
theta_virtual = ds['theta'] * (1 + 0.61 * ds['qv'])

plt.scatter(
    theta_virtual,
    ds['z_position'],
    s=1
)
plt.xlabel('Virtual Potential Temperature (K)')
plt.ylabel('Height (m)')
plt.show()