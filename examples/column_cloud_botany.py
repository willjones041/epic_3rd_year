from tools.nc_parcels import nc_parcels
import numpy as np
import matplotlib.pyplot as plt

try:

    # ==================================================
    # Domain definition
    # ==================================================

    nx = 640
    nz = 250

    origin = np.array([0.0, 0.0])
    extent = np.array([12800.0, 5000.0])
    centre = np.array([6400.0, 2000.0])
    n_par_res = 3

    parcels_per_dim = np.array([
        n_par_res * nx,
        n_par_res * nz
    ])

    dx_parcel = extent / parcels_per_dim
    tuple_ncells = (np.int32(nx), np.int32(nz))
   
    # ==================================================
    # Thermodynamic parameters
    # ==================================================
    l_bubble = 500
    theta_low =  299-1.25    # mixed-layer theta [K]        # mixed-layer qv [kg/kg]
    PSH = 8619           # pressure scale height [m]
    surf_press = 1.0e5      # surface pressure [Pa]
    ql_init = 1.75e-4
    ql_max = 1.0e-3
    z_mixed = 500.0  # mixed-layer depth [m]
    z_top = 3000
    z_bottom = 900
    x_left = centre[0]-l_bubble
    x_right = centre[0]+l_bubble
    gamma_ql = 0.00005e-3  # lapse rate of ql [kg/kg/m]
    theta_lapse_rate = 0.005  # lapse rate above mixed layer [K/m]
    h_qt = 1810
    # Constants
    Rd = 287.05
    Rv = 461.5
    cp = 1005.7
    Lv = 2.501e6
    g = 9.81
    qtml = 0.0141
    rtml = qtml/(1-qtml)
    kappa = Rd / cp
    eps = Rd / Rv

    # ==================================================
    # Create parcel file
    # ==================================================

    ncp = nc_parcels()

    ncp.open("column_botany_20m_r.nc")

    ncp.add_box(
        origin=origin,
        ncells=tuple_ncells,
        extent=extent
    )

    # ==================================================
    # Allocate parcel variables
    # ==================================================

    num_parcel = parcels_per_dim[0] * parcels_per_dim[1]

    position = np.zeros((num_parcel, 2))

    theta = np.zeros(num_parcel)
    qv = np.zeros(num_parcel)
    ql = np.zeros(num_parcel)
    RH = np.zeros(num_parcel)
    temp = np.zeros(num_parcel)

    volume = np.ones(num_parcel) * dx_parcel[0] * dx_parcel[1]

    vorticity = np.zeros(num_parcel)

    b_diag = dx_parcel[0] * dx_parcel[1] / np.pi

    B = np.zeros((num_parcel, 3))
    B[:, 0] = b_diag
    B[:, 2] = b_diag

    # ==================================================
    # Vertical grid
    # ==================================================

    z = dx_parcel[1] * (np.arange(parcels_per_dim[1]) + 0.5)
    x=  dx_parcel[0] * (np.arange(parcels_per_dim[0]) + 0.5)
    press = surf_press * np.exp(-z / PSH)

    theta_z = np.zeros(parcels_per_dim[1])
    qv_z = np.zeros(parcels_per_dim[1])
    ql_z = np.zeros(parcels_per_dim[1])
    temp_z = np.zeros(parcels_per_dim[1])
    RH_z = np.zeros(parcels_per_dim[1])
    theta_v_z = np.zeros(parcels_per_dim[1])

    # ==================================================
    # Thermodynamic functions
    # ==================================================

    def rsat(T, p):
        """Saturation mixing ratio [kg/kg]."""

        es = 611.2 * np.exp(
            17.67 * (T - 273.15) / (T - 29.65)
    )

        return eps * es / (p - es)

        
    def solve_parcel(theta_v_target, p, ql):
        """
        Find T and theta such that

            theta * (1 + 0.61*rsat(T,p) - ql)
            = theta_v_target

        Parameters
        ----------
        theta_v_target : float
            Environmental virtual potential temperature [K]
        p : float
            Pressure [Pa]
        ql : float
            Cloud liquid water mixing ratio [kg/kg]

        Returns
        -------
        T : float
            Parcel temperature [K]
        theta : float
            Parcel potential temperature [K]
        qvs : float
            Parcel saturation specific humidity [kg/kg]
        """

        # Initial guess
        T = theta_v_target * (p / surf_press) ** kappa

        for _ in range(20):

            qvs = rsat(T, p)

            theta = T * (surf_press / p) ** kappa

            f = theta * (1.0 + 0.61 * qvs - ql) - theta_v_target

            # Numerical derivative
            dT = 0.01

            qvs2 = rsat(T + dT, p)
            theta2 = (T + dT) * (surf_press / p) ** kappa

            f2 = theta2 * (1.0 + 0.61 * qvs2 - ql) - theta_v_target

            dfdT = (f2 - f) / dT

            Tnew = T - f / dfdT

            if abs(Tnew - T) < 1e-6:
                T = Tnew
                break

            T = Tnew

        

        return T

    # ==================================================
    # Construct vertical thermodynamic profile
    # ==================================================
    
    for j in range(parcels_per_dim[1]):

        zz = z[j]
      
        p = press[j]

        

        theta_z[j] = theta_low
        qv_z[j] = rtml
        temp_z[j] = theta_z[j] * (p / surf_press) ** kappa
        RH_z[j] = qv_z[j] / rsat(temp_z[j], p)
        theta_v_z[j] = theta_z[j] * (1.0 + 0.61 * qv_z[j] - ql_z[j])
        if zz >= z_mixed and zz <= 3000:
            theta_z[j] = theta_low + (zz - z_mixed) * theta_lapse_rate 
            temp_z[j] = theta_z[j] * (p / surf_press) ** kappa
            qv_z[j] = rtml*np.exp(-(zz-z_mixed)/h_qt)
            ql_z[j] = 0.0
            RH_z[j] = qv_z[j] / rsat(temp_z[j], p)
            theta_v_z[j] = theta_z[j] * (1.0 + 0.61 * qv_z[j] - ql_z[j])
   
        if zz > 3000:
            theta_z[j] = theta_low + (3000 - z_mixed) * theta_lapse_rate + (zz - 3000) * 0.01
            temp_z[j] = theta_z[j] * (p / surf_press) ** kappa
            qv_z[j] = rsat(temp_z[j], p)*0.4
            ql_z[j] = 0.0
            RH_z[j] = qv_z[j] / rsat(temp_z[j], p)
            theta_v_z[j] = theta_z[j] * (1.0 + 0.61 * qv_z[j] - ql_z[j])
                        
            
    
    # # ==================================================
    # Initialise parcels
    # ==================================================

    iparcel = 0

    for i in range(parcels_per_dim[0]):
        xx = x[i]
        for j in range(parcels_per_dim[1]):
            zz = z[j]
      
            p = press[j]

            pos = origin + dx_parcel * np.array([
                i + 0.5,
                j + 0.5
            ])
         

            position[iparcel, :] = pos
            if (zz <= (z_top) and zz >= (z_bottom)) and (xx >= (x_left) and xx <= (x_right)):
                ql[iparcel] = (zz-z_mixed)*gamma_ql
                
                temp[iparcel]= solve_parcel(theta_v_z[j],p,ql[iparcel])
                theta[iparcel] = temp[iparcel]*(surf_press/p)**kappa
                qv[iparcel] = rsat(temp[iparcel], p)
                RH[iparcel] = qv[iparcel] / rsat(temp[iparcel], p)
                theta_v_z[j] = theta[iparcel] * (1.0 + 0.61 * qv[iparcel] - ql[iparcel])
                
                
                
            else:
                theta[iparcel] = theta_z[j]
                qv[iparcel] = qv_z[j]
                ql[iparcel] = 0.0
                RH[iparcel] = RH_z[j] 
                temp[iparcel] = temp_z[j]
                
                
            iparcel += 1

    # ==================================================
    # Print thermodynamic profile
    # ==================================================

    print()
    print("Height    Pressure    Temp      Theta      qv       ql       RH       Theta_v")
    print("(m)       (hPa)       (K)       (K)       (g/kg)    (g/kg)    (%)       (K)")
    print("-" * 80)

    for j in range(parcels_per_dim[1]):

        if j % 5 == 0:

            print(
                f"{z[j]:6.1f}   "
                f"{press[j]/100:8.2f}   "
                f"{temp_z[j]:7.2f}   "
                f"{theta_z[j]:7.2f}   "
                f"{qv_z[j]:7.3f}   "
                f"{ql_z[j]:7.3f}   "
                f"{RH_z[j]*100:6.1f}   "
                f"{theta_v_z[j]:7.2f}"
            )

    # ==================================================
    # Plot profiles
    # ==================================================

    nz_par = parcels_per_dim[1]

    # Since parcels are ordered horizontally first,
    # take one vertical column explicitly.
    column = np.arange(nz_par)

    z_profile = position[column, 1]
    theta_profile = theta[column]
    qv_profile = qv[column]

    temp_profile = temp[column]
    ql_profile = ql[column]
    theta_v_profile = theta_v_z[column]
    RH_profile = qv_profile / rsat(
    temp_profile,
    surf_press*np.exp(-z_profile/PSH)
    )
    fig, ax = plt.subplots(2, 3, figsize=(5, 5))

    for i in range(2):
        for j in range(3):
            ax[i, j].tick_params(
                axis='both',
                which='major',
                labelsize=8
            )
            ax[i, j].tick_params(
                axis='both',
                which='minor',
                labelsize=8
            )

    ax[0, 0].plot(theta_profile, z_profile)
    ax[0, 0].set_xlabel("Theta (K)", fontsize=8)
    ax[0, 0].set_ylabel("Height (m)", fontsize=8)
    ax[0, 0].set_title(
        "Potential Temperature",
        fontsize=8
    )

    ax[0, 1].plot(qv_profile, z_profile)
    ax[0, 1].set_xlabel(
        "qv (kg kg$^{-1}$)",
        fontsize=8
    )
    ax[0, 1].set_ylabel("Height (m)", fontsize=8)
    ax[0, 1].set_title(
        "Water Vapour",
        fontsize=8
    )

    ax[1, 0].plot(RH_profile, z_profile)
    ax[1, 0].set_xlabel("RH (%)", fontsize=8)
    ax[1, 0].set_ylabel("Height (m)", fontsize=8)
    ax[1, 0].set_title(
        "Relative Humidity",
        fontsize=8
    )

    ax[1, 1].plot(temp_profile, z_profile)
    ax[1, 1].set_xlabel("Temperature (K)", fontsize=8)
    ax[1, 1].set_ylabel("Height (m)", fontsize=8)
    ax[1, 1].set_title(
        "Temperature",
        fontsize=8
    )
    ax[0, 2].plot(ql_profile*1e3, z_profile)
    ax[0, 2].set_xlabel("ql (g kg$^{-1}$)", fontsize=8)
    ax[0, 2].set_ylabel("Height (m)", fontsize=8)
    ax[0, 2].set_title(
        "Liquid Water Content",
        fontsize=8
    )
    ax[1, 2].plot(theta_v_profile, z_profile)
    ax[1, 2].set_xlabel("theta_v (K)", fontsize=8)
    ax[1, 2].set_ylabel("Height (m)", fontsize=8)
    ax[1, 2].set_title(
        "Virtual Potential Temperature",
        fontsize=8
    )


    for i in range(2):
        for j in range(2):
            ax[i, j].set_ylim(0, 5000)

    plt.tight_layout()
    plt.show()

    # ==================================================
    # Write datasets
    # ==================================================

    ncp.add_dataset(
        "theta",
        theta,
        unit="K"
    )

    ncp.add_dataset(
        "qv",
        qv,
        unit="kg kg^-1"
    )
    ncp.add_dataset(
        "ql",
        ql,
        unit="kg kg^-1"
    )

    ncp.add_dataset(
        "vorticity",
        vorticity,
        unit="s^-1"
    )

    ncp.add_dataset("volume", volume)

    ncp.add_dataset(
        "x_position",
        position[:, 0]
    )

    ncp.add_dataset(
        "z_position",
        position[:, 1]
    )

    ncp.add_dataset(
        "B11",
        B[:, 0],
        unit="m^2"
    )

    ncp.add_dataset(
        "B12",
        B[:, 1],
        unit="m^2"
    )

    ncp.add_dataset(
        "B22",
        B[:, 2],
        unit="m^2"
    )

    ncp.close()


except Exception as err:
    print(err)