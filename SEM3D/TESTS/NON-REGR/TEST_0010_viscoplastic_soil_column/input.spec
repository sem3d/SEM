# Viscoplastic soft-soil cap over elastic rock.
run_name = "viscoplastic_soil_column";
dim = 3;
ngll = 5;
sim_time = 3.0;
fmax = 10.0;

mesh_file = "mesh4spec";
mat_file = "material.input";
nonlinear = 1;
mpml_atn_param = 0.002;

save_traces = true;
traces_format = hdf5;

capteurs "SOIL_PROFILE" {
    type = points;
    file = "stations.txt";
    period = 10;
};

out_variables {
    dis  = 1;
    vel  = 1;
    acc  = 1;
    edev = 1;
    sdev = 1;
};

prorep = false;

source {
    # A shallow horizontal vibroseis-like force, exciting SH motion in soil.
    coords = 0. 0. -1.;
    type = impulse;
    dir = 1. 0. 0.;
    func = ricker;
    tau = 0.20;
    freq = 5.;
    amplitude = 1.0e6;
};

time_scheme {
    accel_scheme = false;
    veloc_scheme = true;
    alpha = 0.5;
    beta = 0.5;
    gamma = 1.;
    courant = 0.20;
};

pml_infos {
    pml_type = CPML;
    cpml_kappa0 = 1.0;
    cpml_kappa1 = 0.0;
    cpml_rc = 0.001;
    cpml_integration = Order2;
};
