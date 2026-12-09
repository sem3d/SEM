# Material numbering follows the two physical layers in mater.in/mat.dat.
# PML materials are not overridden: they remain linear even where they adjoin
# the nonlinear soil, so this case has exactly one nonlinear physical layer.
material 0 {
    domain   = solid;
    deftype  = Nlkp_Vs_Rho;
    spacedef = constant;
    rho      = 1800.;
    vs       = 250.;
    nlkp     = 5.0e-4;
    poisson  = 0.3333333333;
};

material 1 {
    domain   = solid;
    deftype  = Vp_Vs_Rho;
    spacedef = constant;
    rho      = 2100.;
    vp       = 1800.;
    vs       = 900.;
};
