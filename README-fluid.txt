================================================================================
                  LASER-DRIVEN PLASMA WAKEFIELD ACCELERATION
================================================================================

OVERVIEW
--------
This code simulates the propagation of a laser pulse through a plasma channel
using the FLUID quasi-static module of the INF&RNO particle-in-cell (PIC) code.

The wakefield equations are solved self-consistently with the laser envelope evolution.
An externally injected Gaussian electron bunch is tracked through the plasma wake.

The simulation supports user-defined plasma density profiles with  a parabolic transverse
channel for laser guiding, and full diagnostics output at user-specified intervals.


--------------------------------------------------------------------------------
REPOSITORY CONTENTS
--------------------------------------------------------------------------------

  main-fluid.c                          - Main simulation file
  source_QS_laserIndependentGrid.c      - Quasi-static solver and field routines
  source_beamInitialDistribution.c      - Beam generation and particle push routines
  README-fluid.txt                            - This file


--------------------------------------------------------------------------------
DEPENDENCIES
--------------------------------------------------------------------------------

  - GCC or compatible C compiler (C99 standard)
  - Standard C math library (libm)
  - source_QS_laserIndependentGrid.c must be present in the same directory
  - source_beamInitialDistribution.c must be present in the same directory


--------------------------------------------------------------------------------
COMPILATION
--------------------------------------------------------------------------------

  gcc main-fluid.c -O3 -std=c99 -lm


--------------------------------------------------------------------------------
EXECUTION
--------------------------------------------------------------------------------

  ./a.out

All output files are produced in the directory specified by DIRECTORY_OUTPUT
(default: current directory "./").


--------------------------------------------------------------------------------
UNITS
--------------------------------------------------------------------------------

  All quantities use normalized plasma units unless otherwise noted.

    Length      normalized to the plasma skin depth  kp^-1 = c / omega_p
    Fields      normalized to E0 = m_e c omega_p / e
    Vector pot. normalized to a = e A / m_e c^2
    Energy      expressed as the Lorentz factor gamma = E / m_e c^2


--------------------------------------------------------------------------------
PHYSICS
--------------------------------------------------------------------------------

  Plasma Density Profile
  ----------------------

  The plasma is defined by the user through the function "plasma(z,r)" in
  main-fluid.c.

  The transverse density profile follows a parabolic channel:

    n(z,r)/n0 = 1 + 4r^2 / matched_radius^4


  This channel is designed to guide the laser by matched propagation.

  The longitudinal plasma profile is independent of z in the current example but it is possible to include ramps.

  Laser Pulse
  -----------

  The laser is modeled using an initially Gaussian envelope, specified by
  the function gaussian_envelope.

  The laser evolves self-consistently in the plasma.

  The key dimensionless parameters are:

    a0       - Initial normalized peak vector potential
    kpL      - Normalized laser pulse length
    kpW      - Normalized laser spot size
    k0_kp    - Ratio of laser to plasma wavenumber

  The laser Rayleigh length is defined as:

    Zr = 0.5 * k0_kp * kpW^2

  Externally Injected Beam
  -----------------------

  A Gaussian electron bunch is externally injected into the plasma.

  The distribution is generated using the routine
  generateBeam_GaussianXGaussian, which initializes the bunch with prescribed
  longitudinal and transverse sizes, emittance, and energy.

  The bunch is passive (selfConsb=NO), meaning that it experiences the
  plasma wakefields but does not contribute to the wake generation.


--------------------------------------------------------------------------------
KEY PARAMETERS (the numerical values provided are those in the current
main-fluid.c)
--------------------------------------------------------------------------------

  Quasi-Static Solver
  -------------------

  iter          300       Maximum iterations per propagation step
  err           1e-4      Convergence tolerance
  alpha_A       1.0       Relaxation parameter
  alpha_B       0.98      Relaxation parameter
  psi_min_0    -0.99      Initial minimum pseudo-potential
  d_psi_min     0.01      Pseudo-potential increment


  Plasma
  ------

  z_plasma_start    6.0      Plasma start position (defined variable)
  L_ramp_entrance   100.0    Entrance ramp length (defined variable)
  L_plasma          1000.0   Plasma length (defined variable)
  matched_radius    3.0      Parabolic channel parameter [kp^-1]
  L_ramp_exit       100.0    Exit ramp length (defined variable)
  z_plasma_end      1300.0   Final propagation position [kp^-1]

  Note: The ramp-length and plasma-length variables are defined in the
  source code but are not currently used in the plasma density function.


  Laser (Gaussian laser envelope)
  -------------------------------

  self_consistent_laser    YES    Self-consistent laser evolution
  laserEnvelope            gaussian_envelope
  a0                       1.0    Initial normalized peak vector potential
  kpL                      1.5    Normalized pulse length
  kpW                      3.0    Normalized spot size
  k0_kp                  100.0    Ratio of laser to plasma wavenumber
  kpz0                     0.0    Initial longitudinal focus position
  kpzf                     0.0    Final longitudinal focus position

  Zr                     450.0    Laser Rayleigh length [kp^-1]


  Injected Bunch
  --------------

  Npb             20000     Number of macro-particles
  kpz0b              -5.0   Initial longitudinal centroid position [kp^-1]
  kpsigmazb           0.3   Longitudinal RMS size [kp^-1]
  kpsigmaxb           0.3   Transverse RMS size [kp^-1]
  kpepsib             0.5   Normalized emittance
  gammab           2000.0   Initial Lorentz factor
  dgammab             0.0   Initial energy spread
  nb_over_n0b         1.0   Bunch-to-plasma density ratio
  selfConsb            NO   Bunch does not generate a wake


  Computational Grid
  ------------------

  zmin             -8.0      Rear of co-moving window [kp^-1]
  zmax              6.0      Front of co-moving window [kp^-1]
  dz                1/30     Longitudinal resolution, wakefield grid [kp^-1]
  dzl               1/200    Longitudinal resolution, laser grid [kp^-1]
  rmax             16.0      Transverse box size [kp^-1]
  dr                1/20     Transverse resolution, wakefield grid [kp^-1]
  drl               1/10     Transverse resolution, laser grid [kp^-1]
  ds                Zr/300   Propagation step size [kp^-1]
  Nppc              2        Particles per cell


--------------------------------------------------------------------------------
OUTPUT FILES
--------------------------------------------------------------------------------

  All output is written to DIRECTORY_OUTPUT (default: current directory "./").

  densityProfile    On-axis plasma density n(z,r=0)/n0 versus propagation
                    distance [ASCII]

  a0_max            Peak normalized laser vector potential versus propagation
                    distance [ASCII]

  laserEnergy       Laser energy versus propagation distance [ASCII]

  fieldData         Dump of field data on the wakefield grid at snapshot steps
                    [BINARY]

  laserData         Dump of laser envelope data on the laser grid at snapshot
                    steps [BINARY]. This file is produced when the laser and
                    wakefield grids are different.

  cutEz             On-axis lineout of the longitudinal electric field Ez
                    (normalized to E0) at snapshot steps [ASCII]

  bunch             Dump of the full beam phase space at snapshot steps [ASCII]


  Snapshots are saved at 131 evenly spaced intervals of 10 kp^-1, starting
  from s = 0 and ending at s = 1300 kp^-1.

  The distribution of the output snapshots can be changed by modifying the
  array dumpList[].


  Bunch Phase-Space Format
  ------------------------

  For each beam macro-particle, the following 10 quantities are recorded:

    kp*x  kp*y  kp*(z-ct)  ux  uy  uz  qq  mm  flag_active  flag_selfConsistent

  kp*x, kp*y, kp*(z-ct) --> Spatial coordinates (normalized with kp)

  ux, uy, uz              --> Particle momenta (normalized to m_e c)

  qq                      --> 4*pi*kp*r_c*N_macro, where r_c is the
                              classical electron radius and N_macro is
                              the macro-particle weight

  mm                      --> Particle mass (normalized to m_e)

  flag_active             --> 1 (YES) if the particle is active (i.e.,
                              evolved), or 0 (NO) if the particle is no
                              longer active (e.g., if it has left the
                              computational box)

  flag_selfConsistent     --> 1 (YES) if the particle contributes to the
                              bunch-induced wake, or 0 (NO) if the particle
                              is passive (i.e., only experiences the wake)


--------------------------------------------------------------------------------
SIMULATION LOOP
--------------------------------------------------------------------------------

  Each propagation step s performs the following sequence:

    1. Deposit beam charge onto the grid (linear shape function)
    2. Solve the quasi-static wake equations
    3. Record peak laser amplitude and laser energy
    4. Write field and particle snapshots if the step matches the dump list
    5. Evolve the laser pulse envelope
    6. Push beam particles through the wake fields


================================================================================
