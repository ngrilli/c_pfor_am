# Thermal sub-app for Cable geometry
# Solves for temperature on subdomain using MFEMHypreBoomerAMG preconditioner
# Joule heating is received from J_field_app via MultiApp transfer on submesh,
# Heat conductivity and specific heat are functions of temperature

[Mesh]
  type = MFEMFileMesh
  file = 'Cable.msh'
[]

# Submesh for conductor blocks (copper_support + hts_tape)
# where joule_heating is defined in J_field_app
[SubMeshes]
  [./conductor_submesh]
    type = MFEMDomainSubMesh
    block = 'copper_support hts_tape'
    submesh_boundary = conductor_surface
  [../]
[]

[Problem]
  type = MFEMProblem
[]

[FESpaces]
  # H1FESpace for temperature variable
  [./H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = FIRST
    submesh = conductor_submesh
  [../]
  # L2FESpace for joule heating AuxVariable (received from J_field_app on full mesh)
  [./L2FESpace]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
    submesh = conductor_submesh
  [../]
[]

[Variables]
  [./temperature]
    type = MFEMVariable
    fespace = H1FESpace
  [../]
[]

[ICs]
  [diffused_ic]
    type = MFEMScalarIC
    coefficient = initial_temperature
    variable = temperature
  []
[]

# Joule heating received from J_field_app via transfer on submesh
[AuxVariables]
  [./joule_heating]
    type = MFEMVariable
    fespace = L2FESpace
  [../]
  [./thermal_conductivity_out]
    type = MFEMVariable
    fespace = L2FESpace
  [../]
  [./specific_heat_out]
    type = MFEMVariable
    fespace = L2FESpace
  [../]
[]

[Functions]
  # Thermal conductivity as function of temperature (W/m·K)
  [./thermal_conductivity_hts_tape]
    type = MFEMPiecewiseLinearFunction
    variable = temperature
    x = '4.00 5.00 6.00 7.00 8.00 9.00 10.00 12.00 14.00 16.00 18.00 20.00 22.00 24.00 26.00 28.00 30.00 40.00 60.00 80.00 100.00 120.00 140.00 160.00 180.00 200.00 220.00 240.00 260.00 280.00 300.00'
    y = '1.57902e+02 1.97299e+02 2.36596e+02 2.756885e+02 3.144325e+02 3.5263e+02 3.90123e+02 4.622365e+02 5.295905e+02 5.908555e+02 6.44554e+02 6.884145e+02 7.205415e+02 7.39714e+02 7.46159e+02 7.412155e+02 7.266495e+02 5.82498e+02 3.39516e+02 2.532855e+02 2.26087e+02 2.157655e+02 2.10835e+02 2.079925e+02 2.064665e+02 2.05599e+02 2.05046e+02 2.045505e+02 2.042105e+02 2.03986e+02 2.03788e+02'
  [../]
  [./thermal_conductivity_copper]
    type = MFEMPiecewiseLinearFunction
    variable = temperature
    x = '4.00 5.00 6.00 7.00 8.00 9.00 10.00 12.00 14.00 16.00 18.00 20.00 22.00 24.00 26.00 28.00 30.00 40.00 60.00 80.00 100.00 120.00 140.00 160.00 180.00 200.00 220.00 240.00 260.00 280.00 300.00'
    y = '6.2997e+02 7.867e+02 9.423e+02 1.096e+03 1.247e+03 1.394e+03 1.535e+03 1.795e+03 2.02e+03 2.205e+03 2.343e+03 2.427e+03 2.454e+03 2.426e+03 2.355e+03 2.252e+03 2.129e+03 1.472e+03 7.405e+02 5.268e+02 4.614e+02 4.359e+02 4.23e+02 4.156e+02 4.108e+02 4.074e+02 4.048e+02 4.025e+02 4.004e+02 3.986e+02 3.97e+02'
  [../]
  #[./thermal_conductivity_air]
  #  type = MFEMParsedFunction
  #  expression = '0.0259'  # Air (constant)
  #[../]

  # Specific heat as function of temperature (J/kg·K)
  [./specific_heat_hts_tape]
    type = MFEMPiecewiseLinearFunction
    variable = temperature
    x = '4.00 5.00 6.00 7.00 8.00 9.00 10.00 12.00 14.00 16.00 18.00 20.00 22.00 24.00 26.00 28.00 30.00 40.00 60.00 80.00 100.00 120.00 140.00 160.00 180.00 200.00 220.00 240.00 260.00 280.00 300.00'
    y = '6.52e-01 7.65e-01 8.99e-01 1.055e+00 1.239e+00 1.455e+00 1.708e+00 2.351e+00 3.219e+00 4.364e+00 5.835e+00 7.672e+00 9.909e+00 12.577 15.681 19.238 23.230 48.278 113.183 181.466 238.446 279.035 311.816 328.602 342.038 355.578 365.081 373.347 379.120 384.665 390.164'
  [../]
  [./specific_heat_copper]
    type = MFEMPiecewiseLinearFunction
    variable = temperature
    x = '4.00 5.00 6.00 7.00 8.00 9.00 10.00 12.00 14.00 16.00 18.00 20.00 22.00 24.00 26.00 28.00 30.00 40.00 60.00 80.00 100.00 120.00 140.00 160.00 180.00 200.00 220.00 240.00 260.00 280.00 300.00'
    y = '1.116e-01 1.49e-01 2.129e-01 3.077e-01 4.403e-01 6.185e-01 8.506e-01 1.51e+00 2.483e+00 3.828e+00 5.593e+00 7.81e+00 1.05e+01 1.368e+01 1.733e+01 2.146e+01 2.603e+01 5.455e+01 1.258e+02 1.939e+02 2.479e+02 2.869e+02 3.138e+02 3.317e+02 3.433e+02 3.506e+02 3.553e+02 3.583e+02 3.603e+02 3.62e+02 3.636e+02'
  [../]
  #[./specific_heat_air]
  #  type = MFEMParsedFunction
  #  expression = '1005.0'  # Air
  #[../]

  # Density (kg/m^3) - constant for each material
  [./density_hts_tape]
    type = MFEMParsedFunction
    expression = '6500.0'
  [../]
  [./density_copper]
    type = MFEMPiecewiseLinearFunction
    variable = temperature
    x = '4.00 5.00 6.00 7.00 8.00 9.00 10.00 12.00 14.00 16.00 18.00 20.00 22.00 24.00 26.00 28.00 30.00 40.00 60.00 80.00 100.00 120.00 140.00 160.00 180.00 200.00 220.00 240.00 260.00 280.00 300.00'
    y = '9.0295e+03 9.0295e+03 9.0295e+03 9.0295e+03 9.0295e+03 9.0295e+03 9.0294e+03 9.0294e+03 9.0293e+03 9.0292e+03 9.0291e+03 9.029e+03 9.0289e+03 9.0288e+03 9.0286e+03 9.0285e+03 9.0283e+03 9.0273e+03 9.0244e+03 9.0204e+03 9.0156e+03 9.0099e+03 9.0035e+03 8.9964e+03 8.9888e+03 8.9807e+03 8.9723e+03 8.9636e+03 8.9547e+03 8.9458e+03 8.9369e+03'
  [../]
  #[./density_air]
  #  type = MFEMParsedFunction
  #  expression = '1.225'
  #[../]

  # Combined rho*Cp for time derivative
  [./rhoCp_hts_tape]
    type = MFEMParsedFunction
    expression = 'density_hts_tape * specific_heat_hts_tape'
    symbol_names = 'density_hts_tape specific_heat_hts_tape'
    symbol_values = 'density_hts_tape specific_heat_hts_tape'
  [../]
  [./rhoCp_copper]
    type = MFEMParsedFunction
    expression = 'density_copper * specific_heat_copper'
    symbol_names = 'density_copper specific_heat_copper'
    symbol_values = 'density_copper specific_heat_copper'
  [../]
  #[./rhoCp_air]
  #  type = MFEMParsedFunction
  #  expression = 'density_air * specific_heat_air'
  #  symbol_names = 'density_air specific_heat_air'
  #  symbol_values = 'density_air specific_heat_air'
  #[../]

  [./initial_temperature]
    type = ParsedFunction
    expression = '20.0'
  [../]
[]

[FunctorMaterials]
  # Thermal conductivity materials
  [./thermal_conductivity_hts_tape_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'thermal_conductivity'
    prop_values = 'thermal_conductivity_hts_tape'
    block = 'hts_tape'
  [../]
  [./thermal_conductivity_copper_support_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'thermal_conductivity'
    prop_values = 'thermal_conductivity_copper'
    block = 'copper_support'
  [../]

  # rho*Cp materials for time derivative
  [./rhoCp_hts_tape_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'rhoCp'
    prop_values = 'rhoCp_hts_tape'
    block = 'hts_tape'
  [../]
  [./rhoCp_copper_support_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'rhoCp'
    prop_values = 'rhoCp_copper'
    block = 'copper_support'
  [../]
[]

[Kernels]
  # Heat conduction: k * grad(T) · grad(test)
  [./diffusion]
    type = MFEMDiffusionKernel
    variable = temperature
    coefficient = thermal_conductivity
  [../]

  # Transient term: rho*Cp * dT/dt
  [./dT_dt]
    type = MFEMTimeDerivativeMassKernel
    variable = temperature
    coefficient = rhoCp
  [../]

  # Joule heating source term (uses submesh variable restricted to conductor blocks)
  [./joule_source]
    type = MFEMDomainLFKernel
    variable = temperature
    coefficient = joule_heating
    #block = 'copper_support hts_tape'
  [../]
[]

[BCs]
  # Convective cooling on outer boundary
  #[./outer_convection]
  #  type = MFEMConvectiveHeatFluxBC
  #  variable = temperature
  #  boundary = 'copper_support_sides'
  #  T_infinity = 293.15
  #  heat_transfer_coefficient = 10.0
  #[../]
  # Symmetry/adiabatic on other external boundaries (implicit natural BC)
[]

[AuxKernels]
  # Output thermal conductivity
  [./thermal_conductivity_aux]
    type = MFEMScalarProjectionAux
    variable = thermal_conductivity_out
    coefficient = thermal_conductivity
  [../]

  # Output specific heat
  [./specific_heat_aux]
    type = MFEMScalarProjectionAux
    variable = specific_heat_out
    coefficient = rhoCp
  [../]
[]

[Solvers]
  [./boomeramg]
    type = MFEMHypreBoomerAMG
  [../]
  [./main]
    type = MFEMHypreGMRES
    preconditioner = boomeramg
    l_tol = 1e-12
    l_max_its = 1000
    print_level = 1
  [../]
  [./newton]
    type = MFEMNewtonNonlinearSolver
    use_initial_guess = true
    max_its = 100
    abs_tol = 1e-12
    rel_tol = 1e-8
    print_level = 1
  [../]
[]

[Executioner]
  type = MFEMTransient
  start_time = 0.0
  end_time = 1.11
  dt = 0.0025
[]

[Outputs]
  [./out_submesh]
    type = MFEMParaViewDataCollection
    file_base = OutputData/cable_thermal_thermal
    vtk_format = ASCII
    time_step_interval = 40
    submesh = conductor_submesh
  [../]
[]