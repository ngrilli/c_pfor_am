# Thermal sub-app for Cable geometry
# Solves for temperature on full domain using MFEMHypreBoomerAMG preconditioner
# Joule heating is received from J_field_app via MultiApp transfer on full mesh,
# then transferred to submesh via MFEMSubMeshTransfer for use in conductor blocks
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
  [../]
  # L2FESpace for joule heating AuxVariable (received from J_field_app on full mesh)
  [./L2FESpace]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
  [../]
  # L2FESpace on submesh for joule heating (restricted to conductor blocks)
  [./L2FESpace_submesh]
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

# Joule heating received from J_field_app via transfer on full mesh,
# then transferred to submesh for use in conductor blocks
[AuxVariables]
  [./joule_heating]
    type = MFEMVariable
    fespace = L2FESpace
  [../]
  [./joule_heating_submesh]
    type = MFEMVariable
    fespace = L2FESpace_submesh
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
  # Example: k(T) = k0 * (1 + alpha_k * (T - T0))
  [./thermal_conductivity_hts_tape]
    type = MFEMParsedFunction
    expression = '20.0 * (1.0 + 0.003 * (T - 293.15))'  # HTS tape temperature dependence
    symbol_names = 'T'
    symbol_values = 'temperature'
  [../]
  [./thermal_conductivity_copper]
    type = MFEMParsedFunction
    expression = '400.0 * (1.0 - 0.001 * (T - 293.15))'  # Copper
    symbol_names = 'T'
    symbol_values = 'temperature'
  [../]
  [./thermal_conductivity_air]
    type = MFEMParsedFunction
    expression = '0.0259'  # Air (constant)
  [../]

  # Specific heat as function of temperature (J/kg·K)
  [./specific_heat_hts_tape]
    type = MFEMParsedFunction
    expression = '385.0 * (1.0 + 0.0005 * (T - 293.15))'  # Copper-like
    symbol_names = 'T'
    symbol_values = 'temperature'
  [../]
  [./specific_heat_copper]
    type = MFEMParsedFunction
    expression = '385.0 * (1.0 + 0.0005 * (T - 293.15))'  # Copper
    symbol_names = 'T'
    symbol_values = 'temperature'
  [../]
  [./specific_heat_air]
    type = MFEMParsedFunction
    expression = '1005.0'  # Air
  [../]

  # Density (kg/m^3) - constant for each material
  [./density_hts_tape]
    type = MFEMParsedFunction
    expression = '6500.0'
  [../]
  [./density_copper]
    type = MFEMParsedFunction
    expression = '8960.0'
  [../]
  [./density_air]
    type = MFEMParsedFunction
    expression = '1.225'
  [../]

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
  [./rhoCp_air]
    type = MFEMParsedFunction
    expression = 'density_air * specific_heat_air'
    symbol_names = 'density_air specific_heat_air'
    symbol_values = 'density_air specific_heat_air'
  [../]

  [./initial_temperature]
    type = ParsedFunction
    expression = '293.0'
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
  [./thermal_conductivity_air_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'thermal_conductivity'
    prop_values = 'thermal_conductivity_air'
    block = 'air'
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
  [./rhoCp_air_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'rhoCp'
    prop_values = 'rhoCp_air'
    block = 'air'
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
    coefficient = joule_heating_submesh
    block = 'copper_support hts_tape'
  [../]
[]

[BCs]
  # Convective cooling on outer boundary
  [./outer_convection]
    type = MFEMConvectiveHeatFluxBC
    variable = temperature
    boundary = 'air_external'
    T_infinity = 293.15
    heat_transfer_coefficient = 10.0
  [../]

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

# Transfers within thermal_app: full mesh -> submesh for joule_heating (submesh-restricted variable)
[Transfers]
  # Transfer joule_heating from full mesh to submesh
  [./joule_to_submesh]
    type = MFEMSubMeshTransfer
    from_variable = joule_heating
    to_variable = joule_heating_submesh
    execute_on = 'TIMESTEP_END'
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
  [./out]
    type = MFEMParaViewDataCollection
    file_base = OutputData/cable_thermal_thermal
    vtk_format = ASCII
    time_step_interval = 40
  [../]
  # Output submesh variables (joule_heating_submesh)
  [./out_submesh]
    type = MFEMParaViewDataCollection
    file_base = OutputData/cable_thermal_thermal_submesh
    vtk_format = ASCII
    time_step_interval = 40
    submesh = conductor_submesh
  [../]
[]