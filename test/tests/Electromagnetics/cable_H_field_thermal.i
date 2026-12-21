# H-field main app for Cable geometry with submesh J and thermal
# Solves for magnetic field H on full domain using MFEMHypreAMS preconditioner (suitable for H(curl) problems)
# Calls J_field_app via MultiApp to solve for current density J on submesh (copper_support + hts_tape)
# Calls thermal_app via MultiApp to solve for temperature on full domain

pi = 6.2832
I = 96.0
E0 = 0.0001
Jc0 = 2.66e10
n = 21
mu0 = 1.25663706212e-6
H0 = 81805.6407047012
k = 0.6288

[Mesh]
  type = MFEMFileMesh
  file = 'Cable.msh'
[]

# Submesh for conductor blocks (copper_support + hts_tape)
# where J, resistivity, and joule_heating are defined in J_field_app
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
  [./HCurlFESpace]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = FIRST
  [../]
  [./H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = FIRST
  [../]
  [./HDivFESpace]
    type = MFEMVectorFESpace
    fec_type = RT
    fec_order = FIRST
  [../]
  [./L2FESpace] # L2FESpace for resistivity
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
  [../]
  # Submesh FESpaces for variables restricted to conductor submesh
  [./HCurlFESpace_submesh]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = FIRST
    submesh = conductor_submesh
  [../]
  [./HDivFESpace_submesh]
    type = MFEMVectorFESpace
    fec_type = RT
    fec_order = FIRST
    submesh = conductor_submesh
  [../]
  [./L2FESpace_submesh]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
    submesh = conductor_submesh
  [../]
[]

[Variables]
  [./H]
    type = MFEMVariable
    fespace = HCurlFESpace
  [../]
[]

# J is received from J_field_app via transfer - defined as AuxVariable on full mesh
# Submesh versions for variables restricted to conductor submesh
[AuxVariables]
  [./J]
    type = MFEMVariable
    fespace = HDivFESpace
  [../]
  [./J_submesh]
    type = MFEMVariable
    fespace = HDivFESpace_submesh
  [../]
  [./H_x]
    type = MFEMVariable
    fespace = H1FESpace
  [../]
  [./H_y]
    type = MFEMVariable
    fespace = H1FESpace
  [../]
  [./H_z]
    type = MFEMVariable
    fespace = H1FESpace
  [../]
  [./resistivity_out]
    type = MFEMVariable
    fespace = L2FESpace
  [../]
  [./resistivity_submesh]
    type = MFEMVariable
    fespace = L2FESpace_submesh
  [../]
  [./joule_heating]
    type = MFEMVariable
    fespace = L2FESpace
  [../]
  [./joule_heating_submesh]
    type = MFEMVariable
    fespace = L2FESpace_submesh
  [../]
  [./temperature]
    type = MFEMVariable
    fespace = H1FESpace
  [../]
[]

[Functions]
  # Vector function for tangential BC on H (HCurl space) on air_external boundary
  # Approximate field from current I at radius ~45mm
  r_outer = 0.045
  [./outer_surface_H]
    type = ParsedVectorFunction
    expression_x = 't * (-y / ${r_outer}) * ${I} / (2.0 * ${pi} * ${r_outer})'
    expression_y = 't * (x / ${r_outer}) * ${I} / (2.0 * ${pi} * ${r_outer})'
    expression_z = '0.0'
  [../]

  # Resistivity functions for each material block (uses J_mag from transferred J)
  [./resistivity_hts_tape]
    type = MFEMParsedFunction
    expression = '(${E0} / (${Jc0} * ${mu0})) * (max(J_mag / ${Jc0}, 1.0))^(${n}-1) * ((1.0 + sqrt(${k}*(H_x^2 + H_z^2) + H_y^2)/${H0})^${n})'
    symbol_names = 'J_mag H_x H_y H_z'
    symbol_values = 'J_mag H_x H_y H_z'
  [../]
  [./resistivity_copper_support]
    type = MFEMParsedFunction
    expression = '8e-9 / ${mu0}'
  [../]
  [./resistivity_air]
    type = MFEMParsedFunction
    expression = '1.0 / ${mu0}'
  [../]

  # Derivative term for nonlinear resistivity in HTS tape: (n-1) * resistivity
  [./j_dresistivity_dj_hts_tape]
    type = MFEMParsedFunction
    expression = '(${n}-1) * resistivity'
    symbol_names = 'resistivity'
    symbol_values = 'resistivity'
  [../]
  # Zero derivative for linear materials
  [./j_dresistivity_dj_zero]
    type = MFEMParsedFunction
    expression = '0.0'
  [../]
[]

[FunctorMaterials]
  [./resistivity_hts_tape_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'resistivity'
    prop_values = 'resistivity_hts_tape'
    block = 'hts_tape'
  [../]
  [./resistivity_copper_support_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'resistivity'
    prop_values = 'resistivity_copper_support'
    block = 'copper_support'
  [../]
  [./resistivity_air_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'resistivity'
    prop_values = 'resistivity_air'
    block = 'air'
  [../]
  # Derivative materials for nonlinear resistivity (only needed for HTS tape)
  [./j_dresistivity_dj_hts_tape_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'j_dresistivity_dj'
    prop_values = 'j_dresistivity_dj_hts_tape'
    block = 'hts_tape'
  [../]
  [./j_dresistivity_dj_copper_support_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'j_dresistivity_dj'
    prop_values = 'j_dresistivity_dj_zero'
    block = 'copper_support'
  [../]
  [./j_dresistivity_dj_air_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'j_dresistivity_dj'
    prop_values = 'j_dresistivity_dj_zero'
    block = 'air'
  [../]
[]

[BCs]
  # H field tangential BCs (HCurl space) - MFEMVectorTangentialDirichletBC
  [./air_external_H]
    type = MFEMVectorTangentialDirichletBC
    variable = H
    vector_coefficient = outer_surface_H
    boundary = 'air_external'
  [../]
[]

[Kernels]
  # Faraday law: resistivity * curl H * curl test + dH/dt * test = 0
  # Using lagged nonlinearity with k_coefficient = resistivity(J_mag)
  # For HTS tape block, curlu_dk_dcurlu_coefficient = j_dresistivity_dj
  [./curlcurl]
    type = MFEMNLCurlCurlKernel
    variable = H
    k_coefficient = resistivity
    curlu_dk_dcurlu_coefficient = j_dresistivity_dj
  [../]
  [./dHdt]
    type = MFEMTimeDerivativeVectorFEMassKernel
    variable = H
    coefficient = 1.0
  [../]
[]

[AuxKernels]
  # H components for output
  [./H_x]
    type = MFEMVectorComponentAux
    variable = H_x
    vector_coefficient = H
    component = 0
  [../]
  [./H_y]
    type = MFEMVectorComponentAux
    variable = H_y
    vector_coefficient = H
    component = 1
  [../]
  [./H_z]
    type = MFEMVectorComponentAux
    variable = H_z
    vector_coefficient = H
    component = 2
  [../]
  [./resistivity]
    type = MFEMScalarProjectionAux
    variable = resistivity_out
    coefficient = resistivity
  [../]
[]

# MultiApp definitions
# J_field_app solves for J on submesh (copper_support + hts_tape)
# thermal_app solves for temperature on full domain
[MultiApps]
  [./J_field_app]
    type = TransientMultiApp
    execute_on = 'TIMESTEP_END'
    input_files = 'cable_J_field_thermal.i'
    sub_cycling = true
  [../]
  [./thermal_app]
    type = TransientMultiApp
    execute_on = 'TIMESTEP_END'
    input_files = 'cable_thermal_thermal.i'
    sub_cycling = true
  [../]
[]

# Transfers between sub-apps
[Transfers]
  # Transfer J from J_field_app to H_field_app (for resistivity calculation)
  # J is received on full mesh, then transferred to submesh via MFEMSubMeshTransfer
  [./J_to_H_app]
    type = MultiAppMFEMShapeEvaluationTransfer
    source_variables = 'J'
    variables = 'J'
    from_multi_app = J_field_app
    execute_on = 'TIMESTEP_END'
  [../]

  # Transfer J from full mesh to submesh within H_field_app (for submesh-restricted variable)
  [./J_to_submesh]
    type = MFEMSubMeshTransfer
    from_variable = J
    to_variable = J_submesh
    execute_on = 'TIMESTEP_END'
  [../]

  # Transfer H from H_field_app to J_field_app (for curl H in Ampere law)
  # H is sent from full mesh (H_field_app) to full mesh (J_field_app: H_full),
  # then J_field_app uses MFEMSubMeshTransfer to move H_full -> H (submesh)
  [./H_to_J_app]
    type = MultiAppMFEMShapeEvaluationTransfer
    source_variables = 'H'
    variables = 'H_full'
    to_multi_app = J_field_app
    execute_on = 'TIMESTEP_END'
  [../]

  # Transfer resistivity from H_field_app to J_field_app (for joule heating calculation)
  # Resistivity is computed on full mesh in H_field_app, but needed on submesh in J_field_app
  # Transfer resistivity_out (full mesh) -> resistivity_submesh (submesh) within H_field_app
  [./resistivity_to_submesh]
    type = MFEMSubMeshTransfer
    from_variable = resistivity_out
    to_variable = resistivity_submesh
    execute_on = 'TIMESTEP_END'
  [../]
  # Send resistivity_submesh to J_field_app (which receives on its full mesh as resistivity_full),
  # then J_field_app uses MFEMSubMeshTransfer to move resistivity_full -> resistivity (submesh)
  [./resistivity_to_J_app]
    type = MultiAppMFEMShapeEvaluationTransfer
    source_variables = 'resistivity_submesh'
    variables = 'resistivity_full'
    to_multi_app = J_field_app
    execute_on = 'TIMESTEP_END'
  [../]

  # Transfer joule_heating from J_field_app to thermal_app
  # J_field_app has joule_heating on submesh, thermal_app receives on full mesh
  # thermal_app will use MFEMSubMeshTransfer internally to move to its submesh
  [./joule_to_thermal_app]
    type = MultiAppMFEMShapeEvaluationTransfer
    source_variables = 'joule_heating'
    variables = 'joule_heating'
    from_multi_app = J_field_app
    to_multi_app = thermal_app
    execute_on = 'TIMESTEP_END'
  [../]

  # Transfer joule_heating from full mesh to submesh within H_field_app
  # (for output/visualization on submesh)
  [./joule_to_submesh]
    type = MFEMSubMeshTransfer
    from_variable = joule_heating
    to_variable = joule_heating_submesh
    execute_on = 'TIMESTEP_END'
  [../]

  # Transfer temperature from thermal_app to H_field_app
  [./temperature_to_H_app]
    type = MultiAppMFEMShapeEvaluationTransfer
    source_variables = 'temperature'
    variables = 'temperature'
    from_multi_app = thermal_app
    execute_on = 'TIMESTEP_END'
  [../]
[]

# Preconditioner: MFEMHypreAMS for H(curl) problems
[Solvers]
  [./ams]
    type = MFEMHypreAMS
    fespace = HCurlFESpace
  [../]
  [./main]
    type = MFEMHyprePCG
    preconditioner = ams
    l_tol = 1e-10
    l_max_its = 5000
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
    file_base = OutputData/cable_H_field_thermal
    vtk_format = ASCII
    time_step_interval = 40
  [../]
  # Output submesh variables (J_submesh, resistivity_submesh, joule_heating_submesh)
  [./out_submesh]
    type = MFEMParaViewDataCollection
    file_base = OutputData/cable_H_field_thermal_submesh
    vtk_format = ASCII
    time_step_interval = 40
    submesh = conductor_submesh
  [../]
[]