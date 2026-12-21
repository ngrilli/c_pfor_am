# J-field sub-app for Cable geometry with thermal coupling
# Solves for current density J on submesh (copper_support + hts_tape blocks) using MFEMHypreADS preconditioner (suitable for H(div) problems)
# H field is received from H_field_app via MultiApp transfer
# Resistivity is received from H_field_app via MultiApp transfer
# Joule heating computed as AuxVariable and transferred to thermal_app

I = 96.0
hts_tape_surface = 0.0001824 # 12 mm * 15.2 mm

[Mesh]
  type = MFEMFileMesh
  file = 'Cable.msh'
[]

[Problem]
  type = MFEMProblem
[]

# Submesh for copper_support and hts_tape blocks where J is defined
[SubMeshes]
  [./conductor_submesh]
    type = MFEMDomainSubMesh
    block = 'copper_support hts_tape'
    submesh_boundary = conductor_surface
  [../]
[]

[FESpaces]
  # HDivFESpace (RT) on submesh for J variable
  [./HDivFESpace]
    type = MFEMVectorFESpace
    fec_type = RT
    fec_order = FIRST
    submesh = conductor_submesh
  [../]
  # HCurlFESpace (ND) on submesh for H aux variable (used in kernels)
  [./HCurlFESpace]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = FIRST
    submesh = conductor_submesh
  [../]
  # HCurlFESpace on full mesh for receiving H from H_field_app via MultiApp transfer
  [./HCurlFESpace_full]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = FIRST
  [../]
  # H1FESpace on submesh for J component output
  [./H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = FIRST
    submesh = conductor_submesh
  [../]
  # L2FESpace on submesh for joule heating and resistivity
  [./L2FESpace]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
    submesh = conductor_submesh
  [../]
  # L2FESpace on full mesh for receiving resistivity from H_field_app via MultiApp transfer
  [./L2FESpace_full]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
  [../]
[]

[Variables]
  [./J]
    type = MFEMVariable
    fespace = HDivFESpace
  [../]
[]

# H is received from H_field_app via transfer on full mesh, then transferred to submesh
# Resistivity is received from H_field_app via transfer on full mesh, then transferred to submesh
# Joule heating computed locally on submesh
[AuxVariables]
  [./H_full]
    type = MFEMVariable
    fespace = HCurlFESpace_full  # H received on full mesh from H_field_app
  [../]
  [./H]
    type = MFEMVariable
    fespace = HCurlFESpace  # H on submesh for MFEMVectorFECurlKernel
  [../]
  [./resistivity_full]
    type = MFEMVariable
    fespace = L2FESpace_full  # Resistivity received on full mesh from H_field_app
  [../]
  [./resistivity]
    type = MFEMVariable
    fespace = L2FESpace  # Resistivity on submesh for joule heating calculation
  [../]
  [./J_x]
    type = MFEMVariable
    fespace = H1FESpace
  [../]
  [./J_y]
    type = MFEMVariable
    fespace = H1FESpace
  [../]
  [./J_z]
    type = MFEMVariable
    fespace = H1FESpace
  [../]
  [./joule_heating]
    type = MFEMVariable
    fespace = L2FESpace
  [../]
[]

[Functions]
  # Zero vector function for normal BC on J (HDiv space) on copper_support_sides
  [./J_zero_normal]
    type = ParsedVectorFunction
    expression_x = '0.0'
    expression_y = '0.0'
    expression_z = '0.0'
  [../]
  [./J_inlet]
    type = ParsedVectorFunction
    expression_x = '0.0'
    expression_y = '0.0'
    expression_z = 't * ${I} / ${hts_tape_surface}'
  [../]
[]

[BCs]
  # J field normal BCs (HDiv space) - MFEMVectorNormalDirichletBC
  # Zero normal BC on copper_support_sides boundaries
  [./copper_support_sides_J_zero]
    type = MFEMVectorNormalDirichletBC
    variable = J
    vector_coefficient = J_zero_normal
    boundary = 'copper_support_sides'
  [../]
  [./J_tape_inlet]
    type = MFEMVectorNormalDirichletBC
    variable = J
    vector_coefficient = J_inlet
    boundary = 'hts_tape_inlet'
  [../]
  [./J_tape_outlet]
    type = MFEMVectorNormalDirichletBC
    variable = J
    vector_coefficient = J_inlet
    boundary = 'hts_tape_outlet'
  [../]
[]

[Kernels]
  # Ampere law: curl H test - J test = 0
  # MFEMVectorFECurlKernel: trial=H (HCurl), test=HDiv (curl H in HDiv tested with HDiv test function)
  # MFEMVectorFEMassKernel: trial=J (HDiv), test=HDiv
  [./curlH]
    type = MFEMVectorFECurlKernel
    trial_variable = H
    variable = J
    coefficient = -1.0
  [../]
  [./J_term]
    type = MFEMVectorFEMassKernel
    variable = J
    coefficient = 1.0
  [../]
[]

[AuxKernels]
  # J components for output
  [./J_x]
    type = MFEMVectorComponentAux
    variable = J_x
    vector_coefficient = J
    component = 0
  [../]
  [./J_y]
    type = MFEMVectorComponentAux
    variable = J_y
    vector_coefficient = J
    component = 1
  [../]
  [./J_z]
    type = MFEMVectorComponentAux
    variable = J_z
    vector_coefficient = J
    component = 2
  [../]

  # Compute joule_heating = resistivity * J_mag^2 using inner product
  [./J_mag_sq]
    type = MFEMInnerProductAux
    variable = joule_heating
    first_source_vec = J
    second_source_vec = J
    coefficient = resistivity
  [../]
[]

# Transfers within J_field_app: full mesh -> submesh for submesh-restricted variables
[Transfers]
  # Transfer H from full mesh to submesh
  [./H_to_submesh]
    type = MFEMSubMeshTransfer
    from_variable = H_full
    to_variable = H
    execute_on = 'TIMESTEP_END'
  [../]
  # Transfer resistivity from full mesh to submesh
  [./resistivity_to_submesh]
    type = MFEMSubMeshTransfer
    from_variable = resistivity_full
    to_variable = resistivity
    execute_on = 'TIMESTEP_END'
  [../]
[]

# Preconditioner: MFEMHypreADS for H(div) problems
[Solvers]
  [./ads]
    type = MFEMHypreADS
    fespace = HDivFESpace
  [../]
  [./HyprePCG]
    type = MFEMHyprePCG
    preconditioner = ads
    l_tol = 1e-10
    l_max_its = 10000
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
    file_base = OutputData/cable_J_field_thermal
    vtk_format = ASCII
    time_step_interval = 40
    submesh = conductor_submesh
  [../]
[]