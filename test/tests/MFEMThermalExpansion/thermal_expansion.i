# Single-element MOOSE-MFEM test for temperature-dependent thermal expansion of copper
# Combines MFEMLinearElasticityKernel with MFEMThermalExpansionKernel on a unit cube [0, 1]^3
# following cable_mechanical_thermal.i, with temperature-dependent copper properties
# (lambda, mu, thermal_expansion_coefficient) defined via MFEMPiecewiseLinearFunction
# following test/tests/MFEMPiecewiseLinearFunction/diffusion.i.

# Reference (stress-free) temperature (K)
T_ref = 293.15

[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 3
    nx = 1
    ny = 1
    nz = 1
  []
[]

[Problem]
  type = MFEMProblem
[]

[FESpaces]
  # Vector H1 finite element space for displacement (VDIM ordering required by
  # MFEMLinearElasticityKernel and MFEMThermalExpansionKernel)
  [H1VectorFESpace]
    type = MFEMVectorFESpace
    fec_type = H1
    fec_order = FIRST
    range_dim = 3
    ordering = VDIM
  []
  # Scalar H1 finite element space for temperature and displacement components
  [H1ScalarFESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = FIRST
  []
  # Scalar L2 finite element space for outputting evaluated material properties
  [L2ScalarFESpace]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
  []
[]

[Variables]
  [displacement]
    type = MFEMVariable
    fespace = H1VectorFESpace
  []
[]

[AuxVariables]
  [temperature]
    type = MFEMVariable
    fespace = H1ScalarFESpace
  []
  [disp_x]
    type = MFEMVariable
    fespace = H1ScalarFESpace
  []
  [disp_y]
    type = MFEMVariable
    fespace = H1ScalarFESpace
  []
  [disp_z]
    type = MFEMVariable
    fespace = H1ScalarFESpace
  []
  [alpha_out]
    type = MFEMVariable
    fespace = L2ScalarFESpace
  []
  [lambda_out]
    type = MFEMVariable
    fespace = L2ScalarFESpace
  []
  [mu_out]
    type = MFEMVariable
    fespace = L2ScalarFESpace
  []
[]

[Functions]
  # Spatially uniform temperature ramp from T_ref = 293.15 K (t = 0) to 1000.0 K (t = 1)
  [temperature_load]
    type = ParsedFunction
    expression = '293.15 + 706.85 * t'
  []

  # Temperature-dependent isotropic copper properties (293.15 K to 1000 K),
  # anchored at 293.15 K to (E = 110 GPa, nu = 0.34, alpha = 1.65e-5 1/K).
  # Derived from:
  #   T     [K]   = 293.15  400     500     600     700     800     900     1000
  #   E     [GPa] = 110.0   104.0   98.0    92.0    86.0    80.0    73.0    66.0
  #   nu    [-]   = 0.340   0.344   0.348   0.352   0.356   0.360   0.365   0.370
  #   alpha [1/K] = 1.65e-5 1.71e-5 1.76e-5 1.81e-5 1.85e-5 1.90e-5 1.95e-5 2.00e-5
  # with lambda = E*nu/((1-2*nu)*(1+nu)) and mu = E/(2*(1+nu)).

  [alpha_copper]
    type = MFEMPiecewiseLinearFunction
    variable = temperature
    x = '293.15 400 500 600 700 800 900 1000'
    y = '1.65e-05 1.71e-05 1.76e-05 1.81e-05 1.85e-05 1.90e-05 1.95e-05 2.00e-05'
  []
  [lambda_copper]
    type = MFEMPiecewiseLinearFunction
    variable = temperature
    x = '293.15 400 500 600 700 800 900 1000'
    y = '8.722015e+10 8.531746e+10 8.322271e+10 8.092116e+10 7.839643e+10 7.563025e+10 7.229684e+10 6.855699e+10'
  []
  [mu_copper]
    type = MFEMPiecewiseLinearFunction
    variable = temperature
    x = '293.15 400 500 600 700 800 900 1000'
    y = '4.104478e+10 3.869048e+10 3.635015e+10 3.402367e+10 3.171091e+10 2.941176e+10 2.673993e+10 2.408759e+10'
  []
[]

[FunctorMaterials]
  [copper_mech_mat]
    type = MFEMGenericFunctorMaterial
    prop_names = 'lambda mu thermal_expansion_coefficient'
    prop_values = 'lambda_copper mu_copper alpha_copper'
  []
[]

[BCs]
  # NOTE ON MECHANICAL BOUNDARY CONDITIONS:
  # Standard MOOSE-MFEM currently provides MFEMVectorDirichletBC (constrains all 3 components
  # of an H1 vector variable on a face) and MFEMVectorNormalDirichletBC (for H(div)/RT spaces),
  # but does not provide a built-in component-wise Dirichlet BC for vector H1 variables.
  #
  # Clamping only the back face (z = 0) follows cable_mechanical_thermal.i and removes all
  # 6 rigid-body modes while allowing expansion along x, y, and z throughout the element and
  # on the free front face (z = 1). Note that u_x = u_y = 0 at z = 0 introduces a Poisson
  # constraint near the clamped face, so this is NOT uniform stress-free expansion.
  # See thermal_expansion.md for the ideal roller/symmetry BCs and reference displacements
  # for both cases.
  [clamped_back]
    type = MFEMVectorDirichletBC
    variable = displacement
    vector_coefficient = '0.0 0.0 0.0'
    boundary = 'back'
  []
[]

[Kernels]
  # Isotropic linear elasticity: (c_ikjl grad u_j, grad v_i)
  [elasticity]
    type = MFEMLinearElasticityKernel
    variable = displacement
    lambda = lambda
    mu = mu
  []
  # Thermal expansion RHS: ((3*lambda + 2*mu)*alpha*(T - T_ref), div v)
  [thermal_expansion]
    type = MFEMThermalExpansionKernel
    variable = displacement
    lambda = lambda
    mu = mu
    thermal_expansion_coefficient = thermal_expansion_coefficient
    temperature = temperature
    reference_temperature = ${T_ref}
  []
[]

[AuxKernels]
  # Update temperature before solving elasticity + thermal expansion
  [temperature_aux]
    type = MFEMScalarProjectionAux
    variable = temperature
    coefficient = temperature_load
    execute_on = 'INITIAL TIMESTEP_BEGIN'
  []
  # Extract scalar displacement components for CSV line sampling and inspection
  [disp_x_aux]
    type = MFEMVectorComponentAux
    variable = disp_x
    vector_coefficient = displacement
    component = 0
    execute_on = 'TIMESTEP_END'
  []
  [disp_y_aux]
    type = MFEMVectorComponentAux
    variable = disp_y
    vector_coefficient = displacement
    component = 1
    execute_on = 'TIMESTEP_END'
  []
  [disp_z_aux]
    type = MFEMVectorComponentAux
    variable = disp_z
    vector_coefficient = displacement
    component = 2
    execute_on = 'TIMESTEP_END'
  []
  # Output evaluated temperature-dependent copper properties
  [alpha_aux]
    type = MFEMScalarProjectionAux
    variable = alpha_out
    coefficient = thermal_expansion_coefficient
    execute_on = 'TIMESTEP_END'
  []
  [lambda_aux]
    type = MFEMScalarProjectionAux
    variable = lambda_out
    coefficient = lambda
    execute_on = 'TIMESTEP_END'
  []
  [mu_aux]
    type = MFEMScalarProjectionAux
    variable = mu_out
    coefficient = mu
    execute_on = 'TIMESTEP_END'
  []
[]

[Solvers]
  [boomeramg]
    type = MFEMHypreBoomerAMG
    fespace = H1VectorFESpace
    vector_treatment = by_component
    print_level = 0
  []
  [main]
    type = MFEMHyprePCG
    preconditioner = boomeramg
    l_tol = 1e-12
    l_max_its = 1000
    print_level = 1
  []
[]

[Executioner]
  type = MFEMTransient
  device = cpu
  start_time = 0.0
  end_time = 1.0
  dt = 0.1
[]

[VectorPostprocessors]
  [edge_disp_x]
    type = MFEMVariableLineValueSampler
    variables = disp_x
    start_point = '1.0 1.0 0.0'
    end_point = '1.0 1.0 1.0'
    num_points = 11
  []
  [edge_disp_y]
    type = MFEMVariableLineValueSampler
    variables = disp_y
    start_point = '1.0 1.0 0.0'
    end_point = '1.0 1.0 1.0'
    num_points = 11
  []
  [edge_disp_z]
    type = MFEMVariableLineValueSampler
    variables = disp_z
    start_point = '1.0 1.0 0.0'
    end_point = '1.0 1.0 1.0'
    num_points = 11
  []
[]

[Outputs]
  [out]
    type = MFEMParaViewDataCollection
    file_base = OutputData/ParaViewDataCollection
    vtk_format = ASCII
  []
[]
