# Single element tension test with Chaboche model (316L stainless steel)
# Temperature-dependent properties from NEML chaboche316L.xml
# Boundary conditions:
#   - DirichletBC value 0 on left (x), bottom (y), back (z) faces
#   - Tension load on right face along x axis

[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
  temperature = temperature
[]

[Mesh]
  type = GeneratedMesh
  dim = 3
  nx = 1
  ny = 1
  nz = 1
  xmin = -0.5
  xmax = 0.5
  ymin = -0.5
  ymax = 0.5
  zmin = -0.5
  zmax = 0.5
[]

[Physics/SolidMechanics/QuasiStatic]
  [./all]
    add_variables = true
    strain = FINITE
    incremental = true
  [../]
[]

[AuxVariables]
  [./temperature]
    initial_condition = 20.0  # Reference temperature in Celsius
  [../]
  [./stress_xx]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./stress_yy]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./stress_zz]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./stress_xy]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./stress_xz]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./stress_yz]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./strain_xx]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./strain_yy]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./strain_zz]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./plastic_strain_xx]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./plastic_strain_yy]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./plastic_strain_zz]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./eqv_plastic_strain]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./isotropic_hardening]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./backstress1]
    order = CONSTANT
    family = MONOMIAL
  [../]
  [./backstress2]
    order = CONSTANT
    family = MONOMIAL
  [../]
[]

[AuxKernels]
  [./temperature]
    type = FunctionAux
    variable = temperature
    function = '20.0'
  [../]
  [./stress_xx]
    type = RankTwoAux
    rank_two_tensor = stress
    variable = stress_xx
    index_i = 0
    index_j = 0
  [../]
  [./stress_yy]
    type = RankTwoAux
    rank_two_tensor = stress
    variable = stress_yy
    index_i = 1
    index_j = 1
  [../]
  [./stress_zz]
    type = RankTwoAux
    rank_two_tensor = stress
    variable = stress_zz
    index_i = 2
    index_j = 2
  [../]
  [./stress_xy]
    type = RankTwoAux
    rank_two_tensor = stress
    variable = stress_xy
    index_i = 0
    index_j = 1
  [../]
  [./stress_xz]
    type = RankTwoAux
    rank_two_tensor = stress
    variable = stress_xz
    index_i = 0
    index_j = 2
  [../]
  [./stress_yz]
    type = RankTwoAux
    rank_two_tensor = stress
    variable = stress_yz
    index_i = 1
    index_j = 2
  [../]
  [./strain_xx]
    type = RankTwoAux
    rank_two_tensor = total_strain
    variable = strain_xx
    index_i = 0
    index_j = 0
  [../]
  [./strain_yy]
    type = RankTwoAux
    rank_two_tensor = total_strain
    variable = strain_yy
    index_i = 1
    index_j = 1
  [../]
  [./strain_zz]
    type = RankTwoAux
    rank_two_tensor = total_strain
    variable = strain_zz
    index_i = 2
    index_j = 2
  [../]
  [./plastic_strain_xx]
    type = RankTwoAux
    rank_two_tensor = plastic_strain
    variable = plastic_strain_xx
    index_i = 0
    index_j = 0
  [../]
  [./plastic_strain_yy]
    type = RankTwoAux
    rank_two_tensor = plastic_strain
    variable = plastic_strain_yy
    index_i = 1
    index_j = 1
  [../]
  [./plastic_strain_zz]
    type = RankTwoAux
    rank_two_tensor = plastic_strain
    variable = plastic_strain_zz
    index_i = 2
    index_j = 2
  [../]
  [./eqv_plastic_strain]
    type = MaterialRealAux
    property = eqv_plastic_strain
    variable = eqv_plastic_strain
  [../]
  [./isotropic_hardening]
    type = MaterialRealAux
    property = isotropic_hardening
    variable = isotropic_hardening
  [../]
  [./backstress1]
    type = RankTwoAux
    rank_two_tensor = backstress1
    variable = backstress1
    index_i = 0
    index_j = 0
  [../]
  [./backstress2]
    type = RankTwoAux
    rank_two_tensor = backstress2
    variable = backstress2
    index_i = 0
    index_j = 0
  [../]
[]

[BCs]
  # Fixed faces - zero displacement
  [./xfix]
    type = DirichletBC
    variable = disp_x
    boundary = 'left'
    value = 0
  [../]
  [./yfix]
    type = DirichletBC
    variable = disp_y
    boundary = 'bottom'
    value = 0
  [../]
  [./zfix]
    type = DirichletBC
    variable = disp_z
    boundary = 'back'
    value = 0
  [../]

  # Tension load on right face - prescribed displacement in x direction
  # Ramp up to 2% strain over the simulation (20 steps * 0.05 dt = 1.0 time, 0.01 * 1.0 = 1% strain)
  [./tension]
    type = FunctionDirichletBC
    variable = disp_x
    boundary = 'right'
    function = '0.01*t'
  [../]
[]

[Materials]
  # Temperature-dependent material properties using piecewise linear interpolation
  # Temperature points: 20 275 550 750 900 1000 1100 1400 (Celsius)

  # Young's Modulus (MPa)
  [./E_mat]
    type = VariablePiecewiseLinearMaterial
    variable = temperature
    property = E
    x = '20 275 550 750 900 1000 1100 1400'
    y = '195600 181125 159750 137750 116800 100000 80000 2000'
  [../]

  # Poisson's ratio (constant)
  [./nu_mat]
    type = GenericConstantMaterial
    prop_names = 'nu'
    prop_values = '0.29'
  [../]

  # Isotropic hardening: initial yield stress sigma_0 (MPa)
  [./sigma_0_mat]
    type = VariablePiecewiseLinearMaterial
    variable = temperature
    property = sigma_0
    x = '20 275 550 750 900 1000 1100 1400'
    y = '125.6 97.6 90.9 71.4 66.2 31.82 19.73 2.1'
  [../]

  # Isotropic hardening: saturation stress Q (MPa) - NEML uses R
  [./Q_mat]
    type = VariablePiecewiseLinearMaterial
    variable = temperature
    property = Q
    x = '20 275 550 750 900'
    y = '153.4 154.7 150.6 57.9 0'
  [../]

  # Isotropic hardening: hardening rate b (MPa^-1) - NEML uses d
  [./b_mat]
    type = GenericConstantMaterial
    prop_names = 'b'
    prop_values = '6.9'
  [../]

  # Kinematic hardening: C1 (MPa) - first backstress (NEML C0)
  [./C1_mat]
    type = VariablePiecewiseLinearMaterial
    variable = temperature
    property = C1
    x = '20 275 550 750 900'
    y = '156435 100631 64341 565232 0'
  [../]

  # Kinematic hardening: gamma1 - first backstress (NEML gmodels0)
  [./gamma1_mat]
    type = GenericConstantMaterial
    prop_names = 'gamma1'
    prop_values = '1410.85'
  [../]

  # Kinematic hardening: C2 (MPa) - second backstress (NEML C1)
  [./C2_mat]
    type = VariablePiecewiseLinearMaterial
    variable = temperature
    property = C2
    # Preserve the original drop to zero at 900 C with a repeated knot.
    x = '20 275 550 750 900 1000'
    y = '6134 5568 5227 4108 292 0'
  [../]

  # Kinematic hardening: gamma2 - second backstress (NEML gmodels1)
  [./gamma2_mat]
    type = GenericConstantMaterial
    prop_names = 'gamma2'
    prop_values = '47.19'
  [../]

  # Elasticity tensor
  [./elasticity_tensor]
    type = ComputeVariableIsotropicElasticityTensor
    args = temperature
    youngs_modulus = E
    poissons_ratio = nu
  [../]

  # Chaboche material model
  [./chaboche]
    type = Chaboche
    sigma_0_name = sigma_0
    Q_name = Q
    b_name = b
    E_name = E
    nu_name = nu
    C1_name = C1
    gamma1_name = gamma1
    C2_name = C2
    gamma2_name = gamma2
    tangent_moduli_type = elasto_plastic
    temperature = temperature
    annealing = false
    tolerance = 1e-6
    max_iterations = 10000
  [../]
[]

[Postprocessors]
  # Axial stress and strain (x-direction)
  [./axial_stress]
    type = ElementAverageValue
    variable = stress_xx
    execute_on = 'timestep_end'
  [../]
  [./axial_strain]
    type = ElementAverageValue
    variable = strain_xx
    execute_on = 'timestep_end'
  [../]
  [./axial_plastic_strain]
    type = ElementAverageValue
    variable = plastic_strain_xx
    execute_on = 'timestep_end'
  [../]
  [./eqv_plastic_strain]
    type = ElementAverageValue
    variable = eqv_plastic_strain
    execute_on = 'timestep_end'
  [../]
  [./isotropic_hardening]
    type = ElementAverageValue
    variable = isotropic_hardening
    execute_on = 'timestep_end'
  [../]
  [./lateral_strain_y]
    type = ElementAverageValue
    variable = strain_yy
    execute_on = 'timestep_end'
  [../]
  [./lateral_strain_z]
    type = ElementAverageValue
    variable = strain_zz
    execute_on = 'timestep_end'
  [../]
  [./backstress1]
    type = ElementAverageValue
    variable = backstress1
    execute_on = 'timestep_end'
  [../]
  [./backstress2]
    type = ElementAverageValue
    variable = backstress2
    execute_on = 'timestep_end'
  [../]
[]

[Executioner]
  type = Transient
  num_steps = 750
  dt = 0.002
  dtmin = 1e-6

  nl_rel_tol = 1e-8
  nl_abs_tol = 1e-10
  nl_max_its = 20
  l_tol = 1e-6
  l_max_its = 100

  solve_type = PJFNK
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_package'
  petsc_options_value = 'lu superlu_dist'
[]

[Outputs]
  execute_on = 'timestep_end'
  csv = true
  exodus = true
[]

[Preconditioning]
  [./smp]
    type = SMP
    full = true
  [../]
[]
