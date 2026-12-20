# test the MFEMPiecewiseLinearFunction object for piecewise linear interpolation of a scalar coefficient
# note in this case the solution is not affected by the diffusivity because of the steady state analysis

[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 3
    nx = 5
    ny = 5
    nz = 5
  []
[]

[Problem]
  type = MFEMProblem
[]

[FESpaces]
  [H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = FIRST
  []
  [HCurlFESpace]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = FIRST
  []
[]

[Variables]
  [concentration]
    type = MFEMVariable
    fespace = H1FESpace
  []
[]

[Functions]
  [quadratic_diffusivity]
    type = MFEMPiecewiseLinearFunction
    variable = concentration
    x = '0.0 0.5 1.0'
    y = '1.0 1.5 2.0'
  []
[]

[FunctorMaterials]
  [diffusivity_material]
    type = MFEMGenericFunctorMaterial
    prop_names = 'diffusivity'
    prop_values = 'quadratic_diffusivity'
  []
[]

[AuxVariables]
  [concentration_gradient]
    type = MFEMVariable
    fespace = HCurlFESpace
  []
  [diffusivity_aux]
    type = MFEMVariable
    fespace = H1FESpace
  []
[]

[AuxKernels]
  [grad]
    type = MFEMGradAux
    variable = concentration_gradient
    source = concentration
  []
  # Output diffusivity for visualization
  [diffusivity_aux]
    type = MFEMScalarProjectionAux
    variable = diffusivity_aux
    coefficient = diffusivity
  []
[]

[BCs]
  [bottom]
    type = MFEMScalarDirichletBC
    variable = concentration
    boundary = 'bottom'
    coefficient = 1.0
  []
  [top]
    type = MFEMScalarDirichletBC
    variable = concentration
    boundary = 'top'
    coefficient = 0.0
  []
[]

[Kernels]
  [diff]
    type = MFEMDiffusionKernel
    variable = concentration
    coefficient = diffusivity
  []
[]

[Solvers]
  [boomeramg]
    type = MFEMHypreBoomerAMG
  []
  [main]
    type = MFEMHypreGMRES
    preconditioner = boomeramg
    l_tol = 1e-16
    l_max_its = 1000
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
[]

[Postprocessors]
  [solution_l2_norm]
    type = MFEML2Error
    variable = concentration
    function = 0
  []
[]

[VectorPostprocessors]
  [line_sample]
    type = MFEMVariableLineValueSampler
    variables = 'concentration'
    start_point = '0.5 0.5 0.0'
    end_point = '0.5 0.5 1.0'
    num_points = 101
  []
[]

[Outputs]
  [CSV]
    type = CSV
    file_base = OutputData/diffusion
  []
  [ParaViewDataCollection]
    type = MFEMParaViewDataCollection
    file_base = OutputData/ParaViewDataCollection
    vtk_format = ASCII
  []
[]
