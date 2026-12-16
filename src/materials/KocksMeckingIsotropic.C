// Nicolò Grilli
// Università di Bristol
// 14 Dicembre 2026

#include "KocksMeckingIsotropic.h"

registerMooseObject("c_pfor_amApp", KocksMeckingIsotropic);

InputParameters
KocksMeckingIsotropic::validParams()
{
  InputParameters params = ComputeStressBase::validParams();

  params.addClassDescription("A Kocks-Mecking model with Chaboche-type backstress and return mapping. "
                             "Isotropic hardening based on a single dislocation density evolution: "
                             "\\dot{\\rho} = M * (k_1 \\sqrt{\\rho} - k_2 \\rho) * \\Delta\\gamma. "
                             "Isotropic hardening: M * \\alpha * \\mu * b * \\sqrt{\\rho}");

  // Kocks-Mecking isotropic hardening parameters
  params.addParam<MaterialPropertyName>("taylor_factor_name", "M", "Taylor factor M");
  params.addParam<MaterialPropertyName>("taylor_alpha_name", "alpha", "Taylor coefficient alpha");
  params.addParam<MaterialPropertyName>("burgers_vector_name", "burgers_vector", "Burgers vector b");
  params.addParam<MaterialPropertyName>("k1_name", "k1", "Dislocation storage coefficient k_1");
  params.addParam<MaterialPropertyName>("k2_name", "k2", "Dislocation recovery coefficient k_2");
  params.addParam<MaterialPropertyName>("rho_0_name", "rho_0", "Initial dislocation density");

  // Elastic properties
  params.addParam<MaterialPropertyName>("E_name", "E", "Young's modulus");
  params.addParam<MaterialPropertyName>("nu_name", "nu", "Poisson's ratio");

  // Backstress parameters (Chaboche-type)
  params.addParam<MaterialPropertyName>("C1_name", "C1", "C constant for the first backstress");
  params.addParam<MaterialPropertyName>("gamma1_name", "gamma1", "gamma constant for the first backstress");
  params.addParam<MaterialPropertyName>("C2_name", "C2", "C constant for the second backstress");
  params.addParam<MaterialPropertyName>("gamma2_name", "gamma2", "gamma constant for the second backstress");

  params.addParam<Real>("tolerance", 1e-6, "Yield function tolerance");
  params.addParam<int>("max_iterations", 1000, "Number of return mapping iterations before unconverged");
  params.addParam<MooseEnum>("tangent_moduli_type",
                             MooseEnum("elastic elasto_plastic", "elastic"),
                             "Type of tangent moduli for preconditioner: default elastic");
  params.addCoupledVar("temperature", "Coupled temperature variable");
  params.addParam<bool>("annealing", false, "Use annealing model");
  params.addParam<Real>("annealing_temperature", 1573.0, "Annealing temperature for the recovery of backstress and isotropic hardening");
  return params;
}

KocksMeckingIsotropic::KocksMeckingIsotropic(const InputParameters & parameters)
  : ComputeStressBase(parameters),
    _plastic_strain(declareProperty<RankTwoTensor>(_base_name + "plastic_strain")),
    _plastic_strain_old(getMaterialPropertyOld<RankTwoTensor>(_base_name + "plastic_strain")),
    _eqv_plastic_strain(declareProperty<Real>(_base_name + "eqv_plastic_strain")),
    _eqv_plastic_strain_old(getMaterialPropertyOld<Real>(_base_name + "eqv_plastic_strain")),
    _stress_old(getMaterialPropertyOld<RankTwoTensor>(_base_name + "stress")),
    _strain_increment(getMaterialProperty<RankTwoTensor>(_base_name + "strain_increment")),
    _rotation_increment(getMaterialProperty<RankTwoTensor>(_base_name + "rotation_increment")),
    _elasticity_tensor_name(_base_name + "elasticity_tensor"),
    _elasticity_tensor(getMaterialPropertyByName<RankFourTensor>(_elasticity_tensor_name)),
    _backstress1(declareProperty<RankTwoTensor>(_base_name + "backstress1")),
    _backstress1_old(getMaterialPropertyOld<RankTwoTensor>(_base_name + "backstress1")),
    _backstress2(declareProperty<RankTwoTensor>(_base_name + "backstress2")),
    _backstress2_old(getMaterialPropertyOld<RankTwoTensor>(_base_name + "backstress2")),
    _isotropic_hardening(declareProperty<Real>(_base_name + "isotropic_hardening")),
    _isotropic_hardening_old(getMaterialPropertyOld<Real>(_base_name + "isotropic_hardening")),
    _dislocation_density(declareProperty<Real>(_base_name + "dislocation_density")),
    _dislocation_density_old(getMaterialPropertyOld<Real>(_base_name + "dislocation_density")),
    _taylor_factor(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("taylor_factor_name"))),
    _taylor_alpha(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("taylor_alpha_name"))),
    _burgers_vector(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("burgers_vector_name"))),
    _k1(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("k1_name"))),
    _k2(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("k2_name"))),
    _rho_0(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("rho_0_name"))),
    _E(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("E_name"))),
    _nu(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("nu_name"))),
    _C1(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("C1_name"))),
    _gamma1(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("gamma1_name"))),
    _C2(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("C2_name"))),
    _gamma2(getMaterialPropertyOld<Real>(getParam<MaterialPropertyName>("gamma2_name"))),
    _tolerance(getParam<Real>("tolerance")),
    _max_iterations(getParam<int>("max_iterations")),
    _tan_mod_type(getParam<MooseEnum>("tangent_moduli_type").getEnum<TangentModuliType>()),
    _temperature(coupledValue("temperature")),
    _annealing(getParam<bool>("annealing")),
    _annealing_temperature(getParam<Real>("annealing_temperature"))
{
}

void
KocksMeckingIsotropic::initQpStatefulProperties()
{
  ComputeStressBase::initQpStatefulProperties();
  _plastic_strain[_qp].zero();
  _eqv_plastic_strain[_qp] = 0.0;
  _backstress1[_qp].zero();
  _backstress2[_qp].zero();
  _dislocation_density[_qp] = _rho_0[_qp];
  // Initialize isotropic hardening from Taylor equation
  _isotropic_hardening[_qp] = _taylor_factor[_qp] * _taylor_alpha[_qp] * _G * _burgers_vector[_qp] * std::sqrt(_rho_0[_qp]);
}

void
KocksMeckingIsotropic::computeQpStress()
{
  // Compute elastic stiffness
  computeElasticConstants();

  // Decompose stress
  decomposeStress(_stress_old[_qp]);

  // Decompose strain increment
  decomposeStrainIncrement(_strain_increment[_qp]);

  // Compute trial stress: _trial_stress is deviatoric
  _trial_stress = computeTrialStress();

  // Assume first this strain increment does not induce any plasticity
  _eqv_plastic_strain[_qp] = _eqv_plastic_strain_old[_qp];
  _plastic_strain[_qp] = _plastic_strain_old[_qp];
  _backstress1[_qp] = _backstress1_old[_qp];
  _backstress2[_qp] = _backstress2_old[_qp];
  _dislocation_density[_qp] = _dislocation_density_old[_qp];
  _isotropic_hardening[_qp] = _isotropic_hardening_old[_qp];

  // Compute effective stress
  _effective_deviatoric_stress = _trial_stress - _backstress1[_qp] - _backstress2[_qp];

  if (_annealing && _temperature[_qp] >= _annealing_temperature) { // purely elastic non-incremental stress calculation

    decomposeStrain(_mechanical_strain[_qp]);
    _stress[_qp] = 2.0 * _G * _volumetric_strain;
    _stress[_qp].addIa(_lambda * _volumetric_strain.trace());
    _stress[_qp] += 2.0 * _G * _deviatoric_strain;
    _Jacobian_mult[_qp] = _elasticity_tensor[_qp];

    _plastic_strain[_qp].zero();
    _eqv_plastic_strain[_qp] = 0.0;
    _backstress1[_qp].zero();
    _backstress2[_qp].zero();
    _dislocation_density[_qp] = _rho_0[_qp];
    _isotropic_hardening[_qp] = _taylor_factor[_qp] * _taylor_alpha[_qp] * _G * _burgers_vector[_qp] * std::sqrt(_rho_0[_qp]);

  } else {

    if (yieldFunction(_effective_deviatoric_stress, _isotropic_hardening[_qp]) >= 0.0) { // plastic correction needed

      returnMap(_eqv_plastic_strain_old[_qp],
                _plastic_strain_old[_qp],
                _eqv_plastic_strain[_qp],
                _plastic_strain[_qp]);

    } else { // purely elastic stress update

      _stress[_qp] = _stress_old[_qp] + 2.0 * _G * _volumetric_strain_increment;
      _stress[_qp].addIa(_lambda * _volumetric_strain_increment.trace());
      _stress[_qp] += 2.0 * _G * _deviatoric_strain_increment;
      _Jacobian_mult[_qp] = _elasticity_tensor[_qp];
    }
  }

  // Rotate the stress tensor to the current configuration
  _stress[_qp] = _rotation_increment[_qp] * _stress[_qp] * _rotation_increment[_qp].transpose();

  // Rotate plastic strain tensor to the current configuration
  _plastic_strain[_qp] =
      _rotation_increment[_qp] * _plastic_strain[_qp] * _rotation_increment[_qp].transpose();

  // Calculate the elastic strain
  _elastic_strain[_qp] = _mechanical_strain[_qp] - _plastic_strain[_qp];
}

// Compute shear and bulk modulus
void
KocksMeckingIsotropic::computeElasticConstants()
{
  _G = _E[_qp] / 2.0 / (1.0 + _nu[_qp]);
  _K = _E[_qp] / 3.0 / (1.0 - 2.0 * _nu[_qp]);
  _lambda = _K - (2.0 / 3.0) * _G;
}

void
KocksMeckingIsotropic::decomposeStress(const RankTwoTensor & stress_old)
{
  _deviatoric_stress_old = stress_old.deviatoric();
  _volumetric_stress_old.zero();
  _volumetric_stress_old.addIa(stress_old.trace() / 3.0);
}

void
KocksMeckingIsotropic::decomposeStrainIncrement(const RankTwoTensor & strain_increment)
{
  _deviatoric_strain_increment = strain_increment.deviatoric();
  _volumetric_strain_increment.zero();
  _volumetric_strain_increment.addIa(strain_increment.trace() / 3.0);
}

void
KocksMeckingIsotropic::decomposeStrain(const RankTwoTensor & mechanical_strain)
{
  _deviatoric_strain = mechanical_strain.deviatoric();
  _volumetric_strain.zero();
  _volumetric_strain.addIa(mechanical_strain.trace() / 3.0);
}

// Trial stress assuming the entire strain increment is elastic
// Trial stress includes only the deviatoric component
RankTwoTensor
KocksMeckingIsotropic::computeTrialStress()
{
  return _deviatoric_stress_old + 2.0 * _G * _deviatoric_strain_increment;
}

// Calculate Mises equivalent stress
// this calculation intrinsically removes volumetric components
Real
KocksMeckingIsotropic::getMisesEquivalent(const RankTwoTensor & stress)
{
  return std::sqrt(3 * stress.secondInvariant());
}

// Yield function, plasticity if positive
Real
KocksMeckingIsotropic::yieldFunction(const RankTwoTensor & effective_deviatoric_stress,
                                     const Real yield_stress)
{
  return getMisesEquivalent(effective_deviatoric_stress) - yield_stress;
}

void
KocksMeckingIsotropic::returnMap(const Real eqvpstrain_old,
                                 const RankTwoTensor & plastic_strain_old,
                                 Real & eqvpstrain,
                                 RankTwoTensor & plastic_strain)
{
  // scalar plastic multiplier that is solved for
  Real delta_gamma = 0.0;

  // Residual and Jacobian as a function of delta_gamma
  Real residual;
  Real jacobian;

  // Direction of plastic flow, in tensor form
  RankTwoTensor n;

  // Scalar plastic strain increment
  Real delta_eps_p;

  // Mises equivalent of the effective deviatoric stress
  Real eqv_effective_deviatoric_stress;

  // Iteration counter
  unsigned int i = 0;

  do {
    // update direction of plastic flow
    eqv_effective_deviatoric_stress = getMisesEquivalent(_effective_deviatoric_stress);
    n = (3.0 / 2.0) * _effective_deviatoric_stress / eqv_effective_deviatoric_stress;

    // Update plastic strain increment
    delta_eps_p = std::abs(delta_gamma);

    // Update dislocation density and isotropic hardening
    updateDislocationDensity(delta_eps_p);
    updateIsotropicHardening();

    // Calculate residual and Jacobian
    // For Kocks-Mecking, the hardening rate comes from d(sigma_iso)/d(p)
    // sigma_iso = M * alpha * mu * b * sqrt(rho)
    // d(sigma_iso)/d(p) = M * alpha * mu * b * (1/(2*sqrt(rho))) * drho/dp
    // drho/dp = M * (k_1 * sqrt(rho) - k_2 * rho)
    // So H_iso = M * alpha * mu * b * (1/(2*sqrt(rho))) * M * (k_1 * sqrt(rho) - k_2 * rho)
    //          = M^2 * alpha * mu * b * (k_1/2 - k_2 * sqrt(rho)/2)
    Real H_iso = _taylor_factor[_qp] * _taylor_factor[_qp] * _taylor_alpha[_qp] * _G * _burgers_vector[_qp] 
               * 0.5 * (_k1[_qp] - _k2[_qp] * std::sqrt(_dislocation_density[_qp]));

    residual = eqv_effective_deviatoric_stress - 3 * _G * delta_gamma - _isotropic_hardening[_qp];
    jacobian = -3 * _G - H_iso;

    // Update plastic multiplier
    delta_gamma -= residual / jacobian;

    // Update stress variables
    _effective_deviatoric_stress = _trial_stress - _backstress1[_qp] - _backstress2[_qp] - 2.0 * _G * delta_gamma * n;

    if (i > _max_iterations) // unconverged
      mooseError("Constitutive failure");

    // update iteration counter
    i++;
  }
  while (std::abs(residual) > _tolerance);

  // Update plastic strain, isotropic hardening and back stress
  delta_eps_p = std::abs(delta_gamma);
  eqvpstrain = eqvpstrain_old + delta_eps_p;
  updateDislocationDensity(delta_eps_p);
  updateIsotropicHardening();
  plastic_strain = plastic_strain_old + delta_gamma * n;
  updateBackstress(delta_gamma, n);

  // Update total stress: recombine deviatoric and hydrostatic parts
  _stress[_qp] = _stress_old[_qp] + 2.0 * _G * _volumetric_strain_increment;
  _stress[_qp].addIa(_lambda * _volumetric_strain_increment.trace());
  _stress[_qp] += 2.0 * _G * _deviatoric_strain_increment - 2.0 * _G * delta_gamma * n;

  switch (_tan_mod_type)
  {
    case TangentModuliType::ELASTO_PLASTIC:
      elastoPlasticTangentModuli(eqvpstrain, n);
      break;
    default:
      _Jacobian_mult[_qp] = _elasticity_tensor[_qp];
  }
}

void
KocksMeckingIsotropic::updateIsotropicHardening()
{
  // Isotropic hardening based on Taylor equation: M * alpha * mu * b * sqrt(rho)
  _isotropic_hardening[_qp] = _taylor_factor[_qp] * _taylor_alpha[_qp] * _G * _burgers_vector[_qp] * std::sqrt(_dislocation_density[_qp]);
}

void
KocksMeckingIsotropic::updateDislocationDensity(const Real delta_eps_p)
{
  // Kocks-Mecking dislocation density evolution:
  // \dot{\rho} dt = M * (k_1 \sqrt{\rho} - k_2 \rho) * delta_eps_p; delta_eps_p is already positive
  // keep explicit update as this is called multiple times in the return mapping iterations
  Real drho = _taylor_factor[_qp] 
            * (_k1[_qp] * std::sqrt(_dislocation_density_old[_qp]) - _k2[_qp] * _dislocation_density_old[_qp]) * delta_eps_p;
  _dislocation_density[_qp] = _dislocation_density_old[_qp] + drho;
}

void
KocksMeckingIsotropic::updateBackstress(const Real delta_gamma,
                                        const RankTwoTensor n)
{
  // Same as Chaboche - two-component backstress evolution using Euler implicit time integration
  _backstress1[_qp] = _backstress1_old[_qp] + (2.0/3.0) * _C1[_qp] * delta_gamma * n;
  _backstress1[_qp] /= (1.0 + _gamma1[_qp] * delta_gamma);
  
  _backstress2[_qp] = _backstress2_old[_qp] + (2.0/3.0) * _C2[_qp] * delta_gamma * n;
  _backstress2[_qp] /= (1.0 + _gamma2[_qp] * delta_gamma);
}

void
KocksMeckingIsotropic::elastoPlasticTangentModuli(const Real eqvpstrain,
                                                  const RankTwoTensor n)
{
  RankFourTensor tan_mod;
  RankFourTensor I4(RankFourTensor::initIdentityFour); // I tensor product I
  RankFourTensor I4dev(RankFourTensor::initIdentitySymmetricFour);
  RankFourTensor n_outer_n; // tensor product of n with itself

  // Hardening rate from Kocks-Mecking isotropic hardening
  Real H_iso = _taylor_factor[_qp] * _taylor_factor[_qp] * _taylor_alpha[_qp] * _G * _burgers_vector[_qp] 
             * 0.5 * (_k1[_qp] - _k2[_qp] * std::sqrt(_dislocation_density[_qp]));

  // Kinematic hardening rate (Chaboche-type)
  Real H_kin = (2.0 / 3.0) * (_C1[_qp] + _C2[_qp]);
  Real H = H_iso + H_kin;

  n_outer_n = n.outerProduct(n);

  _Jacobian_mult[_qp] = _K * I4 + 2.0 * _G * (1.0 - (2.0 * _G) / (2.0 * _G + H)) * (I4dev - (3.0/2.0) * n_outer_n);
}
