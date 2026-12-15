// Nicolò Grilli
// Università di Bristol
// 14 Dicembre 2026

#pragma once

#include "ComputeStressBase.h"

#include "RankTwoTensor.h"
#include "RankFourTensor.h"

/**
 * A Kocks-Mecking model with Chaboche-type backstress and return mapping
 * Isotropic hardening based on dislocation density evolution:
 * \dot{\rho} = M * (k_1 \sqrt{\rho} - k_2 \rho) * \Delta\gamma
 * _isotropic_hardening = M * \alpha * \mu * b * \sqrt{\rho}
 */
class KocksMeckingIsotropic : public ComputeStressBase
{
public:
  static InputParameters validParams();

  KocksMeckingIsotropic(const InputParameters & parameters);

protected:
  virtual void initQpStatefulProperties();
  virtual void computeQpStress();

  /// Compute shear and bulk modulus
  virtual void computeElasticConstants();

  /// Decompose stress into deviatoric and volumetric
  virtual void decomposeStress(const RankTwoTensor & stress_old);

  virtual void decomposeStrainIncrement(const RankTwoTensor & strain_increment);

  virtual void decomposeStrain(const RankTwoTensor & mechanical_strain);

  virtual RankTwoTensor computeTrialStress();
  /**
   * Calculate Mises equivalent stress using the secondInvariant function
   * which is the Mises stress when multiplied by a factor 3
   */
  Real getMisesEquivalent(const RankTwoTensor & stress);

  virtual Real yieldFunction(const RankTwoTensor & effective_deviatoric_stress,
                             const Real yield_stress);

  virtual void returnMap(const Real eqvpstrain_old,
                         const RankTwoTensor & plastic_strain_old,
                         Real & eqvpstrain,
                         RankTwoTensor & plastic_strain);

  virtual void updateIsotropicHardening();

  /// Update dislocation density during return mapping iterations
  virtual void updateDislocationDensity(const Real delta_eps_p);

  /// Update backstress after return mapping converged (same as Chaboche)
  virtual void updateBackstress(const Real delta_gamma,
                                const RankTwoTensor n);

  virtual void elastoPlasticTangentModuli(const Real eqvpstrain,
                                          const RankTwoTensor n);

  // epsilon^p
  MaterialProperty<RankTwoTensor> & _plastic_strain;
  const MaterialProperty<RankTwoTensor> & _plastic_strain_old;

  // p
  MaterialProperty<Real> & _eqv_plastic_strain;
  const MaterialProperty<Real> & _eqv_plastic_strain_old;

  // The stress tensor at previous time step
  const MaterialProperty<RankTwoTensor> & _stress_old;

  // delta epsilon_{n+1}
  const MaterialProperty<RankTwoTensor> & _strain_increment;

  // Rotation increment in small strain formulation
  const MaterialProperty<RankTwoTensor> & _rotation_increment;

  // Name of the elasticity tensor material property
  const std::string _elasticity_tensor_name;

  // Elasticity tensor material property
  const MaterialProperty<RankFourTensor> & _elasticity_tensor;

  // Backstress tensors
  MaterialProperty<RankTwoTensor> & _backstress1;
  const MaterialProperty<RankTwoTensor> & _backstress1_old;
  MaterialProperty<RankTwoTensor> & _backstress2;
  const MaterialProperty<RankTwoTensor> & _backstress2_old;

  // Isotropic hardening R
  MaterialProperty<Real> & _isotropic_hardening;
  const MaterialProperty<Real> & _isotropic_hardening_old;

  // Dislocation density
  MaterialProperty<Real> & _dislocation_density;
  const MaterialProperty<Real> & _dislocation_density_old;

  // Kocks-Mecking parameters
  const MaterialProperty<Real> & _taylor_factor;    // M
  const MaterialProperty<Real> & _taylor_alpha;     // alpha
  const MaterialProperty<Real> & _burgers_vector;   // b (Burgers vector)
  const MaterialProperty<Real> & _k1;               // k_1 storage coefficient
  const MaterialProperty<Real> & _k2;               // k_2 recovery coefficient
  const MaterialProperty<Real> & _rho_0;            // initial dislocation density

  // Young's modulus and Poisson's ratio as a function of temperature
  const MaterialProperty<Real> & _E;
  const MaterialProperty<Real> & _nu;

  // Backstress parameters (Chaboche-type)
  const MaterialProperty<Real> & _C1;
  const MaterialProperty<Real> & _gamma1;
  const MaterialProperty<Real> & _C2;
  const MaterialProperty<Real> & _gamma2;

  // Yield function tolerance
  const Real _tolerance;

  // Number of return mapping iterations before unconverged
  const int _max_iterations;

  /// Type of tangent moduli calculation
  const enum class TangentModuliType { ELASTIC, ELASTO_PLASTIC } _tan_mod_type;

  /// Temperature variable value
  const VariableValue & _temperature;

  // Annealing model for the recovery of backstress and isotropic hardening
  const bool _annealing;
  const Real _annealing_temperature;

  // Shear, bulk modulus and first Lamé parameter
  Real _G;
  Real _K;
  Real _lambda;

  // Volumetric and deviatoric stress
  RankTwoTensor _deviatoric_stress_old;
  RankTwoTensor _volumetric_stress_old;

  // Volumetric and deviatoric strain increment
  RankTwoTensor _deviatoric_strain_increment;
  RankTwoTensor _volumetric_strain_increment;

  // Volumetric and deviatoric mechanical strain
  RankTwoTensor _deviatoric_strain;
  RankTwoTensor _volumetric_strain;

  // Deviatoric trial stress
  RankTwoTensor _trial_stress;

  // Return mapping variables changing at each iteration
  RankTwoTensor _effective_deviatoric_stress;
};
