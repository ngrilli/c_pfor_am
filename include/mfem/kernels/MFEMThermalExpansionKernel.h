//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#pragma once

#include "MFEMKernel.h"

/**
 * Adds the thermal expansion linear form integrator to an MFEM linear elasticity problem:
 * \f[
 * ((3\lambda + 2\mu)\alpha (T - T_{\mathrm{ref}}), \nabla \cdot \vec v)_\Omega
 * \f]
 * where \f$\lambda\f$ and \f$\mu\f$ are the Lame parameters, \f$\alpha\f$ is the linear thermal
 * expansion coefficient, \f$T\f$ is the temperature field, and \f$T_{\mathrm{ref}}\f$ is the
 * stress-free reference temperature.
 *
 * This weak form handles spatially varying and discontinuous material properties across block
 * interfaces (including internal jumps in \f$\lambda\f$, \f$\mu\f$, and \f$\alpha\f$) and
 * naturally enforces free-surface thermal tractions without requiring boundary or interface
 * integrals.
 */
class MFEMThermalExpansionKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMThermalExpansionKernel(const InputParameters & parameters);

  virtual mfem::LinearFormIntegrator * createLFIntegrator() override;

protected:
  mfem::Coefficient & _lambda;
  mfem::Coefficient & _mu;
  mfem::Coefficient & _alpha;
  mfem::Coefficient & _temperature;
  mfem::Coefficient & _reference_temperature;
};

#endif
