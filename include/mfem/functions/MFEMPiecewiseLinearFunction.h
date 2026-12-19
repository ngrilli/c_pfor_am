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

#include "Function.h"
#include "LinearInterpolation.h"
#include "MFEMProblem.h"

/**
 * Function object that declares an MFEM scalar coefficient by applying piecewise linear
 * interpolation to another scalar coefficient.
 */
class MFEMPiecewiseLinearFunction : public Function
{
public:
  static InputParameters validParams();

  MFEMPiecewiseLinearFunction(const InputParameters & parameters);

  void initialSetup() override;

protected:
  /// Reference to the MFEMProblem instance.
  MFEMProblem & _mfem_problem;
  /// Source coefficient, resolved after all coefficient-declaring objects are constructed.
  mfem::Coefficient * _source_coefficient;
  /// Interpolation from source coefficient values to output values.
  std::shared_ptr<LinearInterpolation> _linear_interp;
};

#endif