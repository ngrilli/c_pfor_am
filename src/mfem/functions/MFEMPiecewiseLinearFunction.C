//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMPiecewiseLinearFunction.h"

#include "MooseError.h"

namespace
{
class MFEMPiecewiseLinearCoefficient : public mfem::Coefficient
{
public:
  MFEMPiecewiseLinearCoefficient(mfem::Coefficient *& source_coefficient,
                                 std::shared_ptr<LinearInterpolation> linear_interp)
    : _source_coefficient(source_coefficient), _linear_interp(std::move(linear_interp))
  {
  }

  mfem::real_t Eval(mfem::ElementTransformation & T, const mfem::IntegrationPoint & ip) override
  {
    if (!_source_coefficient)
      mooseError("MFEMPiecewiseLinearFunction source coefficient has not been initialized.");

    return _linear_interp->sample(_source_coefficient->Eval(T, ip));
  }

private:
  mfem::Coefficient *& _source_coefficient;
  std::shared_ptr<LinearInterpolation> _linear_interp;
};
}

registerMooseObject("MooseApp", MFEMPiecewiseLinearFunction);

InputParameters
MFEMPiecewiseLinearFunction::validParams()
{
  InputParameters params = Function::validParams();
  params.addClassDescription(
      "Declares an MFEM scalar coefficient by applying piecewise linear interpolation to a "
      "scalar coefficient.");
  params.addRequiredParam<MFEMScalarCoefficientName>(
      "variable", "The scalar MFEM coefficient whose value is used as the abscissa.");
  params.addRequiredParam<std::vector<Real>>("x", "The abscissa values");
  params.addRequiredParam<std::vector<Real>>("y", "The ordinate values");
  params.addParam<bool>(
      "extrapolation",
      false,
      "Use linear extrapolation to evaluate points outside the given data set domain.");
  return params;
}

MFEMPiecewiseLinearFunction::MFEMPiecewiseLinearFunction(const InputParameters & parameters)
  : Function(parameters),
    _mfem_problem(
        cast_ref<MFEMProblem &>(*parameters.getCheckedPointerParam<SubProblem *>("_subproblem"))),
    _source_coefficient(nullptr)
{
  try
  {
    _linear_interp = std::make_shared<LinearInterpolation>(
        getParam<std::vector<Real>>("x"),
        getParam<std::vector<Real>>("y"),
        getParam<bool>("extrapolation"));
  }
  catch (const std::domain_error & e)
  {
    mooseError("In MFEMPiecewiseLinearFunction ", name(), ": ", e.what());
  }

  _mfem_problem.getCoefficients().declareScalar<MFEMPiecewiseLinearCoefficient>(
      name(), _source_coefficient, _linear_interp);
}

void
MFEMPiecewiseLinearFunction::initialSetup()
{
  _source_coefficient = &_mfem_problem.getCoefficients().getScalarCoefficient(
      getParam<MFEMScalarCoefficientName>("variable"));
}

#endif
