//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMThermalExpansionKernel.h"
#include "MFEMProblem.h"

namespace
{
class ThermalExpansionLFIntegrator : public mfem::LinearFormIntegrator
{
public:
  ThermalExpansionLFIntegrator(mfem::Coefficient & lambda,
                               mfem::Coefficient & mu,
                               mfem::Coefficient & alpha,
                               mfem::Coefficient & temperature,
                               mfem::Coefficient & reference_temperature)
    : _lambda(lambda),
      _mu(mu),
      _alpha(alpha),
      _temperature(temperature),
      _reference_temperature(reference_temperature)
  {
  }

  using mfem::LinearFormIntegrator::AssembleRHSElementVect;

  void AssembleRHSElementVect(const mfem::FiniteElement & el,
                              mfem::ElementTransformation & Tr,
                              mfem::Vector & elvect) override
  {
    const int dof = el.GetDof();
    const int sdim = Tr.GetSpaceDim();

    elvect.SetSize(dof * sdim);
    elvect = 0.0;

    mfem::DenseMatrix dshape(dof, sdim);

    const mfem::IntegrationRule * ir = GetIntegrationRule(el, Tr);
    if (!ir)
    {
      const int intorder = 2 * el.GetOrder() + Tr.OrderW();
      ir = &mfem::IntRules.Get(el.GetGeomType(), intorder);
    }

    for (int q = 0; q < ir->GetNPoints(); ++q)
    {
      const mfem::IntegrationPoint & ip = ir->IntPoint(q);
      Tr.SetIntPoint(&ip);
      el.CalcPhysDShape(Tr, dshape);

      const mfem::real_t lam = _lambda.Eval(Tr, ip);
      const mfem::real_t mu = _mu.Eval(Tr, ip);
      const mfem::real_t alpha = _alpha.Eval(Tr, ip);
      const mfem::real_t T = _temperature.Eval(Tr, ip);
      const mfem::real_t T_ref = _reference_temperature.Eval(Tr, ip);

      const mfem::real_t sigma_th = (3.0 * lam + 2.0 * mu) * alpha * (T - T_ref);
      const mfem::real_t w = sigma_th * ip.weight * Tr.Weight();

      for (int k = 0; k < sdim; ++k)
        for (int s = 0; s < dof; ++s)
          elvect(s + k * dof) += w * dshape(s, k);
    }
  }

private:
  mfem::Coefficient & _lambda;
  mfem::Coefficient & _mu;
  mfem::Coefficient & _alpha;
  mfem::Coefficient & _temperature;
  mfem::Coefficient & _reference_temperature;
};
} // namespace

registerMooseObject("c_pfor_amApp", MFEMThermalExpansionKernel);

InputParameters
MFEMThermalExpansionKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription(
      "Adds the thermal expansion domain integrator to an MFEM linear elasticity problem for the "
      "linear form $((3\\lambda + 2\\mu)\\alpha (T - T_{\\mathrm{ref}}), \\nabla \\cdot "
      "\\vec v)_\\Omega$.");

  params.addParam<MFEMScalarCoefficientName>("lambda", "1.", "Name of MFEM Lame constant lambda.");
  params.addParam<MFEMScalarCoefficientName>("mu", "1.", "Name of MFEM Lame constant mu.");
  params.addParam<MFEMScalarCoefficientName>("thermal_expansion_coefficient","0.","Name of linear thermal expansion coefficient alpha.");
  params.addRequiredParam<MFEMScalarCoefficientName>("temperature","Name of temperature coefficient/variable T.");
  params.addParam<MFEMScalarCoefficientName>("reference_temperature","0.","Name of stress-free reference temperature coefficient T_ref.");

  return params;
}

MFEMThermalExpansionKernel::MFEMThermalExpansionKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _lambda(getScalarCoefficient("lambda")),
    _mu(getScalarCoefficient("mu")),
    _alpha(getScalarCoefficient("thermal_expansion_coefficient")),
    _temperature(getScalarCoefficient("temperature")),
    _reference_temperature(getScalarCoefficient("reference_temperature"))
{
}

mfem::LinearFormIntegrator *
MFEMThermalExpansionKernel::createLFIntegrator()
{
  return new ThermalExpansionLFIntegrator(_lambda, _mu, _alpha, _temperature, _reference_temperature);
}

#endif
