# MFEMPiecewiseLinearFunction

Documentation for the `MFEMPiecewiseLinearFunction` MOOSE–MFEM object.

---

## Description

`MFEMPiecewiseLinearFunction` declares an **MFEM scalar coefficient** that applies **piecewise linear interpolation to another (source) scalar coefficient**.

At every integration point `(T, ip)`, the wrapper coefficient:

1. Evaluates the source coefficient, `C_source(T, ip)`.
2. Uses that value as the **abscissa** of a piecewise-linear map defined by the `x` (abscissa) and `y` (ordinate) knot vectors.
3. Returns the interpolated **ordinate** as the coefficient value.

In other words, the object composes a 1-D piecewise-linear transfer function `L(·)` with a spatially varying MFEM coefficient:

```
MFEMPiecewiseLinearCoefficient::Eval(T, ip) = L( C_source(T, ip) )
```

with

```
L(u) = y_i + (y_{i+1} - y_i) * (u - x_i) / (x_{i+1} - x_i),   x_i <= u <= x_{i+1}
```

The class description registered in `validParams()` is:

> Declares an MFEM scalar coefficient by applying piecewise linear interpolation to a scalar coefficient.

Although the object derives from MOOSE `Function`, its runtime behavior is exposed **through the MFEM coefficient it declares** (named after the function object itself), not through the MOOSE `Function::value()` evaluation interface.

---

## Prerequisites

- The object is compiled **only when MFEM support is enabled** (`MOOSE_MFEM_ENABLED`). The entire implementation is guarded by `#ifdef MOOSE_MFEM_ENABLED` / `#endif`; without MFEM the object is neither compiled nor registered.
- The object must be instantiated inside an **MFEM-based problem**: the constructor retrieves `_subproblem` from the parameters and `cast_ref`s it to `MFEMProblem &`. Instantiating it in a plain MOOSE problem will fail.

---

## Input parameters

| Parameter | Required | Type | Default | Description |
|-----------|----------|------|---------|-------------|
| `variable` | yes | `MFEMScalarCoefficientName` | — | The scalar MFEM coefficient whose value is used as the abscissa. |
| `x` | yes | `std::vector<Real>` | — | The abscissa values |
| `y` | yes | `std::vector<Real>` | — | The ordinate values |
| `extrapolation` | no | `bool` | `false` | Use linear extrapolation to evaluate points outside the given data set domain. |

All base `Function` parameters (e.g., `name`, `enable`) are accepted through `Function::validParams()`.

Parameter notes:

- `x` and `y` must contain matching knot data. Validation performed by MOOSE's `LinearInterpolation` (e.g., mismatched vector sizes, invalid abscissa data) surfaces as a `std::domain_error` in the constructor and is re-thrown as a MOOSE error prefixed with the function name (see [Error handling](#error-handling)).
- `x` abscissae should be ordered data spanning the expected range of the source coefficient values.
- `extrapolation = true` enables linear extrapolation based on the end segments for source values outside `[min(x), max(x)]`. With the default `false`, the non-extrapolating behavior of MOOSE's `LinearInterpolation` applies for out-of-domain abscissae.

---

## Example syntax

```text
[Functions]
  [mat_prop_pwl]
    type = MFEMPiecewiseLinearFunction
    variable = temperature_coef
    x = '300 600 900 1200'
    y = '1.0 0.85 0.6 0.2'
  []
[]
```

The object declares an MFEM scalar coefficient named **after the function** (`mat_prop_pwl` in the example above). Other MFEM objects can then reference that coefficient by name wherever an `MFEMScalarCoefficientName` is expected.

---

## How it works

### Coefficient wrapper (`MFEMPiecewiseLinearCoefficient`)

The actual MFEM coefficient is defined in an **anonymous namespace** inside the implementation file. It derives from `mfem::Coefficient` and holds:

- `mfem::Coefficient *& _source_coefficient` — a **reference to the owning function's source-coefficient pointer** (see below),
- `std::shared_ptr<LinearInterpolation> _linear_interp` — the shared knot data / interpolant.

Its `Eval(mfem::ElementTransformation & T, const mfem::IntegrationPoint & ip)` override:

1. Fails fast with `mooseError("MFEMPiecewiseLinearFunction source coefficient has not been initialized.")` if the source coefficient pointer is null.
2. Otherwise computes `_linear_interp->sample(_source_coefficient->Eval(T, ip))` and returns it.

Because the source coefficient is evaluated with the actual `T` / `ip`, any spatial dependence of the source coefficient is preserved; only the value-to-value map `L(·)` is spatially uniform.

### Reference-to-pointer indirection

The function object stores `mfem::Coefficient * _source_coefficient` as a member and passes it to `declareScalar<MFEMPiecewiseLinearCoefficient>(...)` **by reference** (`mfem::Coefficient *&`). The wrapper therefore aliases the function's member pointer.

Resolution happens in `initialSetup()`:

```cpp
_source_coefficient = &_mfem_problem.getCoefficients().getScalarCoefficient(getParam<MFEMScalarCoefficientName>("variable"));
```

Because the wrapper holds a reference to the pointer itself (not a copy of it), assigning the member pointer in `initialSetup()` is immediately visible to the already-declared coefficient — no re-declaration or update call on the wrapper is required. This defers coefficient resolution until after all objects are constructed, so declaration/ordering of the source coefficient in the input file is handled robustly.

### Lifecycle summary

| Stage | Action |
|-------|--------|
| Construction | Builds `LinearInterpolation` from `x`, `y`, `extrapolation` (wrapped in `try`/`catch` for `std::domain_error`); declares the MFEM scalar coefficient named `name()` on the MFEM problem's coefficient registry, forwarding the source-pointer reference and the interpolation shared pointer as constructor arguments. |
| `initialSetup()` | Resolves the source coefficient by the `variable` name and stores its address in `_source_coefficient`. |
| Evaluation | The declared coefficient samples the source coefficient per integration point and maps it through the piecewise-linear interpolant. |

Until `initialSetup()` has run, evaluating the coefficient triggers the "not been initialized" MOOSE error.

---

## Error handling

| Condition | Behavior |
|-----------|----------|
| Source coefficient evaluated before `initialSetup()` resolved `variable` | `mooseError("MFEMPiecewiseLinearFunction source coefficient has not been initialized.")` from `MFEMPiecewiseLinearCoefficient::Eval`. |
| `LinearInterpolation` construction throws `std::domain_error` (invalid knot data) | Caught in the constructor and re-thrown as `mooseError("In MFEMPiecewiseLinearFunction <function name>: <what>")`. |
| `variable` names a coefficient that cannot be resolved in `initialSetup()` | Lookup failure propagates from the MFEM coefficient registry. |

---

## Developer notes

- **File layout**: implementation lives in `MFEMPiecewiseLinearFunction.C`, guarded by `#ifdef MOOSE_MFEM_ENABLED`; declarations/interface in `MFEMPiecewiseLinearFunction.h`.
- **Registration**: `registerMooseObject("c_pfor_amApp", MFEMPiecewiseLinearFunction);` registers the object under the application name shown. Adjust the app name to match the application the object is compiled into.
- **Ownership / lifetime**: the wrapper coefficient binds a reference to the function object's member pointer and shares ownership of the `LinearInterpolation` via `std::shared_ptr`. The declaring `Function` object is expected to outlive use of the coefficient (normal MOOSE object lifetime guarantees).
- **Shared state**: because the interpolant is held through `std::shared_ptr` and the source pointer through a reference, multiple consumers of the declared coefficient observe the same (resolved) source coefficient and the same knot data.
- **Threading**: evaluation is a read-only composition of the source coefficient's `Eval` and `LinearInterpolation::sample`; no mutable state is touched during `Eval`.

---

## Caveats

- The MOOSE-side `Function` evaluation entry points are **not** overridden; do not expect `Function::value(...)` to return meaningful data. The object's purpose is declaring the MFEM coefficient for use inside MFEM problem assembly.
- The source coefficient named by `variable` must be declared before `initialSetup()` runs; a coefficient referenced but never declared will fail at setup time.
- Out-of-range abscissae behavior is controlled solely by `extrapolation`; the exact fallback for `extrapolation = false` follows MOOSE `LinearInterpolation` semantics.
