# MOOSE-MFEM Single-Element Thermal Expansion Test (Copper)

This test verifies the coupling of `MFEMLinearElasticityKernel` and
[`MFEMThermalExpansionKernel`](../../../src/mfem/kernels/MFEMThermalExpansionKernel.C)
on a single 3D hexahedral element using temperature-dependent isotropic copper properties
defined with [`MFEMPiecewiseLinearFunction`](../../../src/mfem/functions/MFEMPiecewiseLinearFunction.C).

- **Input file:** [`thermal_expansion.i`](thermal_expansion.i)
- **Kernel reference:** `cable_mechanical_thermal.i` (MFEM cable thermomechanical sub-app)
- **Function/material reference:** [`test/tests/MFEMPiecewiseLinearFunction/diffusion.i`](../MFEMPiecewiseLinearFunction/diffusion.i)

---

## 1. Governing Equations

The test solves quasi-static isotropic linear thermoelasticity with stress-free reference
temperature $T_{\mathrm{ref}} = 293.15\,\mathrm{K}$:

$$\boldsymbol{\sigma}(\mathbf{u}, T) = \lambda(T)\,(\nabla \cdot \mathbf{u})\,\mathbf{I} + 2\mu(T)\,\boldsymbol{\varepsilon}(\mathbf{u}) - \big(3\lambda(T) + 2\mu(T)\big)\,\alpha(T)\,(T - T_{\mathrm{ref}})\,\mathbf{I}$$

$$-\nabla \cdot \boldsymbol{\sigma} = \mathbf{0} \quad \text{in } \Omega = [0, 1]^3$$

where $\boldsymbol{\varepsilon}(\mathbf{u}) = \frac{1}{2}\big(\nabla\mathbf{u} + (\nabla\mathbf{u})^T\big)$.

In weak form (with zero traction on unconstrained boundaries), the linear system $a(\mathbf{u}, \mathbf{v}) = \ell(\mathbf{v})$ is assembled by:

1. **`MFEMLinearElasticityKernel`** (left-hand side bilinear form):
   $$a(\mathbf{u}, \mathbf{v}) = \int_\Omega \big[\lambda(T)\,(\nabla \cdot \mathbf{u})(\nabla \cdot \mathbf{v}) + 2\mu(T)\,\boldsymbol{\varepsilon}(\mathbf{u}) : \boldsymbol{\varepsilon}(\mathbf{v})\big]\,d\Omega$$
2. **`MFEMThermalExpansionKernel`** (right-hand side linear form):
   $$\ell(\mathbf{v}) = \int_\Omega \big(3\lambda(T) + 2\mu(T)\big)\,\alpha(T)\,(T - T_{\mathrm{ref}})\,(\nabla \cdot \mathbf{v})\,d\Omega$$

Using first-order vector $H^1$ elements (`MFEMVectorFESpace`, `fec_type = H1`, `fec_order = FIRST`, `range_dim = 3`, `ordering = VDIM`), the `ThermalExpansionLFIntegrator` in `MFEMThermalExpansionKernel.C` computes:

```cpp
const mfem::real_t sigma_th = (3.0 * lam + 2.0 * mu) * alpha * (T - T_ref);
const mfem::real_t w = sigma_th * ip.weight * Tr.Weight();

for (int k = 0; k < sdim; ++k)
  for (int s = 0; s < dof; ++s)
    elvect(s + k * dof) += w * dshape(s, k);
```

which evaluates $\ell(\phi_s \mathbf{e}_k) = \int_\Omega \sigma_{\mathrm{th}} \frac{\partial \phi_s}{\partial x_k}\,d\Omega$ directly matching the weak form sign and ordering.

---

## 2. Geometry, Discretization, and Loading

- **Mesh:** Single 3D unit-cube element (`MFEMGeneratedMeshGenerator`, `dim = 3`, `nx = ny = nz = 1`) on $[0, 1]^3$ with default boundaries `left` ($x=0$), `right` ($x=1$), `bottom` ($y=0$), `top` ($y=1$), `back` ($z=0$), `front` ($z=1$).
- **Variables:**
  - `displacement`: vector $H^1$ (`FIRST` order, `VDIM` ordering)
  - `temperature`: scalar $H^1$ (`FIRST` order), projected via `MFEMScalarProjectionAux` (`execute_on = 'INITIAL TIMESTEP_BEGIN'`)
  - `disp_x`, `disp_y`, `disp_z`: scalar $H^1$ (`FIRST` order), extracted from `displacement` via `MFEMVectorComponentAux`
  - `alpha_out`, `lambda_out`, `mu_out`: scalar $L^2$ (`CONSTANT` order), projected via `MFEMScalarProjectionAux`
- **Temperature loading:** Spatially uniform linear ramp from $T_{\mathrm{ref}} = 293.15\,\mathrm{K}$ to $1000\,\mathrm{K}$ over $t \in [0, 1]$ with $\Delta t = 0.1$:
  $$T(t) = 293.15 + 706.85\,t$$

---

## 3. Temperature-Dependent Copper Properties

Three `MFEMPiecewiseLinearFunction` objects interpolate the isotropic copper properties as functions of `temperature` and are exposed to the kernels through `MFEMGenericFunctorMaterial` (`copper_mech_mat`) under the names `lambda`, `mu`, and `thermal_expansion_coefficient`.

The table is anchored at $T_{\mathrm{ref}} = 293.15\,\mathrm{K}$ to the room-temperature copper values in `cable_mechanical_thermal.i` ($E = 110\,\mathrm{GPa}$, $\nu = 0.34$, $\alpha = 1.65 \times 10^{-5}\,\mathrm{K}^{-1}$), with representative polycrystalline copper temperature trends up to $1000\,\mathrm{K}$:

| $T$ (K) | $E$ (GPa) | $\nu$ (-) | $\alpha$ ($\mathrm{K}^{-1}$) | $\lambda$ (Pa) | $\mu$ (Pa) | $K$ (GPa) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 293.15 | 110.0 | 0.340 | `1.65e-05` | `8.722015e+10` | `4.104478e+10` | 114.58 |
| 400 | 104.0 | 0.344 | `1.71e-05` | `8.531746e+10` | `3.869048e+10` | 111.11 |
| 500 | 98.0 | 0.348 | `1.76e-05` | `8.322271e+10` | `3.635015e+10` | 107.46 |
| 600 | 92.0 | 0.352 | `1.81e-05` | `8.092116e+10` | `3.402367e+10` | 103.60 |
| 700 | 86.0 | 0.356 | `1.85e-05` | `7.839643e+10` | `3.171091e+10` | 99.54 |
| 800 | 80.0 | 0.360 | `1.90e-05` | `7.563025e+10` | `2.941176e+10` | 95.24 |
| 900 | 73.0 | 0.365 | `1.95e-05` | `7.229684e+10` | `2.673993e+10` | 90.12 |
| 1000 | 66.0 | 0.370 | `2.00e-05` | `6.855699e+10` | `2.408759e+10` | 84.62 |

The Lamé parameters are computed from Young's modulus $E(T)$ and Poisson's ratio $\nu(T)$ via:

$$\lambda(T) = \frac{E(T)\,\nu(T)}{\big(1 - 2\nu(T)\big)\big(1 + \nu(T)\big)}, \qquad \mu(T) = \frac{E(T)}{2\big(1 + \nu(T)\big)}$$

By default, `MFEMPiecewiseLinearFunction` uses `extrapolation = false`. Because $T(t) \in [293.15, 1000]\,\mathrm{K}$, all evaluations remain strictly inside the tabulated range.

---

## 4. Mechanical Boundary Conditions and Limitation

In classic libMesh-MOOSE single-element thermal expansion tests (e.g. `test/tests/TempDepCTE/TempDepCTE.i` and `test/tests/thermal_expansion/cryspTry.i`), scalar displacement components are constrained with **symmetry/roller BCs**:

- $u_x = 0$ on `left` ($x = 0$)
- $u_y = 0$ on `bottom` ($y = 0$)
- $u_z = 0$ on `back` ($z = 0$)
- traction-free on `right`, `top`, `front`

Those BCs eliminate all 6 rigid-body modes and yield exact, stress-free, uniform thermal expansion $\mathbf{u}(\mathbf{x}, T) = \alpha(T)(T - T_{\mathrm{ref}})\,\mathbf{x}$.

However, in standard MOOSE-MFEM (with `displacement` on an $H^1$ `MFEMVectorFESpace`):

- `MFEMVectorDirichletBC` constrains **all 3 components** on the specified boundary face (applying it on `left`, `bottom`, and `back` would lock those faces and prevent free expansion).
- `MFEMVectorNormalDirichletBC` targets $H(\mathrm{div})$ (`RT`) spaces via `ProjectBdrCoefficientNormal` rather than vector $H^1$ spaces.
- There is currently no built-in component-wise Dirichlet BC class for vector $H^1$ variables in MOOSE-MFEM or in `src/mfem/`.

To stay runnable with existing MOOSE-MFEM classes while following `cable_mechanical_thermal.i`, `thermal_expansion.i` applies:

```ini
[BCs]
  [clamped_back]
    type = MFEMVectorDirichletBC
    variable = displacement
    vector_coefficient = '0.0 0.0 0.0'
    boundary = 'back'
  []
[]
```

This removes all rigid-body modes and allows expansion along $x$, $y$, and $z$ everywhere except on the clamped plane $z = 0$. Because $u_x = u_y = 0$ is enforced on $z = 0$, the element experiences a Poisson clamping constraint near the back face, which makes the displacement depend on $\lambda(T)$ and $\mu(T)$ as well as $\alpha(T)$—testing all three `MFEMPiecewiseLinearFunction` objects simultaneously.

> **To achieve true stress-free roller BCs in MOOSE-MFEM:** add a custom essential BC class under `src/mfem/bcs/` that marks essential DOFs for a single vector component (`component = 0, 1, 2`) on an $H^1$ `VDIM` finite element space, and apply it on `left` ($0$), `bottom` ($1$), and `back` ($2$).

---

## 5. Reference Solutions (Single `HEX8` Element, $2\times2\times2$ Gauss Quadrature)

For the unit cube $[0, 1]^3$ with the piecewise-linear table above and $T(t) = 293.15 + 706.85\,t$, the expected displacement at node `(1, 1, 1)` is:

| $t$ | $T$ (K) | $\alpha(T)$ ($\mathrm{K}^{-1}$) | Clamped `back` (`thermal_expansion.i`) $(u_x, u_y, u_z)$ | Ideal roller BCs $u_x = u_y = u_z = \alpha(T)(T - T_{\mathrm{ref}})$ |
| ---: | ---: | ---: | :---: | ---: |
| 0.0 | 293.15 | `1.650e-05` | `(0.000000e+00, 0.000000e+00, 0.000000e+00)` | `0.000000e+00` |
| 0.2 | 434.52 | `1.727e-05` | `(1.520906e-03, 1.520906e-03, 3.413454e-03)` | `2.441827e-03` |
| 0.4 | 575.89 | `1.798e-05` | `(3.142971e-03, 3.142971e-03, 7.182579e-03)` | `5.083510e-03` |
| 0.6 | 717.26 | `1.859e-05` | `(4.834715e-03, 4.834715e-03, 1.126215e-02)` | `7.882636e-03` |
| 0.8 | 858.63 | `1.929e-05` | `(6.627828e-03, 6.627828e-03, 1.578727e-02)` | `1.090989e-02` |
| 1.0 | 1000.00 | `2.000e-05` | `(8.484582e-03, 8.484582e-03, 2.077635e-02)` | `1.413700e-02` |

Under the clamped-`back` BC, symmetry across the center of the front face $(0.5, 0.5, 1.0)$ also implies that at $t = 1.0$ ($T = 1000\,\mathrm{K}$), node `(0, 0, 1)` displaces by `(-8.484582e-03, -8.484582e-03, 2.077635e-02)`.

---

## 6. Solver, Outputs, and Running the Test

- **Solver:** `MFEMHyprePCG` preconditioned with `MFEMHypreBoomerAMG` (`vector_treatment = by_component`), `l_tol = 1e-12`, `l_max_its = 1000`, matching `cable_mechanical_thermal.i`.
- **Outputs:**
  - `OutputData/ParaViewDataCollection` (`MFEMParaViewDataCollection`, ASCII VTK) containing `displacement`, `disp_x`, `disp_y`, `disp_z`, `temperature`, `alpha_out`, `lambda_out`, and `mu_out`.
  - `OutputData/thermal_expansion_edge_disp_{x,y,z}_*.csv` (`MFEMVariableLineValueSampler`) sampled along the edge from `(1, 1, 0)` to `(1, 1, 1)` (`num_points = 11`).

To run the test (with your MOOSE-MFEM environment activated):

```bash
cd test/tests/MFEMThermalExpansion
../../../c_pfor_am-opt -i thermal_expansion.i
```
