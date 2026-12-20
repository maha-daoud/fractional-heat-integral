
# Fractional Heat Equation — Integral Fractional Laplacian

In this repository, we present numerical simulations of a forced fractional heat equation involving the integral Dirichlet fractional Laplacian on the unit disk.

The objective is to investigate the influence of the fractional order on the evolution of the solution towards its stationary state. 

The numerical methods are implemented in Python, MATLAB and C++.

## Mathematical Model

We consider the following fractional diffusion problem:

```math
\begin{cases}
\displaystyle\frac{\partial u}{\partial t}
+(-\Delta)^s u=1,
& \text{in }(0,T)\times\Omega,\\
u=0,
& \text{in }(0,T)\times(\mathbb{R}^2\setminus\Omega),\\
u(0,x)=0,
& \text{in }\Omega.
\end{cases}
```

where

```math
\Omega=\{x\in\mathbb{R}^2:\ |x|<1\},
\quad 0 < s < 1.
```

For comparison, we also consider the classical heat equation corresponding to s = 1, with homogeneous Dirichlet boundary conditions.

## Fractional Operator

The integral fractional Laplacian is defined by

```math
(-\Delta)^s u(x)
=C_{2,s}\,\mathrm{P.V.}
\int_{\mathbb{R}^2}
\frac{u(x)-u(y)}{|x-y|^{2+2s}}\,dy,
```

where

```math
C_{2,s}
=\frac{4^s s\Gamma(1+s)}
{\pi\Gamma(1-s)}.
```

The homogeneous exterior Dirichlet condition is imposed by extending the solution by zero outside the computational domain.

## Weak Formulation

The bilinear form associated with the integral fractional Laplacian is

```math
a_s(u,v)=
\frac{C_{2,s}}{2}
\int_{\mathbb{R}^2}
\int_{\mathbb{R}^2}
\frac{(u(x)-u(y))(v(x)-v(y))}
{|x-y|^{2+2s}}\,dx\,dy.
```

## Numerical Method

The numerical approximation combines:

- Continuous piecewise-linear (P1) finite elements.
- Radial reduction exploiting the symmetry of the problem.
- A graded radial mesh refined near the boundary.
- Gaussian quadrature and treatment of the singular kernel.
- An implicit Euler scheme for time discretization.

The fully discrete system reads

```math
(M+\Delta t A_s)U^{n+1}
=MU^n+\Delta t F,
```

where M is the mass matrix, A_s is the stiffness matrix associated with the fractional operator, and F is the load vector.

The two-dimensional solutions are reconstructed from the radial finite element approximations.

### Simulation Parameters

| Parameter | Value |
|---|---|
| Domain | Unit disk |
| Boundary conditions | Homogeneous exterior Dirichlet |
| Source term | f = 1 |
| Initial condition | u₀ = 0 |
| Fractional orders | 0.2, 0.4, 0.6, 0.8, 1.0 |
| Radial mesh | 64 elements |
| Time step | 0.0025 |
| Final time | T = 5 |

## Numerical Results

### Spatio-Temporal Evolution

![Fractional diffusion](results/forced_diffusion_3d.gif)

Evolution of the approximate solutions for different fractional orders, using a common vertical and color scale.

### Comparison of Solution Profiles

![Solution profiles](results/forced_diffusion_profiles.gif)

Comparison of the solution profiles along y = 0, illustrating the influence of the fractional order on the solution amplitude and spatial behavior.

### Normalized Solutions

![Normalized solutions](results/forced_diffusion_3d_normalized.gif)

The solutions are normalized by their respective exact stationary values at the center of the disk, allowing a comparison of their relative evolution towards equilibrium.


## Numerical Validation

The exact stationary solution is given by

```math
u_{\infty,s}(x)
=\frac{(1-|x|^2)^s}
{4^s\Gamma(1+s)^2},
\qquad x\in\Omega.
```

This analytical solution provides a reference for assessing the accuracy of the stationary finite element approximations.

The validation includes:

- Recovery of the zero initial condition.
- Numerical positivity.
- Evolution of the solution towards equilibrium.
- Comparison with the nodal interpolant of the exact stationary solution in the discrete mass norm.

Numerical diagnostics are available in
[validation.txt](results/validation.txt).

### Python/C++ Cross-Validation

The Python and C++ implementations have been independently tested for all five fractional orders.

The numerical solutions were compared at all 65 radial nodes and 2001 time samples. The maximum absolute difference between the two implementations is approximately 2 × 10⁻¹³.

Detailed cross-validation results are available in
[cpp_python_validation.txt](results/cpp_python_validation.txt).

## Reproducing the Simulations

### Python

Install the required libraries:

```bash
python -m pip install -r requirements.txt
```

Run the script:

```bash
python fractional_heat_integral.py
```

The finite element solver is implemented in `radial_fem.py`.

The generated figures and animations are saved in the `results` directory.

### MATLAB

Run the following command:

```matlab
fractional_heat_integral
```

The generated figures and animations are saved in the `results_matlab` directory.

### C++

A standalone C++17 implementation is provided for the assembly of the finite element matrices, Cholesky factorization and time integration.

No external C++ library is required.

Compile the code:

```bash
g++ -std=c++17 -O3 fractional_heat_integral.cpp -o fractional_heat_integral
```

Run the executable:

```bash
./fractional_heat_integral
```

The numerical solutions and validation diagnostics are exported as CSV files in the `results_cpp` directory.

To reproduce the comparison between Python and C++, run:

```bash
python compare_cpp_python.py
```

### Implementation Status

The Python and C++ implementations have been successfully executed and numerically cross-validated.

The supplied figures and animations were generated using Python.

The MATLAB implementation has not yet been executed in MATLAB.


## References

For analytical formulas involving the fractional Laplacian of power functions:

**B. Dyda.**  
[Fractional Calculus for Power Functions and Eigenvalues of the Fractional Laplacian](https://doi.org/10.2478/s13540-012-0038-8).  
*Fractional Calculus and Applied Analysis*, 15(4), 536–555, 2012.

For a general two-dimensional finite element implementation on triangular meshes:

**G. Acosta, F. M. Bersetche and J. P. Borthagaray.**  
[A Short FE Implementation for a 2D Homogeneous Dirichlet Problem of a Fractional Laplacian](https://doi.org/10.1016/j.camwa.2017.05.026).  
*Computers & Mathematics with Applications*, 74(4), 784–816, 2017.

For further details on the different realizations of the fractional Laplacian on bounded domains and their mathematical properties, see our survey:

**M. Daoud and E.-H. Laamri.**  
[Fractional Laplacians: A Short Survey](https://doi.org/10.3934/dcdss.2021027).  
*Discrete and Continuous Dynamical Systems – S*, 15(1), 95–116, 2022.

## Author

**Maha Daoud**

[Personal Website](https://sites.google.com/view/mahadaoud/) |
[Simulation Gallery](https://sites.google.com/view/mahadaoud/simulation-gallery)
