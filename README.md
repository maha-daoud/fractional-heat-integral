# Fractional Heat Equation — Integral Fractional Laplacian

In this repository, we present finite element simulations of a forced fractional heat equation on the unit disk, investigating the influence of the fractional order on the evolution towards a stationary state.

The numerical methods are implemented in Python, MATLAB and C++.

## Mathematical Model

```math
\begin{cases}
\displaystyle\frac{\partial u}{\partial t}+(-\Delta)^s u=1,
& (t,x)\in(0,T)\times\Omega,\\
u(t,x)=0, & (t,x)\in(0,T)\times(\mathbb{R}^2\setminus\Omega),\\
u(0,x)=0, & x\in\Omega.
\end{cases}
```

The computational domain is the unit disk

```math
\Omega=\{x\in\mathbb{R}^2:\ |x|<1\}.
```

The nonlocal model is considered for $0<s<1$. For comparison, the case $s=1$ is treated separately using the classical negative Laplacian with homogeneous Dirichlet boundary conditions.

## Fractional Operator

For $0<s<1$, the integral fractional Laplacian is defined by

```math
(-\Delta)^s u(x)=C_{2,s}\,\mathrm{P.V.}
\int_{\mathbb{R}^2}\frac{u(x)-u(y)}{|x-y|^{2+2s}}\,dy,
\qquad
C_{2,s}=\frac{4^s s\Gamma(1+s)}{\pi\Gamma(1-s)}.
```

The homogeneous exterior Dirichlet condition is imposed by extending the finite element functions by zero outside the disk. In particular, interactions with the exterior are included in the stiffness matrix.

## Weak Formulation

The bilinear form associated with the operator is

```math
a_s(u,v)=\frac{C_{2,s}}{2}
\int_{\mathbb{R}^2}\int_{\mathbb{R}^2}
\frac{(u(x)-u(y))(v(x)-v(y))}{|x-y|^{2+2s}}\,dx\,dy.
```

## Numerical Method

- Spatial discretization: continuous piecewise-linear (P1) finite elements on a radial mesh graded towards the boundary.
- Angular integration: the radial form of the nonlocal kernel is evaluated using a hypergeometric function.
- Quadrature: 16-point Gauss–Legendre quadrature and transformations for singular element interactions.
- Time discretization: backward Euler.
- Linear algebra: Cholesky factorization reused at each time step.

The fully discrete system reads

```math
(M+\Delta t A_s)U^{n+1}=MU^n+\Delta t F,
\qquad U^0=0.
```

Here M is the mass matrix, A_s is the stiffness matrix and F is the load vector. Radial symmetry reduces the spatial discretization to one dimension; the displayed surfaces are reconstructed from radial finite element solutions. No two-dimensional triangular mesh is used for these simulations.

For $s=1$, the standard radial Dirichlet stiffness matrix is assembled instead of the integral stiffness matrix.

### Simulation Parameters

| Parameter | Value |
|---|---|
| Domain | Unit disk |
| Boundary conditions | Homogeneous exterior Dirichlet (local Dirichlet at s = 1) |
| Source term | f = 1 |
| Initial condition | u₀ = 0 |
| Fractional orders | 0.2, 0.4, 0.6, 0.8, 1.0 |
| Radial mesh | 64 P1 elements |
| Time step | 0.0025 |
| Final time | T = 5 |

## Numerical Results

### Spatio-Temporal Evolution

![Fractional diffusion](results/forced_diffusion_3d.gif)

Evolution of the approximate solutions on a common vertical and color scale.

### Comparison of Solution Profiles

![Solution profiles](results/forced_diffusion_profiles.gif)

Comparison of the solution profiles along y = 0, highlighting the effect of the fractional order on the amplitude and spatial behavior of the solution.

### Normalized Solutions

![Normalized solutions](results/forced_diffusion_3d_normalized.gif)

The solutions are divided by their respective exact stationary central values to illustrate their relative progress towards equilibrium. This is not a comparison of absolute amplitudes.

The animations use nonuniform physical time samples to make the initial transient easier to see; the numerical time step remains uniform.

## Numerical Validation

The exact stationary solution is

```math
u_{\infty,s}(x)=\frac{(1-|x|^2)^s}{4^s\Gamma(1+s)^2},
\qquad x\in\Omega.
```

For $s=1$ this reduces to the classical stationary solution $(1-|x|^2)/4$.

The stationary numerical solution is compared with the nodal interpolant of this exact solution in the discrete mass norm. This diagnostic is not a full continuum L² error or a spatial convergence study. The value at t = 5 is a finite-time approximation, not necessarily the exact equilibrium.

The Python and C++ implementations were independently executed for all five orders. Their solutions were compared at every one of the 2001 time samples and all 65 radial nodes. The maximum absolute transient difference was below 2.0 × 10⁻¹³.

- [Stationary and transient diagnostics](results/validation.txt)
- [Python/C++ cross-validation](results/cpp_python_validation.txt)

## Reproducing the Simulations

### Python

Install the dependencies:

```bash
python -m pip install -r requirements.txt
```

Run the simulation and visualization script:

```bash
python fractional_heat_integral.py
```

The radial solver is implemented in `radial_fem.py`. The generated GIFs, PNG figures and validation data are saved in `results/`.

### MATLAB

From the repository folder in MATLAB, run:

```matlab
fractional_heat_integral
```

The script assembles the radial finite element matrices and generates the figures and animations in `results_matlab/`. A recent MATLAB release with `tiledlayout` and `clim` is required. The MATLAB implementation has not yet been executed in MATLAB.

### C++

The standalone C++17 implementation assembles the mass and stiffness matrices, applies Cholesky factorization, performs implicit Euler integration and exports the radial numerical solutions as CSV files. No third-party C++ library is required.

Compile and run from the repository folder:

```bash
g++ -std=c++17 -O3 fractional_heat_integral.cpp -o fractional_heat_integral
./fractional_heat_integral
```

On Windows with a configured GNU C++ compiler, use `fractional_heat_integral.exe` as the executable name.

The CSV files are saved in `results_cpp/`, including the radial grid, transient nodal solutions, stationary solutions and validation diagnostics. The visualizations included in this repository are generated by the Python implementation.

To reproduce the cross-language comparison after running C++:

```bash
python compare_cpp_python.py
```

All implementations are configured for the five orders in the parameter table. The C++ and MATLAB hypergeometric continuation routines used here require noninteger continuation exponents; extending them to arbitrary orders, such as s = 0.5, requires additional treatment.

## References

For the analytical stationary solution:

**B. Dyda.**  
[Fractional Calculus for Power Functions and Eigenvalues of the Fractional Laplacian](https://doi.org/10.2478/s13540-012-0038-8).  
*Fractional Calculus and Applied Analysis*, 15(4), 536–555, 2012.

For a general finite element implementation on two-dimensional triangular meshes (independent of the radial implementation used here):

**G. Acosta, F. M. Bersetche and J. P. Borthagaray.**  
[A Short FE Implementation for a 2D Homogeneous Dirichlet Problem of a Fractional Laplacian](https://doi.org/10.1016/j.camwa.2017.05.026).  
*Computers & Mathematics with Applications*, 74(4), 784–816, 2017.

For a broader overview of the different realizations of the fractional Laplacian on bounded domains and their mathematical properties, see our survey:

**M. Daoud and E.-H. Laamri.**  
[Fractional Laplacians: A Short Survey](https://doi.org/10.3934/dcdss.2021027).  
*Discrete and Continuous Dynamical Systems – S*, 15(1), 95–116, 2022.

## Author

**Maha Daoud**

[Personal Website](https://sites.google.com/view/mahadaoud/) | [Simulation Gallery](https://sites.google.com/view/mahadaoud/simulation-gallery)
