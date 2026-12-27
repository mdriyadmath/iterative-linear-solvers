# iterative-linear-solvers
Comparative implementation and convergence analysis of Jacobi and Gauss-Seidel iterative linear solvers in C and MATLAB.
Mathematical Formulation, How to Run, Results & Analysis

## Convergence Plot

![Convergence Comparison](convergence_plot.jpeg)

### Results Summary

**3x3 Validation System (`tol = 1e-6`)**
* **Jacobi:** 15 iterations | `2.3680 ms` | `(2.00000025, 1.99999987, 1.99999999)`
* **Gauss-Seidel:** 11 iterations | `2.0020 ms` | `(2.00000005, 1.99999999, 2.00000000)`

**1D Poisson System (`N = 50`, `max_iter = 1000`, `tol = 1e-6`)**
* **Jacobi:** 1000 iterations | Final Error: `9.547e-02` | `17.1290 ms`
* **Gauss-Seidel:** 1000 iterations | Final Error: `2.869e-02` | `24.3680 ms`

**Key Takeaway:** Gauss-Seidel converged faster on the 3×3 system (11 vs. 15 iterations) and achieved a lower final error on the 1D Poisson system (`2.869e-02` vs. `9.547e-02`).
### How to Run
Open `src/project.m` in MATLAB, click **Run**, and enter `max_iter = 1000`, `tolerance = 1e-6`, and `N = 50` when prompted.
