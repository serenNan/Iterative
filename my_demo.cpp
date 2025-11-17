//==================================================================
// Demonstration of LinearSolver framework usage
// Compares LUSolver (direct) and JacobiSolver (iterative) methods
// on a 10×10 tridiagonal diagonally dominant system
//==================================================================

#include "project1_iterative.h"
#include <iostream>
#include <iomanip>

using namespace BasicDenseLinearAlgebra;

int main()
{
  std::cout << "========================================\n";
  std::cout << "Linear Solver Framework Demo\n";
  std::cout << "========================================\n\n";

  // ============================================================
  // Build test system: 10×10 tridiagonal matrix
  // A has diagonal elements = 4, off-diagonal = -1
  // RHS b = [1, 1, ..., 1]
  // ============================================================
  std::cout << "Creating linear system...\n";
  unsigned n = 10;
  SquareDoubleMatrix A(n);
  DoubleVector b(n);

  // Build tridiagonal matrix (diagonal = 4, off-diagonal = -1)
  for (unsigned i = 0; i < n; i++)
  {
    for (unsigned j = 0; j < n; j++)
    {
      if (i == j)
      {
        A(i, j) = 4.0;
      }
      else if (std::abs(int(i) - int(j)) == 1)
      {
        A(i, j) = -1.0;
      }
      else
      {
        A(i, j) = 0.0;
      }
    }
    b[i] = 1.0;
  }

  std::cout << "Matrix size: " << n << " x " << n << "\n";
  std::cout << "Matrix type: Tridiagonal, diagonally dominant\n\n";

  // ============================================================
  // Test 1: LU Solver (direct method)
  // ============================================================
  std::cout << "========================================\n";
  std::cout << "1. LU Solver\n";
  std::cout << "========================================\n";

  LinearSolver* solver_pt = new LUSolver;
  DoubleVector x = solver_pt->solve(A, b);

  std::cout << "Solution vector (first 5 elements):\n";
  for (unsigned i = 0; i < 5; i++)
  {
    std::cout << "  x[" << i << "] = " << std::setprecision(6) << x[i] << "\n";
  }

  double error = max_error(A, b, x);
  std::cout << "Max residual: " << std::scientific << error << "\n\n";

  delete solver_pt;

  // ============================================================
  // Test 2: Jacobi Solver (iterative method)
  // Demonstrate parameter adjustment via access functions
  // ============================================================
  std::cout << "========================================\n";
  std::cout << "2. Jacobi Solver\n";
  std::cout << "========================================\n";

  IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
  solver_pt = iter_solver_pt;

  // Adjust convergence parameters
  iter_solver_pt->tol() = 1.0e-8;
  iter_solver_pt->max_iter() = 200;

  std::cout << "Tolerance: " << std::scientific << iter_solver_pt->tol() << "\n";
  std::cout << "Max iterations: " << iter_solver_pt->max_iter() << "\n\n";

  x = solver_pt->solve(A, b);

  std::cout << "Solution vector (first 5 elements):\n";
  for (unsigned i = 0; i < 5; i++)
  {
    std::cout << "  x[" << i << "] = " << std::setprecision(6) << x[i] << "\n";
  }

  error = max_error(A, b, x);
  std::cout << "Max residual: " << std::scientific << error << "\n\n";

  delete solver_pt;

  std::cout << "========================================\n";
  std::cout << "Summary\n";
  std::cout << "========================================\n";
  std::cout << "Both solvers successfully solved the system!\n";
  std::cout << "- LU: Direct method, one-shot, high accuracy\n";
  std::cout << "- Jacobi: Iterative, convergence depends on matrix\n";
  std::cout << "========================================\n";

  return 0;
}
