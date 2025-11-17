//==================================================================
// Task V: Analysis of Jacobi solver behavior for different alpha
// Test system: Tridiagonal matrix with parameter alpha
//
// Matrix structure:
//   [ α  -1   0 ]
//   [-1   α  -1 ]
//   [ 0  -1   α ]
//
// RHS: b = [α-1, α-2, α-1] (exact solution x = [1, 1, 1])
//
// Key question: How does alpha affect diagonal dominance and convergence?
//==================================================================

#include "project1_iterative.h"
#include <iostream>
#include <iomanip>
#include <vector>

using namespace BasicDenseLinearAlgebra;

void test_jacobi_with_alpha(double alpha)
{
  std::cout << "\n========================================\n";
  std::cout << "Testing alpha = " << alpha << "\n";
  std::cout << "========================================\n";

  unsigned n = 3;
  SquareDoubleMatrix A(n);
  DoubleVector b(n);

  // ============================================================
  // Build tridiagonal system with parameter alpha
  // ============================================================
  for (unsigned i = 0; i < n; i++)
  {
    for (unsigned j = 0; j < n; j++)
    {
      if (i == j)
      {
        A(i, j) = alpha;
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
  }

  b[0] = alpha - 1.0;
  for (unsigned i = 1; i < n - 1; i++)
  {
    b[i] = alpha - 2.0;
  }
  b[n - 1] = alpha - 1.0;

  // ============================================================
  // Check diagonal dominance
  // Strictly dominant: |a_ii| > Σ_{j≠i} |a_ij|
  // Weakly dominant: |a_ii| = Σ_{j≠i} |a_ij|
  // Not dominant: |a_ii| < Σ_{j≠i} |a_ij|
  // ============================================================
  std::cout << "Diagonal dominance check:\n";
  bool is_diagonally_dominant = true;
  for (unsigned i = 0; i < n; i++)
  {
    double diag = std::fabs(A(i, i));
    double off_diag_sum = 0.0;
    for (unsigned j = 0; j < n; j++)
    {
      if (i != j)
      {
        off_diag_sum += std::fabs(A(i, j));
      }
    }
    std::cout << "  Row " << i << ": |a_" << i << i << "| = " << diag
              << ", Sum|a_" << i << "j| (j!=" << i << ") = " << off_diag_sum;
    if (diag > off_diag_sum)
    {
      std::cout << " [Strictly dominant]\n";
    }
    else if (diag == off_diag_sum)
    {
      std::cout << " [Weakly dominant]\n";
      is_diagonally_dominant = false;
    }
    else
    {
      std::cout << " [Not dominant]\n";
      is_diagonally_dominant = false;
    }
  }

  if (is_diagonally_dominant)
  {
    std::cout << "Matrix is strictly diagonally dominant, Jacobi should converge.\n";
  }
  else
  {
    std::cout << "Matrix is not strictly diagonally dominant, Jacobi may not converge.\n";
  }

  // ============================================================
  // Test Jacobi solver convergence
  // ============================================================
  try
  {
    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
    LinearSolver* solver_pt = iter_solver_pt;

    std::cout << "\nUsing Jacobi solver...\n";
    std::cout << "Tolerance: " << std::scientific << iter_solver_pt->tol() << "\n";
    std::cout << "Max iterations: " << iter_solver_pt->max_iter() << "\n";

    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "\nJacobi solver converged!\n";
    std::cout << "Solution vector:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x[i] << "\n";
    }

    double error = max_error(A, b, x);
    std::cout << "Max residual: " << std::scientific << error << "\n";

    delete solver_pt;
  }
  catch (const IterativeSolverOutOfIterationsError& e)
  {
    std::cout << "\nJacobi solver did not converge: " << e.what() << "\n";
  }
  catch (const std::exception& e)
  {
    std::cout << "\nError occurred: " << e.what() << "\n";
  }

  // ============================================================
  // Use LU solver as reference (always converges for non-singular)
  // ============================================================
  std::cout << "\nUsing LU solver (reference solution)...\n";
  try
  {
    LinearSolver* lu_solver_pt = new LUSolver;
    DoubleVector x_lu = lu_solver_pt->solve(A, b);

    std::cout << "LU solver solution:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x_lu[i] << "\n";
    }

    double error_lu = max_error(A, b, x_lu);
    std::cout << "Max residual: " << std::scientific << error_lu << "\n";

    delete lu_solver_pt;
  }
  catch (const std::exception& e)
  {
    std::cout << "LU solver error: " << e.what() << "\n";
  }
}


int main()
{
  std::cout << "========================================\n";
  std::cout << "Task V: Jacobi Solver Behavior Analysis\n";
  std::cout << "========================================\n";

  std::vector<double> alpha_values = {2.5, 2.0, 1.9, 1.1, 0.01};

  for (double alpha : alpha_values)
  {
    test_jacobi_with_alpha(alpha);
  }

  std::cout << "\n========================================\n";
  std::cout << "Summary\n";
  std::cout << "========================================\n";
  std::cout << "1. alpha = 2.5: Strictly dominant, Jacobi converges\n";
  std::cout << "2. alpha = 2.0: Weakly dominant, Jacobi may converge slowly\n";
  std::cout << "3. alpha = 1.9: Not dominant, but Jacobi still converges!\n";
  std::cout << "4. alpha = 1.1: Not dominant, Jacobi diverges\n";
  std::cout << "5. alpha = 0.01: Diagonal << off-diagonal, severe divergence\n";
  std::cout << "========================================\n";

  return 0;
}
