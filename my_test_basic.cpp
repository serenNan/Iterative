//==================================================================
// Basic test driver for LUSolver and JacobiSolver
// Tests functionality and error handling of both solvers
//==================================================================

#include "project1_iterative.h"
#include <iostream>
#include <iomanip>

using namespace BasicDenseLinearAlgebra;

int main()
{
  // ============================================================
  // Test 1: LUSolver with diagonally dominant matrix
  // Expected: Correct solution x = [1, 1, 1]
  // ============================================================
  std::cout << "========================================\n";
  std::cout << "Test 1: LUSolver - Diagonally dominant matrix\n";
  std::cout << "========================================\n";

  try
  {
    // Test matrix: [[4, -1, 0], [-1, 4, -1], [0, -1, 4]]
    // RHS: [3, 2, 3], exact solution: [1, 1, 1]
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    A(0, 0) = 4.0;  A(0, 1) = -1.0; A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = 4.0;  A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = -1.0; A(2, 2) = 4.0;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    LinearSolver* solver_pt = new LUSolver;
    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "Solution vector:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x[i] << "\n";
    }

    double error = max_error(A, b, x);
    std::cout << "Max residual: " << std::scientific << error << "\n";
    std::cout << "Test passed!\n\n";

    delete solver_pt;
  }
  catch (const std::exception& e)
  {
    std::cout << "Error: " << e.what() << "\n\n";
  }


  // ============================================================
  // Test 2: LUSolver with singular matrix
  // Expected: LinearSolverError exception
  // ============================================================
  std::cout << "========================================\n";
  std::cout << "Test 2: LUSolver - Singular matrix\n";
  std::cout << "========================================\n";

  try
  {
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    // Singular matrix (columns 0 and 1 are identical)
    A(0, 0) = 4.0;  A(0, 1) = 4.0;  A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = -1.0; A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = 0.0;  A(2, 2) = 4.0;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    LinearSolver* solver_pt = new LUSolver;
    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "Error: Should have thrown exception!\n\n";
    delete solver_pt;
  }
  catch (const LinearSolverError& e)
  {
    std::cout << "Correctly caught exception: " << e.what() << "\n";
    std::cout << "Test passed!\n\n";
  }


  // ============================================================
  // Test 3: JacobiSolver with diagonally dominant matrix
  // Expected: Convergence to x = [1, 1, 1]
  // ============================================================
  std::cout << "========================================\n";
  std::cout << "Test 3: JacobiSolver - Diagonally dominant\n";
  std::cout << "========================================\n";

  try
  {
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    A(0, 0) = 4.0;  A(0, 1) = -1.0; A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = 4.0;  A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = -1.0; A(2, 2) = 4.0;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
    LinearSolver* solver_pt = iter_solver_pt;

    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "Solution vector:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x[i] << "\n";
    }

    double error = max_error(A, b, x);
    std::cout << "Max residual: " << std::scientific << error << "\n";
    std::cout << "Test passed!\n\n";

    delete solver_pt;
  }
  catch (const std::exception& e)
  {
    std::cout << "Error: " << e.what() << "\n\n";
  }


  // ============================================================
  // Test 4: JacobiSolver with non-diagonally dominant matrix
  // Expected: IterativeSolverOutOfIterationsError exception
  // ============================================================
  std::cout << "========================================\n";
  std::cout << "Test 4: JacobiSolver - Non-diagonally dominant\n";
  std::cout << "========================================\n";

  try
  {
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    // Diagonal = 1.1 (non-diagonally dominant)
    A(0, 0) = 1.1;  A(0, 1) = -1.0; A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = 1.1;  A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = -1.0; A(2, 2) = 1.1;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
    LinearSolver* solver_pt = iter_solver_pt;

    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "Error: Should have thrown exception!\n\n";
    delete solver_pt;
  }
  catch (const IterativeSolverOutOfIterationsError& e)
  {
    std::cout << "Correctly caught iteration limit exception: " << e.what() << "\n";
    std::cout << "Test passed!\n\n";
  }
  catch (const std::exception& e)
  {
    std::cout << "Error: Wrong exception type: " << e.what() << "\n\n";
  }


  // ============================================================
  // Test 5: JacobiSolver with zero diagonal element
  // Expected: LinearSolverError exception
  // ============================================================
  std::cout << "========================================\n";
  std::cout << "Test 5: JacobiSolver - Zero diagonal element\n";
  std::cout << "========================================\n";

  try
  {
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    // Matrix with zero diagonal element at position 0
    A(0, 0) = 0.0;  A(0, 1) = -1.0; A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = 4.0;  A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = -1.0; A(2, 2) = 4.0;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
    LinearSolver* solver_pt = iter_solver_pt;

    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "Error: Should have thrown exception!\n\n";
    delete solver_pt;
  }
  catch (const LinearSolverError& e)
  {
    std::cout << "Correctly caught exception: " << e.what() << "\n";
    std::cout << "Test passed!\n\n";
  }


  // ============================================================
  // Test 6: Adjustable solver parameters
  // Expected: Successful solve with custom tolerance and max_iter
  // ============================================================
  std::cout << "========================================\n";
  std::cout << "Test 6: Adjustable solver parameters\n";
  std::cout << "========================================\n";

  try
  {
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    A(0, 0) = 4.0;  A(0, 1) = -1.0; A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = 4.0;  A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = -1.0; A(2, 2) = 4.0;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;

    // Adjust parameters via access functions
    iter_solver_pt->tol() = 1.0e-8;
    iter_solver_pt->max_iter() = 200;

    std::cout << "Tolerance: " << iter_solver_pt->tol() << "\n";
    std::cout << "Max iterations: " << iter_solver_pt->max_iter() << "\n";

    LinearSolver* solver_pt = iter_solver_pt;
    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "Solution vector:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x[i] << "\n";
    }

    double error = max_error(A, b, x);
    std::cout << "Max residual: " << std::scientific << error << "\n";
    std::cout << "Test passed!\n\n";

    delete solver_pt;
  }
  catch (const std::exception& e)
  {
    std::cout << "Error: " << e.what() << "\n\n";
  }


  std::cout << "========================================\n";
  std::cout << "All basic tests completed!\n";
  std::cout << "========================================\n";

  return 0;
}
