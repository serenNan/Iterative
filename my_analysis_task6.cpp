//==================================================================
// Task VI: Performance comparison of LU vs Jacobi solvers
//
// Test matrix: Tridiagonal with parameter alpha
// Varying parameters:
//   - Matrix size n: 10, 20, 50, 100, 200, 500
//   - Alpha values: 4.0, 3.0, 2.1, 2.05
//
// Complexity analysis:
//   - LU solver: O(n³)
//   - Jacobi solver: O(n² × N_iter)
//
// Output: performance_results.txt with timing and iteration data
//==================================================================

#include "project1_iterative.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <vector>
#include <fstream>

using namespace BasicDenseLinearAlgebra;

// Data structure to store performance metrics
struct PerformanceResult
{
  unsigned n;
  double alpha;
  double lu_time;
  double jacobi_time;
  unsigned jacobi_iters;
  bool jacobi_converged;
  double lu_error;
  double jacobi_error;
};

// ============================================================
// Build tridiagonal test system with parameter alpha
// Matrix: diagonal = alpha, off-diagonal = -1
// RHS: b = [α-1, α-2, ..., α-2, α-1] (exact solution x = [1,1,...,1])
// ============================================================
void build_tridiagonal_system(double alpha, unsigned n,
                               SquareDoubleMatrix& A, DoubleVector& b)
{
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
}

// ============================================================
// Performance test function
// Runs both LU and Jacobi solvers, measures timing and accuracy
// ============================================================
PerformanceResult test_performance(double alpha, unsigned n)
{
  PerformanceResult result;
  result.n = n;
  result.alpha = alpha;
  result.jacobi_converged = false;
  result.jacobi_iters = 0;
  result.lu_time = 0.0;
  result.jacobi_time = 0.0;
  result.lu_error = 0.0;
  result.jacobi_error = 0.0;

  SquareDoubleMatrix A(n);
  DoubleVector b(n);
  build_tridiagonal_system(alpha, n, A, b);

  // ============================================================
  // Test LU solver with timing
  // ============================================================
  try
  {
    LinearSolver* lu_solver = new LUSolver;

    auto start = std::chrono::high_resolution_clock::now();
    DoubleVector x_lu = lu_solver->solve(A, b);
    auto end = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double, std::milli> elapsed = end - start;
    result.lu_time = elapsed.count();
    result.lu_error = max_error(A, b, x_lu);

    delete lu_solver;
  }
  catch (const std::exception& e)
  {
    std::cout << "LU error (n=" << n << ", alpha=" << alpha << "): " << e.what() << "\n";
    result.lu_time = -1.0;
  }

  // ============================================================
  // Test Jacobi solver with iteration counter
  // Custom derived class to track number of iterations
  // ============================================================
  try
  {
    class JacobiSolverWithCounter : public JacobiSolver
    {
    public:
      unsigned iteration_count;

      JacobiSolverWithCounter() : iteration_count(0) {}

      DoubleVector solve(const SquareDoubleMatrix& A, const DoubleVector& b)
      {
        const unsigned n = A.n();

        if (b.n() != n)
        {
          throw LinearSolverError("Matrix and vector dimensions do not match!");
        }

        for (unsigned i = 0; i < n; i++)
        {
          if (A(i, i) == 0.0)
          {
            std::string error_message =
              "Jacobi solver cannot proceed: zero diagonal element at position " +
              std::to_string(i);
            throw LinearSolverError(error_message);
          }
        }

        DoubleVector x_old(n);
        DoubleVector x_new(n);

        iteration_count = 0;
        bool converged = false;

        while (iteration_count < Max_iter && !converged)
        {
          for (unsigned i = 0; i < n; i++)
          {
            double sum = b[i];
            for (unsigned j = 0; j < n; j++)
            {
              if (j != i)
              {
                sum -= A(i, j) * x_old[j];
              }
            }
            x_new[i] = sum / A(i, i);
          }

          double max_diff = 0.0;
          for (unsigned i = 0; i < n; i++)
          {
            double diff = std::fabs(x_new[i] - x_old[i]);
            if (diff > max_diff)
            {
              max_diff = diff;
            }
          }

          if (max_diff < Tol)
          {
            converged = true;
          }

          for (unsigned i = 0; i < n; i++)
          {
            x_old[i] = x_new[i];
          }

          iteration_count++;
        }

        if (!converged)
        {
          std::string error_message =
            "Jacobi solver failed to converge within " +
            std::to_string(Max_iter) + " iterations.";
          throw IterativeSolverOutOfIterationsError(error_message);
        }

        return x_new;
      }
    };

    JacobiSolverWithCounter* jacobi_solver = new JacobiSolverWithCounter;
    jacobi_solver->max_iter() = 10000;

    auto start = std::chrono::high_resolution_clock::now();
    DoubleVector x_jacobi = jacobi_solver->solve(A, b);
    auto end = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double, std::milli> elapsed = end - start;
    result.jacobi_time = elapsed.count();
    result.jacobi_error = max_error(A, b, x_jacobi);
    result.jacobi_converged = true;
    result.jacobi_iters = jacobi_solver->iteration_count;

    delete jacobi_solver;
  }
  catch (const IterativeSolverOutOfIterationsError& e)
  {
    result.jacobi_converged = false;
    result.jacobi_time = -1.0;
  }
  catch (const std::exception& e)
  {
    std::cout << "Jacobi error (n=" << n << ", alpha=" << alpha << "): " << e.what() << "\n";
    result.jacobi_time = -1.0;
  }

  return result;
}


int main()
{
  std::cout << "========================================\n";
  std::cout << "Task VI: Performance Analysis\n";
  std::cout << "========================================\n";

  std::vector<double> alpha_values = {4.0, 3.0, 2.1, 2.05};
  std::vector<unsigned> n_values = {10, 20, 50, 100, 200, 500};
  std::vector<PerformanceResult> all_results;

  for (double alpha : alpha_values)
  {
    std::cout << "\n========================================\n";
    std::cout << "Testing alpha = " << alpha << "\n";
    std::cout << "========================================\n";

    for (unsigned n : n_values)
    {
      std::cout << "n = " << std::setw(4) << n << " ... ";
      std::cout.flush();

      PerformanceResult result = test_performance(alpha, n);
      all_results.push_back(result);

      std::cout << "LU: " << std::setw(8) << std::fixed << std::setprecision(2)
                << result.lu_time << " ms, ";

      if (result.jacobi_converged)
      {
        std::cout << "Jacobi: " << std::setw(8) << result.jacobi_time << " ms ("
                  << result.jacobi_iters << " iters)";
      }
      else
      {
        std::cout << "Jacobi: Did not converge";
      }
      std::cout << "\n";
    }
  }

  // Save results to file
  std::ofstream outfile("performance_results.txt");
  outfile << "# Performance Analysis Results\n";
  outfile << "# n\talpha\tLU_time(ms)\tJacobi_time(ms)\tJacobi_iters\tJacobi_converged\tLU_error\tJacobi_error\n";

  for (const auto& result : all_results)
  {
    outfile << result.n << "\t"
            << result.alpha << "\t"
            << result.lu_time << "\t"
            << result.jacobi_time << "\t"
            << result.jacobi_iters << "\t"
            << (result.jacobi_converged ? 1 : 0) << "\t"
            << std::scientific << result.lu_error << "\t"
            << result.jacobi_error << "\n";
  }
  outfile.close();

  std::cout << "\nResults saved to performance_results.txt\n";

  std::cout << "\n========================================\n";
  std::cout << "Performance Summary\n";
  std::cout << "========================================\n";
  std::cout << "\nTheoretical complexity:\n";
  std::cout << "  LU solver: O(n^3)\n";
  std::cout << "  Jacobi solver: O(n^2 * N_iter)\n";
  std::cout << "\nObservations:\n";
  std::cout << "1. LU time scales as n^3\n";
  std::cout << "2. Jacobi time depends on iteration count\n";
  std::cout << "3. As alpha approaches 2, Jacobi converges slower\n";
  std::cout << "4. For small problems, LU may be faster\n";
  std::cout << "5. For large problems with fast convergence, Jacobi wins\n";
  std::cout << "========================================\n";

  return 0;
}
