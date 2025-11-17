#ifndef PROJECT1_ITERATIVE_H
#define PROJECT1_ITERATIVE_H

#include "dense_linear_algebra.h"
#include <cmath>
#include <stdexcept>
#include <string>

using namespace BasicDenseLinearAlgebra;


//===================================================
// LinearSolver: Abstract base class for all linear solvers
// Defines common interface via pure virtual solve() method
//===================================================
class LinearSolver
{
public:
  virtual ~LinearSolver() {}

  // Solve the linear system Ax = b
  // Returns solution vector x
  virtual DoubleVector solve(const SquareDoubleMatrix& A,
                            const DoubleVector& b) = 0;
};


//===================================================
// LUSolver: Direct solver using LU decomposition with partial pivoting
// Requirements: Matrix A must be non-singular
// Throws: LinearSolverError if matrix is singular (zero pivot encountered)
//===================================================
class LUSolver : public LinearSolver
{
public:
  LUSolver() {}
  ~LUSolver() {}

  // Solve Ax = b using LU decomposition
  DoubleVector solve(const SquareDoubleMatrix& A,
                    const DoubleVector& b);

private:
  // Perform LU factorization with partial pivoting
  void factorise(const SquareDoubleMatrix& matrix);

  // Solve LU x = b via forward and back substitution
  DoubleVector backsub(const DoubleVector& rhs);

  std::vector<unsigned> Index;      // Row permutation indices from pivoting
  std::vector<double> LU_factors;   // Combined L and U factors (flat storage)
};


//===================================================
// IterativeSolverOutOfIterationsError
// Exception thrown when iterative solver fails to converge
// within specified maximum number of iterations
//===================================================
class IterativeSolverOutOfIterationsError : public LinearSolverError
{
public:
  IterativeSolverOutOfIterationsError() :
    LinearSolverError("Iterative solver failed to converge within maximum iterations!")
    {}

  IterativeSolverOutOfIterationsError(std::string msg) :
    LinearSolverError(msg.c_str())
    {}
};


//===================================================
// IterativeLinearSolver: Base class for iterative methods
// Adds convergence tolerance and maximum iteration parameters
// Default values: tol = 1e-10, max_iter = 100
//===================================================
class IterativeLinearSolver : public LinearSolver
{
public:
  IterativeLinearSolver() : Tol(1.0e-10), Max_iter(100) {}
  virtual ~IterativeLinearSolver() {}

  // Access functions for parameters
  double& tol() { return Tol; }
  unsigned& max_iter() { return Max_iter; }

  // Pure virtual solve method (implemented by derived classes)
  virtual DoubleVector solve(const SquareDoubleMatrix& A,
                            const DoubleVector& b) = 0;

protected:
  double Tol;         // Convergence tolerance
  unsigned Max_iter;  // Maximum number of iterations
};


//===================================================
// JacobiSolver: Iterative solver using Jacobi iteration
// Algorithm: x^{n+1} = D^{-1}(b - (L+U)x^n)
// Requirements: Diagonal elements must be non-zero
// Works best for strictly diagonally dominant matrices
// Convergence criterion: max_i |x^{n+1}_i - x^n_i| < tol
//===================================================
class JacobiSolver : public IterativeLinearSolver
{
public:
  JacobiSolver() {}
  ~JacobiSolver() {}

  // Solve Ax = b using Jacobi iteration
  DoubleVector solve(const SquareDoubleMatrix& A,
                    const DoubleVector& b);
};


//========================================================
// LUSolver implementation
//========================================================

DoubleVector LUSolver::solve(const SquareDoubleMatrix& A,
                              const DoubleVector& b)
{
  factorise(A);                    // Compute LU factors with pivoting
  DoubleVector result = backsub(b); // Solve via substitution
  return result;
}


void LUSolver::factorise(const SquareDoubleMatrix& matrix)
{
  const unsigned n = matrix.n();

  // Allocate storage for LU factors and permutation indices
  LU_factors.resize(n*n, 0.0);
  Index.resize(n, 0);

  // Copy matrix entries into flat storage
  unsigned count = 0;
  for (unsigned i = 0; i < n; i++)
  {
    for (unsigned j = 0; j < n; j++)
    {
      LU_factors[count] = matrix(i, j);
      ++count;
    }
  }

  // LU decomposition with partial pivoting
  for (unsigned j = 0; j < n; j++)
  {
    unsigned imax = 0;

    // Update elements above diagonal (U part)
    for (unsigned i = 0; i < j; i++)
    {
      double sum = LU_factors[n * i + j];
      for (unsigned k = 0; k < i; k++)
      {
        sum -= LU_factors[n * i + k] * LU_factors[n * k + j];
      }
      LU_factors[n * i + j] = sum;
    }

    double largest_entry = 0.0;

    // Update elements on and below diagonal (L part)
    // Search for pivot element
    for (unsigned i = j; i < n; i++)
    {
      double sum = LU_factors[n * i + j];
      for (unsigned k = 0; k < j; k++)
      {
        sum -= LU_factors[n * i + k] * LU_factors[n * k + j];
      }
      LU_factors[n * i + j] = sum;

      // Track largest element for pivoting
      double tmp = std::fabs(sum);
      if (tmp >= largest_entry)
      {
        largest_entry = tmp;
        imax = i;
      }
    }

    // Perform row interchange if needed
    if (j != imax)
    {
      for (unsigned k = 0; k < n; k++)
      {
        double tmp = LU_factors[n * imax + k];
        LU_factors[n * imax + k] = LU_factors[n * j + k];
        LU_factors[n * j + k] = tmp;
      }
    }

    // Store permutation
    Index[j] = imax;

    // Scale elements below diagonal by pivot
    if (j != n - 1)
    {
      double pivot = LU_factors[n * j + j];

      // Check for singular matrix (zero pivot)
      if (pivot == 0.0)
      {
        std::string error_message =
          "Singular matrix: zero pivot in row " + std::to_string(j);
        throw LinearSolverError(error_message.c_str());
      }

      double tmp = 1.0 / pivot;
      for (unsigned i = j + 1; i < n; i++)
      {
        LU_factors[n * i + j] *= tmp;
      }
    }
  }
}


DoubleVector LUSolver::backsub(const DoubleVector& rhs)
{
  const unsigned n = rhs.n();
  DoubleVector result(n);

  // Copy RHS into result vector
  for (unsigned i = 0; i < n; ++i)
  {
    result[i] = rhs[i];
  }

  // Forward substitution: Solve L y = b (with permutation)
  unsigned k = 0;
  for (unsigned i = 0; i < n; i++)
  {
    unsigned ip = Index[i];
    double sum = result[ip];
    result[ip] = result[i];

    if (k != 0)
    {
      for (unsigned j = k - 1; j < i; j++)
      {
        sum -= LU_factors[n * i + j] * result[j];
      }
    }
    else if (sum != 0.0)
    {
      k = i + 1;
    }
    result[i] = sum;
  }

  // Back substitution: Solve U x = y
  for (int i = n - 1; i >= 0; i--)
  {
    double sum = result[i];
    for (unsigned j = i + 1; j < n; j++)
    {
      sum -= LU_factors[n * i + j] * result[j];
    }
    result[i] = sum / LU_factors[n * i + i];
  }

  return result;
}


//========================================================
// JacobiSolver implementation
//========================================================

DoubleVector JacobiSolver::solve(const SquareDoubleMatrix& A,
                                  const DoubleVector& b)
{
  const unsigned n = A.n();

  // Check dimension compatibility
  if (b.n() != n)
  {
    throw LinearSolverError("Matrix and vector dimensions do not match!");
  }

  // Check for zero diagonal elements (required for Jacobi)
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

  // Initialize iteration vectors
  DoubleVector x_old(n);  // x^n (initialized to zero)
  DoubleVector x_new(n);  // x^{n+1}

  unsigned iter = 0;
  bool converged = false;
  double max_diff = 0.0;

  // Jacobi iteration loop
  while (iter < Max_iter && !converged)
  {
    // Compute x^{n+1}_i = (b_i - Σ_{j≠i} a_ij x^n_j) / a_ii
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

    // Check convergence: max_i |x^{n+1}_i - x^n_i| < tol
    max_diff = 0.0;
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

    // Update x^n = x^{n+1} for next iteration
    for (unsigned i = 0; i < n; i++)
    {
      x_old[i] = x_new[i];
    }

    iter++;
  }

  // Throw exception if not converged within max_iter
  if (!converged)
  {
    std::string error_message =
      "Jacobi solver failed to converge within " +
      std::to_string(Max_iter) + " iterations. Maximum change: " +
      std::to_string(max_diff) + ", tolerance: " + std::to_string(Tol);
    throw IterativeSolverOutOfIterationsError(error_message);
  }

  return x_new;
}


#endif // PROJECT1_ITERATIVE_H
