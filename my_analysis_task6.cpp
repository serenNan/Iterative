//==================================================================
/// 任务 VI 性能分析代码
/// 比较 LU 求解器和 Jacobi 求解器的性能
/// 测试不同矩阵大小 n 和不同 α 值
//==================================================================

#include "project1_iterative.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <vector>
#include <fstream>

using namespace BasicDenseLinearAlgebra;

// 性能测试结果结构
struct PerformanceResult
{
  unsigned n;              // 矩阵大小
  double alpha;            // α 参数
  double lu_time;          // LU 求解时间(毫秒)
  double jacobi_time;      // Jacobi 求解时间(毫秒)
  unsigned jacobi_iters;   // Jacobi 迭代次数
  bool jacobi_converged;   // Jacobi 是否收敛
  double lu_error;         // LU 求解误差
  double jacobi_error;     // Jacobi 求解误差
};

// 构造三对角测试矩阵和右端向量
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

// 性能测试函数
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

  // 构造线性系统
  SquareDoubleMatrix A(n);
  DoubleVector b(n);
  build_tridiagonal_system(alpha, n, A, b);

  // ===== 测试 LU 求解器 =====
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
    std::cout << "LU 求解器错误 (n=" << n << ", α=" << alpha << "): "
              << e.what() << "\n";
    result.lu_time = -1.0;
  }

  // ===== 测试 Jacobi 求解器 =====
  try
  {
    // 自定义 Jacobi 求解器,记录迭代次数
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
    jacobi_solver->max_iter() = 10000;  // 增加最大迭代次数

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
    std::cout << "Jacobi 求解器错误 (n=" << n << ", α=" << alpha << "): "
              << e.what() << "\n";
    result.jacobi_time = -1.0;
  }

  return result;
}


int main()
{
  std::cout << "========================================\n";
  std::cout << "任务 VI: 性能分析\n";
  std::cout << "========================================\n";

  // 测试不同的 α 值
  std::vector<double> alpha_values = {4.0, 3.0, 2.1, 2.05};

  // 测试不同的矩阵大小
  std::vector<unsigned> n_values = {10, 20, 50, 100, 200, 500};

  // 存储所有结果
  std::vector<PerformanceResult> all_results;

  // 运行性能测试
  for (double alpha : alpha_values)
  {
    std::cout << "\n========================================\n";
    std::cout << "测试 α = " << alpha << "\n";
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
                  << result.jacobi_iters << " 次迭代)";
      }
      else
      {
        std::cout << "Jacobi: 未收敛";
      }
      std::cout << "\n";
    }
  }

  // 输出结果到文件
  std::ofstream outfile("performance_results.txt");
  outfile << "# 性能分析结果\n";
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

  std::cout << "\n结果已保存到 performance_results.txt\n";

  // 分析和总结
  std::cout << "\n========================================\n";
  std::cout << "性能分析总结\n";
  std::cout << "========================================\n";
  std::cout << "\n理论复杂度:\n";
  std::cout << "  LU 求解器: O(n³)\n";
  std::cout << "  Jacobi 求解器: O(n² × N_iter)\n";
  std::cout << "\n观察:\n";
  std::cout << "1. LU 求解器的时间随 n³ 增长\n";
  std::cout << "2. Jacobi 求解器的时间取决于迭代次数\n";
  std::cout << "3. α 越接近 2,Jacobi 收敛越慢(或不收敛)\n";
  std::cout << "4. 对于小规模问题,LU 可能更快;对于大规模且收敛快的问题,Jacobi 可能更优\n";
  std::cout << "========================================\n";

  return 0;
}
