//==================================================================
/// 任务 V 分析代码
/// 研究 Jacobi 求解器在不同 α 值下的行为
///
/// 测试线性系统:
/// [[α, -1, 0],      [x1]   [α-1]
///  [-1, α, -1],  *  [x2] = [α-2]
///  [0, -1, α]]      [x3]   [α-1]
//==================================================================

#include "project1_iterative.h"
#include <iostream>
#include <iomanip>
#include <vector>

using namespace BasicDenseLinearAlgebra;

void test_jacobi_with_alpha(double alpha)
{
  std::cout << "\n========================================\n";
  std::cout << "测试 α = " << alpha << "\n";
  std::cout << "========================================\n";

  unsigned n = 3;
  SquareDoubleMatrix A(n);
  DoubleVector b(n);

  // 构造矩阵和右端向量
  // 对角线: α
  // 上/下对角线: -1
  // b[0] = b[n-1] = α-1, b[1:n-2] = α-2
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

  // 检查对角占优性
  std::cout << "对角占优性检查:\n";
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
    std::cout << "  行 " << i << ": |a_" << i << i << "| = " << diag
              << ", Σ|a_" << i << "j| (j≠" << i << ") = " << off_diag_sum;
    if (diag > off_diag_sum)
    {
      std::cout << " [严格对角占优]\n";
    }
    else if (diag == off_diag_sum)
    {
      std::cout << " [弱对角占优]\n";
      is_diagonally_dominant = false;
    }
    else
    {
      std::cout << " [非对角占优]\n";
      is_diagonally_dominant = false;
    }
  }

  if (is_diagonally_dominant)
  {
    std::cout << "矩阵是严格对角占优的,Jacobi 迭代应该收敛。\n";
  }
  else
  {
    std::cout << "矩阵不是严格对角占优的,Jacobi 迭代可能不收敛。\n";
  }

  // 尝试使用 Jacobi 求解器
  try
  {
    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
    LinearSolver* solver_pt = iter_solver_pt;

    // 使用默认参数
    std::cout << "\n使用 Jacobi 求解器...\n";
    std::cout << "容差: " << std::scientific << iter_solver_pt->tol() << "\n";
    std::cout << "最大迭代次数: " << iter_solver_pt->max_iter() << "\n";

    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "\nJacobi 求解器成功收敛!\n";
    std::cout << "解向量:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x[i] << "\n";
    }

    double error = max_error(A, b, x);
    std::cout << "最大残差: " << std::scientific << error << "\n";

    delete solver_pt;
  }
  catch (const IterativeSolverOutOfIterationsError& e)
  {
    std::cout << "\nJacobi 求解器未收敛: " << e.what() << "\n";
  }
  catch (const std::exception& e)
  {
    std::cout << "\n发生错误: " << e.what() << "\n";
  }

  // 使用 LU 求解器作为参考
  std::cout << "\n使用 LU 求解器(参考解)...\n";
  try
  {
    LinearSolver* lu_solver_pt = new LUSolver;
    DoubleVector x_lu = lu_solver_pt->solve(A, b);

    std::cout << "LU 求解器解向量:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x_lu[i] << "\n";
    }

    double error_lu = max_error(A, b, x_lu);
    std::cout << "最大残差: " << std::scientific << error_lu << "\n";

    delete lu_solver_pt;
  }
  catch (const std::exception& e)
  {
    std::cout << "LU 求解器错误: " << e.what() << "\n";
  }
}


int main()
{
  std::cout << "========================================\n";
  std::cout << "任务 V: Jacobi 求解器行为分析\n";
  std::cout << "========================================\n";

  // 测试不同的 α 值
  std::vector<double> alpha_values = {2.5, 2.0, 1.9, 1.1, 0.01};

  for (double alpha : alpha_values)
  {
    test_jacobi_with_alpha(alpha);
  }

  std::cout << "\n========================================\n";
  std::cout << "分析总结\n";
  std::cout << "========================================\n";
  std::cout << "1. α = 2.5: 严格对角占优,Jacobi 收敛\n";
  std::cout << "2. α = 2.0: 弱对角占优,Jacobi 可能不收敛或收敛缓慢\n";
  std::cout << "3. α = 1.9: 非对角占优,Jacobi 预期不收敛\n";
  std::cout << "4. α = 1.1: 非对角占优,Jacobi 预期不收敛\n";
  std::cout << "5. α = 0.01: 对角元素远小于非对角元素,Jacobi 预期不收敛\n";
  std::cout << "========================================\n";

  return 0;
}
