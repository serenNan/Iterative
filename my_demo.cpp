//==================================================================
/// 演示驱动代码
/// 展示如何使用 LinearSolver 框架
//==================================================================

#include "project1_iterative.h"
#include <iostream>
#include <iomanip>

using namespace BasicDenseLinearAlgebra;

int main()
{
  std::cout << "========================================\n";
  std::cout << "线性求解器框架演示\n";
  std::cout << "========================================\n\n";

  // 创建矩阵和右端向量
  std::cout << "创建线性系统...\n";
  unsigned n = 10;
  SquareDoubleMatrix A(n);
  DoubleVector b(n);

  // 初始化为三对角矩阵(对角占优)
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

  std::cout << "矩阵大小: " << n << " x " << n << "\n";
  std::cout << "矩阵类型: 三对角,对角占优\n\n";

  // ===== 使用 LU 求解器 =====
  std::cout << "========================================\n";
  std::cout << "1. 使用 LU 求解器\n";
  std::cout << "========================================\n";

  LinearSolver* solver_pt = new LUSolver;
  DoubleVector x = solver_pt->solve(A, b);

  std::cout << "解向量(前5个元素):\n";
  for (unsigned i = 0; i < 5; i++)
  {
    std::cout << "  x[" << i << "] = " << std::setprecision(6) << x[i] << "\n";
  }

  double error = max_error(A, b, x);
  std::cout << "最大残差: " << std::scientific << error << "\n\n";

  delete solver_pt;

  // ===== 使用 Jacobi 求解器 =====
  std::cout << "========================================\n";
  std::cout << "2. 使用 Jacobi 求解器\n";
  std::cout << "========================================\n";

  IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
  solver_pt = iter_solver_pt;

  // 调整容差和最大迭代次数
  iter_solver_pt->tol() = 1.0e-8;
  iter_solver_pt->max_iter() = 200;

  std::cout << "容差: " << std::scientific << iter_solver_pt->tol() << "\n";
  std::cout << "最大迭代次数: " << iter_solver_pt->max_iter() << "\n\n";

  x = solver_pt->solve(A, b);

  std::cout << "解向量(前5个元素):\n";
  for (unsigned i = 0; i < 5; i++)
  {
    std::cout << "  x[" << i << "] = " << std::setprecision(6) << x[i] << "\n";
  }

  error = max_error(A, b, x);
  std::cout << "最大残差: " << std::scientific << error << "\n\n";

  delete solver_pt;

  // ===== 比较两种求解器 =====
  std::cout << "========================================\n";
  std::cout << "总结\n";
  std::cout << "========================================\n";
  std::cout << "两种求解器都成功求解了线性系统!\n";
  std::cout << "- LU 求解器: 直接法,一次计算,精度高\n";
  std::cout << "- Jacobi 求解器: 迭代法,收敛速度取决于矩阵性质\n";
  std::cout << "========================================\n";

  return 0;
}
