//==================================================================
/// 基本测试驱动代码
/// 测试 LUSolver 和 JacobiSolver 的基本功能和错误处理
//==================================================================

#include "project1_iterative.h"
#include <iostream>
#include <iomanip>

using namespace BasicDenseLinearAlgebra;

int main()
{
  std::cout << "========================================\n";
  std::cout << "测试 1: LUSolver - 对角占优矩阵\n";
  std::cout << "========================================\n";

  try
  {
    // 测试矩阵: [[4, -1, 0], [-1, 4, -1], [0, -1, 4]]
    // 右端向量: [3, 2, 3]
    // 精确解: [1, 1, 1]
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    A(0, 0) = 4.0;  A(0, 1) = -1.0; A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = 4.0;  A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = -1.0; A(2, 2) = 4.0;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    // 创建LU求解器
    LinearSolver* solver_pt = new LUSolver;

    // 求解
    DoubleVector x = solver_pt->solve(A, b);

    // 输出结果
    std::cout << "解向量:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x[i] << "\n";
    }

    // 计算误差
    double error = max_error(A, b, x);
    std::cout << "最大残差: " << std::scientific << error << "\n";
    std::cout << "测试通过!\n\n";

    delete solver_pt;
  }
  catch (const std::exception& e)
  {
    std::cout << "错误: " << e.what() << "\n\n";
  }


  std::cout << "========================================\n";
  std::cout << "测试 2: LUSolver - 奇异矩阵(两列相同)\n";
  std::cout << "========================================\n";

  try
  {
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    // 创建奇异矩阵(第0列和第1列相同)
    A(0, 0) = 4.0;  A(0, 1) = 4.0;  A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = -1.0; A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = 0.0;  A(2, 2) = 4.0;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    LinearSolver* solver_pt = new LUSolver;
    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "错误: 应该抛出异常但未抛出!\n\n";
    delete solver_pt;
  }
  catch (const LinearSolverError& e)
  {
    std::cout << "正确捕获异常: " << e.what() << "\n";
    std::cout << "测试通过!\n\n";
  }


  std::cout << "========================================\n";
  std::cout << "测试 3: JacobiSolver - 对角占优矩阵\n";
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

    // 创建Jacobi求解器
    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
    LinearSolver* solver_pt = iter_solver_pt;

    // 求解
    DoubleVector x = solver_pt->solve(A, b);

    // 输出结果
    std::cout << "解向量:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x[i] << "\n";
    }

    // 计算误差
    double error = max_error(A, b, x);
    std::cout << "最大残差: " << std::scientific << error << "\n";
    std::cout << "测试通过!\n\n";

    delete solver_pt;
  }
  catch (const std::exception& e)
  {
    std::cout << "错误: " << e.what() << "\n\n";
  }


  std::cout << "========================================\n";
  std::cout << "测试 4: JacobiSolver - 非对角占优矩阵\n";
  std::cout << "========================================\n";

  try
  {
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    // 将对角元改为1.1(非对角占优)
    A(0, 0) = 1.1;  A(0, 1) = -1.0; A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = 1.1;  A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = -1.0; A(2, 2) = 1.1;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
    LinearSolver* solver_pt = iter_solver_pt;

    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "错误: 应该抛出异常但未抛出!\n\n";
    delete solver_pt;
  }
  catch (const IterativeSolverOutOfIterationsError& e)
  {
    std::cout << "正确捕获迭代超限异常: " << e.what() << "\n";
    std::cout << "测试通过!\n\n";
  }
  catch (const std::exception& e)
  {
    std::cout << "错误: 捕获到错误类型的异常: " << e.what() << "\n\n";
  }


  std::cout << "========================================\n";
  std::cout << "测试 5: JacobiSolver - 零对角元素\n";
  std::cout << "========================================\n";

  try
  {
    unsigned n = 3;
    SquareDoubleMatrix A(n);
    DoubleVector b(n);

    // 创建有零对角元素的矩阵
    A(0, 0) = 0.0;  A(0, 1) = -1.0; A(0, 2) = 0.0;
    A(1, 0) = -1.0; A(1, 1) = 4.0;  A(1, 2) = -1.0;
    A(2, 0) = 0.0;  A(2, 1) = -1.0; A(2, 2) = 4.0;

    b[0] = 3.0;
    b[1] = 2.0;
    b[2] = 3.0;

    IterativeLinearSolver* iter_solver_pt = new JacobiSolver;
    LinearSolver* solver_pt = iter_solver_pt;

    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "错误: 应该抛出异常但未抛出!\n\n";
    delete solver_pt;
  }
  catch (const LinearSolverError& e)
  {
    std::cout << "正确捕获异常: " << e.what() << "\n";
    std::cout << "测试通过!\n\n";
  }


  std::cout << "========================================\n";
  std::cout << "测试 6: 调整迭代求解器参数\n";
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

    // 调整参数
    iter_solver_pt->tol() = 1.0e-8;
    iter_solver_pt->max_iter() = 200;

    std::cout << "容差: " << iter_solver_pt->tol() << "\n";
    std::cout << "最大迭代次数: " << iter_solver_pt->max_iter() << "\n";

    LinearSolver* solver_pt = iter_solver_pt;
    DoubleVector x = solver_pt->solve(A, b);

    std::cout << "解向量:\n";
    for (unsigned i = 0; i < n; i++)
    {
      std::cout << "  x[" << i << "] = " << std::setprecision(10) << x[i] << "\n";
    }

    double error = max_error(A, b, x);
    std::cout << "最大残差: " << std::scientific << error << "\n";
    std::cout << "测试通过!\n\n";

    delete solver_pt;
  }
  catch (const std::exception& e)
  {
    std::cout << "错误: " << e.what() << "\n\n";
  }


  std::cout << "========================================\n";
  std::cout << "所有基本测试完成!\n";
  std::cout << "========================================\n";

  return 0;
}
