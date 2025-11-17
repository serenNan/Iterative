#ifndef PROJECT1_ITERATIVE_H
#define PROJECT1_ITERATIVE_H

// 包含提供的密集线性代数头文件
#include "dense_linear_algebra.h"
#include <cmath>
#include <stdexcept>
#include <string>

// 使用 BasicDenseLinearAlgebra 命名空间中的类
using namespace BasicDenseLinearAlgebra;


//===================================================
/// 抽象基类:线性求解器
/// 定义所有线性求解器的通用接口
//===================================================
class LinearSolver
{
public:
  /// 虚析构函数
  virtual ~LinearSolver() {}

  /// 纯虚函数:求解线性系统 Ax = b
  /// @param A 系数矩阵(方阵)
  /// @param b 右端向量
  /// @return 解向量 x
  virtual DoubleVector solve(const SquareDoubleMatrix& A,
                            const DoubleVector& b) = 0;
};


//===================================================
/// LU分解求解器
/// 使用LU分解和部分主元法求解非奇异线性系统
/// 要求:矩阵 A 必须非奇异
//===================================================
class LUSolver : public LinearSolver
{
public:
  /// 构造函数
  LUSolver() {}

  /// 析构函数
  ~LUSolver() {}

  /// 求解线性系统 Ax = b
  /// @param A 系数矩阵(必须非奇异)
  /// @param b 右端向量
  /// @return 解向量 x
  /// @throws LinearSolverError 如果矩阵奇异(遇到零主元)
  DoubleVector solve(const SquareDoubleMatrix& A,
                    const DoubleVector& b);

private:
  /// 对矩阵进行LU分解(带部分主元)
  void factorise(const SquareDoubleMatrix& matrix);

  /// 使用LU分解进行回代求解
  DoubleVector backsub(const DoubleVector& rhs);

  /// 存储主元置换的索引
  std::vector<unsigned> Index;

  /// 存储LU分解因子(平坦打包成 nxn 向量)
  std::vector<double> LU_factors;
};


//===================================================
/// 迭代求解器超出迭代次数错误
/// 当迭代求解器在最大迭代次数内未收敛时抛出
//===================================================
class IterativeSolverOutOfIterationsError : public LinearSolverError
{
public:
  /// 使用默认消息构造
  IterativeSolverOutOfIterationsError() :
    LinearSolverError("Iterative solver failed to converge within maximum iterations!")
    {}

  /// 使用自定义消息构造
  IterativeSolverOutOfIterationsError(std::string msg) :
    LinearSolverError(msg.c_str())
    {}
};


//===================================================
/// 抽象中间类:迭代线性求解器
/// 为迭代方法添加收敛容差和最大迭代次数
//===================================================
class IterativeLinearSolver : public LinearSolver
{
public:
  /// 构造函数:设置默认值
  IterativeLinearSolver() : Tol(1.0e-10), Max_iter(100) {}

  /// 虚析构函数
  virtual ~IterativeLinearSolver() {}

  /// 访问收敛容差(可读写)
  double& tol()
  {
    return Tol;
  }

  /// 访问最大迭代次数(可读写)
  unsigned& max_iter()
  {
    return Max_iter;
  }

  /// 纯虚函数:求解线性系统(由派生类实现)
  virtual DoubleVector solve(const SquareDoubleMatrix& A,
                            const DoubleVector& b) = 0;

protected:
  /// 收敛容差
  double Tol;

  /// 最大迭代次数
  unsigned Max_iter;
};


//===================================================
/// Jacobi 迭代求解器
/// 使用 Jacobi 迭代法求解线性系统
/// 要求:矩阵 A 最好是严格对角占优
/// (|a_ii| > Σ_{j≠i} |a_ij| 对所有 i)
//===================================================
class JacobiSolver : public IterativeLinearSolver
{
public:
  /// 构造函数
  JacobiSolver() {}

  /// 析构函数
  ~JacobiSolver() {}

  /// 使用 Jacobi 迭代求解线性系统 Ax = b
  /// @param A 系数矩阵(对角元素不能为零)
  /// @param b 右端向量
  /// @return 近似解向量 x
  /// @throws LinearSolverError 如果对角元素为零
  /// @throws IterativeSolverOutOfIterationsError 如果未在最大迭代次数内收敛
  DoubleVector solve(const SquareDoubleMatrix& A,
                    const DoubleVector& b);
};


//========================================================
// LUSolver 成员函数实现
//========================================================

/// LU分解求解
DoubleVector LUSolver::solve(const SquareDoubleMatrix& A,
                              const DoubleVector& b)
{
  // 执行LU分解
  factorise(A);

  // 通过回代得到解
  DoubleVector result = backsub(b);

  return result;
}


/// LU分解(带部分主元)
void LUSolver::factorise(const SquareDoubleMatrix& matrix)
{
  // 获取未知数个数
  const unsigned n = matrix.n();

  // 为LU因子和置换索引分配存储空间,初始化为零
  LU_factors.resize(n*n, 0.0);
  Index.resize(n, 0);

  // 复制矩阵值
  unsigned count = 0;
  for (unsigned i = 0; i < n; i++)
  {
    for (unsigned j = 0; j < n; j++)
    {
      LU_factors[count] = matrix(i, j);
      ++count;
    }
  }

  // 对每一列进行循环
  for (unsigned j = 0; j < n; j++)
  {
    // 初始化 imax,当前列中最大元素所在的行
    unsigned imax = 0;

    // 处理对角线以上的行
    for (unsigned i = 0; i < j; i++)
    {
      double sum = LU_factors[n * i + j];
      for (unsigned k = 0; k < i; k++)
      {
        sum -= LU_factors[n * i + k] * LU_factors[n * k + j];
      }
      LU_factors[n * i + j] = sum;
    }

    // 初始化最大主元元素的搜索
    double largest_entry = 0.0;

    // 处理对角线以下的行 -- 需要进行主元选择!
    for (unsigned i = j; i < n; i++)
    {
      double sum = LU_factors[n * i + j];
      for (unsigned k = 0; k < j; k++)
      {
        sum -= LU_factors[n * i + k] * LU_factors[n * k + j];
      }
      LU_factors[n * i + j] = sum;

      // 在对角线以下的行中找到新的最大元素?
      double tmp = std::fabs(sum);
      if (tmp >= largest_entry)
      {
        largest_entry = tmp;
        imax = i;
      }
    }

    // 测试是否需要交换行;如果需要,执行交换!
    if (j != imax)
    {
      for (unsigned k = 0; k < n; k++)
      {
        double tmp = LU_factors[n * imax + k];
        LU_factors[n * imax + k] = LU_factors[n * j + k];
        LU_factors[n * j + k] = tmp;
      }
    }

    // 记录索引(反映主元置换的原始线性系统的行重新编号)
    Index[j] = imax;

    // 除以主元元素
    if (j != n - 1)
    {
      double pivot = LU_factors[n * j + j];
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

  } // 列循环结束
}


/// LU求解器的回代
DoubleVector LUSolver::backsub(const DoubleVector& rhs)
{
  // 首先将rhs向量复制到结果向量中
  const unsigned n = rhs.n();
  DoubleVector result(n);
  for (unsigned i = 0; i < n; ++i)
  {
    result[i] = rhs[i];
  }

  // 前向替代循环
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

  // 回代
  // 注意:必须使用int以避免循环溢出!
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
// JacobiSolver 成员函数实现
//========================================================

/// Jacobi迭代求解
DoubleVector JacobiSolver::solve(const SquareDoubleMatrix& A,
                                  const DoubleVector& b)
{
  // 获取系统大小
  const unsigned n = A.n();

  // 检查维度匹配
  if (b.n() != n)
  {
    throw LinearSolverError("Matrix and vector dimensions do not match!");
  }

  // 检查对角元素是否为零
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

  // 初始化解向量为零向量
  DoubleVector x_old(n);
  DoubleVector x_new(n);

  // Jacobi 迭代
  unsigned iter = 0;
  bool converged = false;
  double max_diff = 0.0;  // 在循环外声明以便在异常消息中使用

  while (iter < Max_iter && !converged)
  {
    // 计算新的迭代值: x^{n+1}_i = (b_i - Σ_{j≠i} a_ij * x^n_j) / a_ii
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

    // 检查收敛性: max_i |x^{n+1}_i - x^n_i| < tol
    max_diff = 0.0;
    for (unsigned i = 0; i < n; i++)
    {
      double diff = std::fabs(x_new[i] - x_old[i]);
      if (diff > max_diff)
      {
        max_diff = diff;
      }
    }

    // 判断是否收敛
    if (max_diff < Tol)
    {
      converged = true;
    }

    // 更新旧解为新解
    for (unsigned i = 0; i < n; i++)
    {
      x_old[i] = x_new[i];
    }

    iter++;
  }

  // 如果未收敛,抛出异常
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
