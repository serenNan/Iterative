# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## 项目概述

这是一个 C++ 数值计算项目,用于实现面向对象的线性方程组求解器框架。项目包含:
- 密集线性代数基础类(矩阵、向量)
- 直接求解器(LU分解)
- 迭代求解器(Jacobi迭代法)

**课程**: MATH49111/69111 Project 1b: Iterative linear solvers

## 核心架构

### 类层次结构

```
LinearSolver (抽象基类)
├── LUSolver (直接求解器)
└── IterativeLinearSolver (抽象中间类)
    └── JacobiSolver (Jacobi 迭代求解器)
```

### 命名空间

所有密集线性代数相关的类和函数都在 `BasicDenseLinearAlgebra` 命名空间中。

### 关键类说明

**BasicDenseLinearAlgebra 命名空间中的现有类**:
- `DoubleMatrix`: 通用密集矩阵(m×n),行优先存储
- `SquareDoubleMatrix`: 方阵(n×n),继承自 DoubleMatrix
- `DoubleVector`: 双精度向量
- `LULinearSolver`: 完整的 LU 分解求解器实现(可作为 LUSolver 的参考)
- `LinearSolverError`: 线性求解器运行时异常类

**需要实现的类** (在 `project1_iterative.h` 中):
- `LinearSolver`: 抽象基类,定义纯虚函数 `solve(const SquareDoubleMatrix& A, const DoubleVector& b)`
- `IterativeLinearSolver`: 中间抽象类,添加 `tol` 和 `max_iter` 成员及访问函数
- `LUSolver`: 继承 LinearSolver,基于 LULinearSolver 重写
- `JacobiSolver`: 继承 IterativeLinearSolver,实现 Jacobi 迭代
- `IterativeSolverOutOfIterationsError`: 继承 LinearSolverError,迭代不收敛时抛出

## 构建和测试

### 编译命令

```bash
# 编译驱动代码(假设使用 g++)
g++ -std=c++11 -o my_project1_iterative my_project1_iterative.cpp

# 启用范围检查(调试模式)
g++ -std=c++11 -DRANGE_CHECKING -o my_project1_iterative my_project1_iterative.cpp

# 优化编译
g++ -std=c++11 -O3 -o my_project1_iterative my_project1_iterative.cpp
```

### CMake 配置(如需要)

项目遵循头文件库模式,如需 CMake:
```cmake
cmake_minimum_required(VERSION 3.10)
project(Iterative)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
```

### 测试用例

**测试矩阵 1** (对角占优,所有求解器都应收敛):
```
A = [[4, -1, 0], [-1, 4, -1], [0, -1, 4]]
b = [3, 2, 3]
精确解: x = [1, 1, 1]
```

**测试矩阵 2** (参数化三对角矩阵):
```
A_ii = α, A_{i,i+1} = A_{i,i-1} = -1
b_1 = b_n = α-1, b_i = α-2 (i=2,...,n-1)
```
- α > 2: 严格对角占优,Jacobi 应收敛
- α ≤ 2: 非对角占优,Jacobi 可能不收敛

## 算法说明

### Jacobi 迭代法

将矩阵 A 分解为 A = L + D + U (下三角 + 对角 + 上三角):
```
x^{n+1} = D^{-1}(b - (L+U)x^n)
```

**收敛条件**: 矩阵 A 严格对角占优:
```
|a_ii| > Σ_{j≠i} |a_ij|  对所有 i
```

**收敛判据**:
```
max_i |x_i^{n+1} - x_i^n| < tol
```

**复杂度**: O(n² × N_iter),其中 N_iter 是迭代次数

### LU 分解

**复杂度**: O(n³) 用于分解,O(n²) 用于回代

## 关键实现要求

### 错误处理

1. **LinearSolverError**: 检测代数运算异常
   - LU 分解中的零主元(奇异矩阵)
   - Jacobi 迭代中的零对角元素

2. **IterativeSolverOutOfIterationsError**:
   - 迭代次数超过 `max_iter` 时抛出
   - 必须继承自 `LinearSolverError`

### 接口约定

```cpp
// LinearSolver 基类
virtual DoubleVector solve(const SquareDoubleMatrix& A,
                          const DoubleVector& b) = 0;

// IterativeLinearSolver 新增成员
double& tol();           // 容差访问函数
unsigned& max_iter();    // 最大迭代次数访问函数
```

### 默认参数

- 迭代容差: `tol = 1.0e-10`
- 最大迭代次数: `max_iter = 100`

## 辅助函数

```cpp
// 计算解的最大残差: max_i |Σ_j A_ij x_j - b_i|
double max_error(const SquareDoubleMatrix& matrix,
                 const DoubleVector& rhs,
                 const DoubleVector& soln);
```

## 文件组织

### 必须提交的文件

1. `dense_linear_algebra.h` - 提供的密集线性代数库(即使未修改也要提交)
2. `project1_iterative.h` - 新实现的求解器类
3. `my_*.cpp` - 所有测试/分析驱动代码(前缀 `my_` 避免命名冲突)
4. `project1_iterative.pdf` - 项目报告(最多11页)

### 报告结构

- 第1页: 标题页(包含学生ID)
- 第2-5页: 任务概述和代码/类结构 [3分]
- 第6-9页: 错误处理和任务V分析 [8分]
- 第10-11页: 求解器性能分析(任务VI) [6分]

## 注意事项

1. **不要修改现有接口**: `dense_linear_algebra.h` 中的类接口不能改变,否则自动测试会失败
2. **范围检查**: 使用 `-DRANGE_CHECKING` 编译时启用断言检查
3. **常量传递**: 矩阵和向量通过 `const &` 传递
4. **内存管理**: 所有示例代码使用裸指针,需手动 `delete`
5. **存储格式**: 矩阵按行优先存储,a(i,j) = a_flat_packed[i*M+j]
6. **初始化**: 矩阵和向量构造时元素初始化为0.0

## 性能分析要点

- LU 求解器: O(n³) - 直接求解,一次计算
- Jacobi 求解器: O(n² × N_iter) - 迭代求解,收敛速度取决于矩阵性质
- 对比不同 α 值(4.0, 3.0, 2.1, 2.05)下的性能和收敛行为
- 绘制求解时间随矩阵规模 n 变化的曲线,验证复杂度理论

## 开发建议

1. 先实现 `LinearSolver` 和 `LUSolver`,用简单测试验证
2. 再实现 `IterativeLinearSolver` 和 `JacobiSolver`
3. 系统测试错误处理(奇异矩阵、不收敛情况)
4. 使用 `max_error()` 验证解的精度
5. 使用 `<chrono>` 进行性能计时分析
