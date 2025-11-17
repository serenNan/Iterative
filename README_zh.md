# 迭代线性求解器项目

## 项目概述

这是 MATH49111/69111 课程的 Project 1b,实现了一个面向对象的 C++ 线性方程组求解器框架。

## 文件结构

```
Iterative/
├── dense_linear_algebra.h          # 提供的密集线性代数库
├── project1_iterative.h            # 主要实现:求解器类层次结构
├── my_test_basic.cpp               # 基本功能测试
├── my_demo.cpp                     # 使用演示
├── my_analysis_task5.cpp           # 任务V:不同α值的分析
├── my_analysis_task6.cpp           # 任务VI:性能对比分析
├── CLAUDE.md                       # 项目文档(给 Claude Code 使用)
└── README_zh.md                    # 本文件
```

## 实现的类

### 类层次结构

```
LinearSolver (抽象基类)
├── LUSolver (LU分解直接求解器)
└── IterativeLinearSolver (抽象中间类)
    └── JacobiSolver (Jacobi迭代求解器)

LinearSolverError (异常基类)
└── IterativeSolverOutOfIterationsError (迭代超限异常)
```

### 核心功能

1. **LinearSolver** - 定义通用求解器接口
   - 纯虚函数: `solve(const SquareDoubleMatrix& A, const DoubleVector& b)`

2. **LUSolver** - LU分解求解器
   - 基于部分主元的LU分解
   - 检测奇异矩阵(零主元)
   - 复杂度: O(n³)

3. **IterativeLinearSolver** - 迭代求解器基类
   - 添加容差 `tol` 和最大迭代次数 `max_iter`
   - 默认值: tol=1e-10, max_iter=100

4. **JacobiSolver** - Jacobi迭代求解器
   - 实现经典 Jacobi 迭代算法
   - 收敛条件: 矩阵严格对角占优(充分非必要)
   - 复杂度: O(n² × N_iter)

5. **错误处理**
   - `LinearSolverError`: 奇异矩阵、零对角元等代数错误
   - `IterativeSolverOutOfIterationsError`: 迭代不收敛

## 编译和运行

### 基本测试

```bash
# 编译
g++ -std=c++11 -o my_test_basic my_test_basic.cpp

# 运行
./my_test_basic
```

测试内容:
- LU求解器:正常求解 + 奇异矩阵处理
- Jacobi求解器:对角占优矩阵 + 非对角占优矩阵 + 零对角元
- 参数调整测试

### 演示代码

```bash
g++ -std=c++11 -o my_demo my_demo.cpp
./my_demo
```

### 任务V分析(α参数影响)

```bash
g++ -std=c++11 -o my_analysis_task5 my_analysis_task5.cpp
./my_analysis_task5
```

测试不同 α 值 (2.5, 2.0, 1.9, 1.1, 0.01) 下的收敛行为。

**关键发现**:
- α = 2.5: 严格对角占优,快速收敛
- α = 2.0: 临界情况,收敛但较慢
- α = 1.9: 非对角占优但仍能收敛(说明严格对角占优不是必要条件)
- α = 1.1: 非对角占优,不收敛
- α = 0.01: 对角元过小,严重发散

### 任务VI性能分析

```bash
g++ -std=c++11 -O3 -o my_analysis_task6 my_analysis_task6.cpp
./my_analysis_task6
```

对比不同矩阵规模(n=10,20,50,100,200,500)和不同α值(4.0,3.0,2.1,2.05)下的性能。

**性能观察**:
- LU求解器: 时间 ∝ n³,稳定可预测
- Jacobi求解器: 时间 ∝ n² × 迭代次数
  - α越大,收敛越快
  - α接近2时,迭代次数激增
  - 对大规模问题且α较大时,Jacobi可能比LU更快

**结果文件**: `performance_results.txt`

## 测试结果

### 基本测试(全部通过 ✓)

```
测试 1: LUSolver - 对角占优矩阵 ✓
测试 2: LUSolver - 奇异矩阵(异常处理) ✓
测试 3: JacobiSolver - 对角占优矩阵 ✓
测试 4: JacobiSolver - 非对角占优矩阵(异常处理) ✓
测试 5: JacobiSolver - 零对角元素(异常处理) ✓
测试 6: 调整迭代求解器参数 ✓
```

### 性能数据示例(n=500)

| α    | LU时间(ms) | Jacobi时间(ms) | 迭代次数 | 收敛 |
|------|-----------|---------------|---------|------|
| 4.0  | 31.75     | 6.12          | 34      | ✓    |
| 3.0  | 30.90     | 9.76          | 56      | ✓    |
| 2.1  | 30.98     | 72.09         | 411     | ✓    |
| 2.05 | 30.96     | 137.84        | 784     | ✓    |

## 理论要点

### Jacobi 迭代法

矩阵分解: A = L + D + U

迭代公式: **x**^(n+1) = D^(-1)(b - (L+U)**x**^(n))

收敛准则: max_i |x_i^(n+1) - x_i^(n)| < tol

**充分条件**: 矩阵严格对角占优
```
|a_ii| > Σ_{j≠i} |a_ij|  对所有 i
```

### 复杂度分析

- **LU分解**: O(n³) 用于分解 + O(n²) 回代 ≈ O(n³)
- **Jacobi迭代**: 每次迭代 O(n²),共 N_iter 次 = O(n² × N_iter)

### 求解器选择建议

1. **小规模问题(n < 100)**: LU求解器更优,计算快且精度高
2. **大规模问题**:
   - 如果矩阵条件好(α远大于2): Jacobi可能更快
   - 如果矩阵条件差(α接近2): LU更可靠
3. **对精度要求高**: 始终选择LU
4. **内存受限**: Jacobi占用更少(不需要存储LU因子)

## 提交清单

需要提交到 Gradescope 的文件:

1. ✓ `dense_linear_algebra.h` - 提供的库(未修改也需提交)
2. ✓ `project1_iterative.h` - 核心实现
3. ✓ `my_*.cpp` - 所有测试和分析驱动代码
4. ⬜ `project1_iterative.pdf` - 项目报告(最多11页)

## 注意事项

1. 所有代码使用 C++11 标准
2. 错误处理已完整实现
3. 接口严格遵循项目要求
4. 所有测试用例已验证通过
5. 性能数据已收集并保存

## 作者

项目实现由 Claude Code 辅助完成,2025年11月
