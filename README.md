# Particle Rolling Optimizer

**一种基于物理直觉与多重启局部搜索的全局优化算法 (MATLAB 实现)**

[![MATLAB](https://img.shields.io/badge/MATLAB-2025b-blue.svg)](https://www.mathworks.com/products/matlab.html)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

## 📖 简介

**Particle Rolling Optimizer (粒子滚落优化器)** 是一种用于求解连续非线性函数全局最优解的启发式算法。

该算法的灵感来源于一个直观的物理现象：*在凹凸不平的曲面上均匀洒下一把粒子，让其自由滚落至谷底，所有粒子最终停驻的位置中，海拔最低的那个点很可能就是全局最低点。*

本算法将这一思想数学化：
1. **均匀洒落** – 使用低差异序列 (LHS) 在搜索空间生成初始点。
2. **自由滚落** – 每个点独立运行局部优化器 (`fmincon` 或 `patternsearch`)，模拟粒子滚向谷底。
3. **谷底去重** – 使用 DBSCAN 密度聚类识别并合并相同的局部极小值。
4. **动态跳跃** – 模拟 Basin Hopping，从当前谷底扰动生成新起点，反复探索以跳出浅谷。

该方法兼具 **多重启局部搜索** 的鲁棒性和 **物理启发式算法** 的直观性，特别适合：
- 存在大量局部极小值的非凸函数。
- 需要同时获得多个局部极小值分布信息的场景。
- 中低维度 (D ≤ 50) 且计算预算充足的优化问题。

## ✨ 核心特性

- **多起点策略**：结合 LHS 均匀采样，显著提升全局覆盖能力。
- **自适应聚类**：基于 DBSCAN 自动识别“谷底”，支持任意形状的极小值区域。
- **混合求解器**：支持基于梯度的 `fmincon` (SQP) 和无需梯度的 `patternsearch`。
- **并行加速**：内置 `parfor` 并行支持，可根据 CPU 核心数自动配置。
- **动态跳跃**：模拟退火风格的扰动机制，增强跳出局部最优的能力。
- **完整历史记录**：输出所有发现的局部极小值及其吸引域大小。

## 📋 要求

- **MATLAB 版本**：R2021b 及以上 (推荐 R2025b)。
- **必需工具箱**：
  - [Optimization Toolbox](https://www.mathworks.com/products/optimization.html) (使用 `Method='gradient'` 时需要)
  - [Statistics and Machine Learning Toolbox](https://www.mathworks.com/products/statistics.html) (DBSCAN 聚类和 LHS 采样需要，缺少时会自动回退)
- **可选工具箱**：
  - [Parallel Computing Toolbox](https://www.mathworks.com/products/parallel-computing.html) (启用并行加速需要)
  - [Global Optimization Toolbox](https://www.mathworks.com/products/global-optimization.html) (使用 `Method='derivative-free'` 时需要 `patternsearch`)

## 🚀 快速开始

### 1. 克隆仓库
```bash
git clone https://github.com/NQLOVELSJ/particle-rolling-optimizer.git
cd particle-rolling-optimizer