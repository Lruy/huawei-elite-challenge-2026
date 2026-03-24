# 华为软件精英挑战赛 2026 - 初赛解决方案

## 赛题概述

**题目名称**：简单多边形重叠消除 - 最小平移向量计算

**核心问题**：给定两个简单多边形A和B，计算最小平移向量(MTV, Minimum Translation Vector)，使多边形B沿该向量平移后与多边形A完全无重叠。

## 解决方案

### 官方解决方案

**原理**：基于分离轴定理（SAT）的算法，用于计算两个多边形之间的最小平移向量（MTV）。它首先读入两个多边形，然后对每个测试点（即平移向量）将多边形2进行平移，并计算平移后的多边形2与多边形1之间的MTV：如果它们相交，则返回能使它们刚好分离的最小位移向量；如果不相交，则返回零向量。程序以交互方式运行，需要读入特定的“OK”标记来同步输入输出。

**分数**：官方demo为231821分数，优化极限24w+。

## 项目结构

```
win/
├── data/                   # 输入数据目录
│   ├── batch_compare.py    # 批量比较脚本
│   ├── draw_polygons.py    # 绘制多边形脚本
│   ├── polygon_judge.py    # 多边形凹凸性判断脚本
│   ├── practice_*          # 练习题数据
│   └── practice_offical_*  # 参考数据
├── demos/                  # 程序目录
├── Interactor              # 官方交互器
├── Runner                  # 官方运行期
├── README.md               # 项目说明
├── run_all.bat             # win平台批量运行脚本
└── run_and_test.bat        # 官方测试脚本
```

## 编译运行

### 官方编译命令
```powershell
./run_and_test.bat ../Solution.cpp ./data/practice_1.in ./data/practice_1.out
```

### 运行测试
修改脚本对应可执行文件，例：*set SOLUTION=.\demos\Solution_from_git.cpp*
```powershell
./run_all.bat
```

## 作者

LuanQi

## 许可证

本项目仅用于2026华为软件精英挑战赛参赛使用。

