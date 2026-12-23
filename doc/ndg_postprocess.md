# NdgPostProcess 后处理介绍

后处理对象（`NdgPostProcess`）负责读取 NetCDF 输出文件、测点插值、绘图与误差诊断。
求解器在 `matSolve` 过程中按输出间隔将物理场写入

```
<caseName>.<m>-<N>/<caseName>.<m>-<N>.nc
```

其中 `m` 为网格编号、`N` 为单元阶数；文件内变量为 `fphys(Np, K, Nvar, Nt)` 与
`time(Nt)`。

## 构造

```matlab
% 由网格联合与算例名构造（注意：NdgPostProcess 按相对路径查找输出文件，
% 构造前应 cd 到输出目录所在位置）
pos = NdgPostProcess(meshUnion, caseName);

% 或由求解器直接构造（自动取输出选项与当前目录）
pos = makeNdgPostProcessFromNdgPhys(phys);
```

注意：**构造任何求解器都会以 CLOBBER 模式重建同名输出文件**，即清空已有结果。
如仅需后处理已有结果，请用普通网格（`makeUniformQuadMesh` 等）构造
`NdgPostProcess`，切勿重新构造求解器。

## 时间与物理场访问

| 方法 | 说明 |
| :---: | :---: |
| `pos.time{m}` | 输出时刻（Nt） |
| `pos.Nt`, `pos.Nvar`, `pos.Nmesh` | 步数、变量数、网格数 |
| `accessOutputResultAtStepNum(t)` | 第 t 步物理场（cell 数组，每网格 Np×K×Nvar） |

## 测点插值

三个方法均返回 `Nt×Nvar×Ng`（或 `Ng×Nvar`）的测点时间序列，测点定位由
`NdgMesh.accessGaugePointLocation` 完成（叉积点在单元判定 + Newton 逆变换 +
节点插值矩阵）；**域外测点返回零值**（`cellId = 0`）。

| 方法 | 数据来源 |
| :---: | :---: |
| `interpolateOutputResultToGaugePoint(xg, yg, zg)` | 全部输出时刻（nc 文件） |
| `interpolateOutputStepResultToGaugePoint(xg, yg, zg, t)` | 指定单步（nc 文件） |
| `interpolatePhysFieldToGaugePoint(fphys, xg, yg, zg)` | 内存场（每网格 Np×K×Nfield，取前 Nvar 个动力场） |

## 绘图

| 方法 | 说明 |
| :---: | :---: |
| `drawAnimation` | 逐帧动画并写出 avi，依赖 `NdgMesh.draw`（1D 线图 / 2D trisurf，句柄增量更新） |

## 诊断

| 方法 | 说明 |
| :---: | :---: |
| `checkMassVolume(field)` | 体积（水体）守恒曲线 |
| `evaluateNormErr1/2/Inf(fphys, fext)` | 与精确解的 L1/L2/L∞ 误差；`fext` 为**传入参数**（每网格 Np×K 节点布局的精确解，如 `adv.evaluateExactField(ftime)`），不再借用求解器的 `fext` 属性 |

## 典型用法

```matlab
phys = TidalRiverChannelRegion2d(1, 16);
phys.matSolve();
pos  = makeNdgPostProcessFromNdgPhys(phys);

xg = linspace(-54e3, -30e3, 7)';  yg = 250*ones(7,1);
g  = pos.interpolateOutputResultToGaugePoint(xg, yg, yg);  % Nt x 3 x 7
pos.checkMassVolume(1);                                     % 水体守恒
pos.drawAnimation;                                          % 动画输出
```