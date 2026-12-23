# 嵌套开边界工作流（ChannelOBC 算例）

`Application/SWE/SWE2d/Benchmark/ChannelOBC` 提供大域—区域单向嵌套的完整参考实现：
大域提供潮波动力，区域以开边界条件（Flather + NonLinearFlatherDepth）接收大域结果。

## 大域算例（TidalRiverChannelLarge2d）

大域为矩形河道，左边界以 Clamped/ClampedVel 施加解析潮波，右边界给定流量。
直接构造并求解：

```matlab
large = TidalRiverChannelLarge2d(1, 48);   % (阶数, 单元数)
large.matSolve();
```

## 区域算例（TidalRiverChannelRegion2d）

区域位于大域内部，四周边界为开边界：

```matlab
region = TidalRiverChannelRegion2d(1, 16, large);  % 大域对象提供嵌套数据
region.matSolve();
```

区域求解的每个 RK 阶段执行 `matUpdateExternalField`：

1. `AccessLargeResult` 将大域 NetCDF 结果一次性插值到区域全部边界边节点
   （`BoundaryEdge.xb/yb`），缓存为 `boundaryResult{m}`（Ntime×Nvar×Ng）；
2. 当前时刻落在相邻两个输出时刻 `tP < t ≤ tN` 之间时，按时间权重混合
   `alpha_P = (tN - t)/(tN - tP)`（近步大权重，时刻重合时分母为零则取整步）；
3. 结果 reshape 为边界面布局 `(Nfp × Ne × Nfield)` 填入 `fphys`，由
   `mxImposeBoundaryCondition` 消费。

大域结果文件名由大域对象的 `outputCaseName` 选项派生，避免硬编码。

## fext 布局约定

`fext` 属性**只**存放边界外部场，布局为边界面布局 `(Nfp × Ne × Nfield)`——
与 1D 求解器的遗留整网格布局不同。误差评估用的精确解请通过
`evaluateExactField` 等接口显式获取，不要写入 `fext`。

## 验证结论（48 vs 16 单元，7 个内部测点）

| 指标 | 相对波幅 |
| :---: | :---: |
| h 误差（rms / max） | 4.8% / 12.0% |
| hu 误差（rms / max） | 5.0% / 13.7% |
| hv 误差 | 恒为 0（一维潮波） |

水体体积 `checkMassVolume` 在 4.473~4.494×10⁹ m³ 之间振荡（域内水体 4.48×10⁹，
开边界潮波进出 ±0.24%），质量守恒良好。

## 注意事项

* 构造任一求解器都会 **CLOBBER 同名输出文件**——先跑大域，再构造区域；
  若仅做后处理，用普通网格构造 `NdgPostProcess`。
* `NdgPostProcess` 使用相对路径，构造前先 `cd` 到输出目录。
* 区域构造器的 `largeSolver` 参数**不可省略**：构造时立即读取大域结果插值到边界节点，
  因此必须先完成大域 `matSolve`。
* 区域类自带 `checkGaugePoint` 诊断，直接绘制大域/区域在 3 个测点的水深与流量对比曲线。
