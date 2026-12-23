# NDG-FEM

NDG-FEM (Nodal Discontinuous Galerkin Finite Element Methods) 是采用Matlab语言建立的节点间断伽辽金有限元函数库，其采用NDG方法对微分方程进行离散，具有高阶精度、可利用非结构化网格计算等特点。此外，由于格式具有紧致性，其优点同时包括易于并行化，适用hp自适应加密等优势。

Matlab作为广泛应用于科学计算商业软件，其不仅包含高效矩阵计算函数库，同时还有丰富的可视化工具。根据Matlab语言特性，模型采用NDG方法与无积分方法结合，使离散方程为矩形与向量乘积形式，在计算体积分与面积分时也皆采用矩阵形式计算来提高模拟效率。

## Features

NDG-FEM模型特点包括

* 采用Matlab面向对象语言编写，将单元、网格、计算物理场各个模块相互分离，并提高代码重用性；
* 模型包括多种标准单元，如线单元（一维），三角形、四边形单元（二维），三棱柱单元（三维）；三棱柱单元可通过 `getStdCell(N, type, Nz)` 工厂构造，其中 `Nz` 为可选的垂直阶数（默认与水平阶数 `N` 相同）；四棱柱单元（`PrismQuad`）尚未实现，构造时会显式报错；
* 模型包含多种水动力问题求解器，包括对流方程（一维、二维、三维），浅水方程（一维、二维、三维与层化三维）；
* 模型采用矩阵形式计算体积分与面积分，有效提高了计算效率；
* 配套后处理库 `NdgPostProcess` 提供NetCDF结果读取、测点插值、绘图动画与误差诊断（见 [后处理介绍](ndg_postprocess.md)）；
* 内置大域—区域单向嵌套开边界算例 `ChannelOBC`（Flather + NonLinearFlatherDepth，见 [嵌套开边界工作流](ndg_nesting_obc.md)）；

## Documentation

| 文档 | 内容 |
| :---: | :---: |
| [ndg_mesh_intro.md](ndg_mesh_intro.md) | `NdgMesh` 网格对象与属性 |
| [ndg_postprocess.md](ndg_postprocess.md) | `NdgPostProcess` 后处理链路 |
| [ndg_nesting_obc.md](ndg_nesting_obc.md) | 嵌套开边界工作流（ChannelOBC） |
