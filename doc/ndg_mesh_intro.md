# NdgMesh 网格介绍

计算网格对象（各类 `NdgMesh` 对象）主要包含计算域内各个单元几何信息和单元连接信息，此外单元面连接与边界信息单独存储在 edge 对象（`mesh.InnerEdge`、`mesh.BoundaryEdge`）内。

`NdgMesh` 对象基本属性包括

| 属性名 | 说明 | 大小 | 类型 |
| :---: | :---: | :---: | :---: |
| cell | 标准单元对象 | 1 | `StdCell` |
| K | 单元个数 | 1 | double |
| Nv | 顶点个数 | 1 | double |
| EToV | 单元内顶点编号 | (cell.Nv, K) | double |
| EToR | 单元区域编号 | K | `enumRegion`（int8） |
| InnerEdge | 内部边对象 | 1 | `NdgInnerEdge2d` / `NdgSideEdge3d` |
| BoundaryEdge | 边界（halo）边对象 | 1 | `NdgHaloEdge2d` / `NdgHaloEdge3d` |
| ind, status | 网格编号与单元状态 | K | int8 |
| vx, vy, vz | 顶点坐标 | Nv | double |
| EToM, EToE, EToF | 相邻网格、单元与面编号 | K | double |
| x, y, z | 插值节点坐标 | (cell.Np, K) | double |
| J | 节点处雅克比行列式 | (cell.Np, K) | double |
| rx, ry, rz 等 | 坐标变换导数 | (cell.Np, K) | double |
| LAV, charLength | 单元长度/面积/体积与特征长度 | K | double |
| xc, yc, zc | 单元中心坐标 | K | double |
