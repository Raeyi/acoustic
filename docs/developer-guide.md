# 压电声场 SDK 开发说明

宿主以 `bin/acoustic-run.exe` 提交 Gmsh 网格、材料和仿真配置。程序按配置的 `schema` 选择二维双 IDT 声表面波延迟线或轴对称压电膜式声学传感器。三个随附案例位于 `examples/dual-idt`、`examples/mems-pmut-sensor`、`examples/mems-thin-film-pressure`。后两个案例使用不同的膜层、尺寸、电极、读出负载和压力定义。

## 接入与数据流

| 阶段 | C++ 实现及原生后端 | 交付给下一阶段 |
| --- | --- | --- |
| `prepare` | `modules/acoustic-sdk/src/workflows.hpp` 读取配置，复制三个权威输入。已有网格直接复制，提供 GEO 时调用随包 Gmsh | `01-input/layout.msh`、两份 JSON、GEO、SHA-256 |
| `field` / SAW | `modules/saw` 处理物理组、材料旋转和差模电端口，启动本地 openCFS 解机械–静电压电耦合，从 HDF5 提取电荷与表面位移 | 两列复导纳、跨 gap 位移、压电张量置零的直通对照 |
| `field` / 膜式传感器 | `modules/mems` 将电极面按材料厚度生成力学层，准备 P2 轴对称机械–静电–声学耦合模型，在 openCFS 中逐工况做谐响应 | 频率、导纳/阻抗、发射声压、开短路接收数据、电荷与互易性核查 |
| `fit` / SAW | 表面位移分解正、反水平方向传播波，识别传播时延/衰减；Foster 模型拟合自导纳，结合电直通和传播段拟合跨端口导纳；ngspice 重放 | 两端口器件、双激励及带载三份激励网表，复 S 与群时延对照 |
| `fit` / 膜式传感器 | 单模态 BVD 支路与两个压力受控源联合辨识，ngspice 独立执行阻抗、短路、开路、带载四个分析 | 四引脚子电路、四份激励网表、逐频复数对照及训练/留出误差 |

### 输入约定

每个算例目录包含 `geometry.geo`、`materials.json`、`simulation.json`。宿主提供 `--mesh` 时程序使用给定的 Gmsh MSH 2.2 ASCII 一阶二维网格，同时保留权威 GEO 供审计。需要面域和边界物理组、SI 长度、正向频率和一致的电极语义。主体与薄金属的厚度、材料张量、端口顺序和观察位置应与选用的物理配置一致。宿主可从相应示例的三份输入派生自己的器件。

| 配置 | 主要字段 | 当前求解范围 |
| --- | --- | --- |
| `multipeec-saw-piezo-field-v1` | `sweep.start_hz/stop_hz/points`、`field`、`integration.gap_left_m/gap_right_m/carrier_hz/surface_points/phase_velocity_min_m_s/phase_velocity_max_m_s`、`source_ohm/load_ohm/reference_impedance_ohm` | 截面平面应变、指定二维 IDT 电极、两组独立差模电驱动。均匀扫频至少 25 点，载频两侧各保留至少两个点，采样密度需满足空间 Nyquist 条件 |
| `multipeec-pmut-simulation-v1` | `sensor_sweep_hz.start/stop/step`、`mems_field.physical_groups/material_keys/incidence`、`mems_field.calibration_charge_C`、`observation.position_r_z_m`、`excitation`、`readout` | 轴对称、小信号、分层压电膜；固支外缘、自由背面、前侧空气域及一阶吸收外边界。支持刚性挡板正入射或指定前表面法向压力。电路辨识至少九个频点 |

### SAW 场端口与传输线

用两次独立电压激励提取差模 $Y_{11},Y_{12},Y_{21},Y_{22}$，电流方向流入器件。器件端口排序和单位见 `02-field/port-model.json`。弹性体中压电张量置零的对照用于辨识冻结在载频的静电/介电直通。跨 gap 的正反向两波拟合给出载频相位延迟，空间群延迟取载频及其相邻两频点的相位斜率。最终网络含匹配的等效电传输线以及受控源。电路内部的 1 Ω 是行波坐标归一化，输入端外部源电阻、输出端负载及 S 参数参考阻抗分别由算例声明。

若空间衰减一致性门槛未通过，`attenuation_identified=false`，模型导出无损传播近似并保留有符号拟合量。正向和反向 IDT 的单独绝对效率无法由两端口的联合传输响应唯一确定。组延迟使用相位展开，低传输幅值和粗频率采样均可造成较大误差。场与电路在指定参考阻抗下比较复 S，误差量为 $|S_{field}-S_{SPICE}|$。

### 膜式传感器场端口与声压

在同一网格上执行电压发射、已知总电荷标定、开路受压、短路受压四个工况。电流进入顶电极，电压为顶减底，采用 RMS 和 $\exp(+j\omega t)$。电导纳通过总电荷与标定电压求取。发射场的位移积分结合带符号的法向压力，通过虚功互易关系得到每 Pa 短路电流。独立浮置电极场解给出开路电压，直接表面电荷通量保存在核查表。在挡板正入射例中，单位自由场入射压力对应两倍阻塞压力；直接施加压力例以给定表面牵引为参考。

场结果给出指定观察点 $p_{tx}/V$、原生开路 $V_{oc}/p$、短路 $I_{sc}/p$ 和中心位移。等效电路支持电阻抗和压电接收读出；发射声压保留在场结果。读出带载电压以场端 Norton 方程接入配置的 $R\parallel C$ 求得。对机械/声学边界、压力加载面或介质作变更后需重新求解场。模型、电端及压力控制源的逐项映射见 [膜式电路接口](mems-circuit.md)。

## 产物与归属

- SAW 的场级数据位于 `02-field/wide/field_y.csv`、`02-field/surface.csv`、`02-field/clamped/field_y.csv`；器件与三个激励存于 `03-fit/circuit`。 `03-fit/circuit/wide/field-spice.csv` 是场与 ngspice 的对照，原生 RAW 保存在同目录。
- 膜式传感器的原生场级数据位于 `02-field/solver/field.csv`，四工况和频次清单位于 `02-field/solver`。 `03-fit/circuit` 保存器件、激励及模型系数，`03-fit/raw` 保存每个 ngspice 任务的原生复数结果，`03-fit/validation` 保存对照。
- 频率、几何、材料和 readout 来自算例。有限元矩阵及谐响应由随包 openCFS 计算，C++ 模块负责输入映射、源/端口定义、场量积分、模型辨识和网表导出。宿主可使用三阶段接口独立查看或消费每一层产物。
- 阶段执行、场/网格收敛、降阶误差和实验验证分别检查。某一阶段完成表示其契约和已登记的检查通过；具体物理精度、参数来源和未验证项以各案例报告和机器记录为准。
