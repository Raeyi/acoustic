# Multi-PEEC 声学仿真 SDK

Windows x64 · C++17 · 压电声场、接收端口与 SPICE 电路联仿

## 首次运行

解压整个 RAR，在 SDK 根目录打开终端，直接运行本机程序。目录名可含空格。运行目录应选新路径。Gmsh、openCFS、HDF5 原生 DLL 和 ngspice 已放入 runtime/。目标机需要兼容的 Microsoft Visual C++ x64 运行库。

    .\bin\acoustic-run.exe all --case ".\examples\mems-pmut-sensor" --run ".\run-pmut"
    .\bin\acoustic-run.exe all --case ".\examples\mems-thin-film-pressure" --run ".\run-film"
    .\bin\acoustic-run.exe all --case ".\examples\dual-idt" --run ".\run-saw"

校验解压后的全部交付文件可运行 .\bin\acoustic-run.exe verify-package "."。

每个案例只有三份权威输入：geometry.geo、simulation.json 和 materials.json。由宿主直接供网格时，加 --mesh "D:\mesh\device.msh"；传入 Gmsh 2.2 ASCII 的一阶带物理标签网格。薄膜在场求解时使用二阶有限元形函数。模型类型由输入的物理 schema 选择。软件执行不读取 reference/、论文数据或案例目录名。

| 入口 | 输入 | 主要输出 |
|---|---|---|
| prepare | 三份输入，可选宿主网格 | 01-input/ 中的冻结输入、网格和 SHA-256 |
| field | 同一 run 的 01-input | 02-field/ 下的复数端口模型、原生 HDF5、频率台账和求解资源 |
| fit | 同一 run 的端口场解、读出配置 | 03-fit/ 下的器件及激励 .sp、ngspice RAW、场与电路比较 |

分阶段调用时，prepare 传 --case 和 --run；field 与 fit 只传 --run。读取各阶段 status.json 并检查进程退出码。失败时保留原目录，改过权威输入后在新目录重新执行。使用预编译应用无需 Python、脚本启动器、联网或安装解包工具。

## 案例与数据

| 示例目录 | 压力或电端定义 | 查看结果 |
|---|---|---|
| examples/mems-pmut-sensor | 715 µm ScAlN 圆膜。前侧刚性挡板正入射，1 MΩ 并联 10 pF | 开路与带载接收、输入阻抗、中心位移、10 mm 发射声压 |
| examples/mems-thin-film-pressure | 600 µm AlN 圆膜。指定前面压，500 kΩ 并联 27 pF，独立材料键、网格物理组 | 同一端口定义下的复数结果及 5 mm 发射声压 |
| examples/dual-idt | 双差分 IDT、独立两端激励、两端口复导纳 | S11、S21 等复数幅相和群时延，辨识传播段及衰减可信度 |

薄膜的 FEM 结果为 02-field/solver/field.csv。数字单位为 SI，复数为实、虚部两列。端口模型为 I = YV + Isc·p，I 为流入上电极的电流。场解直接给出浮置电极开路响应。带载场预测由该端口接入规定的并联 R、C 计算。发射声压取场探针。

器件网表位于 03-fit/circuit/device.sp。同目录下 impedance.sp、receive_short.sp、receive_open.sp、receive_loaded.sp 四份激励可独立回放；保存 .include 所用的相对目录。压力输入 1 V 表示 1 Pa；其归一化基准来自 simulation.json。03-fit/validation/comparison.csv 包含场、独立 ngspice 和解析电路的复数曲线。

## COMSOL 模型转换 mph2geo

`bin/mph2geo.exe` 是 SDK 随带的 COMSOL `.mph` 转 Gmsh GEO 工具，从已保存的三维 COMSOL 模型读取几何与域材料，生成可用 Gmsh 打开的 GEO，以及与共享材料库配套的实体映射。单文件 EXE 内嵌 Python、MPh、JPype、NumPy 和 Gmsh 4.11.1，目标机无需安装 Python 或网格工具；运行前需本机装有可从该模型导出 STEP 的 COMSOL。

    .\bin\mph2geo.exe --mph "D:\models\demo.mph" --materials-library "D:\data\materials.json" --output-geo "D:\out\demo.geo" --output-mapping "D:\out\demo_mapping.json"

四个参数均必填。输出 `.geo` 保存实体的形状、尺寸与位置，可单独用 Gmsh 划网格；`_mapping.json` 用实体 ID 关联材料库。退出码、传参与 Qt 接入详见 [source/modules/mph2geo/README.md](source/modules/mph2geo/README.md)。源码在 `source/modules/mph2geo/`，默认不参与 SDK 构建，传 `-DMULTIPEEC_MPH2GEO_BUILD=ON` 使其加入构建（需 MinGW-w64 与 RC）。内嵌运行时的第三方许可位于 `notices/mph2geo-runtime/`。

## 集成与验证

- [开发与数据接口](docs/developer-guide.md)、[界面接入](docs/ui-integration.md)、[编译说明](docs/BUILD.zh-CN.md)、[薄膜声路公式及网表](docs/mems-circuit.md)。
- 两档网格可用 bin/mems-mesh-check.exe COARSE_FIELD.csv FINE_FIELD.csv simulation.json NEW_DIR 做复数误差检查。通过返回 0，超限返回 2，输入或执行失败返回 1。逐频比较和失败记录与拟合误差分开保存。
- [薄膜传感器验证报告](reference/mems-sensors.pdf)含三维模型、网格、扫频比较、留出误差、文献同频对照和资源实测。reference/mems/ 提供复数 CSV、网表、逐频质量记录。reference/dual-idt-field-spice.pdf 是已有 SAW 研究报告；reference/saw-native/ 是本版原生运行的输出。
- 支持线性轴对称压电薄膜、外缘固支、自由背面和前侧声辐射。封闭背腔、残余应力、静电式电容换能、任意三维膜片和封装阵列尚待扩展。把传感器接到不同电路可复用 .sp；改变声学负载需重做场解。
- release-manifest.json 记录各文件的大小和 SHA-256。仓库源文件和应用程序使用同一构建定义，宿主可直接启动 acoustic-run.exe，或链接 CMake 目标 MultiPEEC::MEMS、MultiPEEC::SAW。
