# 宿主界面与作业协议

Windows x64 宿主通过原生可执行文件 `bin/acoustic-run.exe` 提交作业。根目录下的 `runtime` 已含 Gmsh、openCFS、HDF5 运行库和 ngspice。宿主用进程 API 分别传递可执行路径与参数，为每次作业分配独立可写目录，即可把求解集成到现有工程界面。

## 可直接执行的调用

下列命令以解压后的 SDK 根目录为当前目录。命令中 `runs` 下的新任务目录由程序创建。日常集成使用同一正式入口。

```text
bin\acoustic-run.exe all --case examples\mems-thin-film-pressure --run runs\film-001
bin\acoustic-run.exe all --case examples\mems-pmut-sensor --run runs\pmut-001
bin\acoustic-run.exe all --case examples\dual-idt --run runs\saw-001
```

宿主有自己的网格时，可以逐阶段执行。下例的 `D:\host\device.msh` 由宿主提供，对应的 `--case` 目录仍须包含同一结构的三份权威输入。

```text
bin\acoustic-run.exe prepare --case examples\mems-thin-film-pressure --mesh D:\host\device.msh --run runs\film-002
bin\acoustic-run.exe field --run runs\film-002
bin\acoustic-run.exe fit --run runs\film-002
```

| 参数/动作 | 宿主行为 |
| --- | --- |
| `all` | 对新作业完成输入、场解、网表辨识和实际 ngspice 验证，返回最后执行状态 |
| `prepare` | 对新作业冻结 `--case` 和可选 `--mesh`；未提供网格时调用 Gmsh |
| `field` | 使用指定作业中已完成并通过哈希核验的 `01-input` |
| `fit` | 从已完成的 `01-input`、`02-field` 辨识模型并执行实际电路重放 |
| `--runtime DIR` | 可选。指向具有本包相同子目录结构的运行时根目录 |
| `--bin DIR` | 可选。指向 `saw-*`、`mems-*` 等配套原生工作程序目录 |

`--run` 在四种动作中均为必填。`all/prepare` 需要 `--case` 并可提供 `--mesh`。 `field/fit` 只接收现有运行目录和可选的程序路径。已经存在的阶段目录会触发错误，需在新运行目录重做相应作业以保留历史。

## 控件到输入的绑定

| 页面 | 输入或动作 | 服务端边界 |
| --- | --- | --- |
| 文件 | 打开设备案例目录，选择可选 MSH，选新运行目录 | 由 `simulation.json.schema` 选择物理族。显示 `materials.json.units` 与网格格式 |
| SAW | 扫频、载频、gap 端点、空间探针数、相速度搜索区间、源/负载/参考电阻 | 输入绑定 `sweep` 与 `integration`。场解后读取差模导纳与两端独立激励的表面位移 |
| 膜式 | 层材料与电极组映射、网格细化、开始/终止/步进、观察点、压电激励、压力参考、并联读出 R 和 C | 输入绑定 `mems_field`、`mesh`、`sensor_sweep_hz`、`observation`、`excitation`、`readout`。显示 Pa 是自由场入射或外加牵引 |
| 求解 | 连续运行或准备/场解/导出三个按钮 | 校验前序成功及 SHA-256，可读控制台获取当前阶段 |
| 电路 | 导出器件与激励 | 膜式子电路与激励应保留同目录关系，宿主给 ngspice 的工作目录设为 `03-fit/circuit` |

## 状态、诊断与图表

三个同期目录分别为 `01-input`、`02-field`、`03-fit`，每个目录写入 `status.json`。界面可以轮询状态，并在进程退出后收取文件。解析更新中的 JSON 时应容忍一次读取恰逢重写，下一轮重新读取。状态值依次为 `running` 及 `completed` 或 `failed`。成功记录的 `sha256` 字段列出阶段产物的哈希。失败时显示 `error` 和阶段内对应日志，保留已经产生的原始证据。

退出码 0 表示命令成功，非零时应保留 stderr 和退出码，并查询该阶段 `status.json`，参数或目录错误可能发生在创建阶段之前。每个已结束子进程的 `commands` 项提供原生程序名、参数、`exit_code`、`wall_s`、日志，能够取数时还带 `peak_rss_bytes_direct_process`。该内存数仅覆盖相应的直接子进程。四次 openCFS 的详细度量在膜式场模块的 `02-field/solver/execution.json` 中。

| 图表或结果 | 数据源及绘制方法 |
| --- | --- |
| SAW 两端口 | `02-field/wide/field_y.csv` 读复导纳，`03-fit/circuit/wide/field-spice.csv` 读场与电路对照。幅度电平、相位与时延分别标单位，指标采用复 S 的绝对差 |
| 膜式声电响应 | `02-field/solver/field.csv` 含 $Z$（Ω）、观察点 $p_{tx}/V$（Pa/V）、原生 $V_{oc}/p$（V/Pa）和中心位移。图标示正相量约定、压力参考及观察距离 |
| 膜式模型拟合 | `03-fit/validation/comparison.csv` 同行给出 `field_`、`spice_`、`analytic_model_` 的复相量，`role` 为 `train/holdout`。分别绘制开路、实际 R∥C 接收和阻抗。带载场参考图例注明“由场端口接入负载计算” |
| 验证和溯源 | 膜式包括 `03-fit/validation/validation.json` 和 `02-field/solver/port_checks.csv`，SAW 查看 `03-fit/propagation/propagation.json`、`03-fit/circuit/identification.json`。外部实测应有单独来源、单位及同一参考平面 |

公共 API、字段及对应的原生工作模块见 [开发说明](developer-guide.md)。电源和压力到 SPICE 节点的映射见 [膜式电路接口](mems-circuit.md)。
