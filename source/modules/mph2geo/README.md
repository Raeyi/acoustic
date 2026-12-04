# MPH2GEO 1.4.0 · Windows x64

`mph2geo.exe` 从已保存的三维 COMSOL 模型读取几何和域材料，生成可用 Gmsh 打开的 GEO，以及与共享材料库配套的实体映射。转换使用模型副本，无需先求解或划分 COMSOL 网格。

## 输出光仿真 GEO

### 运行前准备

1. 在运行转换的 Windows x64 计算机上安装 COMSOL，并确认能从该模型导出 STEP（CAD Import Module、Design Module 或具备该能力的 LiveLink 许可）。程序默认通过本机回环连接启动 COMSOL 的 client-server 会话。自定义安装路径可将含 `comsol.exe` 的 `bin\win64` 目录加入当前进程的 `PATH`。
2. 解压交付包，在含 `mph2geo.exe` 的目录打开 PowerShell。单文件 EXE 已内嵌 Python、MPh、JPype、NumPy 和 Gmsh 4.11.1。可先运行 `.\mph2geo.exe --version` 核对版本。
3. 准备自己的 `.mph` 文件和可写的 schema 2 共享材料库。下面的命令沿用 Notion 页的示例目录，运行时把 `--mph` 改为实际模型路径。已有材料库直接使用其路径。首次建库时，新建 UTF-8 文本文件 `.\data\materials.json`，写入 `{"schemaVersion":2,"materials":[]}`。

### CLI 传参

```powershell
.\mph2geo.exe `
    --mph ".\demo\demo13\model.mph" `
    --materials-library ".\data\materials.json" `
    --output-geo ".\result\optic\model_optic.geo" `
    --output-mapping ".\result\optic\model_optic_mapping.json"
```

四个参数均必填。路径可用绝对路径或相对于当前工作目录的路径。

| 参数 | 传入内容 |
| --- | --- |
| `--mph` | 已保存且已完成三维几何构建的 COMSOL 模型文件。 |
| `--materials-library` | 已存在的可写材料库。按受支持的物性及规范化数值查重。匹配时复用已有 `materialId`，未匹配时登记新材料并写回此库。 |
| `--output-geo` | 输出几何文件的完整路径，建议使用 `.geo` 后缀。 |
| `--output-mapping` | 输出实体材料映射 JSON 的完整路径，可与 GEO 放在不同目录。 |

### 输出文件

```text
result/optic/
├── model_optic.geo
└── model_optic_mapping.json
```

- **model_optic.geo** 保存实体的形状、尺寸和位置，可单独用 Gmsh 打开或重新划网格。坐标沿用源几何的单位，文件中的 `dim` 表示每个坐标单位对应的米数。
- **model_optic_mapping.json** 用 `entities[].dimension` 和 `entities[].id` 定位 GEO 的几何实体，用 `entities[].materialId` 关联本次指定的材料库。未分配材料的域保留在 GEO 中，映射只列出有材料分配的实体。向下游传递结果时请同时提供对应的材料库。

### 模型范围与诊断

支持单套已构建的三维实体几何，包括平面边界和可用直线拉伸精确重建的等截面圆柱面、圆弧与通孔。自由曲面、装配、虚拟几何和网格定义的几何超出当前转换范围。程序会检查生成几何的尺寸、域边界及共享界面。

受支持的材料属性需要可解析为常数，且单位和张量形式能映射到材料库。没有材料库对应项的 COMSOL 属性会跳过。若已支持的属性使用表达式或无法确认单位，可在标准错误中查看具体材料和属性。

## 接入 Qt 桌面应用

用 `QProcess::setProgram` 指定 EXE，以 `setArguments` 传入四对参数。选项名和路径分别作为独立的 `QString` 传入，路径含空格时也无需在值内加引号。若传相对路径，用 `setWorkingDirectory` 明确基准目录。

用 `readyReadStandardOutput` 读取运行时解包、读取 COMSOL、生成 GEO 和写出材料映射的进度。进程正常退出且返回 `0` 后再读取结果。返回 `2` 表示命令行解析失败，`5` 表示文件检查、转换、校验或写出失败，详情见标准错误。读取映射时使用能无损表示 `uint64` 的类型保存材料 ID。

## 从源码构建

源码位于 `source/`，包含 C++17 CLI、COMSOL 的 Python 桥接代码、材料库实现、C++ 依赖和预置运行时资源。请在 Windows x64 上将 CMake 3.24 或更高版本、Ninja 和 MinGW-w64 的 `g++`、`windres` 加入 `PATH`。从解压目录打开 PowerShell，执行以下命令。

```powershell
Set-Location .\source
cmake --preset ninja-release
cmake --build --preset ninja-release
.\build\ninja-release\mph2geo.exe --version
```

上述构建使用 `source/runtime/mph-runtime.bin`，可离线生成单文件 EXE。本次重建使用 CMake 4.3.3、Ninja 1.13.2 和 GCC 16.1.0。需要更新嵌入依赖时，可使用 `source/scripts/build_mph_runtime.py` 重新生成资源。交付版采用 CPython 3.12.14、MPh 1.4.0、JPype1 1.7.1、NumPy 2.5.4 和 Gmsh 4.11.1。运行时第三方许可位于 `licenses/`。

命令示例与输出文件名沿用 [Notion · 物理模型解析 / MPH2GEO](https://app.notion.com/p/41b70e1859d480ef9c0bed6589ede1e4)。
