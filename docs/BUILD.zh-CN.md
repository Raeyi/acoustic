# Windows x64 编译与分发目录

解压 SDK 后可以直接运行 `bin\acoustic-run.exe --help`。预编译的 C++ 程序与求解器均已随包，案例复跑只需一条原生命令。

```text
bin\acoustic-run.exe all --case examples\mems-pmut-sensor --run runs\pmut-replay
```

## 重编译程序

使用支持 C++17 的 Visual Studio 2022 x64 工具链和 CMake 3.24 或更新版本。在 SDK 根目录执行如下命令。

```text
cmake -S source -B build-native -G "Visual Studio 17 2022" -A x64
cmake --build build-native --config Release --parallel
cmake --install build-native --config Release --prefix rebuilt
```

顶层 CMake 工程编译 SAW 静态库、MEMS 静态库、工作程序和原生作业入口。安装目标 `rebuilt` 含本次构建的 `bin`、`include` 和 `lib`。第三方求解器仍从发布包的 `runtime` 读取。保留原始交付目录并使用相对当前目录的 `--runtime` 可重测新构建。

```text
rebuilt\bin\acoustic-run.exe all --case examples\dual-idt --run runs\rebuilt-saw --runtime runtime
rebuilt\bin\acoustic-run.exe all --case examples\mems-thin-film-pressure --run runs\rebuilt-film --runtime runtime
```

| 目录或构建目标 | 内容 |
| --- | --- |
| `source/modules/acoustic-sdk`、`acoustic-run` | 使用 Win32 进程、日志和 SHA-256 接口的 C++17 编排程序 |
| `source/modules/saw`、`MultiPEEC::SAW` | 双 IDT 场输入、复导纳提取及其公开 C++ 接口，配套传播、辨识、比较程序 |
| `source/modules/mems`、`MultiPEEC::MEMS` | Gmsh/薄膜材料映射、openCFS 场解、单端口及压力受控电路、ngspice 验证 |
| `source/third_party` | 本次编译使用的网格读取组件和 picojson |
| `runtime` | 布局固定的 Gmsh、openCFS、HDF5 动态库、ngspice 原生运行时 |

## 宿主调用边界

平台集成的正式入口为 `bin/acoustic-run.exe`。Windows 进程接口可隔离 C++ 运行库 ABI；按阶段读取落盘数据便于独立验证，也支持保留现有的几何和网格能力。[界面与作业协议](ui-integration.md)

需要直接调用单个计算模块的 C++ 宿主可在同一 CMake 工程中链接 `MultiPEEC::SAW` 或 `MultiPEEC::MEMS`。接口见 `include/multipeec/saw_field.hpp`、`saw_identify.hpp`、`mems_field.hpp`、`mems_circuit.hpp`。API 使用 STL 与 `std::filesystem::path`，需相容的 x64 MSVC、Release 运行库及异常处理方式。发生异常时保留输出目录、原生日志和退出信息。调用 `run_field` 时显式传入本包 openCFS 可执行文件路径以及 HDF5 DLL 的目录，膜式降阶和验证分别调用 `fit_circuit`、`verify_circuit`。

`docs/static-library-qa.json` 记录上一版 SAW SDK 的包外静态链接和网格读取测试，可追溯旧接口的验证范围。当前版本的两个物理族以新生成的案例运行目录、场求解账本、ngspice RAW 和对应报告为验证依据。
