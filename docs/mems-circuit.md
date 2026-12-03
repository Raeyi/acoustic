# 压电膜式声学传感器的电路接口

`mems-circuit` 将同一几何、材料和声学边界下的复电导纳与压力接收响应转换成可接入前置放大器的 SPICE 子电路。程序运行时只需 C++ 模块和 ngspice。场求解、输入准备和整体工作流由 SDK 的原生入口处理。

## 电端口与压力输入

子电路实例为 `Xdevice ep en p pr mems_sensor`。电压为顶电极减去回流电极电位，电流正方向流入顶电极。采用 RMS 相量和 `exp(+jωt)`。压力控制输入 `V(p,pr)` 的 1 V 表示 1 Pa，作用面及正方向继承 `simulation.json` 的 `excitation.rx_reference`。在刚性挡板入射模式下给入射波幅值，反射引起的阻塞压力因子已经包含在场解中。在施加前表面压力的模式下给指定的表面压力幅值。模型输出一份压力定义到 `model.json`。

定义电短路时每单位压力的端口电流为 $I_s$，零压力端口导纳为 $Y$。在给定负载 $Y_L=1/R_L+j\omega C_L$ 下，

$$ I=YV+I_s p,\qquad V_{oc}/p=-I_s/Y,\qquad V_L/p=-I_s/(Y+Y_L). $$

压力端是高输入阻抗的受控信号端。声腔、阻尼和辐射对机械振动的影响已经包含在用于提取的场模型中。改变背腔、流体或入射方式需要重新生成场解。该端的支路电流不能当作体积速度用于连接第二个声学负载。

## 从场量映射至电路

对共振频率 $f_m$ 和加载品质因子 $Q$ 定义 $H(f)=[1+jQ(f/f_m-f_m/f)]^{-1}$。在同一组训练频点上辨识电与压力两组复相量，

$$ Y=G_0+j\omega C_0+G_m H,\qquad I_s=j\omega C_p+I_m H. $$

| 场中行为 | 系数与单位 | SPICE 实现 |
| --- | --- | --- |
| 带内背景电荷储能及损耗 | $C_0$ (F)、$G_0$ (S) | 静电容与并联电导，$G_0=0$ 时省略电阻 |
| 同一膜片模态的储能和总损耗 | $f_m$ (Hz)、$Q$、$G_m$ (S) | 串联 $R_m=1/G_m$、$L_m=Q/(2\pi f_m G_m)$、$C_m=G_m/(2\pi f_m Q)$ |
| 每单位压力引起的非共振电荷 | 带符号的 $C_p$ (C/Pa) | 串入静电容下端的受控电压源，增益 $-C_p/C_0$ (V/Pa) |
| 声压驱动模态所产生的接收电流 | 带符号的 $I_m$ (A/Pa) | 串入动支路下端的受控电压源，增益 $-I_m/G_m$ (V/Pa) |

固定极点后，以实系数同时拟合复数的实部和虚部。保证 $C_0,G_m>0$、$G_0\ge0$。搜索范围由训练频率给定，品质因子搜索区间为 0.5 至 10000。相对残差加权使用各自训练峰值的 3% 作为分母下限，避免接近零的相量主导结果。每三行中索引为 2 的样本留出，从零开始计数。全部原生开路电压均保留作交叉检验。$Q$ 来自电与声接收共用的复极点。单独的机械质量、有效受压面积、压电变压器变比以及结构损耗和辐射损耗的各自份额无法从这两个响应唯一分离。

## 原生 API 和中间文件

`multipeec/mems_circuit.hpp` 中的 `fit_circuit`、`verify_circuit` 可由宿主直接调用。命令行签名如下。

```text
mems-circuit fit FIELD.csv simulation.json NEW_CIRCUIT_DIR
mems-circuit verify FIELD.csv simulation.json CIRCUIT_DIR RAW_DIR NEW_VALIDATION_DIR
```

输入 CSV 使用 SI 单位，列名为 `frequency_hz`、`y_S_real/imag`、`i_sc_A_per_Pa_real/imag`、`voc_V_per_Pa_real/imag`。其中 `/imag` 表示同一前缀加 `_imag` 的独立列。至少需要九个递增的正频点。若配置含 `sensor_sweep_hz`，程序逐点核对频率与起点、终点、步长。配置需声明 `readout.resistance_ohm`、`readout.capacitance_F`、`excitation.tx_voltage_rms_V`、`excitation.rx_incident_pressure_rms_Pa`、`excitation.rx_reference`。输出目录要求是新目录，保留此前结果。

| 文件 | 工作点或结果 |
| --- | --- |
| `device.sp`、`model.json` | 四引脚子电路、模态系数与 SI 单位、压力定义、激励与读出 |
| `impedance.sp` | 压力源置零，以指定 RMS 电压驱动，$Z=-V_{drive}/I(Vdrive)$ |
| `receive_short.sp` | 施加指定 RMS 压力，零伏电源短接电端，$I_s=-I(Vshort)/p$ |
| `receive_open.sp` | 施加指定 RMS 压力，读出端加 $10^{15}$ Ω 数值泄放电阻以提供直流通路 |
| `receive_loaded.sp` | 施加指定 RMS 压力并接入用户给定的并联 R、C，输出 $V/p$ |
| `comparison.csv` | 每频点的场参考、ngspice 和模型公式结果，以及训练/留出标记 |
| `validation.json` | 全复数归一均方根误差、绝对误差、相对参考峰值的最大误差及重放门槛 |

每个激励文件包含源、终端和所有 AC 分析行，在器件文件所在目录运行即可解析 `.include device.sp`。四份不同名 RAW 对应四个激励文件，例如 `ngspice -b -r receive_loaded.raw receive_loaded.sp`。输出原始电压和电流采用配置的激励幅值，验证程序再换算为阻抗及每 Pa 灵敏度。使用二进制原生 RAW 时需要与读取端相同的双精度字节序。

开路参考为独立浮置电极场解。带载参考由场导纳、短路接收电流和外接导纳按上式计算。短路场量的提取方法在场模块记录中给出。验证将 SPICE 与模型公式的每项最大复误差除以该项参考峰值，限值为 $10^{-7}$。场模型的拟合误差分训练和留出组原样记录。网格收敛及实测对照见案例报告。
