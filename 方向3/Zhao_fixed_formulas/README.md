# 固定门限下的两组残差校正实验

[返回方向 3](../README.md) · [下载 (k−9)/4 工程](https://raw.githubusercontent.com/zhl0002/16bit-SAR-ADC-SRM-Innovations/main/%E6%96%B9%E5%90%913/Zhao_fixed_formulas/ALA_k9_div4.zip) · [下载 (2k−20)/10 工程](https://raw.githubusercontent.com/zhl0002/16bit-SAR-ADC-SRM-Innovations/main/%E6%96%B9%E5%90%913/Zhao_fixed_formulas/ALA_nine.zip)

两组实验都采用 Zhao 架构的 16 位、1 MS/s 行为模型。常规 SAR 转换结束后保持 CDAC 不动，统计额外比较中正判决的次数 $k$，再把估计残差加到常规数字输出。输入幅度为 −2.5 dBFS，单端末级步长 $\Delta=42.713716\,\mu\mathrm{V}$。下表给出每个频点 12 组、每组 100 000 点的平均 SNDR。两组实验的比较器噪声不同，适合在同一公式内比较拍数的影响。

| 校正量（LSB） | 比较器噪声 RMS | 额外比较次数 | 1.03 kHz | 478 kHz |
|---|---:|---:|---:|---:|
| $(k-9)/4$ | 1.5 LSB | 10 | 92.55 dB | 92.64 dB |
| $(k-9)/4$ | 1.5 LSB | 18 | 95.02 dB | 95.05 dB |
| $(2k-20)/10$ | 38 µV，约 0.890 LSB | 10 | 95.38 dB | 95.42 dB |
| $(2k-20)/10$ | 38 µV，约 0.890 LSB | 20 | 95.52 dB | 95.53 dB |

## 1. 比较器噪声为 1.5 LSB，比较 10 次和 18 次

$$
\hat V_{\mathrm{res}}=\frac{k-9}{4}\Delta
$$

![1.5 LSB 下的两种比较次数与 SNDR](ALA_k9_div4/SNDR.png)

[运行说明](ALA_k9_div4/) · [MATLAB 源码](ALA_k9_div4/sar_ala_k9_div4.m) · [工作点数据](ALA_k9_div4/results.csv) · [频谱图](ALA_k9_div4/FFT.png) · [噪声扫描图](ALA_k9_div4/noise_sweep.png) · [扫描数据](ALA_k9_div4/sweep.csv)

## 2. 比较器噪声为 38 µV，比较 10 次和 20 次

$$
\hat V_{\mathrm{res}}=\frac{2k-20}{10}\Delta
$$

保留原始九组对照。目标结果为紫色的 **Fixed10** 和 **Fixed20**。10 次时该公式与原式 $(2k-N)/N$ 相差恒定的 −1 LSB。SNDR 计算剔除直流，因此两条 SNDR 曲线重合。两组实验的 10 次结果均保留了这一偏置，可在各自的 `OutputDC_uV` 列查看。

![九组对照中的固定公式 SNDR](ALA_nine/SNDR.png)

[运行说明](ALA_nine/) · [MATLAB 源码](ALA_nine/sar_ala_nine.m) · [工作点数据](ALA_nine/results.csv) · [频谱图](ALA_nine/FFT.png) · [噪声扫描图](ALA_nine/noise_sweep.png) · [扫描数据](ALA_nine/sweep.csv)

## 复现步骤

解压对应的 ZIP，将 MATLAB 当前目录切换到包含 `.m` 文件的文件夹。第一组运行 `results = sar_ala_k9_div4;`，第二组运行 `results = sar_ala_nine;`。压缩包包含脚本、说明、PNG 和 CSV。较大的 `records.mat` 为程序运行时生成的波形及统计记录，未随包分发。重新运行会覆盖该目录下同名结果文件。