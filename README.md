# 点云球面重构与球心间距检验

从单站扫描点云估计球心和半径，再用**不同位置的球心三维间距**对照干涉仪位移。提供独立的 C++17 筛点和拟合函数、原始扫描文件、公开参考数据、逐站结果和复算脚本。

[处理方法](docs/method.md) · [数据与文件格式](data/README.md) · [分组统计](results/summary.csv) · [球心坐标与直径](results/centers.csv) · [全部间距偏差](results/pairs.csv) · [NIST 逐题结果](results/nist.csv)

**30M 的原始 XYZ 结果更好，12 月 18 日这组则是极坐标更好。** 以筛点后的等权正交拟合为例，前者在 30M 的间距 RMS 为 **0.1265 mm**，后者在 12 月 18 日为 **0.1658 mm**，各自 10 对间距都落在 ±0.300 mm 内。对新的实测批次，应在独立试验中确认坐标模型。

## 处理流程

![实测点云筛选后拟合，公开参考数据全点拟合，最后分别比对干涉仪和参考解](docs/flow.png)

处理过程保留原始点号。[DBSCAN](include/dbscan_filter.hpp) 只负责保留最大密度簇，[正交最小二乘](include/fit_sphere.hpp) 对传入的每一点等权拟合。干涉仪读数仅用于最后评价。半径自由求解，未引入随机误差。

## 主要实测结果

表中 RMS、最大绝对偏差均为 mm。两种算法在同一坐标路径使用完全相同的保留点。右列为原有 DBSCAN + soft-L1 鲁棒拟合的对照结果。

| 批次 | 坐标 | 等权球面 RMS | 等权间距 RMS | 等权最大绝对偏差 | 等权 ±0.300 mm 内 | 原鲁棒间距 RMS |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1M_15 | XYZ | 0.1894 | **0.0872** | 0.1430 | 10/10 | 0.0741 |
| 1M_15 | 极坐标 | 0.1903 | 0.3240 | 0.5554 | 6/10 | 0.3201 |
| 1M_7599 | XYZ | 0.1214 | **0.0251** | 0.0490 | 10/10 | 0.0211 |
| 1M_7599 | 极坐标 | 0.1220 | 0.3038 | 0.5649 | 6/10 | 0.2992 |
| 30M | XYZ | 0.2113 | **0.1265** | 0.2202 | 10/10 | 0.1312 |
| 30M | 极坐标 | 0.2112 | 0.4151 | 0.6529 | 4/10 | 0.4061 |
| 12 月 18 日 | XYZ | 0.2144 | 0.2818 | 0.5126 | 7/10 | 0.3412 |
| 12 月 18 日 | 极坐标 | 0.2148 | **0.1658** | 0.2746 | 10/10 | 0.1273 |

12 月 18 日的 5 站使用[历史拟合记录](data/20261218/fit_snapshot.json)复算间距，原始 TXT 暂缺。其余 54 个扫描文件从原始记录重新拟合。详见[数据来源](data/README.md)。

![两批实测在十个位置对上的间距偏差，浅蓝带表示允许范围](docs/pairs.png)

**偏差 = 球心间距 − 干涉仪读数差的绝对值。** 例如 30M 位置 1 至 5 的 XYZ 间距为 399.778247 mm，干涉仪为 399.840800 mm，偏差 −0.062553 mm。最大绝对偏差出现在位置 3 至 5，偏差 −0.220168 mm。5 个球心组成 10 对间距，各对共享位置，不能视作 10 次独立重复试验。

### 为什么还要看球面残差

![30M 实测球冠覆盖范围与保留点的球面残差分布](docs/cap.png)

30M 位置 1 只扫描到一个小球冠。两种坐标的球面残差相近，但球心间距 RMS 相差约 0.289 mm。局部球冠拟合得好，依然可能出现半径与球心一起偏移的情况。完整的直径和球心坐标见 [centers.csv](results/centers.csv)。

### 早期不调焦数据

统一改用自由球拟合，以下为原始 XYZ 路径的等权**间距 RMS**，单位 mm。横向只比较同一批次各点数设置。

| 批次 | 100 点 | 625 点 | 2500 点 |
| --- | ---: | ---: | ---: |
| 多距离 1 m | 39.9488 | 40.0333 | 39.9971 |
| 多距离 15 m | 3.0055 | 3.1049 | 3.0767 |
| 多距离 30 m | 1.7899 | 1.7790 | 1.8265 |
| 不调焦 2 | 10.7171 | 10.6813 | 未采集 |

这些批次与上面的 30M 来自不同采集文件。增加点数没有稳定降低间距偏差。旧批次的角度编码、补偿方式以及扫描异常记录见[数据说明](data/README.md)。现有数据缺少逐站姿态，未做阿贝修正。分析见[误差来源与限制](docs/method.md)。

## NIST 公开球面自检

使用 [NIST 公开练习数据](https://www.nist.gov/pml/sensor-science/dimensional-metrology/algorithm-testing) 中的 30 组球面。按本项目设定，球心三维偏差和半径绝对偏差必须同时严格小于 0.0001 mm。

| 算法 | 两项均达标 | 最大球心偏差 / mm | 最大半径绝对偏差 / mm |
| --- | ---: | ---: | ---: |
| 全点等权正交最小二乘 | **30/30** | 6.8973 × 10⁻⁹ | 2.6266 × 10⁻⁹ |
| 原 DBSCAN + soft-L1 | 21/30 | 0.064539 | 0.022420 |

[每题输入与参考解](data/nist_sphere/) · [每题计算值和判定](results/nist.csv)。这些偏差衡量给定点集上软件与参考解的一致性。未做 PTB TraCIM 正式认证，不能据此推断实测设备具有纳米级精度。

## C++17 调用

将 `include` 加入头文件搜索路径即可，无第三方 C++ 依赖。单站输入为 `std::vector<std::array<double, 3>>`，输出为球心的三个坐标和半径，单位 mm。

```cpp
#include "fit_sphere.hpp"
#include "dbscan_filter.hpp"

spherefit::Sphere rebuild(const std::vector<std::array<double, 3>>& xyz) {
    const auto selected = spherefit::dbscanFilter(xyz);
    return spherefit::fitSphere(selected);
}
```

对已经整理好的全点参考题直接调用 `spherefit::fitSphere(xyz)`。返回值包含 `center[0..2]`、`radius`。输入需至少 4 个有限且能确定球面的点，退化输入和迭代失败会抛出异常。旧版头文件与新版同名，仅供[独立对照编译](tools/reproduce.py)。

## 本地复算

用 Python 3.10 以上版本、NumPy 和支持 C++17 的 g++。将编译器加入 PATH，在仓库根目录运行以下命令。

```sh
python -m pip install numpy
python tools/reproduce.py --check
```

脚本先校验输入 SHA-256，在临时目录编译三个程序，结果写入 `build/`，与 `results/` 中五份表逐行比较。编译器可用 `--compiler clang++` 指定。CSV 默认保留计算精度，图表按需舍入。

如需取出筛选后的点云，运行 `python tools/reproduce.py --check --export-xyz`。程序在 `build/selected/批次/坐标路径/` 下按原文件名生成 TXT，每行 `x,y,z`，无表头。只导出有原始坐标的实测文件，点坐标未投影到拟合球面。

可选的独立验证使用 scikit-learn 复核所选点号，SciPy 复核等权球参数，再从球心重算每对距离。绘图另需 Matplotlib 和中文字体，例如 Noto Sans CJK SC。

```sh
python -m pip install scipy scikit-learn matplotlib
python tests/verify.py
python tools/figures.py
```

### 文件索引

| 文件 | 内容 |
| --- | --- |
| [data/](data/) | 实测 TXT、NIST 球面数据、输入清单与来源说明 |
| [results/selected_ids.csv](results/selected_ids.csv) | 每站保留的原始点号，按空格分隔 |
| [results/centers.csv](results/centers.csv) | 每站球心、半径、直径、原始与保留点数、球面残差 |
| [results/pairs.csv](results/pairs.csv) | 所有 274 行位置对结果，按批次、坐标和算法区分 |
| [results/summary.csv](results/summary.csv) | 每种配置的偏差均值、MAE、RMS、最大绝对偏差和范围内数量 |
| [results/nist.csv](results/nist.csv) | 两种算法各 30 组公开题对照 |
| [docs/flow.html](docs/flow.html) | 可离线打开的处理流程图源文件 |
| [docs/method.md](docs/method.md) | 坐标公式、筛选、迭代方法、精度定义和误差分析 |
