# GJ 10241 · TESS 重复深暗降候选

2026-12-25 · 邻近恒星目录观测补遗

两段相隔约五年的 TESS 光变中，目标都出现了相似的深暗降。建议保留为**食双星候选**，待更多食时、像素级定位或视向速度资料验证。当前资料不支持指定唯一周期、拆分组件或增加已确认行星数。

![S30 和 S97 的实测光变叠图](gj10241.png)

## 编号与距离

| 字段 | 核对值 |
|---|---|
| CNS5id / GJ | 445 / 10241 |
| TIC / 2MASS | 10863087 / J01434512-0602400 |
| Gaia DR3 source_id | 2479453696216295296 |
| CNS5 更新版视差 | 46.7251 ± 0.1526 mas |
| 按全精度视差折算 | 21.40 pc，约 69.8 光年 |
| Gaia DR3 原始视差 | 46.7046 ± 0.0432 mas，RUWE 1.63 |
| 收录建议 | 单独保留在补遗。主卷 CNS1 和 CNS2 的范围不含这个 GJ 编号。 |

匹配依据为 TIC 与 CNS5 中一致的 Gaia 长编号，并对照自行和天区。视差沿用项目的 CNS5 更新版口径。CNS5 当前这一行列出 1 个组件。光变候选和 RUWE 都不能单独证实恒星伴星。主卷中的多星标志、组件和行星栏保持原状。

## 重新下载的观测

| TESS 扇区 | 暗降中心 BTJD | 中心 36 分钟暗降 | 连续三点平均的最大暗降 |
|---|---:|---:|---:|
| S30 | 2133.14096 | 29.73% | 30.97% |
| S97 | 3974.21988 | 28.92% | 30.69% |

时间为 BJD_TDB − 2457000。取 SPOC 两分钟产品中 QUALITY=0 且 SAP、PDCSAP 均有限的采样。暗降中心是按缺光量加权的时刻，表中精度仅供复现。用中心两侧 0.25–0.65 天内的中位数作参考。SAP 中心暗降为 29.76% 和 29.24%。差分像在目标附近，用圆高斯拟合得到的中心距像素文件头参考点约 0.12、0.17 像素。该算法未使用专门的 PRF 标定，不能排除极近的混光。Gaia DR3 在 0.012° 半径内的本次查询仅返回目标一条。

另查 S3、S108，按相同深暗降阈值未见类似事件。若假设两次为相同类型的周期性暗降，间隔 1841.078925 天允许多个整数分频。对 P ≥ 10 天，在预测中心 ±18 分钟内有至少 8 个有效采样且相对亮度中位数高于 97% 时排除该方案，184 种间隔分频中仍有 23 种未排除。未考虑主次食不同、食时变化或漏掉窄食，不能把间隔当周期。该筛选不提供概率。

[事件](events.csv) · [扇区与原始数据地址](sectors.csv) · [差分像](pixels.csv) · [周期排查](aliases_10863087.csv) · [测量来源](provenance.json)

## 复算

在 [sectors.csv](sectors.csv) 下载四份两分钟光变文件到 inputs 文件夹。S30 和 S97 另各取一份像素文件，将对应下载地址末尾的 `_lc.fits` 换成 `_tp.fits` 即可。安装 NumPy、SciPy 和 Astropy 后，在本目录运行 `python remeasure.py inputs rerun`。输出写入单独的 rerun 文件夹。

[相对光变数据](photometry.csv) · [离线复算脚本](remeasure.py)

## 资料

- [CNS5 持续更新版](https://dc.zah.uni-heidelberg.de/tableinfo/cns5update.main) · [CNS5 论文](https://doi.org/10.1051/0004-6361/202244250)
- [TIC 10863087](https://exofop.ipac.caltech.edu/tess/target.php?id=10863087) · [MAST TESS](https://archive.stsci.edu/missions-and-data/tess) · [Gaia Archive](https://gea.esac.esa.int/archive/)
- 资料来源包括 TESS、STScI/MAST、ESA Gaia 与 DPAC、CNS5 团队。项目观察笔记不宣称首次发现。