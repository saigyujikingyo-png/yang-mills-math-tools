# 第 279 轮输入、复核和限度

2026-12-29。数学前件沿 [#277](../physical-peakrelay277/README.md) 的普通同史假设，使用其[固定开源版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d4d4049318ef4150db71e050a9a18bc9388d4284/research/physical-peakrelay277-2026-12-15)。同一普通热容峰的非空号 \(G\) 由预先固定的细网格和两端函数组成。S1 在 [SYNC](SYNC.md) 中若作式号指的是相位同步结论，主稿中若作热谱前件指的是 A277.1。没有混用 #278 的格密度与这里的网格数。各段的 \(K\) 按其定义分别可为网格长度、事件核、更新算子，主稿谱律只谈**辅助更新**。没有改底库及生产数据。发布承接[第 278 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/de08ae9073a92bdccc79a16a7b17e25a81787594/research/physical-spingate278-2026-12-15)。

本目录下运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`，需要项目既有 Lean 4.32 与 mathlib 缓存。省略 `--lean` 只做 Python 与 NumPy 检查。

* [同步](check_sync.py) 核 8364 组有理首次命中界、196608 条带权圆路径。[单片筛选](check_sharp.py) 核 936 组成组容斥与不等间距界、27 组带权角度与 Bayes 上界。
* [分块与秩](check.py) 在 192 组闭圆筛选中枚举 49152 个词，含 84 组非正半定的对称筛选。另核 147960 个环子集及 11670 组分点、972 个流量取等、11664 项秩预算、776 组有限谱律。125 项泊松误差用高精度十进制，仅数值对照。
* [原算子](check_moments.py) 核 1728 组有理迹差，1100 组不对易，1680 组严格。81 组重合记录、324 组加权下端、6160 项中心化后验迭代及 624 组双向交换。谱例为独立正时间模型或有限更新，用于核取等范围与可能的负谱。
* [交叠](check_clash.py) 核 2340 项匹配、5460 组三原子保留子集、12100 个凹上端支撑面与 1400 项阈值预算。[双片](check_pair.py) 核 16 张有限表的 1216 份稀有与普通记录，含 160 维合计的报告算子。详见[复核与反例](Audit.md)。
* [Audit.lean](Audit.lean) 有 45 条标量和有限和声明，逐条查公理白名单。包括二幂凸性、分块扣除、保平衡二次型、支持质量和标量迹差。没有形式化算子迹估计、逐号极小极大、原场事件选择、概率生成函数极限或 Wilson 上游。

同日检查十一组登记来源、[OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)和[六支 Wilson 反馈](../physical-incidence258/INPUT.md)。本轮没有新增外部数学前提。
