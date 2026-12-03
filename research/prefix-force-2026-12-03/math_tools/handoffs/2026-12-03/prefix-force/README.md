# 同源传播的逐列响应、整组替换与全阶平滑

2026 年 12 月 3 日，研究工具卡 prefix-force。固定普通 SU(2) Wilson 时间真空。这里的全阶指在同一空间格、同一波源上对所有 n 的结论。两盒的数值依赖原有统计输入。没有宣称证明连续质量间隙。

| 入口 | 给出的结果 |
|---|---|
| [全阶推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/PHYSICAL.md) | 对 \(U=P^d,\ z_n=(I-\Pi_{(I-U^4)v})U^{4n}v\)，平滑范数平方比至少为 v 上 U 的谱方差。再经真空单臂、生成树和空间换边，给 4³、6³ 的两步整组替换下端，代价随体积恶化。 |
| [不变子空间论文与阈值覆盖](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/ISP.md) | 查对原论文、Lean 构造和公开日志。把可求和误差改成同源相对误差。给定空间盒，一个有限分箱字典可统一近似所有 \(L^2\) 波的高斯增量。原 8,192 帧工作输入给 \(Pz_n\) 最优总体量除以 \(N_n\) 大于 \(2.18\,10^{-9},9.43\,10^{-10}\)。字典极大，系数随波变化。 |
| [整组核和阈值交叉](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/BUFFER.md) | 两侧真实缓冲的相对代价，混合片控制后的有符号成本，原 \(Pz_2\) 联合零响应诊断，倍圆标签的有理门槛。 |
| [逐列证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/PROOF.md) · [同帧读数](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/MEASURE.md) | 合法共同起点双分支的 \(1\le p\le2\) 版本、反向力差、中央色积分、151 项线性行。旧 6,144 帧回溯首步有正响应，原投影态的有限组得分仍跨零。 |
| [循环矩与新链](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/CYCLIC.md) | 224 层 \(h=a\) 的全阶矩放宽及唯一内部切换。新取 8 条训练及 32 条留出链，各 48 帧。四词和五词试验都跨零。 |
| [后验和反例](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/POSTERIOR.md) · [来源](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/SOURCES.md) | 真前缀与条件混合、外移长弧、六钉与反射核查。 |

## 复算

从下载包根目录执行。包内各推导之间用同级相对链接。本机版本为 Python 3、NumPy 1.26.4、SciPy 1.11.4、SymPy 1.12、g++ 13.3 和 Lean 4.36.0。要求支持 C++17。浮点报告按本机工具链逐字比较，跨平台末位可能不同。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/prefix-force
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --replay sample --jobs 4
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --replay full --jobs 6
~~~

第一条研究命令运行 16 项检查，含原仓三卡和 34 条本卡、29 条上游 Lean 标量核验。后两条分别抽样和全部重建种子，不覆写已归档数据。复算使用临时编译目录。正式运行已完成两批全种子重放，[288 层回单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/seed-force.json)包含原 374,784 项和新增 552,960 项，[224 层回单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/seed-cyclic.json)含 103,680 个双臂数值。Lean 检查只涉及列明的算术。

[阈值行生成器](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/prefix-force-2026-12-03/research/prefix-force-2026-12-03/math_tools/handoffs/2026-12-03/prefix-force/threshold.py)接收同方向两侧条件平移、阈值、外臂、冻结系数、同源分母读数和目标。先在允许读取的中央信息上分组。方向、阈值及分组系数都在训练后冻结。确认时按整链汇总原行，时间真空修正与分母同时支付。相邻帧不能当独立链。旧档没有新分箱和旋转接缝标签。

## 下一步

先用同一 \(Pz_2\) 比较小型嵌套阈值、合法端片分组和有符号交叉项，并把未覆盖的条件方差单列。继续追踪同一物理尺度下原谱方差、覆盖误差以及低能端，禁止把一次有限谱上端当统一间隙。
