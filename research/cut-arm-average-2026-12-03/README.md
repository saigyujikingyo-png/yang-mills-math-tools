# 单星切口的外臂平均与对向三边路径估计

2026 年 12 月 3 日 · 数学工具卡 cut-arm-average · [本轮发行包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/cut-arm-average-2026-12-03)

[外臂证明及读数](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-arm-average-2026-12-03/research/cut-arm-average-2026-12-03/math_tools/handoffs/2026-12-03/cut-arm-average/ARMS.md)　[四钉解析推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-arm-average-2026-12-03/research/cut-arm-average-2026-12-03/math_tools/handoffs/2026-12-03/cut-arm-average/RADIAL.md)　[完整统计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-arm-average-2026-12-03/research/cut-arm-average-2026-12-03/math_tools/handoffs/2026-12-03/cut-arm-average/analysis.json)　[反向支撑检查](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-arm-average-2026-12-03/research/cut-arm-average-2026-12-03/math_tools/handoffs/2026-12-03/cut-arm-average/cones.py)　[复算入口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-arm-average-2026-12-03/research/cut-arm-average-2026-12-03/math_tools/handoffs/2026-12-03/cut-arm-average/check.py)

## 可接入的两项结果

**原场读数。** 在保持原切口权和反射方向的条件下，每份旧场取一个副本。距离 1、5、9 步的两条外臂分别可取 2、6、10 个合法中间读数，随后保留全部叉积。对每个单项独立追踪更新范围，既可共用一次辅助路径，也保留原 12 阶减去条件积分的零均值检验。两盒 6144 帧均为旧确认流，β 同为 2.299188，时间周期 288。表内为整条外链作单位的样本标准误之比，涵盖原投影参数区间。

| 盒 | 条件 12 一步增益 | 条件 12 四步增益 | 两主行最大绝对 t |
|---|---:|---:|---:|
| 4³ | 6.3529–6.4812 | 6.8183–6.8405 | <.492 |
| 6³ | 5.5854–5.6301 | 4.6242–4.6348 | <.467 |

同一 \(Pz_2\) 的读数仍未检出正号。零均值对照在平均后四行的绝对 t 都小于 1.196。只取末次更新，6³ 一步的该对照在参数右端约 +2.80 个标准误。两者均保留。新旧统计共用同一批外样本，逐链先作差。没有增加独立外链或汇合风险事件。这里未重做上游的 42 维全锥筛查。

**解析估计。** 在原各向同性 SU(2) 指定时间真空、偶立方周期边长至少四、β≥2 下，同一空间面除中心边外的三边共同转动，给出对向两枚钉的内积上端。另沿中心边方向取切片，逐项证明跨向项非负。两把修正径向试词都得到 \(\beta^2\mathcal N_\lambda<167\)，故 \(\mathcal Q\ge\mathcal R/334\)，原裸磁剪切的完整半步相对界至少 \(19/81181\)。若同一格的传播阶 Gram 绝对行和均至多 2，满足单独支付四分之一的阶数个数，任意固定面和条件均值、显式共同径向与未修正多仿射三类分别至多 27、20、14。这里只加强试词准入及筛选。仍须建立真实晚阶的共同正响应。

## 复算

在解压后的包根运行。Python 3、NumPy，标量检查用 Lean 4 的 Std，种子重放用 g++ 及 C++17。使用本机 g++ 13.3、禁用浮点收缩与树向量化的构建。默认核对四个报告和全部旧值，不联网。两种重播只在临时目录构建，逐项检查浮点位模式，换编译器或数学库可能改变末位。重播失败时应先查构建与原场对齐。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/cut-arm-average
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
python3 -B "$p/check.py" --lean --fixture
python3 -B "$p/check.py" --replay --jobs 8
~~~

原点对齐 165888 项，独立重建全部 552960 个归档数字。四项报告依次核查有理旋转及界、邻接和开路、合法支撑与越界反例、整链及全参数区间。26 条 Lean 只核标量。上游另复核 [0b9cc4e2 径向更正](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b9cc4e297febab8e51587053c1642ce55a87eb4/research/propagated-inner-arms-2026-12-03/scalar/shear_radial_cap.md) 和 [5ead37c3 原切口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5ead37c354f12075db11eb07569b8319a85907d4/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/cut-balance/README.md)，未把上游 19 条标量再计入本轮。原场仅继承 [8e742267 确认版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/z2-column-wall-2026-12-03)。[上游 50ab41f5 勘误](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b9cc4e297febab8e51587053c1642ce55a87eb4/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/inverse-colour/ERRATUM.md)继续有效。

**继续核查。** 在固定外场上重复独立辅助路径，分开估计可去除的臂噪声和给定外场后剩下的方差。等成本比较时应计入辅助更新工作量。择重需独立训练及冻结确认。对解析式优先检查对向三边路径的条件独立、沿中心边取向时规范投影以及两组径向系数。真实时间真空的谱底判据使用普通幂，须先逐固定阶匹配同一物理时间和同一相，随后再取无界阶。有限圆投影差与全谱间隙之间仍有这个缺口。

12 月 3 日核对项目 11 组公开索引，包括 GitHub、arXiv、INSPIRE、[OpenAI 数学手稿](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic formal-math](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336)及 [DeepMind Superhuman](https://github.com/google-deepmind/superhuman/commit/9b620a92886b3a7655b30ddcfe36e725e9596509)。本轮只采用可直接验证的正转移、Bessel 递推及分层更新原理，见两页推导。没有从这些外部索引引入动力学前提。
