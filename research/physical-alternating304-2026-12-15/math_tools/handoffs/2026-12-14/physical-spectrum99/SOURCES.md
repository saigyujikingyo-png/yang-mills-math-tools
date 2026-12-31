# 来源、证据界线与最小复核

2026 年 12 月 14 日 UTC。本分工只在指定目录作独立推导和离线复算。
全轮公开源扫描、阶段表和固定发布由主控汇总。
未重编十月工程，未把本页或前轮纸面推导标为 Lean 定理。

## 一　原对象和上游输入

* 十月 [OpenAI-YM-20261028 固定提交 3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)
  的原对象按 [第 83 轮 INPUT](../../2026-12-12/physical-rg83/INPUT.md)
  与 [第 98 轮来源核对](../../2026-12-13/physical-source98/SOURCES.md)。
  使用原表示和概率 Haar、原正向面、\(G.\mathrm{Simple}\) 及同一运行。
  不额外要求群连通。相的接口按
  [第 92 轮 PHASE](../../2026-12-13/physical-roofaudit92/PHASE.md)。
* [第 98 轮 TRACE](../../2026-12-13/physical-flow98/TRACE.md)、
  [BRIDGE](../../2026-12-13/physical-flow98/BRIDGE.md)
  是算术模型、正核和重合位置核查的对象。其 (60) 及统计同型式的漏项
  和四维连续群反例见 [AUDIT](AUDIT.md)。旧预算保留。
* [第 98 轮 LAW (6)](../../2026-12-13/physical-source98/LAW.md)
  的单面上尾来自删面后的字符非负。
  [AREA (E2)](AREA.md) 将其用于同一横向一步内的部分改价，
  不同切口之间另用 Hölder。只用单面时不需要这项扩展。
  [第 98 轮 CUT](../../2026-12-13/physical-orbit98/CUT.md)、
  [STRIPS](../../2026-12-13/physical-orbit98/STRIPS.md)
  供应原交换和尾点分带定义。
* [第 84 轮任意矩形](../../2026-12-12/physical-axis84/RECTANGLE.md)
  和 [UV (U1)](../../2026-12-12/physical-axis84/UV.md)
  分别给固定正形状热界和移动短轴的粗幂。
  只取得这些纸面输入时，(P1) 给面积乘对数固定次幂的规模。
  (Q1) 的有限格乘积支配不依赖这两页。
* [第 91 轮参数与矩形](../../2026-12-13/physical-renorm91/README.md)
  是本卷最重的纸面前提，特别是
  [CLOCK](../../2026-12-13/physical-renorm91/CLOCK.md)、
  [SUFFIX](../../2026-12-13/physical-renorm91/SUFFIX.md)、
  [ESCAPE](../../2026-12-13/physical-renorm91/ESCAPE.md)、
  [SCALING](../../2026-12-13/physical-renorm91/SCALING.md)。
  [MOVING](MOVING.md) 另逐处标出 SEAM、MULTI、COMPRESSION、
  SLICE 和长辅助积分的使用。若真实截取时钟或其稀疏网格转移不成立，
  本卷 (M3)–(U5)、(P2) 的锐对数因子和 (E6) 的移动尺度依据均需重查。
  (F3)、(P3)、(Q1)、(Q2) 有独立的有限格证明。
* [第 85 轮 PRESSURE (P6)](../../2026-12-12/physical-thermal85/PRESSURE.md)
  用在每个原盒的实形状聚点。[第 83 轮 CONE](../../2026-12-12/physical-cone83/CONE.md)
  提供同提取的低窗传递，[第 92 轮 ROOF](../../2026-12-13/physical-spectral92/ROOF.md)
  是另一项条件入口。没有从任一辅助时钟另取真空相。

[CLASSICAL](CLASSICAL.md)、[PATCH](PATCH.md) 和
[CONDITIONAL](CONDITIONAL.md) 的条件重抽、条件二阶矩、三项 Hölder
及小盒排布使用本卷 (Q1)，另无外部动力学输入。
[classical.py](classical.py) 用真正的非负正半定有限核检验
\(1/k\) 的门槛及其接近例。它们只检代数，不能把这些核当成 Wilson 作用。

## 二　本轮另查的公开论文

以下只用原文标出的数学背景或明确界，未以其它模型的结果代替本项目的 Wilson 输入。

* Andreas Winter，
  [arXiv:1507.07775v6，第 2 页引理 2](https://arxiv.org/pdf/1507.07775v6#page=2)。
  条件熵的连续模量只按被条件化系统的有限维数付费。
  [RECOVERY (R2)](RECOVERY.md) 的第一、二项用同一界及混合指示位证明。
  完整原片并非有限维，本卷先用 \(K_{s/2}\) 控制被删的热谱熵，
  再对截断后的 \(Y\) 使用此界。最小反查为全混合比特的成对纯化，
  若 \(BC\) 未与参考系统相关就无法恢复最大纠缠。
* D. Pérez-García、F. Verstraete、M. M. Wolf、J. I. Cirac，
  [arXiv:quant-ph/0608197v2，第 2.1–2.2 节](https://arxiv.org/pdf/quant-ph/0608197v2#page=3)。
  参考矩阵乘积态和完全正传递的写法。原文的有限辅助系统或规范形式
  不给这里的横向热迹上端。必须另证
  [STRIPS (Q3)–(Q5)](STRIPS.md) 的等值块投影、完整横传递和有符号矩阵的正上端。
  [quantum.py](quantum.py) 用真正非对角的翻转，漏掉恒等缓冲时答案为零。
* William Donnelly，
  [arXiv:1109.0036v2，第 2–4 页](https://arxiv.org/pdf/1109.0036v2#page=2)。
  原文说明边界规范自由度和表示分块对熵的贡献，采用横跨边的分割嵌入。
  本卷全边按尾点分组，结论限这种张量积分割。不能把原文的
  \(\log\dim V_\lambda\) 单项当作这里完整的面积系数。
  [check.py](check.py) 比较树与闭圈的边界报告。
* Đorđe Radičević，
  [arXiv:1509.08478v2，第 5.3 节](https://arxiv.org/pdf/1509.08478v2#page=21)，
  [期刊版 DOI 10.1007/JHEP04(2016)163](https://doi.org/10.1007/JHEP04%282016%29163)。
  该处研究弱耦合时软模的对数项，含二维空间的分析和试算。
  本卷 [AREA](AREA.md) 的主项按**每张切面的格点数**计，
  既不从该文的软模推得，也未算出它所讨论的普适有限项。
  最小复查是双矩形多出的两个点和每切面四组角链，
  见 [quantum.py](quantum.py) 的 300 组计数。

## 三　复算的边界

所有主断言由正文证明或明确条件给出。脚本仅核对有限代数、正向及反向几何、
小群或有理数据，输出中的小数用于阅读。复算不调用网络、系统时钟、
外部数据或第三方 Python 包。它没有运行四维生产规模的全部
4139 组压缩，也没有在任一原提取上认证低温幂。
