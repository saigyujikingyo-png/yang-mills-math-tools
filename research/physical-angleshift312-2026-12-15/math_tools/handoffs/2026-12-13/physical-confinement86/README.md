# 第 86 轮　真 Wilson 基本群通量、中心电荷与物理热谱

**尚未证明所有物理支撑相的正质量间隙。** 这一组纸面推导的主要进展是，在十月同一历史的普通 Wilson 方体上，把基本群六个周期的下端从裸面积推进到物理面积的 \(R^{o(1)}\) 倍。先固定 \(R\) 再取细化时，每个允许的基本群周期都严格存活。对于单连通群的非平凡外加中心扭曲，保留了另一个有限层判据，尚无相同的物理下端。以下均未作 Lean 形式化。

## 主结果与使用顺序

固定十月 \(G.\mathrm{Simple}\) 的原矩阵群、原表示和一份同时满足 Selected 与 Poetry 的历史。令 \(H=G^\circ,\ F=G/H,\ A=\ker(\widetilde H\to H)\)。在最细层以真实坏面附近的小盒修正有限商平坦场，若其四个绕圈全平凡，则将盒外边按有限标架带入 \(H\)，提升面后补闭，得到 \(u\in A^6\)。在有外自同构时，事件按存在一份标架给出指定值来计。

对每个 \(u\in A^6\)，[连通群 (123)](COARSE.md)、[一般群 (131)](EXTEND.md) 给
\[
   \liminf_{N\to\infty}\Pr_{N,p}
   \{\text{修正成功，有限绕圈全平凡，提升周期为 }u\}
              \ge e^{-C_\epsilon R^{2+\epsilon}}
                   \quad(\epsilon>0,\ R=\mathrm{period}(p)).
\]
更精确的层号和系数见原式。这个下端在 \(R\to\infty\) 仍可趋零。固定 \(p\) 的同一共同形状表上，[无孤立零点 (136)](NOZEROS.md) 将各 \(u\) 的严格正性从原方体延到所有正实矩形。原 \(SO(3)\) 的 \(64\) 种周期因而都存在。对每个磁三元组 \(m\in A^3\)，[物理能量 (126)–(128)](MAGNET.md) 给其最低能量上端 \(C R^{1+o(1)}\)。有分支时这里用带标架的热迹。上端不提供普通中性激发的正下端。

| 可逐项复核的环节 | 证明及用途 |
|---|---|
| 原细格事件与真谱 | [SPARSE](SPARSE.md)、[LIFT](LIFT.md)、[CUT](CUT.md)、[DUAL](DUAL.md) 从实际原作用读出六周期，保留所有电字符的整数正热谱。[MONOPOLE](MONOPOLE.md) 用逐片最短匹配把连通群单步核的全轨迹误差压至 \(C V_4 e^{-c\beta n_*}\)。|
| 非连通原群 | [COMPONENTS](COMPONENTS.md)、[COMBINED](COMBINED.md) 先补有限商，再把整套有限标架留在切片核中。[KYFAN](KYFAN.md) 给受普通核逐点支配的矩阵核的有序谱比较。|
| 粗层插入 | [INSERT (120)](INSERT.md) 在真第 \(m\) 层用环形规变插入任意增量，每面仍为 \(O(M_m^{7/10}/\sqrt{b_m})\)。含局部修盒、带符号气体和 Haar 球的总价至多 \(n_m^2\sqrt{b_m}M_m^{4/5}\)。|
| 穿过全部层 | [THREAD](THREAD.md)、[TRACK (115)](TRACK.md) 只比较首末层的合格读数，按很多横切片的非零绕圈同时计费。误读概率至多 \(\exp[-n_m^2\sqrt{b_m}M_m/(1+\log b_m)^P]\)。[BOXES (130)](BOXES.md) 给另一种几何证明，允许每个坏胞的全部后代失效，仍可用同一分量检测全部一、二周期。|
| 与原形状同列 | [COARSE](COARSE.md)、[EXTEND](EXTEND.md) 比较前两项指数。[NOZEROS](NOZEROS.md) 用逐点非负的辅助核处理六张缝的任意组合，并给最低能量重数的置换表示约束 (138)。|

这里 \(b_m=\bar\beta+c_G\log d_m\)，\(n_m=R d_m\)，\(M_m=\exp((\log\log b_m)^2)\)。在热谱提取中始终保留同一原裸耦合。没有声称两个不同规范群的独立构造等价。

## 和物理质量隙的接口

* [FORMS (29)–(34)](FORMS.md) 给同一提取上可用的普通正谱组合。以 \(SO(3)\) 为例，在共同空间 \((2s)^3\) 的两只实时间圆上，令 \(p=Z(2s)/Z(s)^2,\ r_t=P_t(0,0),\ v_t=E_{P_t}(-1)^{m\cdot e}\)。若同一实际大盒聚点满足 \(p\max\{1,r_{2s}/(8r_s^2),v_{2s}/v_s^2\}\ge0.93710\)，则各支撑相 \(\Delta_\xi\ge4\cdot10^{-6}/s\)。本轮没有证明该不等式。
* [FLUX](FLUX.md)、[LIMIT](LIMIT.md)、[CUBE](CUBE.md)、[SINGLE (43)](SINGLE.md) 给只检查一个真实方向的电中性热迹的途径。中心阶 \(k\ge2,\ K=k^2\)，若 \(1-Q(2s;(2s)^3)/Q(s;(2s)^3)^2\le\exp[-12000K(\log K)^2]\)，则 \(\Delta_\xi\ge0.1/(2s)\)。[ABSENCE](ABSENCE.md) 允许对确切缺失的扭曲降阶。此处仍需一次强纯度输入。
* 一张**外加**真中心缝若消失，[COLOURS (132)](COLOURS.md)、[CHANNEL (134)–(135)](CHANNEL.md) 证明在同一固定方体上，任一充分高的固定粗层必有三值读数，相邻两条间隔 \(R/4\) 的带几乎必同值，把后一条带作中心平移后几乎必不同值。两误差之和至多 \(C e^{-c x_m^2}\) 的细化上极限。反向有有限格上端 \(Z_h/Z\le3\sqrt{d}+\sqrt{e}\)。未排除这种读数。
* [FINITE](FINITE.md)、[AREA (58)](AREA.md) 给全谱路线的真实障碍。对十月允许的直积 \(H\times F\)，物理普通热谱有整体 \(h_F=|\operatorname{Hom}(\mathbb Z^4,F)|/|F|\) 重数因子。某些耦合的 \(H\times\mathbb Z_2\) 忠实表示里，有限格七个带电底能都严格正又超多项式趋零。此结论不涉及局部词在支撑相中的正能见证。
* 对连通群另有只用原作用的裸格比较。[FRAME](FRAME.md)、[SMOOTH](SMOOTH.md)、[DOUBLE](DOUBLE.md)、[MESH](MESH.md)、[SWEEP](SWEEP.md) 给逐层改进。[PAST](PAST.md)、[SPREAD (100)–(101)](SPREAD.md) 用四维严格过去插值和二维单位流得 \(-\log(a E_\chi^{\rm phys})\le C_{\mathbf L}D_\chi(1+\log\beta_N)^4\)。[ALLSIX](ALLSIX.md)、[SIXLOG (106)](SIXLOG.md) 控制所有外加及提升通量。这里 \(D_\chi\) 仍为发散的裸横面积。

## 输入与复算

十月源码固定为 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的发布包。原定理和量词见[逐行输入表](../../2026-12-12/physical-rg83/INPUT.md)。直接用到[删面 (184)](../../2026-12-12/variance64/TWIST.md)、[粗层棋盘 (P15)](../../2026-12-12/physical-rg83/CELLS.md)、[修盒 (P6)](../../2026-12-12/physical-rg83/FILL.md)、[气体 (P10)](../../2026-12-12/physical-rg83/GAS.md)、[换带 (P4)](../../2026-12-12/physical-rg83/THEOREM.md)、[热预算](../../2026-12-12/physical-density84/RECTANGLE.md)、[零温 (11)](../../2026-12-12/physical-cooling85/COOL.md) 和[支撑相下端 (7)](../../2026-12-12/physical-cone83/CONE.md)。这些前轮纸面结果是本目录的输入。比较文献见 [FORMS §4](FORMS.md) 与 [FRAME §4](FRAME.md)。

在本目录运行以下命令。源码校验的参数为含 SOURCES.sha256 的实际十月根目录。

~~~sh
python3 -B check.py --numpy
python3 -B stress.py
python3 -B chains.py
python3 -B channel.py
python3 -B audit.py /path/to/OpenAI-YM-20261028-3456e5e75cf8d4cd558955a5c7638fba2d68f464
~~~

脚本均已运行。固定清单及 23 份 Lean 文件摘要吻合。脚本检查了有限群计数、非分裂提升、192 组矩阵核、280 组插值、14040 个四元数面、7344 个逐层电面、7840 种游走切口、5000 组跨层间距和一次 \(SO(3)\) 六方向连续插入。另有 350 组局部闭流、528 组四段矩阵和 290 组最低能量置换谱。负例中两条相隔半圈的线可有两份不同同调的最短修正。小格 \(SO(3)\) 测试用近同一 Cartan 的非对易方向，任取正交轴时可能产生单极，故理论中保留了 (121) 的协变小差条件。有限检查不能代替概率界、谱极限和面积估计的证明。
