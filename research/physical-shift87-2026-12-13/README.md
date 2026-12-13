# 第 87 轮　两带的相对平移、热动量和物理应力

本轮把共同正隙的一种充分检验缩到同一张普通四维周期盒的两条固定宽带，每次在两条带的对应小盒中各读一位。另给完整端片的比较、热动量的量化、应力曲线及局部实迹编码。**尚未证明这些检验在指定的四维 Wilson 作用上通过，克雷问题的质量间隙部分仍开放。** 下列结论以十月构造、同一物理历史和前轮纸面推导为前提，有限复算的范围见末节。

### 第一项实验

给定 \(C_0>0\)，沿指定的 \(R=\mathrm{period}(p)\)，一律先固定盒 \(R^4\) 和原提取，在该盒内细化 \(N\to\infty\)，再沿盒列扩盒。选定一根空间轴。在 \(l=\lceil (C_0/4)\log R\rceil\) 附近和关于时间零的镜像带各读一位。预先列好小盒读法和每项一个固定正概率。每票在同一构形上共选读法与整数位置，在两臂分别独立掷出 \(\eta^\pm=\pm1\)，沿该轴各移动 \(\eta^\pm\) 个物理单位，按真实粗化核读取 \(B^\pm\)。当 \(\eta^+B^+=\eta^-B^-\) 时记赞成。给定底场每票重新抽选，做 \(n_R\sim R^3/(1+\log R)^4\) 票，取奇数。胜率 \(p_{R,N}\) 包括原场和所有抽样。

\[
 \liminf_R\liminf_N p_{R,N}\ge1/2,\qquad
 \boxed{\quad\liminf_R\liminf_N p_{R,N}=1/2
           \quad\Longrightarrow\quad
       \Delta_\xi\ge3/C_0\quad\text{对每个指定支撑相}.\quad}
\]

[COINS (65)–(67)](math_tools/handoffs/2026-12-13/physical-shift87/COINS.md) 还可用其他票数、带噪读数。只要求上端趋于公平，无需规定趋近速度。不同票共享同一底场，不能当成独立的物理样本。目录在 [COARSE (61)–(64)](math_tools/handoffs/2026-12-13/physical-shift87/COARSE.md) 中指定，基本 \(SU(2)\) 可取各粗层的单条闭走线实迹加一枚独立币，或实迹的有理阈值。也可逐盒只选一项，按 (62) 检验一个对齐与错位的差。没有假设某一预先指定的方环覆盖全部慢谱。

### 同一原圆的端片

令 \(P_b\) 为相隔 \(b=2l\) 的两张完整空间片的真联合律，\(P_b^h\) 只移动其中一张 \(h\)，
\(B_b(h)=\int(\sqrt{dP_b}-\sqrt{dP_b^h})^2\)。可取 \(h=1\) 或 \(h=a\)，\(a\) 是格距。若任一支撑相在 \(0<E<g\) 有谱，则
\[
                  B_b(h)\ge c_g\min(1,h^2 R^3 e^{-2g b}).
\]
[ORDER (68)–(71)](math_tools/handoffs/2026-12-13/physical-shift87/ORDER.md) 保留有符号的误差项和逐样本下表，故此式即使 \(C_0g\ge3\) 仍成立。\(B_b(1)\) 的二重下极限为零已足以推出 \(3/C_0\)。若它还有 \(R^{-\eta+o(1)}\) 的上端，\(\eta>0\)，则给 \((3+\eta)/C_0\)。完整的推导依次使用以下内容。

| 证明 | 在论证中的作用 |
| --- | --- |
| [TWO](math_tools/handoffs/2026-12-13/physical-shift87/TWO.md) 及[独立复核](math_tools/handoffs/2026-12-13/physical-plaquette87/AUDIT.md) | 两条整带与最近两端片的距离平方之比在 1 至 2 之间。可逆核能任意接近 2。 |
| [SLIDE](math_tools/handoffs/2026-12-13/physical-shift87/SLIDE.md)、[EMPIRICAL](math_tools/handoffs/2026-12-13/physical-shift87/EMPIRICAL.md) | 固定小盒的低能跃迁先传给端片条件均值的随机 Gram，用两次时间差控制可能有负号的单次读数。 |
| [FIXED](math_tools/handoffs/2026-12-13/physical-shift87/FIXED.md)、[ANTISYMMETRIC](math_tools/handoffs/2026-12-13/physical-shift87/ANTISYMMETRIC.md) | 在可分辨的尺度只需一个固定阈值，两带可同宽。保留实际反射和平移后的空间平均。 |
| [FOUR (72)–(77)](math_tools/handoffs/2026-12-13/physical-shift87/FOUR.md) | 同盒重复布置 \(k\asymp R/\log R\) 对带，同时移动所有正带。若联合距离平方除 \(a^2\) 的上端为 \(R^{\delta+o(1)}\)，则每相 \(\Delta_\xi\ge(4-\delta)_+/C_0\)。时间反射奇性给额外计数。总费用须共同支付。 |
| [多位置](math_tools/handoffs/2026-12-13/physical-plaquette87/POSITIONS.md)、[实迹](math_tools/handoffs/2026-12-13/physical-plaquette87/SHIFT.md) | 对完整两片可先存原空间闭路的有限位实迹，再检验单位平移。连通群只用固定格长实迹，分支群另保留长路和随机偏移。 |

### 所有边框均收缩的拓扑限制

[FOREST (78)–(83)](math_tools/handoffs/2026-12-13/physical-shift87/FOREST.md) 允许先固定二周期森林。对中心有不分裂有限提升的群，如 \(SU(p^2)/\mathbb Z_p\)（\(p\) 为素数），充分大的每个固定裸 \(\beta\) 下，任何偶数块长在此最坏边框测试上必定失败。薄片相距半圈，各自影响局限在更新传播锥内，迫使高概率拓扑标签可加。只排除此类充分条件。

[REFLECT (84)–(88)](math_tools/handoffs/2026-12-13/physical-shift87/REFLECT.md) 直接对原 Wilson 转移保留非平凡磁接缝。二阶中心扭曲没有二阶提升时，空间反射插入的归一磁迹有指数小的上端。各固定有限物理空间的极限磁能级全部奇偶等重，允许磁能级全逃逸。换轴后，普通电负号和磁反射负号中至少一类在足够细长的盒上靠近普通真空；均没有给局域态的低窗构造。

**对第 265 阶段的直接订正。** [CUBIC (95)–(96)](math_tools/handoffs/2026-12-13/physical-shift87/CUBIC.md) 给同一类群的普通全迹上限。两张固定方向的中心薄片使四种磁反射分型热迹相等，第一轴换时后则看到普通电符号的三元组。空间三边同为 \(T\)，\(m=T/s\ge2\) 时，真空归一与否所得的 \(Z(2s)/Z(s)^2\) 在连续形状表不超过
\(\min\{1-3\sqrt3/8,2^{1/(m-1)}/4\}\)。[NOSEED](math_tools/handoffs/2026-12-13/physical-shift87/NOSEED.md) 另按四次与二次热矩比较。对 \(SO(6)\) 排除了两倍的 0.93710 和九倍的 1/2 两个输入，对 \(SU(2)\) 没有这条排除。

### 热动量的独立限制

这一部分考察的是时间周期 \(t\sim C_0\log R\) 的热圆及其对径片。各空间边仍为 \(R\)，使用同一裸作用。与前面的 \(R^4\) 盒不能互换。

* [LABELS](math_tools/handoffs/2026-12-13/physical-shift87/LABELS.md)、[DIAGONAL](math_tools/handoffs/2026-12-13/physical-shift87/DIAGONAL.md)、[INTEGER](math_tools/handoffs/2026-12-13/physical-shift87/INTEGER.md)、[SECOND](math_tools/handoffs/2026-12-13/physical-shift87/SECOND.md) 和 [COMPLEX](math_tools/handoffs/2026-12-13/physical-shift87/COMPLEX.md) 从原轴及斜轴的反射切开证明有理平移标记来自整数动量，沿空间周长的复化不按分母付费。
* [CHIRP (11)](math_tools/handoffs/2026-12-13/physical-shift87/CHIRP.md) 由变相位积分得到极限各正温热迹的任意固定动量矩。[ALIAS](math_tools/handoffs/2026-12-13/physical-shift87/ALIAS.md) 和 [READOUT](math_tools/handoffs/2026-12-13/physical-shift87/READOUT.md) 排除固定正紧盒、有限能窗中的动量混叠，处理真实整格取整和多个方向。未证明动量受能量的线性上界。
* [FRACTIONS](math_tools/handoffs/2026-12-13/physical-shift87/FRACTIONS.md)、[ONE (25)](math_tools/handoffs/2026-12-13/physical-shift87/ONE.md)、[BAND](math_tools/handoffs/2026-12-13/physical-shift87/BAND.md) 和 [MOMENTS](math_tools/handoffs/2026-12-13/physical-shift87/MOMENTS.md) 给出单轴固定频带。此热圆的对径律只移动一个格步，距离平方乘 \((t/a)^2\) 若二重下极限小于 \(\pi^2\)，则所有支撑相 \(\Delta_\xi\ge 2/C_0\)。[RANK](math_tools/handoffs/2026-12-13/physical-shift87/RANK.md) 另比较倍数动量的有序能级。

### 其他三组推导

* [物理应力](math_tools/handoffs/2026-12-13/physical-stress87/README.md) 从同一应力差曲线提取正标量壳谱。给出倍距比、尺度方差、平移荷和真实四点输入之间的定量关系，以及高阶短时仍不能决定谱底的例子。
* [条件运输](math_tools/handoffs/2026-12-13/physical-transport87/ONE.md) 与[指定点场](math_tools/handoffs/2026-12-13/physical-transport87/PHYSICAL.md) 区分推送塔和物理相，给出共同谱下端的一位编码。归一读数可能病态。另有[有限格判据](math_tools/handoffs/2026-12-13/physical-transport87/CERT.md)和[中心约束](math_tools/handoffs/2026-12-13/physical-transport87/CENTER.md)。
* [分向强度](math_tools/handoffs/2026-12-13/physical-plaquette87/ANISOTROPY.md)、[反号例](math_tools/handoffs/2026-12-13/physical-plaquette87/SIGN.md) 和[原实迹](math_tools/handoffs/2026-12-13/physical-plaquette87/SCALAR.md) 核对压力路线的适用范围。改变忠实表示的反例保留原 Wilson 作用；没有把随盒变化的表示作为同一条物理历史。

### 复算范围

在发行包根目录运行 `python3 -B replay-all.py`。本目录的 [check.py](math_tools/handoffs/2026-12-13/physical-shift87/check.py) 调用 [stagger.py](math_tools/handoffs/2026-12-13/physical-shift87/stagger.py) 和 [pair.py](math_tools/handoffs/2026-12-13/physical-shift87/pair.py)，包括斜切真实缝、有限群面展开、角度算术、共端片正转移、带符号下表、条件多数票及多带核例。其他三组各有自己的检查程序。有限测试不能核验无界阶、原场长距上端或逐相极限证明。未开新生产链。文献、分析侧合订和限序的接口见[来源说明](math_tools/handoffs/2026-12-13/physical-shift87/SOURCES.md)。
