# 第 88 轮　普通短迹、指定真空相与绕圈能量

对十月构造的每条指定历史，先固定物理盒沿原格距提取，随后沿原扩盒序列同时提取实长矩形及有理平移。这张第二层表仍用同一裸作用。对该表上的立方空间 \(T^3\) 定义
\[
 Z_0(s)=\sum_i e^{-sE_i},\qquad
 0=E_1\le E_2\le\cdots,\qquad
 P_{\rm th}=\frac{Z_0(2s)}{Z_0(s)^2},\quad m=T/s.
\]
每个热根都按重数计，真空归一只除去首特征值的幂。未去掉任何中心扇区。

**普通全迹的一个充分条件。** 在同一张表上，若有一组 \(K\ge1,T,s>0\) 满足
\[
        Z_0(s)\le K,\qquad m\ge 2^{19}K^{7/3},
\]
则原来每个支撑相 \(\xi\) 的物理正谱下端满足 \(T\Delta_\xi\ge24K^{1/3}\)。第一项可由 \(P_{\rm th}\ge1/K\) 支付。详见 [VARIABLE (61)](math_tools/handoffs/2026-12-13/physical-angle88/VARIABLE.md)。

**尚未证明实际 Wilson 提取满足这一条件。** 所缺的是共同物理尺度上的动力学上端。有限格有限体积计算、单一剪切源的间隙及有扭曲的某一条低能谱都不能直接提供该上端。克雷问题的正质量隙部分仍开放。

## 推导的次序

1. [HALF](math_tools/handoffs/2026-12-13/physical-scale88/HALF.md) 以原三轴半平移的热差排除不应有的低动量。时间和一个空间轴交换时，沿缝的平移要保留。[RECURRENCE](math_tools/handoffs/2026-12-13/physical-scale88/RECURRENCE.md) 对允许有号的幂和延拓，不用低根间距。[POLYNOMIAL](math_tools/handoffs/2026-12-13/physical-scale88/POLYNOMIAL.md) 与 [CENTERED](math_tools/handoffs/2026-12-13/physical-scale88/CENTERED.md) 先给随秩增长的尺度条件。
2. [TAIL](math_tools/handoffs/2026-12-13/physical-scale88/TAIL.md) 用合流 Hermite 插值控制保留若干热根以后的总权。[CUBIC (49)–(53)](math_tools/handoffs/2026-12-13/physical-scale88/CUBIC.md) 将空间盒收在固定八倍以内，三个方向逐个扩边，再加倍时间。只有固定初值从第二层回到原盒。无界次递推在每一张足够靠后的第一层表上进行。[STEPS](math_tools/handoffs/2026-12-13/physical-scale88/STEPS.md) 与 VARIABLE 进一步减少短时条件的幂次。
3. [PLATEAU (61)–(66)](math_tools/handoffs/2026-12-13/physical-scale88/PLATEAU.md) 给出等价的定性条件。在某列 \(T_j\to\infty,\ T_j/s_j\to\infty\) 上普通纯度的上极限大于零，等价于某个有限尺度通过 (49) 的起始条件。届时所有长宽比有界的大盒都有固定的低根数 \(k_0\)。这些根距零至多指数小，其余谱有一致正下端。允许多个低根。用[相谱秩增长](math_tools/handoffs/2026-12-12/physical-cooling85/RANK.md) 把结论传给全部原支撑相。没有把相的质量隙反推为整迹有界。

## 各项结果的适用范围

| 核查目标 | 结论和附加要求 |
|---|---|
| 任意紧单群的普通相 | [动量与阈值](math_tools/handoffs/2026-12-13/physical-angle88/README.md) 给实长条件、谱尾与带插入比较。[原相与局域谱](math_tools/handoffs/2026-12-13/physical-twist88/README.md) 保留三向中心投影及拓扑标签，证明压缩迹的相权下端。 |
| 原应力与真空 | [平移荷与慢尾](math_tools/handoffs/2026-12-13/physical-vacuum88/README.md) 限制允许的低能谱。逆对数尾很小仍未排空开窗。 |
| 连通紧单群的绕圈谱 | [有限中心与热低群](math_tools/handoffs/2026-12-13/physical-flux88/README.md) 给出提升障碍、热重数、单圆输入和两个时空方向的迹比较。在 (66) 下，未出现在低群的电磁标签有随周长线性增长的能量下端。[WIDE](math_tools/handoffs/2026-12-13/physical-twist88/WIDE.md) 允许任意大的横向长度。 |
| 带厚度的环 | [矩形估计](math_tools/handoffs/2026-12-13/physical-loop88/README.md) 另要求所测中心电荷不出现在普通低根中。两次取迹给分离矩形的面积上端。去周长重整和角点交叠的读数要另做匹配。 |
| 分析侧第 87 轮 | [COOLING](math_tools/handoffs/2026-12-13/physical-flux88/COOLING.md) 核对单圆、商群和实长冷却，在同一输入下以有理步长给出 \(T\Delta_\xi>3.116\)。 |

## 独立重放

在发行包根运行 `python3 -B replay-all.py`。六个目录各有检查入口。本目录的 [check.py](math_tools/handoffs/2026-12-13/physical-scale88/check.py) 运行 [moments.py](math_tools/handoffs/2026-12-13/physical-scale88/moments.py)、[orientation.py](math_tools/handoffs/2026-12-13/physical-scale88/orientation.py)、[certificate.py](math_tools/handoffs/2026-12-13/physical-scale88/certificate.py) 和 [tail.py](math_tools/handoffs/2026-12-13/physical-scale88/tail.py)。所覆盖的是有限算术、取向、矩比较与对照例。连续极限和原场动力学仍需数学证明。参考资料、旧稿与本轮独立核验的边界见[来源说明](math_tools/handoffs/2026-12-13/physical-scale88/SOURCES.md)。
