# ETD62 · 单侧高谱尾的局部反例与远端预测的替代判据

2027-01-02 · 接 [ETD61](../etd61-wilson-response-20270102/README.md)，门 P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 仍 **OPEN**。解析证明均为 **PROVED-DRAFT**。首要复核 [NR3–4](NEAR.md)、[DU2](DUAL.md) 和 [FL3](FLOW.md)。

**结论改变了下一步。** 在下述强度范围，真实 Wilson 场的未加权高谱尾有发散下界。EX2 仍是上界，不能用它右侧的发散推断远端影响发散。应从原导数式保留对真实响应的权重，或先积分有时间厚度的内部区域。

## 1. 哪个估计失败

纯 SU(2) 四维正周期 Wilson，归一 Haar，完整 Gauss 迹，偶 h，空间边 $L=4h$，$m=3L^3$。同裸参数 $\beta$。按 [SP](../etd61-wilson-response-20270102/SPACE.md) 在真实时间步两侧用共同标架取 $Y=x+y$，远端满强度记录 W。左端全部空间键同步读数 $z=tY+\sqrt tG$。C 为给定 z 的 Y 协方差。记
$$
 R=t\operatorname{Cov}(E[Y|z,W]|z),\quad
 g(t)=E\|E[Y_e|z,W]-E[Y_e|z]\|^2,\quad E\operatorname{Tr}R=tm g(t).
$$
这里 R 沿用 FR6，区别于 SP1 的两片交叉协方差。目标为固定 $0<c<1$ 时 $\sup_{c\beta\le t\le\beta}\beta m g(t)=O(1)$。

令 $\Phi_K(S)=\operatorname{Tr}(S-KI)_+^2$，固定 $K\ge0$。当 $\beta\to\infty,\ \limsup\beta/\log h\le B$ 时，以下积分的发散范围已得到下界证明，
$$
 \int_c^{1+1/h} E\Phi_K(v\beta A(v\beta))\,dv/v^2 .
$$

|A 的取法，均允许加上原 Ward 投影及校正|有证明的发散范围|机制|
|---|---|---|
|原始 C|$4Bc\le1$|[NR](NEAR.md) 两根倾斜读数给水平径向大方差|
|一个子格旋转平均后的条件均值协方差|$4Bc\le1$|[GS](GAUGE.md) 另一子格的星仍产生大方差|
|两端片共同的全顶点规范轨道条件均值协方差|$4Bc<1$|[OB](ORBIT.md) 球面分部积分测试轨道均值|
|两端片各自完整规范轨道的条件均值协方差|$4Bc<1$|[DU](DUAL.md) 去整道跨面权后处理额外交叉力|

后三者为对可能替换量的检验，未主张可以将 EX1 的 C 直接替换。NR 在 $a\beta\le t\le b\beta,\ 0<a<b<1$ 给 $E\Phi_K(tA)\gtrsim m t^{-12}\exp(-(12-u)t)$，某固定 $u>0$ 可以非常小。没有给出生产格点上可见的最小体积。

[CL](CLOCK.md) 从 Pei v1 (3.6)、(3.8) 及 F.2 推出，在**条件性调度**、固定末层参数和 $h\asymp D_N$ 下，$\beta/\log h\to11/(3\pi^2)$。此时分界为 $3\pi^2/44\simeq0.67293$。只用 (3.9) 的上界则保证到 $3\pi^2/88$。未证明分界以上谱尾有界。这里没有物理相变结论。

## 2. 保留空间局域性可得到什么

以下采用 [SC4](../etd60-wilson-cubes-20270102/SCORE.md) 的同参数立方差 $C_s=16\log Z(s^4)-\log Z((2s)^4)=O(1)$，固定 $h/s>1$ 与有界 $L/s$。这给 $h\Delta+R_h=O(1)$，其中 $\Delta=F(h-1)-F(h),\ R_h=\int_0^\beta m g(t)dt$。该输入沿弱耦合加细仍是条件性的。

* **远场。** [FR1–6](FAR.md) 给定真实四维薄壳后，远块成为两侧壳条件均值的交叉协方差。按二进空间盒分块，若壳解释的方差比例 $q_r$ 沿加倍尺度可和，可增大固定近场半径使 $Q_*<1$。允许超限，按与更远壳增益的迹内积支付。记其积分为 $\mathcal F=\int E W_F\,dv/v^2$，范围 $[c,1+1/h]$。比例条件逐盒成立时 $\mathcal F=0$。FR5 仅在强耦合处有直接输入。
* **近场。** [FR7](FAR.md) 在原始全谱判据失效的区间仍能无局部混合假设地把近场项压至 $O(\log m)$。所以 $\mathcal F=O(\log m)$ 时有 $g=O(\log m/(m\beta))$。这个结论仍缺远场估计。
* **去掉对数。** 取 $4\mid s,\ h\ge2s+2$，以两侧各 $s/2$ 步的时间边界 V 估计左侧 Y。沿同一布朗路径积分，$L_e$ 为给定读数后再给 V 的单键均值方差积分。[FL](FLOW.md) 已控 $E(\sum_e L_e)^2$。若 $\mathcal F=O(1)$，只需对固定键再证 $E[(mL_e)\log_+(mL_e)]=O(1)$。另一选择是 [LT1](LOCALTEST.md) 的局部噪声二阶偏差 $\mathscr K$ 有统一上界。两项都无需 W。
* **替代远层估计。** [LY](LAYERS.md) 用逐层去墙的真条件方差增量代替累计壳增益，按各层方向的重叠付费。适合测试大特征值每层都有、但方向不同的情形。也可直接走 [SL2](SLAB.md)，按两端热迹改变参照律，整片只取内层预测均值的最大方差。SL3 的独立积分检验需要 $h\ge3s+2$ 等额外时间余量。

## 3. 现场 Codex 的复核次序

1. 固定同一裸参数、截面、方向和时间标架。先以 [SP1](../etd61-wilson-response-20270102/SPACE.md) 核端点，再分别记录 C、规范轨道均值和 R。对 NR/DU 的小概率管做条件积分或有校正的重加权。有限批次未见事件不能推翻渐近下界。
2. 优先测 [LT1](LOCALTEST.md) 的 $(|G_j|^2-4)A_e$，同时保留符号和误差。给定同一个 z 独立重抽两份边界，读条件均值。直接用两份 Y 会混入内部波动。再与 [FL4](FLOW.md) 的累计键分配交叉验证。不要在每时重置布朗路径。
3. 以 [FR6](FAR.md) 的薄壳及 [LY2](LAYERS.md) 的分层矩阵各做一次外层检验。记录近邻数、每层伙伴数、未吸收方向和最后一个整盒增量。若只能界住未缩放的有限常数，先看 [LT2](LOCALTEST.md) 的高端固定比例，不擅自外推。
4. 保留 [WM](../etd59-wilson-thermal-20270102/WIND.md) 的中心通量和 [PK](../etd61-wilson-response-20270102/SPIKE.md) 的非局部尖峰。不同时间余量、裸作用、投影或生产盒之间不得直接拼接。

## 4. 可复算范围

Python 3 和 NumPy，在本目录运行 `python3 -I -B replay.py`。九脚本各在两份干净临时目录运行，整份 [REPLAY.json](REPLAY.json) 再逐字节比较。ETD61 六程序记录复算一致。全部是有限核、局部几何、积分恒等式和对照，不含生产 Wilson 抽样、Lean 或外审。[回攻账本](EVENT-LEDGER.md) 记录来源、推导和缺口。质量间隙与无限体积桥接保持未决。
