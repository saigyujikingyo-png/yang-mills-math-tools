# 第 91 轮　普通热迹、压力与局域算子的熵增

**尚未取得四维 Wilson 提取上的正质量间隙。** 本轮提高了可由热迹推出共同正隙的门槛，
并给出数个独立的动力学检验。其中全迹的主判据只要求一处有限长宽比。
只在原提取的同一张相容形状表上使用。上游假设、模型范围和未形式化部分见
[来源与复核](math_tools/handoffs/2026-12-13/physical-entropy91/SOURCES.md)。

## 1　一次完整的普通热迹

令 \(K(s,T)=\mathscr Z(s;T,T,T)\) 为原 Gauss 空间上以最高转移根归一的全迹，
\(m=T/s\)。保留一切重数和普通中心扇区。
沿用第 83 至 90 轮的相容实表、谱支、整数缝和逐相传递前提。
存在充分大而有限的起点，若有一个 \(m\) 超过起点且
\[
   K(s,T)\le m^{71/60},
   \qquad\text{则每个指定支撑相同时有 }\Delta_\xi\ge g>0 .
\]
等温热概率的平方和至少 \(m^{-71/60}\) 也够用，因为
\(K(2s,T)\le K(s,T)\)。未求出此处起点的数值。需要显式起点时可用
[第 89 轮 LINEAR (1)](math_tools/handoffs/2026-12-13/physical-seed89/LINEAR.md)。
这里的假设约束 \(K\) 本身。让不同的 \(m\) 使用彼此独立的连续极限，无法把所得结论传到同一个真空。

* [ALIAS](math_tools/handoffs/2026-12-13/physical-entropy91/ALIAS.md)、[UNITS](math_tools/handoffs/2026-12-13/physical-entropy91/UNITS.md)、[BINARY](math_tools/handoffs/2026-12-13/physical-entropy91/BINARY.md) 给出动量初值。
  对任何固定 \(1\le\rho<2\)，若 \(K\le m^\rho\)，则每个非零整数动量的能量满足
  \(sE\ge c_\rho\log m\)。[另一证明](math_tools/handoffs/2026-12-13/physical-alias91/README.md) 进一步给
  \(sE\ge(2-\rho)\log m-5\log\log m-O(1)\)。它不控制任意多的零动量态。
* [SLIT (24)–(39)](math_tools/handoffs/2026-12-13/physical-barrier91/SLIT.md) 在首次接触的盒上始终使用同一枚素数。
  三维非零角都须可用。按同一动量余类的实际热时长比较，把较短边获得的误差送回下一次割缝。
  七轮给 \(59/50\)。[独立检查第 4 节](math_tools/handoffs/2026-12-13/physical-test91/AUDIT.md)
  保留前七轮，再加一轮得到 \(71/60\)，需同时修改末次允许的实参数。
  [重启](math_tools/handoffs/2026-12-13/physical-barrier91/RESTART.md) 末端给
  \(g=3/(2^{19}s_{\rm end})\)。最终才把普通表计数送到原支撑相。
* [单模数反向例](math_tools/handoffs/2026-12-13/physical-alias91/COUNTERS.md) 以二次总量支持一颗非零大原子。
  未证明相容的全部 Wilson 缝也允许这个例子。

## 2　同一真实压力的三个入口

取 \(U=u_0e^x,\ b(x)=U^4P(\infty,U,U,U)\)，\(I(X)=\int_0^X b(x)\,dx\)。
\(P\) 总是每物理四体积的对数配分减同一裸参数的四轴无限体积密度。
下列任一上端都足够。仍缺真实低温估计。

1. 若 \(b\to0\)，则
   \(\liminf I(X)/\log X<0.78245\) 已足够。
   [TRAFFIC](math_tools/handoffs/2026-12-13/physical-entropy91/TRAFFIC.md)、[VELOCITY](math_tools/handoffs/2026-12-13/physical-entropy91/VELOCITY.md)、[FOUR](math_tools/handoffs/2026-12-13/physical-entropy91/FOUR.md)
   将按真实编号计数的净流量拆成必须通过的一份和正余量。
   [SHAPES](math_tools/handoffs/2026-12-13/physical-entropy91/SHAPES.md)、[FLUX](math_tools/handoffs/2026-12-13/physical-entropy91/FLUX.md) 以正轴流量写出可自动搜索的线性限制。
   单独这套给 0.779348232801。[STATIC](math_tools/handoffs/2026-12-13/physical-pressure91/STATIC.md)
   再加逐轴支撑线，[认证](math_tools/handoffs/2026-12-13/physical-pressure91/CERTIFICATE.md)
   以 560 个非零权和全部能量上的余项给 0.782453869421。
   也可用允许稀疏尖峰的 (69)。[SCALAR](math_tools/handoffs/2026-12-13/physical-entropy91/SCALAR.md) 给只用相应标量放宽的障碍。
2. 不要求 \(b\to0\) 时，\(\liminf I(X)/\log X<1/4\) 已足够。
   [KINETIC](math_tools/handoffs/2026-12-13/physical-pressure91/KINETIC.md) 另允许
   \(4I(X)\le\log X+o((\log X)^{2/5})\) 在一列 \(X\to\infty\) 上成立。
3. 在同一裸表上取等四体积的形状对数差
   \(J_L(x)=\log Z(LU,U,U,U)-\log Z(L^{1/4}U,L^{1/4}U,L^{1/4}U,L^{1/4}U)\)。
   只须
   \(\liminf_{X\to\infty}\sup_{0\le Y\le X}\int_0^Y J_L/\log X < (L-1-\log L)/4\)。
   见 [COST](math_tools/handoffs/2026-12-13/physical-pressure91/COST.md)。
   若 \(b\to0\)，[RATIO (67)](math_tools/handoffs/2026-12-13/physical-entropy91/RATIO.md) 将右端乘三。
   例如 \(L=16\) 时可用 9.17055。
   这些同体积差不需要绝对配分零点。

## 3　从压力到局部跃迁

对一轴紧的另一份压力 \(B(s)=s^4P(s,\infty,\infty,\infty)\)，有 \(0\le B(s)\le b(\log(s/u_0))\)。
取直径参数 \(D\) 的薄片实时间代数中的任意有限算子表 \((O_i)\)，
两项 \(\sum O_i^*O_i,\sum O_iO_i^*\) 均不超过单位算子。
按 [DETECTOR](math_tools/handoffs/2026-12-13/physical-entropy91/DETECTOR.md) 的原长圆能量跃迁，正能差窗满足
\[
      q[1/s,2/s]\le 7\cdot10^7(1+5D/(27s))^3 B(s).
\]
小盒的时间宽度、薄片极限和取相顺序不能省略。

| 证明 | 能核验的步骤 |
|---|---|
| [LOCALITY](math_tools/handoffs/2026-12-13/physical-entropy91/LOCALITY.md)、[两根斜轴](math_tools/handoffs/2026-12-13/physical-jump91/CROSS.md) | 同一方盒细化后薄片对易。保留两根斜转移，净间距可用比例超过 1/2 |
| [PUMP](math_tools/handoffs/2026-12-13/physical-entropy91/PUMP.md)、[SHARP](math_tools/handoffs/2026-12-13/physical-entropy91/SHARP.md) | 用只升能的算子生成试验态。有限截断中取熵导数，撤截断后控制正向总率。式 (99) 在独立双态上取等 |
| [连续频率](math_tools/handoffs/2026-12-13/physical-jump91/FRAME.md)、[DENSE](math_tools/handoffs/2026-12-13/physical-entropy91/DENSE.md) | 保留同温压力，先对位置卷积，再对实时间取偶部，得到上式 |
| [TILES](math_tools/handoffs/2026-12-13/physical-entropy91/TILES.md)、[OPERATOR](math_tools/handoffs/2026-12-13/physical-entropy91/OPERATOR.md) | 两端热向量、反射和局部算子范数，给另一条带对数的估计及中心导数式 |
| [PACK](math_tools/handoffs/2026-12-13/physical-entropy91/PACK.md)、[WINDOWS](math_tools/handoffs/2026-12-13/physical-entropy91/WINDOWS.md)、[ARRAY](math_tools/handoffs/2026-12-13/physical-entropy91/ARRAY.md)、[FOREST](math_tools/handoffs/2026-12-13/physical-entropy91/FOREST.md)、[CLOCK](math_tools/handoffs/2026-12-13/physical-entropy91/CLOCK.md)、[SIMULTANEOUS](math_tools/handoffs/2026-12-13/physical-entropy91/SIMULTANEOUS.md) | 对原格薄片表保留时间相同的乘积、错位及条件响应 |
| [TRANSVERSE](math_tools/handoffs/2026-12-13/physical-entropy91/TRANSVERSE.md)、[CONTACT](math_tools/handoffs/2026-12-13/physical-entropy91/CONTACT.md)、[RESOLVENT](math_tools/handoffs/2026-12-13/physical-entropy91/RESOLVENT.md)、[分时读数](math_tools/handoffs/2026-12-13/physical-jump91/SNAPSHOTS.md) | 对任意有界四维原带用横向平移和多时长。适用更宽，须付邻近温度的压力 |
| [ENCODING](math_tools/handoffs/2026-12-13/physical-entropy91/ENCODING.md)、[FOCK](math_tools/handoffs/2026-12-13/physical-entropy91/FOCK.md)、[INNOVATION](math_tools/handoffs/2026-12-13/physical-entropy91/INNOVATION.md) | 逐模相干态及按已读空间前缀计费的熵下界 |

## 4　裸参数、条件预测与适用范围

* [时钟、尺度律及矩形短圆](math_tools/handoffs/2026-12-13/physical-renorm91/README.md) 独立于前述长时判据。
  其中裸位移 \(h\) 到物理长度 \(e^{-h/c_G}\) 的变换另依赖移动裸位移的真空端估计 (U1)
  和十月高层历史的逐字段转移。见 [独立审计](math_tools/handoffs/2026-12-13/physical-test91/AUDIT.md)。
  只知道每个固定 \(h\) 时的极限不能代替这一步。
* [真实条件核](math_tools/handoffs/2026-12-13/physical-stein91/README.md) 给物理段更新和二元阈值上的反向检验。
  单顶点三环的 \(SU(2)\) 范例可核出开桥下端。生产点四维空间细化与扩盒时的同一估计仍缺。

## 5　复算和修正

在本目录运行下列命令。完整压缩包根目录执行 `python3 -B replay-all.py` 可顺序检查各分册。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py
~~~

本目录 14 个入口验证有限等式、整数系数、反例和选定矩阵。浮点求解器只用来提议压力权重，
公开权重的认证独立使用整数和分数。未重编十月 Lean 工程。本轮没有新开四维生产链。
独立复核发现早稿中形状证书在迟起段漏乘起始幂，已按真实次数和新的展开中心全部重算。
谱窗式 (95) 已补每空间体积到每四维体积换算的 \(s\)。
详见 [形状记录](math_tools/handoffs/2026-12-13/physical-pressure91/CERTIFICATE.md) 和 [熵与反射记录](math_tools/handoffs/2026-12-13/physical-jump91/AUDIT.md)。
