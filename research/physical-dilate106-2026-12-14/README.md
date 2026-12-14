# 第 106 轮　普通热迹的等体积比较、整动量与正原指数

2026 年 12 月 14 日。这里研究同一条 Wilson 历史在大物理盒中的热谱。
本轮给出可用于判别的充分条件、无严格初值时的必要条件，以及反向检验。
**尚未证明真实四维各向同性运行满足任一低温充分条件。**
这些新推导处于纸面复核阶段。原相的传递、来源及复算边界见 [SOURCES](math_tools/handoffs/2026-12-14/physical-dilate106/SOURCES.md)。

## 1　两只普通圆

在同一相容表取 \(u_n=2^nu_0\)，用 \(u_n\) 度量长度。
\(Z_n(t;S)\) 只减去所有形状共用的全无限四体积项。
\(K_n(t;S)\) 则把该有限空间的首能归零，故
\[
 Z_n(t;S)=e^{ta_n(S)}K_n(t;S)
    =\sum_i e^{t[a_n(S)-w_i(S)]},\qquad
 a_n(S)=u_n^4\operatorname{vol}(S)P(\infty,u_n S),\qquad w_i=u_n E_i .
\]
使用全部普通 Gauss 谱、联合整数标记及全部重数。下文省略空间时取 \(S_*=(4,8,32)\)。
记
\[
 X_n=\frac{K_n(1)^2}{K_n(2)},\quad
 J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2),\qquad b_n=a_n(1,1,1).
\]
\(X_n\) 为逆纯度。\(J_n\) 是第 102 轮同一空间、两种周期的完整对径片亲和度的负对数。
取固定 \(x,Y,Z>0\)，
\[
       D_n=Z_n(4x;x,Y,Z)-Z_n(2x;2x,Y,Z)\ge0 .
\]
例如 \(x=1/2,\ Y=Z=1\) 时两盒为四维单位立方和一长一短的同体积矩形。
差取长短盒减等边盒。保持共同减法是必要的。

在 [BRIDGE](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md) 及所列上游前提下，
**假定 \(\sup_n X_nJ_n<\infty\)**，以下任一项均足以推出全部指定支撑相共有一个正质量下端。

| 需要的额外信息 | 可用充分条件 | 依据 |
|---|---|---|
| 整条后尾的立方压强趋零 | \(b_n\to0\) 且 \(\liminf_n D_n=0\) | [RIGID (30)](math_tools/handoffs/2026-12-14/physical-dilate106/RIGID.md) |
| 仅矩形差 | \(D_n\to0\) 在整条后尾成立 | [面积审计 §4](math_tools/handoffs/2026-12-14/physical-areaaudit106/README.md) |
| 允许任意稀疏的子列 | \(\limsup_n\log^+(1/D_n)/[X_n^{3/11}\log^{17/11}(eX_n)]=\infty\) | [逐层计数 (A17)](math_tools/handoffs/2026-12-14/physical-exaudit106/README.md) |
| 能读到二倍立方的正原指数 | 可把上行分母换成 \((U+L)(U+R^{1/3}L^{2/3})\)，见该稿的 \(R,U,L\) | [SCALAR (54)](math_tools/handoffs/2026-12-14/physical-dilate106/SCALAR.md) |

分母中 \(X_n\) 可换成 \(n+1\)。\(D_n=0\) 时分子取无穷。
\(b_n=0\) 已有严格初值，最后一行只需讨论 \(b_n>0\)。
第一行还可把 \(D_n\) 换成
\(\left|Z_n(t;x,Y,Z)-Z_n(t/q;qx,Y,Z)\right|\)，
固定整数 \(q\ge2,\ t\ne qx\)。排除的点是换轴自动相等之处。
对任意 \(q\) 的表达式没有声称后面三行同时适用。

### 为什么相等会有后果

由[伸长稿](math_tools/handoffs/2026-12-14/physical-additive106/README.md)及[审计 §1](math_tools/handoffs/2026-12-14/physical-areaaudit106/README.md)，
在紧形状上可以统一减去 \(h_n=K_n(1)[K_n(1)/K_n(32)]^{1/31}\asymp X_n\)，
余项、一、二阶时间导数和非零动量热权绝对有界。
\(|h_{n+1}-h_n|\) 有界。若 \(b_n\to0\)，没有严格初值要求足够晚的每一层
都在固定能量窗内有奇分量，而且 \(\liminf X_n b_n\) 与 \(\liminf X_nJ_n\) 都严格为正。

在两种形状的谱支配对中，[AREA (17)–(19)](math_tools/handoffs/2026-12-14/physical-dilate106/AREA.md) 把同体积差除以时长后的极限
写成整数重数覆盖区间的 Laplace 积分加线性项。[ATOM (20)–(24)](math_tools/handoffs/2026-12-14/physical-dilate106/ATOM.md) 专门处理零点二阶质量。
第二个零点迫使每条正能弦塌缩。由[整段比较](math_tools/handoffs/2026-12-14/physical-dilate106/NECESSARY.md)和
[实解析延拓](math_tools/handoffs/2026-12-14/physical-dilate106/RIGID.md)，沿一根轴的所有正能量必须正比于该轴长度。
在同一形状上用互逆分子 \(2,(r+1)/2\)，再令奇数 \(r\to\infty\)，
该条件迫使半周期平移亏量为零，与奇分量冲突。另有逐根扩至三轴的证明。
以上只用极限正谱的局部有限性，允许在零点积聚。

### 如何处理稀疏的相遇

记 \(W_n\) 为单位立方有奇动量分量的最低 \(w_i\)。没有严格初值时，
\(D_n\ge e^{-C(1+W_n)}\)。拆开的各步便于检查。

1. [FILTER](math_tools/handoffs/2026-12-14/physical-dilate106/FILTER.md) 与 [CROSS](math_tools/handoffs/2026-12-14/physical-dilate106/CROSS.md) 分别在长时间和短时间控制误差。
   [两盒检验](math_tools/handoffs/2026-12-14/physical-excite106/README.md) 用逐根消去和额外一次大盒比较，
   热秩的幂先降到 \(8/15\)，再降到 \(8/17\)，各带相应对数。
2. [小盒与大盒计数](math_tools/handoffs/2026-12-14/physical-exaudit106/README.md) 在小立方用二项式平方压住高能，
   在大立方用同一个多项式携带所有后续谱表的零点。到达相应层后才去掉那层的因子。
   中段精确消去，远尾保留一份真实正时迹。这给 \(1/3\) 及 \(3/11\) 两个版本。
3. [SCALAR](math_tools/handoffs/2026-12-14/physical-dilate106/SCALAR.md) 加入零指数的双零点，扣除整批静止根。
   若 \(R=1+(8b_n)^{-1}\sum_i[a_n(2,2,2)-w_i(2,2,2)]_+=O(1)\)，
   则 \(\log^+(1/D_n)\le C\log^2(e X_n)\)。
   此处收费的根在 \(W_n\to\infty\) 时最终都属于零动量。
   \(R\) 的小量没有从 \(X_nJ_n=O(1)\) 自动获得。

## 2　另外两种低温读法

以下判据各自独立，不附加上节的 \(X_nJ_n=O(1)\)。

* **累计亲和度。** 仍取 \(S_*,T=32\)，
  \(\liminf_{N\to\infty}\sum_{n<N} J_n/\log N<1647/4784\) 已足够。
  若另有 \(\log(K_n(1)/K_n(2))\to0\)，门槛放到 \(3755299/1871760\)。
  见[热流比较与不同形状系数](math_tools/handoffs/2026-12-14/physical-thermalflow106/README.md)
  及[独立复核](math_tools/handoffs/2026-12-14/physical-thermalcheck106/FLOW.md)。
  第一项的级数判据保留了每个前缀的分母。这是第 102 轮后新增的纸面加强。
* **一次中性读数。** 对 \(SU(2)\)，空间 \(u(4,8,32)\)。
  \(K^0\) 只取全部三向中心电荷平凡的子空间。
  \(Y\) 是两份各自中性且合计动量为零的热迹。对 \(R=K^0,Y\) 定义
  \(X_R(t)=R(t)^2/R(2t)\)。只要
  \(\min\{X_{K^0}(u/32), X_Y(u/64)\}\le49/29\)
  在一个固定的 \(u>0\) 上成立，就有 \(\inf_\xi\Delta_\xi>2^{-21}/u\)。
  见[单次核验 (C1+)](math_tools/handoffs/2026-12-14/physical-thermalcheck106/README.md)。
  [中性谱卷](math_tools/handoffs/2026-12-14/physical-neutral106/README.md) 另列一般群的平移、原面响应和小空间电分裂。
  含磁背景的分数重数不可放进普通整数计数。

[全形状首根卷](math_tools/handoffs/2026-12-14/physical-strict106/README.md) 将实际零能重数恰为分支数的
全域命题，等价到空间分支平凡、提升周期为零的压缩表中一个电中性块的全域唯一性。
仍需证明右端。没有把小盒的唯一性推广到全域，也没有把有限格单重性传到极限。

## 3　动量、错误修正与对照

[普通和斜轴积分窗](math_tools/handoffs/2026-12-14/physical-dilate106/WINDOW.md)、[选分母](math_tools/handoffs/2026-12-14/physical-dilate106/CHOICE.md)、[保号](math_tools/handoffs/2026-12-14/physical-dilate106/SIGN.md)
和[回传 (9)–(11)](math_tools/handoffs/2026-12-14/physical-dilate106/TRANSFER.md) 把触发另一频带的门槛从 \(E^{7/4}\) 降到
\(E^{3/2}\)，采用第 90 轮的短时界。若某正动量 \(m\ge C_{\epsilon,a}(1+E)^{3/2}\)
已有能量不超过 \(E\) 的态，在指定轴放大 \(2a\) 倍的空间上必有
\(|m'-4a^2m|\le4a^2m\epsilon,\ E'\le2a(1+\epsilon)E\) 的态。
\(a\) 为任意固定正整数。见[第二种构造及旁观方向](math_tools/handoffs/2026-12-14/physical-turn106/README.md)
与[窗宽审计](math_tools/handoffs/2026-12-14/physical-chirpaudit106/README.md)。没有由此得到线性动量锥。

[全部非零标记](math_tools/handoffs/2026-12-14/physical-hotrisk106/README.md) 在 \(X_nJ_n=O(1)\) 下，
沿 \(W_n\to\infty\) 的有限值子列，最低能量至少为
\(W_n-C W_n^{3/4}\log(2W_n)\)。因此偶数分量不能靠越来越大的公因子躲在低窗。

[峰点配对](math_tools/handoffs/2026-12-14/physical-dilate106/PARITY.md) 的初稿把一根支上的严格下降误用于两支的最小值上。
修正后只推出单奇与双奇两类都到达最低主阶。
[独立反例与平台检验](math_tools/handoffs/2026-12-14/physical-parcheck106/README.md)
允许第三类更高，并给出这种情形下的右侧平台和单、双奇热权比。
反例针对所列松弛条件，未实现完整原 Wilson 圆。
动量传递、峰点与整数计数分别验证，未把三种检验当作三份独立概率事件。

## 4　复算

在项目根运行以下命令可核主稿有限测试。发行包根目录另有统一入口 replay-all.py。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-14/physical-dilate106/check.py
~~~

第 265 阶段原 24 根按旧设计重算，单侧工作上端 \(0.000164472870085\)，
预算 \(0.000007865096388\)，相差约 \(20.91\) 倍。
原统计仅供诊断，未加新样本。新测试另覆盖互逆角、带权区间积分、
切比雪夫多项式双零点、按正原指数计费以及可使三类同高推断失败的例子。
程序检查有限实例，未形式化验证全部上游极限和本轮命题。
