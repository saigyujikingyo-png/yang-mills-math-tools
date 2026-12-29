# 第 107 轮　移动层计数、长轴和局部费用的独立反查

核查对象为 [WINDOW](../physical-propagate107/WINDOW.md) 的 (1)–(12)。沿用那里的 \(u_n,S_*,a_n,b_n,w,\lambda,Z,K,X_n,J_n,d_n,h_n,U_n,W_n\)，括号内数字指该稿。

**结论。** 在所列输入下，(8)–(10)、(12)、几何启动和逆否成立。以下给出两处简化和几项放宽。

* 式 (8) 用对数坐标的一次反函数即可。原稿的两个幂同时保留。把辅助费用 \(A_m\) 的折扣由 \(2^{-|i-m|}\) 改成 \(4^{-|i-m|}\)，则 (3) 在 \(0<p<1/4\) 都成立。\(p\) 逼近 \(1/4\) 时要提高每轴保留率。
* 跨层时把能量除以空间体积。三次保标记比较直接从第 \(m\) 层送到第 \(n\) 层，既给 (6)，也给 (10) 所需的主系数。中间两根旁观边可以很长。
* [幂次版](POWER.md) 只要求 \(\log U_n=o(n)\)，容许 \(d_n,b_n\) 同时无界。存在固定有限幂 \(D\ge1\)，可以用 \(R_n=\sup_i U_i^D e^{-|i-n|/2}\) 代替 (3) 中的 \(B_n\)。若保留 (2) 的位置公式，则把其中**两处** \(U_i\) 同时换成 \(U_i^{2D}\) 已够。若 \(U_n=O((1+n)^\alpha)\) 且缺少严格初值，则 \(W_n=O((1+n)^{D\alpha})\)。该证明未在无界斜率时恢复原费用的线性幂。
* [混合估计](MIXED.md) 把两项费用分开。若仅 \(b_n\) 有界，任意固定的 \(U_i^{1+\epsilon}\) 已够，另有 \(U_i\exp(C(1+\log U_i)^{3/4})\) 的较紧读法。若 \(b_n=o(\log n)\) 且 \(U_n=O((1+n)^\beta)\)，则缺少严格初值时 \(W_n\le(1+n)^{\beta+o(1)}\)。
* [两体积估计](TWO.md) 另用四的倍数斜向比较，给 \(0\le1-Z_n(16s)/Z_{n+1}(s)\le C J_{n+1}\) 于 \(s=1,2\)。普通热迹证明还控制二者之间的整个时段。无增长假设时 \(X_N\le h_0+C'\sum_{j=1}^N X_jJ_j\)。特别 \(\log U_n=o(n)\) 等价于 \(\log K_n(1)=o(n)\)。单给 \(J_n\to0\) 已有 \(\log U_n=o(n)\)、\(a_n(S_*)-d_n/31\to0\)。这不等于已验收严格初值。
* [前缀估计](PREFIX.md) 结合第 106 轮的有理正组合及整数段证明。令 \(P_N=\sum_{i<N}\log[Z_{i+1}(1;S_*)/Z_i(16;S_*)]\)。若 \(\liminf P_N/\log N<1868/2093\) 即足够得到严格初值。若另有 \(J_i\to0\)，门槛可放到 \(3313747/3536715\)。另给保留第二份矩形比负项的级数版，未核验实际运行的读数。

## 1　假设和提取

使用 [BRIDGE §1、§3](../physical-roofaudit100/BRIDGE.md) 的同一张第二层 Wilson 实表。保持原群、实裸历史、正转移、全 Gauss 谱、中心、正整数重数和共同四体积减法。同一相容提取上，先固定每套有限物理盒和有理缝，完成原加细和扩盒。所有随 \(n\) 改动的量只从所得实表计算。

除正热谱和四轴置换外，实际还用以下输入。

1. [压强单调、无穷端及 P3](../../2026-12-12/physical-thermal85/PRESSURE.md)，[R2](../../2026-12-12/physical-thermal85/ROOTS.md) 和[携带全部整数标记的实支](../../2026-12-13/physical-seed89/PLANES.md)。按数值排序的比较单独不保证奇性。
2. [真实半周期格基](../../2026-12-13/physical-shear86/SEAM.md)、[联合半移](../../2026-12-13/physical-shear86/CUBE.md)、[真实方形比较](../physical-extremal103/README.md)、[带平移的三角比较 T9](../physical-flataudit103/TRIANGLE.md) 及其原格正核和角色收敛。第二阶中心差可消去任意公共常数。仅给一套带整数的抽象热谱不保证这些输入。
3. [三次幂验收与回传](../physical-roofaudit100/BRIDGE.md) 所列的上游纸面条件，特别是同一第二层表对第一层的有限近似、反射词和原支撑相的接口。

原稿另假设 \(d_n,b_n=O(1)\)、\(\log U_n=o(n)\)。这是全序列条件。若另给 \(d_n=O(1),J_n\to0\)，[FLAT §1、(14)](../physical-affinex103/FLAT.md) 给 \(b_n=O(1)\) 及 \(\log h_n=o(n)\)，由 \(X_n\le e^{d_n}K_n(1)\) 得最后一项。另由同轮 [SLIT (13)](../physical-propagate107/SLIT.md)，不预设 \(J_n\to0\) 时，单给 \(d_n=O(1)\) 也有 \(b_n=O(1)\)，仍须检查 \(\log U_n=o(n)\)。若单给 \(X_nJ_n=O(1)\)，[面积核查 §1](../physical-areaaudit106/README.md) 已得全部三项。本卷没有实测十月运行的这些输入。

## 2　移动层的两个幂和精度

设 \(A_m=\sup_i 4^{-|m-i|}U_i\)，\(B_n\) 如 (2)。以下取 \(0<p<1/4\)。若想原封保留 \(A_m=\sup_i 2^{-|m-i|}U_i\)，本节的代数只需 \(0<p\le1/5\)。令 \(z_i=\log_{16}U_i,\ b=\log_{16}B_n,\ r=n-i\)。每个 \(i\) 满足
\[
 z_i-p|r-z_i|\le b,\qquad
 z_i\le\max\{(b+pr)/(1+p),\ (b-pr)/(1-p)\}.
\]
因为左边是两条递增直线的较小值。右边对 \(r\) 的 Lipschitz 常数是 \(p/(1-p)<1/3\)，故 \(r\) 可换成 \(n-m\)，误差由 \(\log_{16}4^{|m-i|}=|m-i|/2\) 支付。在 \(Q=16^{m-n}q\) 处得到比 (8)–(9) 略紧的式子
\[
 \frac{A_m}{q}\le\max\left\{
  (B_n/q)^{1/(1+p)}Q^{-p/(1+p)},
  (B_n/q)^{1/(1-p)}Q^{p/(1-p)}\right\}.                         \tag{A}
\]
特别 \(A_n=O(q^{1/(1-p)})\) 在 \(q/B_n\to\infty\) 时成立，而停止层 \(Q\) 落在固定正紧段才直接给 \(A_m=o(q)\)。

折扣改动对 (4)–(5) 无碍。[FLAT (9)、(13)](../physical-affinex103/FLAT.md) 及 [ANGLE (5)](../physical-affinex103/ANGLE.md) 在有界参数段给
\[
 |h_{n+1}-h_n|+|h_n\gamma_n-h_{n+1}\gamma_{n+1}/16|
    \le C(U_n+U_{n+1}),\qquad \gamma_n=a_n(S_*)-d_n/31 .
\]
第一项先求和得到 \(\log h_n=o(n)\)，第二项再向未来求和，因 \(\sum_{j\ge0}4^j16^{-j}=4/3\) 仍有 \(h_n|\gamma_n|\le C A_n\)。[紧盒闭包](../physical-additive106/README.md) 只平移固定层数。[短时伸长 (3)](../physical-hotrisk106/README.md) 在 \(2^{-k}\le v<2^{1-k}\) 用第 \(n-k\) 层，所付 \(4^k\le4v^{-2}\) 可吸收入 \(e^{C v^{-3}}\)。二阶差所用最短时长为 \(v/2\)，所以 (5) 第二式的下端是 \(2^{1-n}\)。

## 3　三次伸长直达目标层

把所有长度写成第 \(m\) 层的单位。令 \(\mathbf v\) 满足 \(c_0 s_i\le v_i\le s_i\)，\(S\) 在正紧盒内，取 \(\tau\le \min\{1,c_0\min s_i/2\}\) 且 \(2^m\tau\ge1\)。从 \(\mathbf v\) 逐轴伸到 \(2^{n-m}S\)。在当前边 \(x\) 伸至 \(x'\) 时，另两根为 \(Y,Z\)，可任意长。由逐轴压强单调及就近二进层的立方上端，
\[
 a_m(\tau,Y,Z)\le C\tau^{-3}YZ,\qquad
 \frac{w'}{x'YZ}\le\frac{x(x'-\tau)}{x'(x-\tau)}
    \left(\frac{w}{xYZ}+\frac{a_m(\tau,Y,Z)}{xYZ}\right)
 \le (1+C\tau)\frac{w}{xYZ}+C\tau^{-3}.                          \tag{B}
\]
末式只用尚未伸长的 \(x\) 有固定正下端。选择起点一根最低奇支。末端的能量以第 \(m\) 层计至少 \(2^{m-n}W_n(S)\)，体积为 \(2^{3(n-m)}V_S\)。于是
\[
 \frac{16^{m-n}W_n(S)}{V_S}
       \le (1+C\tau)\frac{W_m(\mathbf v)}{V_{\mathbf v}}
                          + C\tau^{-3}.                           \tag{C}
\]
只要有一次有限奇支，由双向比较各处都有。先固定任一足够晚的 \(m\) 及固定起点与 \(\tau\)，即得一致的 (6)。也可把固定起点取在各目标的共同内盒，此时先减小 \(c_0\)。对 \(q\le W_n(S)\) 再取 \(\tau=LQ^{-1/4}\)，(6) 保证可预选固定 \(L\) 使 \(2^m\tau\ge1\)。充分大的 \(Q\) 上由 (C)
\[
 W_m(\mathbf v)\ge Q(V_{\mathbf v}/V_S)(1-CQ^{-1/4}).
\]
这里没有累计层数的损失，也没有用变长旁观盒上的 (4)。

三次减半时，第 \(j+1\) 步取 \(T=2^jt,\ X=s_{j+1}\)，\(j=0,1,2\)，已改的旁观边已减半。两份半缝的时空为 \((T;X,Y',Z')\) 和 \((X/2;2T,Y',Z')\)。两者的四体积都为 \(tV_S\)。固定 \(0<t_-\le t\le t_+<\min_i s_i/8\) 时它们都在 (C) 的内盒。留一份固定小的时间比例给 (4)，其余用上式，即得 \(C A_m e^{-dQt}\)，其中 \(d<1\) 是任意预定常数。末端 \(Z_m(8t;S/2)=Z_{m-1}(16t;S)\)。

## 4　计数和外推

[逐窗计数 (8)–(12)](../physical-mark107/README.md) 的右谱频率必须取 \(\theta=-16\lambda_{m-1}\)。平方权多 \(16^2\)，右谱移动时间为 \(16LQ^{-1/4}\)，其下端须不低于 \(2^{2-m}\)。增大固定 \(L\) 后由 \(Q\le C16^m\) 保证。右谱的外窗、负频及高频尾与两迹逐幂误差都只用一次 \(A_m\)。窗内的下界 \(1-C e^{-cQ^{7/8}}\) 来自二项概率，与热秩及 \(A_m\) 无关。除以该数只把原窗计数的系数增加 \(O(e^{-cQ^{7/8}})\)。若把 \(A_m\) 也乘在倍率中，就无法从 (A) 得出所需结论。

取 \(Q_*\) 充分大，停在 \(Q_*\le Q<16Q_*\)。每端外扩总和至多 \(Q_*^{-1/16}/(1-16^{-1/16})\)，层数仍至少为一。停止窗远离零，用 (4) 的平方权得 \(O(A_m)\)。各层倍率的积有界，按 (A) 除以原始 \(q\) 后，连同所有加项给出
\[
 \frac{N_n([a,b])}{q}
 \le C_{a,b}\left[(B_n/q)^{1/(1+p)}
                       +(B_n/q)^{1/(1-p)}\right],
 \qquad 0<a<b<1,\quad q\le W_n(S).                                \tag{D}
\]
这是 (7) 的定量版。\(q\) 要超过固定门槛，常数不对 \(a\downarrow0\) 或 \(b\uparrow1\) 一致。

在 (11) 的外推中，第二份频率为 \(-\lambda/2\)，相应的时间一平方权使用原时间 \(1/2\)。第一份用 (C) 的同层版本，给 \(W_n(1/2,Y,Z)\ge(1-\epsilon)W/2\)。所以两份中段各由 (D) 得 \(o(W)\)。高频截尾的余量为
\[
 (1-2\epsilon)(1-\epsilon-\epsilon^2)-(1-3\epsilon)
             =\epsilon^2+2\epsilon^3>0.
\]
低段二阶权足够，因为 \(k=\lceil\delta W\rceil\) 时每项余量可提出 \(\omega^2\)，剩余 \(k-1\) 次幂。由 \(A_n=O(W^{1/(1-p)})\) 先固定 \(\delta\) 再缩小 \(\eta\)，使 \(\eta+\delta\log(3e\eta/\delta)<-2\)。外推阶 \(k+1+o(W)\)，特征根全在 \([0,1]\)。先取 \(W\) 极限，再送 \(\delta\downarrow0\)，最后送 \(\epsilon\downarrow0\)，得到 (11)。联合半移要保留第二、第三轴的奇性，单轴估计不足以启动。

## 5　长时间及逆否

对于 \(T\ge16\)，三次加倍的第 \(j+1\) 步取 \(U=T/2^j\)，已加倍的旁观边取二，其余取一。两份半缝为 \((1;U,Y',Z')\) 和 \((U/2;2,Y',Z')\)。沿真实奇支从长空间先把长边缩到一，再把旁观边送回立方。左端 \(1/2\) 时倍率 \(2U-1\le2T\)，加项在倍率内为固定常数，故奇能量至少 \(c W_n/T-C\)。这条次序使左端截面的旁观边都不超过二。

第一份取半单位时间付奇能量及首指数，剩余时间换轴得
\[
 Z_n(1/2;U,Y',Z')=Z_n(U;1/2,Y',Z')\le C H_n e^{CT},
 \qquad H_n=h_n+C_0 A_n .
\]
另有 \(a_n(U,Y',Z')\le CT\)。第二份的剩余时间 \(U/2-1/2\ge3/2\)，早已在紧空间。每项亏量至多 \(C H_n e^{CT-c W_n/T}\)，即 (12)。也可只为上界保留三份正项。这里 \(H_n\) 的常数允许放大到覆盖所用固定盒。

在没有严格初值的反设下，[BRIDGE §1](../physical-roofaudit100/BRIDGE.md) 给所有 \(M\ge1\) 上的
\[
 (M/65536)^{1/3}\le K_n(1;M,M,M)
    \le H_n\exp((M^3-1)b_n).
\]
取 \(M=2^{17}H_n^3\)，则 \(b_n\ge(\log 2)/(3\cdot2^{51}H_n^9)\)。逐轴放开边二时用 P3，三个增量各至多 \(b_n/4\)，给 \(a_n(2,2,2)/8\le3b_n/4\)。若 \(W_n\) 在某条完整后尾几何增长，取 \(T=W_n^{1/3}\)。因 \(\log H_n=o(n)\)，(12) 上端趋零，而差的下端至少 \(e^{Tb_n}(1-C H_n e^{-Tb_n/4})\to\infty\)，矛盾。奇支完全缺位时半缝差恒零，首指数满足 \(b_{n+1}=16b_n\)，与 \(b_{n+1}\le12b_n\) 合用即给 \(b_n=0\)，再由同一验收逆否矛盾。

选定 \((16^p/2)^{1/3}<\rho<1\)。按 (11) 的序列量词，对有限个旁观边配置有共同门槛 \(W_n(S)\ge L B_n\) 保每步至少 \(\rho\)。立方取 \(W_n\ge L B_n/\rho^2\)，三次及换层后 \(W_{n+1}\ge2\rho^3W_n\)，而 \(B_{n+1}\le16^p B_n\)，故一旦启动就得到上述整尾矛盾。原稿 \(p<1/8,\ \rho=9/10\) 时 \(2\rho^3=729/500>\sqrt2\)。有限个早层只需调大常数。立方盒内的最低奇根经置换和 R2 送到任意固定紧盒，方形比较中第一分量为奇时四分之一缝系数恰为一。[T1](../physical-flataudit103/TRIANGLE.md) 给 \(M_n(1)\le C X_nJ_n\)，从而得 (3) 的两个下端。

严谨的逆否是固定实表和 \(p\) 后，不存在适用的常数。例如 \(W_n/B_n\) 无界，或 \(\log^+(1/D_n)/B_n\) 无界，其中 \(D_n\) 是固定矩形差或 \(X_nJ_n\)，零值按无穷计。若 \(U_n=o(\log n)\)，则 \(B_n=o(\log n)\)，故沿一列 \(D_n\le n^{-c}\) 足够。单次超过某个自行指定的常数，或只知 \(U_n=O(\log n)\) 和某个固定幂次的下降，未导出这一逆否。严格初值后的 \(g=16h/T_0\) 沿用 BRIDGE 的原运行及指定相，无跨群一致性声明。

## 6　反向检查和复算

* 单尖峰 \(U_n=L,\ U_i=1\ (i\ne n)\) 给 \(B_n=L^{1-p}\)。取 \(m=n,\ q=L\)，则 \(q/B_n=L^p\to\infty\)。删去 (A) 第二支后的右边仍趋零，左边恰为一。此例只测试费用代数，不声称可实现为原 Wilson 表。
* 固定紧盒内存在任意多近零频率时，\(\sum\omega^2\) 有界仍允许一阶和无界。泰勒中必须原样保留常数和一次项。
* [check.py](check.py) 在项目根只读运行，标准库，无需联网，无文件输出。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-14/physical-winaudit107/check.py
~~~

脚本用整数和有理数检查 (A) 两支、折扣、三轴直达、两类半缝几何、短端、启动与压强的常数，并核对[幂次版](POWER.md) 的停止层、[两体积](TWO.md) 的斜切、对数凸性与消元，[混合估计](MIXED.md) 的倍率，以及[前缀估计](PREFIX.md) 的两个门槛。无穷谱、提取与回传由正文及上游输入承担。另已在相同目录层级运行第 106 轮的完整前缀证书脚本，复核所用的上游有理正组合与谱多项式。两份均只使用标准库。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-14/physical-thermalflow106/check.py
~~~

本卷脚本的结果如下。

~~~text
fee branches 5472 two reverse checks passed
three direct stretches 128
short and long seam volumes 57 joint parities passed
squared polynomials 44 negative unsquared 6
pressure and launch 6859/4000 extrapolation margin 237/51200
endpoint and stopping cases 21 power gap 3/40
two volumes, positive spectra and slope signs 64 144
overlap chain volumes 195 two endpoint orders passed
rectangle prefix threshold 1868/2093 signed coefficient 2093/3736
rectangle prefix threshold 3313747/3536715 signed coefficient 3536715/6627494
two reference dilations, dynamic endpoints and rank ratios passed
all exact checks passed
~~~
