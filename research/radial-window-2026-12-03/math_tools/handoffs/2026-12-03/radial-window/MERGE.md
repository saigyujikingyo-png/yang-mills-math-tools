# 同期工具侧结果的合并与一处指标勘误

交叉读取固定提交 [600ad6d3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/README.md)，只核本页所引版本。三列用同一个原格 \(Z_{421}\) 旧漏向。径向部分采用另一套匹配后的物理布局，二者不合并计费。

## 1　旧漏向可再省一笔角平均和两个迹上端

接[工具侧 ROOTS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/ROOTS.md)的缩短。记 \(W=(Pv,P^2v,P^3v),\ O=(v,Pv)\)。对 \(p\ne0,\ (Z_{421}O)^*Wp=0\)，用[本包三列](WILSON.md)的 \(H\succeq hI/\beta^2,\ h>3.5270\,10^{-24}\) 和成本迹上端 \(6/\beta^2\)，得 \(A=W^*W\succeq h^2 I/(6\beta^2)\)。由奇部误差、\(\|v\|\le4/\beta\)，
\[
 \|O^*Wp\|\le 48\cdot2^{-422}|p|_2/\beta^2,\qquad
 O^*PO\succeq O^*P^2O\succeq h^2I/(6\beta^2).
\]
减掉前两个系数上的 \((O^*PO)^{-1}O^*Wp\) 得 \(p_*\)。它只作比较，所有估价仍用原 p。则 \(O^*Wp_*=0,\ |p-p_*|_2\le\kappa |p|_2,\ \kappa=288\cdot2^{-422}/h^2\)。令 \(L=1+10^{-70}>1+3\kappa\)。

\(p_*(z)/z\) 是在 \(s\,d\mu_v(s)\) 下对 1、s 正交的二次多项式，根在 [0,1]，故其圆周绝对平方随余弦非增。对于任一有普通正转移的实单片 Y 和该轴原平移 V，Poisson 核随余弦非减。应用独立两角的反向排序再给误差项支付三列迹，得
\[
             \|p(V)Y\|\le L|p|_2\|Y\|.
\]
这里同时用三次。负侧斜成本可将 \(3a^2\) 换成 \(L^2a^2\)，合成空间试词的正向成本也可同样替换。额外一次取 \(Y=T_{12}(B)\)，因为 \(1-S\preceq I\)，即使其轴与 V 不同，仍有
\[
            \|p(V)Y\|_{1-S}^2\le L^2|p|_2^2\|Y\|^2 .
\]
因此 [WILSON](WILSON.md) 的 \(B_*=b^2-1.637e^2\) 可换为 \(b^2-L^2 e^2\)。在该方向重新算 X，\(h'=X^2/(2L^2 a^2)\) 只对这个 p 成立，不能改写成全方向矩阵下端。单把取 \(x^2=h'/(3\sqrt2 a^2)\)，合成取 \(x^2=h'/(L^2\sqrt2 a^2)\)。保持原旧表，按[新词校正](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/COMMON.md)用余项次数 n，令 \(\epsilon=1/T_n(3)\)，份额下端为 \((x-\epsilon)_+^2/[2(1+\epsilon)^2]\)。n 是精确条件投影次数，非局部热浴次数；程序的键值是多项式次数 \(n-1\)。

|新词处理|至少一把|同系数合成|
|---|---:|---:|
|原 \(Z_{421}\)|\(3.6653\,10^{-25}\)|\(1.0995\,10^{-24}\)|
|n=16|本界为零|\(6.3094\,10^{-26}\)|
|n=17|\(2.1958\,10^{-25}\)|\(8.3137\,10^{-25}\)|
|n=18|\(3.3866\,10^{-25}\)|\(1.0509\,10^{-24}\)|

下端向下舍入。[复算](uniform.json)。仅在原漏向上扣去旧试词的投影而不损分子。其他方向仍用 [WILSON](WILSON.md) 的全方向表。各行各列都是替代读法。

## 2　四位置检验的常数

[工具侧 RADIAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/RADIAL.md) 式 (9) 的权指数少了一层。该固定版 SHA256 为 `4e96636ec4e8c9e14d4bf52efd1c25d91338ffd63ec068a8c3bb2f213037149f`。沿用该文的 \(S f(x)=f(2x),\ D_j=1-4^{-j}S,\ Q_d=\prod_{j<d}D_j^2 K_0,\ P_d=D_dQ_d\)。对照[本包式 (4)](SCALES.md)，取 \(l=\log2\)。正确式为
\[
 Q_d(x)=x^{2d}\int_{[0,l]^{2d}}
   \exp\Big(2\sum_{i=1}^d(d-i+1)(u_{2i-1}+u_{2i})\Big)
     K_0(xe^{\sum u_i})\,du .
\]
原因是二次对数导数在积分点给 \((xe^{s+t})^2\)，不能只提取 \(x^2\)。式 (10) 的 \(B_d\) 相应为
\[
             \prod_{j=1}^d[(4^j-1)/(2j)]^2 .
\]
\(P_d\) 的积分把 \(K_0\) 换成 \(F(y)=K_0(y)-K_0(2y)\)。所以 \(P_1(x)/x^2\to9\log2/4\)，原 \((\log2)^3\) 的上端和等价均不成立。

**不用接近零时做浮点相消。** 由 \(yK_1(y)=\int_0^\infty \exp(-\sqrt{y^2+v^2})\,dv\) 有 \(yK_1(y)\ge e^{-y}\)，故 \(F(y)\ge e^{-2y}\log2\)。取 \(x=10^{-3}\)，积分点 \(y\le4x\)，得 \(P_1(x)/x^2\ge(9/4)(1-8x)\log2>1.48\)，旧常数小于一。用的是 \(\log2>2/3\)。直接四点系数 \((1,-9/4,3/2,-1/4)\) 不变。[ORDER](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/ORDER.md) 中直接按该核计算的矩阵元无需修改。修正的指数权仍满足对数凹卷积，\(\log B_d\) 仅比原式改 \(O(d)\)，所报衰减阶和无穷乘积的前两项不因此改变。

本包的偶数次乘积与工具侧的奇数次乘积相邻。尺度比 2 的无穷乘积相同，两侧独立得到相同的旧两点主常数和无穷阶主率。此处不重复计作两项成果。
