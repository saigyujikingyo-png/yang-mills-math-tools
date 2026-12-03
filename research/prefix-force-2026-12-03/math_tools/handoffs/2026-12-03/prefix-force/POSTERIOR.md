# 两个前缀问题及交叉平方

逐列揭示波函数时，要下控条件预测的增量。两墙交换标签的后验要上控可辨认程度。二者都要先积分后续变量，界的方向不同。

## 混合条件律先相减

沿用[主控双墙后验](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/992f30816d5fd3ca1429ac3e61ab82c4dc7a7aa9/research/propagated-inner-arms-2026-12-03/scalar/shear_wall_cycles.md)的调和前缀权 \(\omega\)。在每个真前缀，下一读数的条件密度为 \(f,g\)，标签后验为 \(t,1-t\)。令 \(D=f-g,\ Q=tf+(1-t)g\)。由逐点恒等式
\[
 Q((1-t)f+tg)-fg=t(1-t)D^2
\]
得到 \(\alpha_i=E_\omega[t(1-t)\int D^2/Q]\)。端点 t 为 0 或 1 时按极限解释。设 \(a\) 为给定函数，\(0<L\le Q\)。有
\[
 C_a=\int(2aD-Qa^2),\qquad
 C_a\le\int D^2/Q\le C_a+\int(D-Qa)^2/L.                       \tag{1}
\]
右边只保留残差的平方。仅有训练好的判别函数和下端 \(C_a\) 不够证明上界。直接选择 \(a=0\) 已可抵消所有公共成分。

设下一根原链接对 Haar 的条件律是热浴的混合。给定两个不同标签，在**分别按真实前缀积分其余场后**，六钉场的分布记为 \(\nu_+,\nu_-\)，包含 \(\beta\) 在场向量中。写 \(p_h(u)=e^{h\cdot u}/Z(|h|)\)，\(Z(t)=2I_1(t)/t\)。对 \(\bar\nu=t\nu_++(1-t)\nu_-\) 设 \(m=E_{\bar\nu}h,\ b=E_{\bar\nu}\log Z(|h|)\)。Jensen 给 \(Q(u)\ge L(u)=\exp(m\cdot u-b)\)。取 \(\sigma=\nu_+-\nu_-\) 时
\[
 \int D^2/L=e^b\iint
 \frac{Z(|h+k-m|)}{Z(|h|)Z(|k|)}\,d\sigma(h)d\sigma(k).         \tag{2}
\]
这是两个同号项减两份异号项。在 \(a\) 为常数时可把 \(\sigma\) 换成 \(\sigma-a\bar\nu\)，得到式 (1) 的余项。多项式 a 可用对 \(h+k-m\) 的导数实现。无可信 \(m,b\) 时，可用任意已证明的指数型下支撑代替。拟合的 \(m,b\) 不能直接充当确定界。权重和系数固定后，抽样式 (2) 需要同前缀独立两份真场或有计费的近似。把同一场自配会把方差计进均值平方。

**可核验的小例子。** 取 \(t=1/2,\ g=1\)，\(f=\cosh(b_0 u_1)/Z(b_0), b_0=1/6\)。与零场逐对比 Hellinger 平方为 \(1-Z(b_0/2)/\sqrt{Z(b_0)}>.00086\)。混合后的 \(Q\ge(1+1/Z(b_0))/2\)，且
\[
 \int D^2=\frac{Z(2b_0)+1}{2Z(b_0)^2}-1.
\]
下端用 \(a\) 沿 \(u_1^2-1/4\) 优化。球面矩 \(E u_1^{2j}={2j\choose j}/[4^j(j+1)]\) 与 Taylor 余项给
\(2.9984450\cdot10^{-6}<\alpha<3.0088573\cdot10^{-6}\)，且 \(H^2(f,g)\le\alpha\)。在同一数值尺规下，混合 Hellinger 上端低于原单弦预算，逐对下端超过它百倍。这是单个 SU(2) 热浴混合例，未给出第 265 阶段真实前缀或八库的新入账上端。

## 独立反向检查

* 四位奇偶对，交换两份的末位，先各读前三位。直接边缘化重得前六项零、末两项 \(9/32,63/575\)，\(\prod(1-\alpha_i)=16/25\)。在 \(n=16,w=4\) 的独立自旋例，热纯度约 .13534，墙交换亲和度上端小于 \(8.36\cdot10^{-57}\)。同圆替代不成立。[精确对照](controls.json)
* 核对[单侧 Hellinger 的式 (2)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f3c98533540930ac289023f89b0d8e27ba855287/research/propagated-inner-arms-2026-12-03/scalar/shear_wall_chord.md)。令 \(s^2=dQ/dP\) 为前缀似然比，给定前缀后才消去下一步 \(t^2-s^2\) 的条件均值。两块整数多项式重算 3、26 个非负末块。该常数不能直接替换第 265 阶段另一种权下的常数。
* 原有限圆 \(2n\)，端点各外移 s。原弧带插入 \(O\) 的条件均值 \(F\) 对同一外端点重取平均得到 \(G\)，新两端按 \(K_{n+2s}K_{n-2s}/Z_{2n}\) 抽取。任意同源线性组合的两份独立长正弧分别读 \(\sum c_iO_i\)，取共轭交乘，保留全部异词项。四阶矩在原端点用四份。两态 \(q=1/2,n=4,s=1,F=1/K_n\) 给 \(H=t=256/257,\ E|G|^2=69632/70161\)，若复制长弧改圆得到 \(4096/4097\)。\(t=\|\Phi\|^2/Z_{2n}\) 是热修正需要的量。当前新增 90 项未抽取该长弧，不可将它们代入。[八个有理圆](audit.json)
* [跨层运输原档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/transported-slab-control-2026-12-03)的轨道差按同帧 \(K-N+A+B-2C\) 后取整链均值。在 \(4^3\) 第三对角为 −3.48364461 SE，逐链删一为 [−4.03064,−3.04708]。\(6^3\) 第一组对角最大绝对值 .35775，连交叉后第二、三词为 −.74851834。保留方向币和原训练身份，无新增验收。
* [共面双角式 (4)–(6)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bf462d11522b5f1789bc12bf19fcc7e8cc206780/research/propagated-inner-arms-2026-12-03/scalar/shear_orbit_localization.md)中，辅助边积分后只转回中央，奇层速度与两个端点不动。各项有给定其余场的弦上界才可逐项剥离。反射支只取正奇层，给定其余链接后 \(Ox_{-t}\) 固定。三个非恒等支各付两项函数平方，得到系数 6。分母的四分之一由分支概率抵消。这里改读的是中央色的条件积分，未把固定双角稀疏族当作全桥。
* [四钉稿式 (5)–(7)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/24107cb1149f39787f2a2e3df372fc92baefc79d/research/propagated-inner-arms-2026-12-03/scalar/shear_joint_pins.md)须按新残差支撑合并后平方，继而积分揭示值消去异旧支撑。双端两份预测乘子至多 \((h-bw/2)^2\)，系数 \(1/2+b/h=1-r/2\)。互斥红蓝四角在同一余项 \(f-L\) 上取混合差平方除四，逐个正交分量的权是同时碰到两色的概率，至多为 1。它下控该余项的多列质量。与全桥计费、半份加回和本卡直接时间行均分开。
