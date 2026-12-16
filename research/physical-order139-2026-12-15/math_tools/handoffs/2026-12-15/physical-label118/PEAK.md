# 体带宽度、匹配截尾与两种中心

## 1　真实短圆与热容峰之间的振幅

本页沿用 [第117轮 T1–T8](../physical-heat117/TRANSITION.md)。在一份谱上记
\[
 T_s=e^{-sH},\quad K(s)=\operatorname{Tr}T_s,\quad
 B=T_{1/2}/\sqrt{K(1)},\quad W=\sqrt X B,\quad u_i=Xp_i,
 \quad F(s)=\operatorname{Tr} W^{2s},\quad L=\log X .
\]
\(H\) 以首能为零，\(p_i\) 是 \(B^2\) 的本征值，\(X^{-1}=\sum p_i^2\)，\(c=\log\max u_i\)。这里的 \(B^2\) 为算子积。逐点平方用 \(\circ 2\)。\(W^s\) 在真实半圆时长 \(s/2\) 上是未归一振幅。以共同两片的同一 Haar 底计算
\[
   B_s=W^s/\sqrt{F(s)},\qquad P_s=B_s^{\circ 2}.
\]
因此 \(P_s\) 是 \(s\) 圆对径片律。有限格要求 \(1/2,s/2\) 为整步，其他实数代入仅用谱演算。每个固定层先取有限的时长后作原格逼近，最后才改变层号。零核空白部分不计。

令 \(X\to\infty,\ c>0,\ V=\sum_i u_i(u_i-1)^2\)。先设 T2，即
\(\log(2+V/c^2)=o(L)\)。令 \(F(t_*)=2X,\ t=t_*(1+z/L)\)，\(z\) 在任一固定实紧段。定义
\[
 I=\{i:\log u_i\ge c/2\},\qquad r=|I|,\qquad
 H_t=\mathbf1_I B_t,\quad w_H=\|H_t\|_{\rm HS}^2,\quad
 \alpha^2=X/F(t).
\]
则 \(r=X^{o(1)},\ \alpha^2\to (1+e^z)^{-1},\ w_H=1-\alpha^2+o(1)\)。在这个窗口中有
\[
 \begin{split}
  X^{-1}\sum_{i\notin I}(t_*\log u_i)^2 u_i^t
      &\le X^{-1/2+o(1)},\\
  X^{-1}\sum_i\left(\mathbf1_{i\notin I}u_i^{t/2}-\sqrt{u_i}\right)^2
      &\le X^{-1/2+o(1)}. 
 \end{split}                                                     \tag{P1}
\]
第一式在 \(t\) 的复半径 \(t_*/L\) 圆上用 T5，误差 \(X^{1/2+o(1)}\)，再用 Cauchy 的二阶导数界。即使 \(c\) 很小，T5 的指数误差前仍只有 \(O((1+L/c)^2V)=X^{o(1)}\)，恢复项保留 \((e^c-1)t_*\)。第二式展开平方，在 \(t,(t+1)/2\) 分别用 T5，并用 \(F(1)=X\)。还在时长一的概率 \(p_i\) 下有
\[
 \Pr\{|t_*\log u_i|>\epsilon\}\le
     \frac{V}{X(1-e^{-\epsilon/t_*})^2}=X^{-1+o(1)}
\]
对任意固定 \(\epsilon>0\) 成立。**这是按所用热权的窄带结论。** T5 不要求每个非头部根都落在 \(o(1/t_*)\) 的带内。添一份固定偏离的低权根就可破坏这种全支撑说法。

## 2　带符号头部不会隐藏匹配质量

在同一端点基底，\(B\) 逐点非负。对任意秩 \(r\) 的有符号核 \(H'\)，按其奇异向量逐项取绝对值，
\[
  \int B\,|H'|\le\|B\|_{\rm op}\|H'\|_1
        \le\sqrt{r p_1}\|H'\|_{\rm HS}.                           \tag{P2}
\]
\(\|H'\|_1\) 表示迹范数。用了 \(\||f|\|_2=\|f\|_2\)。这里 \(p_1=e^c/X\)。于是由 P1 得
\[
 \left\|P_t-\alpha^2 P_1-H_t^{\circ 2}\right\|_{L^1}=o(1),
 \qquad
 \|P_t-P_1\|_{\rm TV}\longrightarrow \frac{e^z}{1+e^z}.            \tag{P3}
\]
第一式先按 Hilbert–Schmidt 范数换掉余部，再用 P2。第二式用
\(\int\min(P_1,H_t^{\circ 2})\le\int B|H_t|\)。即使 \(H_t\) 有负的核元也成立。

实际纪录列 \(0<c_0\le c\le C,\ V=O(1)\) 有更快的 L¹ 余项。改取
\(I'=\{\log u\ge c/L\}\)，
\(\widetilde H_t=\mathbf1_{I'}(W^t-W)/\sqrt{F(t)}\)。
则 \(|I'|=O(L^2)\)。在外面
\[
 |u^{t/2}-\sqrt u|\le C t\sqrt u\,|u-1|
\]
由区间上幂函数的导数界得出。故用 \(\widetilde H_t\) 替换 P3 中的 \(H_t\)，误差为 \(O(L/\sqrt X)\)，系数仍是确切的 \(X/F(t)\)。此处没给 T3 的极限剖面放入一个未经验证的速度。

预先固定两端同名字母读数 \(a(x),b(y)\)。对 \(D_j=\{a=b=j\}\) 定义
\[
 D_t^{[k]}=\inf_{|S|\le k}\sum_{j\notin S}P_t(D_j).
\]
也可以在给定的一族有限匹配中对左式取上确界。若 \(k\gg r\)，删去最大的 \(k\) 项后，
\[
 D_t^{[k]}\le\alpha^2+\frac{r w_H}{k+1}+o(1).                    \tag{P4}
\]
事实上 \(d_j=\int_{D_j}H_t^2\) 满足
\(\sum_j\sqrt{d_j}\le\|H_t\|_1\)，证明是逐奇异向量对互不交的左右组用 Cauchy。降序重排给 \(\sum_{j>k}d_j\le(\sum_j\sqrt{d_j})^2/(k+1)\)。若按 \(H_t^{\circ2}\) 的左端质量删去最大的标签，也有同样上端。对每个剩余标签的各行投影到右奇异空间，限制到该标签右端集合的平方范数至多为原行的平方范数乘该集合上的右投影对角元积分。这些积分的总和至多为 \(r\)。若按 \(P_t\) 的单端质量删，余下各组头部质量至多 \(1/(k+1)+o(1)\) 不足以直接乘秩。可先删到 \(2/(k+1)\)，余下超出此值的头部质量至多二倍 P3 的 L¹ 误差，截断后用 \(\sum\sqrt{d_j}\) 即得 \(o(1)\)。

若这两端在 \(P_1\) 下匹配概率 \(1-o(1)\)，任意 \(k\) 个标签在一侧总概率 \(o(1)\)，则任意删法都保留 P3 的第一项至 \(o(1)\)。[C7](CIRCLE.md) 给这样的同一原片函数，可取 \(k=\lfloor\sqrt X\rfloor\)。故
\[
 \boxed{\quad D_t^{[k]}\to\frac{1}{1+e^z},
      \qquad \|P_t-P_1\|_{\rm TV}\to\frac{e^z}{1+e^z} .\quad}        \tag{P5}
\]
对一族匹配只要有一份这样的读数，截尾后再取最优值也有 P5。不能解读为每一种删法均取到上端。

## 3　只见热容峰时损失什么

若只知 \(t\ge2\) 时热容达到 T4 极值，T6–T8 给出
\(t w_i/L\) 在热概率下趋两端各半，且 \(\log K(t)=o(L)\)。在 \(t(1+z/L)\) 下两端权重趋 \(e^z/(1+e^z)\) 和 \(1/(1+e^z)\)。由集中和一个趋零的对角阈，可将低能端取为 \(tw_i\le o(L)\)，秩为 \(X^{o(1)}\)。记其振幅为 \(H'\)，余部为 \(G'\)。由于 \(p_1\le X^{-1/2}\)，P2 给 \(\int B |H'|=o(1)\)。
   
这还**不能**直接把 \((H'+G')^{\circ 2}\) 与 \(G'^{\circ 2}\) 分离。不过 P4 的截尾论证 只需在截后匹配的集合上用三角不等式，得到
\[
 \limsup D_{t(1+z/L)}^{[k]}\le(1+e^z)^{-1}.
\]
另取 \(E=\{|H'|\le B\}\)，则 \(\int_E (H')^2+\int_{E^c} B^2\le\int B |H'|\)。因此新律在 \(E\) 上的质量至多 \(\|G'\|_{\rm HS}^2+o(1)\)，所以
\[
 \liminf\|P_{t(1+z/L)}-P_1\|_{\rm TV}\ge e^z/(1+e^z).              \tag{P6}
\]
只用了热容极值，不用 T5。这里的中心 \(t\) **未必**满足 \(F(t)=2X\)。

## 4　介于二者之间的一项充分检验

假设 \(c=o(L)\)，在 \(t_*\) 上有 T3 的函数收敛和 \(ct_*/L\to1\)，不需要 T2。则 \(t_*\to\infty\)。按 \(u_i^{t_*}/F(t_*)\) 抽样，
\(Y=t_*\log u_i/L\) 的矩母函数在零邻域收敛至 \((1+e^z)/2\)，故 \(Y\) 弱收敛至两点 0、1 等重。也可只用 \(z=0,1,2,3,4\)，展开非负量 \((e^Y-1)^2(e^Y-e)^2\) 后由其期望趋零及二阶矩有界得出同一结论。处理负 \(z\) 时另需该处的尾控制，可直接使用 T3。
   
在 \(t=t_*(1+z/L)\) 下仍能取 \(I=\{Y\ge1-\epsilon_X\}\)，\(\epsilon_X\to0\) 足够慢，\(|I|\le 2X^{\epsilon_X}\)，
\(\sum_{i\notin I}u_i^t=(1+o(1))X\)，并有 \(\sum_{i\in I}u_i=o(X)\)。现在
\[
 F((t+1)/2)\ge X,\qquad
 \sum_{i\in I}u_i^{(t+1)/2}
      \le\sqrt{\sum_{i\in I}u_i\sum_{i\in I}u_i^t}=o(X).
\]
第一式只用 \(F(1)=F(2)=X,\ t\ge3\) 和凸性。展开 P1 第二个平方，除 \(X\) 后趋零。故 P3–P5 的极限仍成立，其中 P5 要有短圆公共标签。甚至只要在要测的这一点 \(t\ge3\) 给出秩 \(r=o(k)\)、\(r p_1=o(1)\) 的头部及余部总量 \(\sum_{i\notin I}u_i^t=X+o(X)\)，且 \(F(t)=O(X)\)，相同证明就能使用。
 
**边界。** 不能只假设函数剖面收敛就无条件跨过 \(t_*\downarrow2\)。取 \(3m\) 份 \(u=1/2\)、\(m\) 份 \(u=b_m>1\) 及一份 \(U=\sqrt m/\log m\)，
\(b_m(b_m-1)=3/4-U(U-1)/m\)。则 \(X=\sum u=\sum u^2\sim3m\)，\(t_*\to2\)，\(U^{t_*}\sim X\)，T3 成立。余部的 P1 第二式趋于
\(((\sqrt{1/2}-1)^2+(\sqrt{3/2}-1)^2)/2>0\)。这是对谱推理的边界检查，未要求这份谱给出弥散公共标签。

## 5　配对半群的精确中心

按 Neon 提供的测试，把标称强度记为 \(b>0\)，标称时长记为 \(t_0=\log N/b\)，以便不与 T1 的 \(c,t_*\) 混淆。取偶数 \(N\)、全均匀投影 \(P\)、无不动点的配对置换 \(A\) 和固定 \(\delta>0\)。令 \(\theta=\delta/t_0,\ \lambda_+=e^{-b/2},\ \lambda_-=e^{-b/2-\theta}\)。矩阵
\[
 M^t=(1-\lambda_+^t)P+
         \frac{\lambda_+^t+\lambda_-^t}2 I+
         \frac{\lambda_+^t-\lambda_-^t}2 A
\]
是所有正实时间逐元严格正的半群。此处 \(K(t)=\operatorname{Tr}M^{2t}\)。在常数方向、配对偶去常数方向、配对奇方向分别取本征值得
\[
 \begin{split}
 K(t)&=1+e^{-bt}\big[N e^{-\theta t}\cosh(\theta t)-1\big],\\
 X&=N\cosh^2\theta/\cosh(2\theta)+O(1),\\
 c&=b+\theta-\tfrac32\theta^2+O(\theta^4+1/N),\qquad V\sim N\theta^2.
 \end{split}                                                     \tag{P7}
\]
故 \(\log(2+V/c^2)/\log X\to1\)，T2 失效。设 \(s=t_0+y/b\)，固定 \(y\)。则
\[
 K(s)\to1+e^{-y-\delta}\cosh\delta,\qquad
 F(s)/X\to e^{y+\delta}+\cosh\delta .                             \tag{P8}
\]
两个极限可带固定阶导数。用单点标签，\(P_1\) 距均匀对角表的 TV 趋零。任意时刻对角权相同且逐行最大，故删 \(o(N)\) 把标签后最优匹配质量仍等于总对角质量加 \(o(1)\)，即
\[
 \frac{N}{K(s)}
 \left[\frac{1-e^{-bs/2}}{N}+\tfrac12 e^{-bs/2}(1+e^{-\theta s})\right]^2 .
                                                              \tag{P9}
\]
TV 等于一减此式再加 \(o(1)\)。
 
* 等热权中心 \(K(t_b)=2\) 有 \(b(t_b-t_0)\to\log\cosh\delta-\delta\)。在 \(t_b(1+z/L)\)，\(C/L^2\to e^z/(1+e^z)^2\)。P9 趋 \((1+\operatorname{sech}\delta)/(2(1+e^z))\)。尤其在峰心确为 \((1+\operatorname{sech}\delta)/4<1/2\)。对热容实际极大点亦然。三个能量级的方差写成各对的权重乘能差平方，若 \(s/t_0\) 有界而 \(|s-t_0|\to\infty\)，两大组中一组失重，配对内能差 \(2\theta\) 的贡献除 \(L^2\) 后趋零。若 \(s/t_0\to\infty\) 则用 \(N e^{-bs}\) 的指数尾。故极大点满足 \(s-t_b=o(1)\)。
* T3 的校准点为 \(F(t_*)=2X\)。若 \(\cosh\delta<2\)，则 \(b(t_*-t_0)\to\log(2-\cosh\delta)-\delta\)，剖面变为 \(\cosh\delta+(2-\cosh\delta)e^z\)。若 \(\cosh\delta\ge2\)，则 \(t_*/t_0\to\operatorname{arcosh}(2)/\delta\)，且 \(b(t_*-t_0)\to-\infty\)。这由 P7 在 \(s=at_0,\ 0<a<1\) 时 \(F(s)/X\to\cosh(a\delta)\) 及 P8 夹得。此时首根在校准点失重，剖面极限恒为 2。两种情形在校准中心的 P9 都等于
\[
               \frac{1+\min(\cosh\delta,2)}4+o(1).
\]
   
以 \(\log X/b\) 代 \(t_0\) 的扰动是 \(o(1)\)。若在矩阵参数中隐式地用这个时长定义 \(\theta\)，由连续性和 P7 的一致估计，在 \(\theta\sim b\delta/\log N\) 附近有解，以上限值不变。两种时钟都演示了不能仅凭热容峰主阶外推等式。它们没有触及 T5 的加权结论。
