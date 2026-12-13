# 原路径运输的分层下端及其最优截断

本节区分两套正票。第一套用相同空间、裸参数的长短两圆，真空归一
\(K_s=\operatorname{Tr}T_s\)，保持长圆的一条完整补弧。
第二套使用两只圆交换端片的亲和度。两个量各自校准，不能直接相加。

## 1　固定活动弧

取 \(L=ms,\ h=s/2,\ d=ks\le L/2\)，实际格步均为整数。
令正票为 \(L,s\) 两只独立真圆，负票为合并的一只 \(L+s\) 圆。
给长度 \(L-d\) 的同一完整补弧，两端为 \(x,y\)。正票的端点律与条件权比分别为
\[
 P(x,y)=\frac{T_d(x,y)T_{L-d}(x,y)}{K_L},\qquad
 w=\frac{T_{d+s}(x,y)}{K_s T_d(x,y)} .
\]
在全原路径上选可逆换元，须含所有内部场和必要的两侧辅助密度。
\(X=\exp(-C)\)，其中 \(C\) 为负票作用减正票作用，再减底测度雅可比的对数。
实际正票归一律记为 \(\pi\)。由换元
\[
 E_\pi[X\mid\text{补弧}]=w,\qquad
 E_\pi X=\frac{K_{L+s}}{K_sK_L}\le K_s^{-1}.
\]
该处 \(X\) 是**非归一**票比，未知的配分常数不能抹去。
对 \(\lambda>0\)，令 \(\phi(v)=v/(1+v)\)。理想与真实得分之差为
\[
 E_\pi[\phi(\lambda w)-\phi(\lambda X)]
   =E_\pi\frac{\lambda^2(X-w)^2}{(1+\lambda w)^2(1+\lambda X)}.
\]
详见主控[第 95 轮 BACKTRACK (30)–(34)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2ad0bdd9a4abf936573ecaf1963f2dbf2c29b631/research/physical-order95-2026-12-13/math_tools/handoffs/2026-12-13/physical-order95/BACKTRACK.md)。
独立核对时固定 \(x\)，写 \(a_i=T_{ih}(x,\cdot), r_i=a_i/a_{i+2}\)。
以 \(T_h(y,z)a_i(z)/a_{i+1}(y)\) 作概率，\(r_{i+1}\) 为 \(r_i\)
的调和平均。凸性给 \(\int a_{i+1}^2 r_{i+1}^p\le\int a_i^2r_i^{p-1}\)。
依次取整数 \(p=2k-1,\ldots,1\)，末项是 \(\int a_1^2\)。
在 \(x\) 上积分及 Cauchy 即
\(E_P(T_d/T_{d+s})^{k-1/2}\le\sqrt{K_s K_{2(L-d)}}/K_L\le\sqrt{K_s}\)。
所以 \(k\ge2\) 时 \(E_\pi\phi(\lambda w)\ge
\lambda/(\lambda+K_s^{1+1/(2k-1)})\)。上述积分不证明真实换元达标。

## 2　一次换元后的任意多步证书

取保 \(\pi\) 的任意正 Markov 核 \(G_1,\ldots,G_n\)。
可每步重抽一个真实条件块，完全混合不是输入。也可先按固定日程
混合若干不对易热浴。依场选择下一步时须重新核实保律。
从 \(h_0=\lambda X\) 起，给 \(0\le h_i\le B_i\)，
\(B_i\) 为确定的有限非负数，末端 \(h_n=B_n=1\)。
\[
 d_i=E_\pi (h_i-G_i h_{i-1})_+,\qquad
   \boxed{\quad \sum_i d_i<1
    \ \Longrightarrow\ K_s\le \frac{\lambda}{1-\sum_i d_i}.\quad}   \tag{L1}
\]
确实 \(d_i\ge E h_i-E h_{i-1}\)。每项被积量最多 \(B_i\)，
即使 \(h_0\) 有大尾也成立。若给真实起点后，以任意数量的条件样本
非负无偏估计 \(G_i h_{i-1}\)，取正部再平均只会上调 \(d_i\)。
每层训练的函数在验收时必须冻结。统计误差与原真空匹配仍须单列。

给定所有核和上限，对允许的中间函数求最小总收费，有闭式
\[
 v_0=h_0,\qquad v_i=\min(B_i,G_i v_{i-1}),\qquad
          \inf\sum_i d_i=1-E v_n.                                 \tag{L2}
\]
事实上 \((h_i-v_i)_+\le(h_i-G_i h_{i-1})_++G_i(h_{i-1}-v_{i-1})_+\)。
反向取中间 \(h_i=v_i\)，末端强制为一，只有最后一步收费。
故若从第一步起全 \(B_i=1\)，所有后续核都不能再提高最优下端，
\(E v_n=E\min(1,G_1h_0)\)。这给出一类方法的严格失败判据。

例如 \(n\) 个公平位，\(X=2^n{\bf1}_{\{0^n\}}\)，\(\lambda=1\)，
每步依次重抽一位。全程上限一时只收回 \(2^{1-n}\)，
上限 \(B_i=2^{n-i}\) 恰好收回一。可将 \(X\) 换为 \((1-\epsilon)X+\epsilon\)
使其严格正。此例只检验截断策略。较大的中间上限要另付采样方差。
若能另从同一精确倾斜律抽样，可用相对形式。取
\(e_i=E_{h_i\pi/E h_i} (1-G_i h_{i-1}/h_i)_+\)，令零分母处贡献零，
则 \(\prod(1-e_i)\le E h_0\)，每个读数不超过一。不得省去倾斜归一与采样费。

在 (L1) 中可把 \(G_i h_{i-1}\) 改成任一非负的 \(G_i h_{i-1}+Z_i\)，
其中 \(E_\pi Z_i=0\)。例如光滑原群场上的加权散度
\(Z_i=\operatorname{div}W-\nabla S\cdot W\) 可由 Haar 分部积分零均值。
这给 Stein 试词另一个接口。若新增的是任意有符号校正而无逐点下界，
则单次读数界和 (L2) 需要重证。

## 3　由长圆生成片

此处复核主控在第 95 轮后给出的另一构造。
在 [OPEN (O5)](OPEN.md) 中以长圆 \(L\) 形成 \(H_d^{(L)}\)，
短圆只留一组对径片，交换两圆各自所选的一片。对内场使用真积分，
理想亲和度为
\[
 A_d=\operatorname{Tr}(H_d^{(L)}T_s)/K_s .
\]
设 \(R=L+s\)。在同一只 \(R\) 圆上取锚点 \(W\)，两侧分别走 \(h\)
到 \(x,z\)，再走 \(d\) 到 \(u,v\)。定义
\(p_{u,W}(x)=T_h(W,x)T_d(x,u)/T_{d+h}(W,u)\)。
按路径逐项相乘得
\[
     A_d K_s K_L/K_R
             =E_R\,\operatorname{Aff}(p_{u,W},p_{v,W})^2 .          \tag{L3}
\]
给 \(W\) 的 \((u,v)\) 联合核是 \(T_{L-2d}\) 两端同乘相同的非负函数，
因而半正定，包括 \(L=2d\) 时两点重合的极限。
在 Hilbert–Schmidt 空间对投影
\(|\sqrt{p_{u,W}}\rangle\langle\sqrt{p_{u,W}}|\) 去均值，
保留均值平方范数，再投到只给 \(W\) 的同型单位投影，
右侧至少 \((E\operatorname{Aff}(p_{u,W},p_W)^2)^2\ge e^{-2c_d}\)。
这里 \(c_d=I_R(X_0;X_d\mid X_{-h})\)，最后用 KL 与亲和度的 Jensen 界。

为核实常数，设 \(F(t)=E_R\log T_t(X_0,X_t)\)。
三片真密度有一项与 \(t\) 无关的校正。写 \(F(R)=E_R\log T_R(X_0,X_0)\)，则
\[
 c_t=I_R(X_0;X_t\mid X_{-h})=F(t)-F(t+h)+F(R)-F(R-h).
\]
确实，条件似然比为
\(T_t(X_0,X_t)T_R(X_{-h},X_{-h})/
[T_{t+h}(X_{-h},X_t)T_{R-h}(X_{-h},X_0)]\)。
\(F(R)-F(R-h)\le0\)，可用 Jensen 和
\(\langle\sqrt{T_R(\cdot,\cdot)_{\rm diag}}, T_h\sqrt{T_R(\cdot,\cdot)_{\rm diag}}\rangle/K_R\le1\)
证明。也就是说 \(c_t\le F(t)-F(t+h)\)，不能随意写成等号。
给 \(X_{-h}\) 后，沿剩余开弧用条件数据处理，
\(c_t\) 对 \(0<t<R-h\) 非增。
当 \(d=2kh\) 时，前 \(2k\) 项之和至多
\[
  F(h)-F(R-h)
     \le\log E_R\frac{T_h(X_0,X_h)}{T_{R-h}(X_0,X_h)}
     =\log(K_s/K_R).
\]
于是 \(2kc_d\le\log(K_s/K_R)\)。
再用 \(\log K_L\le(\log K_s+(m-1)\log K_R)/m\)，得到
\[
 A_d\ge K_s^{-1-1/k-1/m}\,K_R^{1/k+1/m}\ge K_s^{-1-1/k-1/m}.       \tag{L4}
\]
因此 \(K_s\le m^{3/2+o(1)}\)、\(k=7\) 时理想亲和度超过
\(m^{-7/4}\) 的幂余量至少 \(1/28-o(1)\)。
这里比较的是端点真律。只要给定端点的实际双射不能无损匹配，
就还要减 [OPEN (O4)](OPEN.md) 的纤维损失。
