# 先读取中央符号的旧预测

沿用 [SEVEN](SEVEN.md) 或 [WINDOW](WINDOW.md)。令 $\mathcal R$ 为全部过去和中央放开块外场。取确定的 $a_n>0,H_n\ge1$ 使
\[
 \sqrt{V_\mathcal R(w)}\ge a_n\|w\|,\qquad
 \|Y\|\le H_n\|w\|,\quad \log(1/a_n)=o(n),\quad \sup_n H_n<\infty.
\]
可用前两稿显式下端并把 $a_n$ 截至 1。下面只给旧预测添加一个中央二值符号，允许与旧信息任意非线性组合。

设 q 为中央共享 z 边。给定其余原场，两旁路之差归一取轴 e，几乎必然有 $v=\operatorname{sgn}(q\cdot e)$。$t=q\cdot e$ 的密度为
\[
 D(t)=\tfrac2\pi\sqrt{1-t^2}\ E_\omega
 e^{H_0t+H_\perp\cdot\omega\sqrt{1-t^2}}/Z_H,\qquad |H|\le6\beta .
\]
有 $D(0)\ge d_0=e^{-12\beta}/2$，复圆 $|t|\le1/2$ 上 $|D(t)|\le D_*=4e^{24\beta}$，由实球面平均及指数绝对值即得。两个符号条件概率各至少 $d_0$。

取 4 的正倍数 M，$l=d_0/(32D_*M)$，
\[
 Z=-\sin(M\arccos(t/l))1_{\{|t|\le l\}}.
\]
以 $t=l\cos\theta$ 代入，Lebesgue 下对 0 至 M−2 次全消，正半段除 l 后积分 $M/(M^2-1)$。以 Cauchy 系数界计入密度，逐给定 q 外部有
\[
 |E Z|\le b_M=2lD_*(2l)^{M-1}/(1-2l),\qquad
 E[Zv]\ge d_M=l d_0/M.
\]
第二式用常数项的两倍正半段，再扣 $2l D_*(2l)/(1-2l)$，即使不使用偶次改进也足够。与 [INNOVATION §3](../propagated-cut/INNOVATION.md) 同一读法，M 依精度增长。

记 $E[w|\mathcal R,v]=a+bv$，$R=\sqrt{V_{\mathcal R\vee v}(w)}$。两个符号概率的下端给 $\|a\|_2\le d_0^{-1/2}\|w\|$。$E[Zw|\mathcal R]=E[ZY|\mathcal R]$ 来自真实过去 Markov 条件，Y 不读 q。先给定 q 外部、再向下投影，条件 Cauchy 得
\[
 d_M\|b\|_2\le R+b_M(H_n+d_0^{-1/2})\|w\|,\qquad
 a_n\|w\|\le R+\|b\|_2 .
\]
选 M 使 $b_M(H_n+d_0^{-1/2})\le d_M a_n/2$，则
\[
 R/\|w\|\ge d_Ma_n/[2(1+d_M)].
\]
所需 $M=O_\beta(1+\log(1/a_n)+\log H_n)$，$d_M$ 仅按 $M^{-2}$ 衰减，因此平方份额的 n 次根仍趋 1。该结论对固定 k 的整表可用同一 M。若改对未来条件化，不能在中间等式把 w 直接替换成 Y。最后可按 [SEVEN §3](SEVEN.md) 的有限能量比较再给定未来。
