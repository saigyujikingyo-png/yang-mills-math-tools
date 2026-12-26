# 只读两只有限形状的长时压力

[GAUGE (48)](GAUGE.md) 用 \(m\to\infty\) 的长度极限恢复压力。
若只需一列积分判据，每个给定 \(X\) 用一个有限整数 \(m=m(X)\)
就够。可对无界冷端的整段使用同一个长宽比，不需要把无限真空外推到某个未经证明的精度。

固定 \(L=m^4,\ h=\log m\)，取
\[
 \begin{split}
 J_L(x)&=\log Z(Lu,u,u,u)-\log Z(mu,mu,mu,mu),\quad u=u_0e^x,\\
 R_L(x)&=L^{-1}\max(0,J_L(x)),\qquad
 Z_L(X)=\int_0^X R_L(x)\,dx,\\
 \epsilon_L(X)&=(X+h)/L+3/\sqrt L .
 \end{split}
\]
则完整普通热表上无条件成立
\[
 \begin{split}
  0\le b(x)&\le J_L(x)/L+F(x)/L+6b(x)/\sqrt L ,\\
 \int_0^X|b(x)-R_L(x)|\,dx
     &\le \epsilon_L(X)\,[F(0)+4I(X)] .                           \tag{75}
 \end{split}
\]
第二式的 \(R_L\) 也可保留原符号。
首式可在 \(m\ge3\) 时把含 \(b\) 的余项直接收到左边。
更明确地，若 \(4\epsilon_L(X)<1\)，则
\[
 \boxed{\qquad
 I(X)\le\frac{Z_L(X)+\epsilon_L(X)F(0)}{1-4\epsilon_L(X)} .
 \qquad}                                                         \tag{76}
\]

**证明。** 精确恒等式为
\(J_L=L b+\log K_L-F(x+h)\)，且 \(0\le\log K_L\le F(x)\)。
由 [KINETIC 第 1 节](KINETIC.md)，对 \(r\ge0\)，
\(b(x+r)\le3e^{2r}b(x)\)，因此
\(F(x+r)\le F(x)+6(e^{2r}-1)b(x)\)。这给首式。
令 \(B=F(0)+4I(X)\)，则 \([0,X]\) 上 \(F\le B\)，
而 \(F(X+r)\le(1+6e^{2r})B\)。
逐点
\[
               |b-J_L/L|\le L^{-1}\max(F(x),F(x+h)).
\]
在 \(x+h>X\) 的末段，按 \(r=x+h-X\) 额外支付
\(\int_0^h6e^{2r}B\,dr\le3\sqrt L B\)；
其余全段按 \(XB\) 支付。实际可去掉 \(\epsilon_L(X)\) 的 \(h/L\)。
正部投影只缩小与非负 \(b\) 的差，故 (75)、(76) 成立。

**实际读法。** 例如取
\(m(X)=\lceil(X\log(2+X))^{1/4}\rceil\)，则 \(\epsilon_L=O(1/\log X)\)。
以下每项独立地给出共同正隙。
\[
 \begin{array}{ll}
 \displaystyle\liminf_{X\to\infty}
   \frac{4Z_L(X)-\log X}{(\log X)^{2/5}}\le0 ,
 \\[6pt]
 Z_L(X)\le(c_0+o(1))\log X,\qquad
 \displaystyle\int_0^X R_L(x)\min(1,R_L(x))\,dx=o(\log X)
                         &\text{沿一列 } X\to\infty .
 \end{array}                                                      \tag{77}
\]
两者都使相应子列上 \(I=O(\log X)\)，故 (75) 的积分误差只有 \(O(1)\)。
第二式中用到 \(r\mapsto r\min(1,r)\) 在非负半轴上为 2-Lipschitz。
现在依次用 [STRIP (63)](STRIP.md)、[STATIC (69)](STATIC.md) 即可，
\(c_0\) 取后者当页的值。
第一项不需取正部，也不需对 \(0\le Y\le X\) 的原函数取上确界。
若检验分母 \(1+\Lambda(X)\) 的判据，可直接把 (76) 右端除以 \(1+\Lambda(X)\) 作为该比值的上端，其中 \(\Lambda(X)=\max_{0\le x\le X}F(x)\)。

在同一有限 \(X,m\) 的整段，按 [GAUGE (46)](GAUGE.md) 可把 \(J_L(x)\) 换成
原 Wilson 两盒在 \(B_{N,p}-c_G x\) 的普通对数配分差的极限，
或用总面期望差从热端积分得到。
先固定 \(X\) 与整数 \(m\) 取原表极限，再沿 \(X\to\infty\) 增加 \(m\)。
没有把 \(m(X)\) 送进未经证明的 \(N,p,X\) 联合极限。
如果只保留固定 \(m\)，仍可用 [COST (16)](COST.md)，条件的形式不同。

