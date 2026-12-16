# 只积分回程的一部分

每条回程只积分长度为 \(d\) 的末段，\(0<d\le s/2\)，保留其余原路径。
在两种同号布局间作一次条件热浴，记换号概率为 \(t_d\)。
这要求两票间使用同样的真积分。有限格上 \(s,d\) 均为实际可用格距倍数。

令 \(D=e^{-dH}\)，\(B=e^{-(s-d)H}\)，\(W(x)=D(x,x)\)。
两端点是每只短圆的末段起点和终点，联合密度为 \(D(x,y)B(x,y)/K(s)\)。
转到底测度 \(d\eta=W(x)dx\)，写
\[
 A(x,y)=\frac{D(x,y)}{\sqrt{W(x)W(y)}},\qquad
 C(x,y)=\frac{B(x,y)}{\sqrt{W(x)W(y)}},\qquad M=A\circ C .
\]
\(\circ\) 为逐点乘积。两核半正定、逐点非负、算子范数一。
\(A\le1\) 逐点成立，\(M\) 半正定，\(\operatorname{Tr}M=\operatorname{Tr}C=K(s-d)\)，
\(\int M\,d\eta^2=K(s)\)。以下均在 \(L^2(\eta)\) 计算。

## 1　短段的正下端

给两只圆的有序端点 \((x,y),(x',y')\)，交叉比为
\(r=A(x,y')A(x',y)/(A(x,y)A(x',y'))\)，故 \(r/(1+r)\ge A(x,y')A(x',y)/2\)。
取 \(L=M^{1/2}AM^{1/2}\)，得到
\[
     2 K(s)^2 t_d\ge\operatorname{Tr}L^2,\qquad
     \operatorname{Tr}L=\int A^2 C\,d\eta^2
            \ge\frac{K(s)^2}{\int C\,d\eta^2}\ge\frac{K(s)^2}{K(d)} .
\]
最后一步只用 \(C\) 的范数及 \(\eta(1)=K(d)\)。再用
\(\operatorname{Tr}\sqrt L=\|A^{1/2}M^{1/2}\|_1\le\sqrt{K(d)K(s-d)}\)
及 \((\operatorname{Tr}L)^3\le(\operatorname{Tr}\sqrt L)^2\operatorname{Tr}L^2\)，得
\[
 \boxed{\qquad
     \frac{K(s)^4}{2 K(d)^4 K(s-d)}
        \ \le\ t_d\ \le\frac{K(2s)}{2K(s)^2}.
 \qquad}                                                              \tag{63}
\]
矩阵积分先在严格正的有限核上作。一般连通紧群有限 Wilson 格上，
逐点积 \(M\) 的迹等于对角积分也可由 Hilbert 特征向量的张量积直接得到。
同一公式允许 \(d<s\) 的正核，右端的证明需 \(d\le s/2\)，即固定了两只圆的对径片。
左端未使用这一约束。投影热核给一个等号极限，\(k\) 个等质量互不连通类别时
\(K(\cdot)=k,\ t_d=1/(2k)\)。

## 2　相交费用及内场复用

给上述有序端点，标签条件成功率不超过 \(r\)。
若各对共用完整原路径，且在每一对上固定这两对端点、始终保持两票真条件律，
则两次同时换号概率仍满足
\[
                          w_d\le K(d)/K(s)^3 .                        \tag{64}
\]
这次相交积分同 [SHARED (61)](SHARED.md)，改到底测度 \(\eta\) 后更短。
对应两条伙伴弧的内积分是
\[
 B_0(x,y)=\int A(u,z)^{1/2} C(u,z)\sqrt{A(x,z)A(u,y)}\,d\eta(u)d\eta(z).
\]
去掉 \(A(u,z)^{1/2}\le1\) 后用 \(C\) 的算子范数，得
\(B_0(x,y)^2\le (A1)(x)(A1)(y)\)。
再积第一只共用原圆给出
\[
  K(s)^3 w_d\le \int C(x,y) B_0(x,y)^2\,d\eta(x)d\eta(y)
            \le \langle A1,C A1\rangle\le K(d).
\]

## 3　任意固定时间比例

取 \(d=s/2^a\)，\(a\ge1\) 为固定整数。这一页的 \(a\) 不指格距。
对全迹 \(K(s_0,T)\le m^\alpha,\ m=T/s_0\)，及任意固定 \(\epsilon>0\)，
取 \(j=a,2a,\ldots, a(1+\lceil\alpha/\epsilon\rceil)\)。
总有一个 \(j\) 在 \(s=2^j s_0\) 满足
\(\log K(d)-\log K(s)\le\epsilon\log m\)。
因为这些相邻对数差之和至多 \(\alpha\log m\)。
继而 (63)、(64) 给
\[
     t_d\ge m^{-5\epsilon}/(2K(s)),\qquad
     w_d\le m^\epsilon/K(s)^2 .
\]
若每期实际算法保住在此末段上的 \(t_d\) 的固定比例且满足 (64) 的端点约束，
取 \(n=\lceil m^{\alpha/2+\sigma}\rceil+1,\ \sigma>11\epsilon\)，
由 (60) 在这些有限周期中至少一次换号的概率趋于一。
反向只须实测联合成功率有固定正下端。
取 \(\alpha+2\sigma<\rho<3\pi/\mathrm B(1/2,1/4)\)，(48) 仍可接原相传递。

式 (63) 的工作是从相邻时间的迹条件推局部到一段的可行性。
它并未给指定的各向同性原作用找到跨细化可行的末段积分算法，
也未假设普通热迹在物理短圆上的真实增长已知。
