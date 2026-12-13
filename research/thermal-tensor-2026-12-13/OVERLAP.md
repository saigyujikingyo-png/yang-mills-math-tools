# 一份带标签的二点表就能计费

本篇给 [CAPACITY](CAPACITY.md) 两个补充。一个是只用正混合时的有限副本强逆界，另一个是允许剩余相关时的精确单份归约。后一种代价改变了验收条件，不必先造指数多张独立副本。全部对数取自然底。

## 1　允许误差和不完全条件独立

固定有限字母联合概率表 \(P\)。给 \(N\) 份左右整列 \(X^N,Y^N\) 及标记 \(J\) 一张任意联合律 \(T\)，记 \(Z_i=(X_i,Y_i)\)。三项都由同一个 \(T\) 计算，
\[
 a=N^{-1}I_T(J;Z^N),\qquad b=N^{-1}D(T_{Z^N}\Vert P^{\otimes N}),
 \qquad c=N^{-1}I_T(X^N;Y^N\mid J).
\]
\(J\) 可以依两侧而定，允许可数或标准 Borel 标记。没有规定它是某台采样器的免费输入。定义
\[
 {\cal C}_N(P)=\inf_T\{a+b+2\sqrt b+2\sqrt c\}.
\]
有精确等式
\[
                  \boxed{ {\cal C}_N(P)={\cal C}_1(P) .}           \tag{H1}
\]

取一份的独立重复给上端。反向取独立均匀下标 \(I\)，单份标记改为
\(J'=(I,J,Z_1,\ldots,Z_{I-1})\)，输出取 \(Z_I\)。
新代价 \(a',b',c'\) 满足
\[
 \begin{split}
 a'+b'&=E_{J'}D(T_{Z_I\mid J'}\Vert P)
       =N^{-1}E_JD(T_{Z^N\mid J}\Vert P^{\otimes N})=a+b,\\
 b'&\le b,\qquad
 c'=N^{-1}\sum_i I_T(X_i;Y_i\mid J,Z_{<i})\le c.                 \tag{H2}
 \end{split}
\]
最后一步只把两个单侧熵都改为给定双方完整过去，联合熵按原链式展开。
\(a'\) 可能比 \(a\) 大，故必须把线性 \(b\) 计在内。取数据处理时，
左右各用私有随机通道，三项分别不增。两侧共用的随机性要另外核算。

单份优化对有限字母可以限制 \(|J|\le |\mathcal X||\mathcal Y|+2\)。
给定每项的输出表，保留其平均表、平均联合熵、平均两边熵之和。
这在维数 \(|\mathcal X||\mathcal Y|+1\) 中应用 Carathéodory 即得。
有限优化不等于给出了真场上随时间一致的上端。

## 2　一个二态通道的精确值

令 \(P_q(x,y)=(1+qxy)/4\)，\(0\le q\le1/4\)，两边符号取 \(\pm1\)。
置
\[
 d(v)=\tfrac12[(1+v)\log(1+v)+(1-v)\log(1-v)],\quad
 f(q)=2d(\sqrt q),\quad W(q)=f(q)-d(q).
\]
有
\[
          \boxed{\quad {\cal C}_1(P_q)=W(q),\qquad
          \tfrac34 q\le W(q)\le 2q .\quad}                        \tag{H3}
\]
这个数是二元对称源的经典 Wyner 共同信息。这里增加的是对允许误差与残余相关的三项收费证明。有关固定信道的强逆定理见 [Yu 与 Tan](https://arxiv.org/abs/1709.02168)，换测度的思路可参照 [Tyagi 与 Watanabe](https://arxiv.org/abs/1805.04625)。

上端让 \(J\) 是公平符号，给它后独立输出均值同为 \(\sqrt q J\) 的两符号。
此时 \(b=c=0,\ a=W(q)\)。下端把 \(T\) 取成任意单份，记
\(s=E_T XY,\ u=E_T[X|J],v=E_T[Y|J],\ z=E_T uv\)，
\(S\) 是两独立公平符号的律。Pinsker 分别给
\(|s-q|\le\sqrt{2b}\)、\(|s-z|\le\sqrt{2c}\)。
\(d\) 的偶次级数系数非负，故
\(d(u)+d(v)\ge f(|uv|)\)。后者关于 \(uv\) 为凸函数。
记 \(A=\operatorname{atanh}(\sqrt q)/\sqrt q\)（零处取一），
\(B=\operatorname{atanh}q\)。对 \(f\) 在 \(q\) 取支撑线，得
\[
 \begin{split}
  a+D(T_{XY}\Vert S)&=E[d(u)+d(v)]+c\ge f(q)+A(z-q)+c,\\
  D(T_{XY}\Vert S)&=b+d(q)+B(s-q),\\
  a+b&\ge W(q)-(A-B)\sqrt{2b}-A\sqrt{2c}+c.                     \tag{H4}
 \end{split}
\]
因为 \(0\le B\le A\le 4/3<\sqrt2\)，即得 (H3)。
粗界用 \(v^2/2\le d(v)\le v^2\) 即可。不能把 \(I_T(J;X,Y)\)
换成两端任意一个的互信息而保留本证明。

## 3　正混合在任意固定总误差下的下端

设 \(Q=\sum_{i=1}^r p_i\mu_i\otimes\nu_i\) 逼近 \(P^{\otimes N}\)。
任取输出律 \(T_0\)，按 \(Q\) 的真后验给它补标记 \(J\)，则
\[
 a\le\log r/N,\quad b=D(T_0\Vert P^{\otimes N})/N,\quad
 c\le D(T_0\Vert Q)/N.
\]
末式由补标记前后 KL 相等、给标记后参考律为乘积而得。
若 \(\epsilon={\rm TV}(P^{\otimes N},Q)<1\)，取 \(T_0\) 为两律逐点较小者除以 \(1-\epsilon\)，则 \(b,c\le l/N\)，\(l=-\log(1-\epsilon)\)。由 (H1)–(H4)，对任何私有读出的 \(P_q\) 都有
\[
 \log r\ge NW(q)-l-(2A-B)\sqrt{2Nl}.                              \tag{H5}
\]
若更容易得到亲和度 \(z_0=\operatorname{Aff}(P^{\otimes N},Q)>0\)，
取归一化几何平均作 \(T_0\)，则 \(b+c\le-2\log z_0/N\)。
令 \(l_0=-\log z_0\)，有
\[
 \log r\ge NW(q)-2l_0-2\sqrt{N l_0[(A-B)^2+A^2]}.                \tag{H6}
\]
**验收不必有固定的总变差成功率。** 若 \(N q^2\to\infty\)，
只要 \(-\log z_0=o(Nq^2)\)，仍须 \(\log r\ge NW(q)-o(Nq)\)。
特别在 \(q\to0\) 时 \(W(q)/q\to1\)。
这加强了 [SHARP (S3)](SHARP.md) 的二态下端。
(S1) 仍有独立用途，它不要求一个高维向量来自独立重复。

用 (H5) 代替 [CAPACITY (C4)](CAPACITY.md)，(C3) 对所有固定
\(0<\epsilon<1\) 成立。若 \(\epsilon=0\)，(C5) 的随机码上端未给零误差，不能照用。
若实际只保证某一套概率的支撑重合，(H5) 中 \(l\) 可以任意大。

## 4　单份热谱读数

对 (C1) 的任一前缀表，甚至只需 \(0<\sigma_i\le1/2\)，有
\[
 \tfrac34(\pi_i^{(t)})^2 B_{ii}(t)
     \le {\cal C}_1(P_t)
     \le 2\sqrt{\sum_{ij}\pi_i^{(t)}\pi_j^{(t)} B_{ij}(t)^2}
     \le \tfrac12 e^{-mt}.                                      \tag{H7}
\]
下端挑一个固定标签，未命中时在各侧各自掷一枚公平币。
上端不取标记，输出用真律，此时 \(a=b=0,\ c=\sum\pi_i\pi_j d(B_{ij})\)。
故
\[
                \lim_{t\to\infty}-t^{-1}\log{\cal C}_1(P_t)=m.
\]
单份的最简单上界就是原二点函数的平方和。该极限本身没有解掉红外问题。
有用之处在于可以换一个**可构造**的中间联合律，在较好控制的部分付标记、
在困难部分付少量 KL。例如在无界子列上能证明
\(a\le e^{-\gamma t+o(t)}\)、\(b+c\le e^{-2\gamma t+o(t)}\)，即得 \(m\ge\gamma\)。
选择已知的概率模型 \(p_J\) 和参考乘积核 \(q_{X|J}q_{Y|J}\)，还可以用
\[
 I_T(J;Z)\le E_T[-\log p_J(J)],\qquad
 c\le E_{T_J}D(T_{XY|J}\Vert q_{X|J}q_{Y|J})
\]
给离散标记及两侧条件代价分别作上界。若只给连续标记，前式需换成
\(I_T(J;Z)\le E_{T_Z} D(T_{J|Z}\Vert p_J)\)。所有费用在同一 \(T\) 上测量。

另有一个直接通过反射的用法。按 [BRIDGE](BRIDGE.md) 第二节的真实两臂，
以 \(A\) 为报告，\(T\) 为真输出和报告的联合律，\(b=0\)。
\(a\le H(A)\) 若报告为离散。给 \(A\) 后令
\(a_i=E(h_i|A)\)、\(V_{ij}(A)=\operatorname{Cov}(h_i,h_j|A)\)，则
\[
 c\le E\sum_{ij}\pi_i\pi_j\,
         \frac{V_{ij}(A)^2}{(1-a_i^2)(1-a_j^2)} .                 \tag{H8}
\]
按给定标签的实际边缘乘积作 \(\chi^2\) 比较即得。分母为零时，对应符号确定，
贡献取零。预先把每个有界读数乘 \(1/2\) 时，倒分母不超过 \(16/9\)。
这里使用的是**条件协方差平方的期望**，不能换成 (B2) 的整体协方差平方。
若取有限格、热圆、符号读数或相平均，均沿用 (C1) 的固定布局和逐相覆盖前提。
