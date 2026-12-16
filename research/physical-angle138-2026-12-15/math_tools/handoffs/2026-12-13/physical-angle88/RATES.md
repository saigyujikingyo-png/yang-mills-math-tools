# 前 \(k_0\) 个热权的方差与整迹速率

在 [UNIFORM](UNIFORM.md) 的假设下，取 \(0<a<\lambda_*\)，
给定 \(1\le C<\infty\)。对 \(R\le X_i\le CR\)，记
\(\bar E=k_0^{-1}\sum_{i\le k_0} E_i(\mathbf X)\)。
有
\[
 \begin{aligned}
      R E_{k_0}(\mathbf X)+R B(\mathbf X)&=O_C(e^{-aR/2}),\\
                   R|B(\mathbf X)-\bar E|&=O_C(e^{-aR}),\\
       |Z(t;\mathbf X)-k_0|&=O_C(e^{-aR}) \qquad (R\le t\le CR).
 \end{aligned}                                                  \tag{R1}
\]
所有 \(O\) 常数也可依 \(a\) 与形状表。对第一式无需损失 \(1/k_0\) 次幂。
因此同表的无限空间热压满足
\[
             e_P(t)=tP(t,\infty,\infty,\infty)=
 \begin{cases}
   O(t^{-3}e^{-at}), & k_0=1,\\
   O(t^{-3}e^{-at/2}), & k_0>1 .
 \end{cases}                                                   \tag{R2}
\]
整迹的速率与首指数的速率要分开。

## 一　两个幂和足够

用 [PLATEAU (64)](../physical-scale88/PLATEAU.md) 的同一换轴，只取 \(j=1,2\)。
即使 \(k_0=1\) 也可取这两次。保持 \(\mathbf X=R\boldsymbol\theta\)，
沿射线记
\[
 v_i(R)=e^{-R E_i(R\boldsymbol\theta)},\qquad
 r=e^{2R[B(2\mathbf X)-8B(\mathbf X)]}\le1 .
\]
对任意 \(a<b<\lambda_*\)，所有涉及的相当长宽比上的第 \(k_0+1\) 项
最终至少为 \(b\)。前 \(k_0\) 个编号能量一致趋零且无非平凡动量，
见 [UNIFORM §3](UNIFORM.md)。各次去缝时实际时间至少为 \(R\)，
包括换轴后以 \(X_i\) 作时间的另一份半缝。
以任一小的 \(\eta R\) 上的有界短迹支付 \((1-\eta)b>a\)，
可将每步相对误差和普通端点两份尾和都记为 \(O_C(e^{-aR})\)。
将两端同除 \(e^{16jR B(\mathbf X)}\) 后，两端有界，故
\[
     \sum_{i\le k_0} [r v_i(2R)]^j
        =\sum_{i\le k_0} [v_i(R)^{16}]^j+O_C(e^{-aR}),\qquad j=1,2 .
                                                                  \tag{R3}
\]

## 二　先倒推方差

用均匀编号的方差
\[
   V(v)=\frac1{2k_0^2}\sum_{i,l\le k_0}(v_i-v_l)^2.
\]
由 (R3)，\(V(v(R)^{16})=r^2 V(v(2R))+O_C(e^{-aR})\)。
按 [PLATEAU (61)](../physical-scale88/PLATEAU.md) 的定性结论，
全部 \(v_i(R)\) 一致趋近一，故 \(z\mapsto z^{16}\) 在这些数之间的导数
最终至少为二。于是
\[
     4V(v(R))\le V(v(2R))+O_C(e^{-aR}) .
\]
沿倍距向后求和，方差有界，得 \(V(v(R))=O_C(e^{-aR})\)。
由于 \(v_1=1\)，这就给出 (R1) 的能量项。前 \(k_0\) 项是否重合不影响证明。

## 三　一次幂和恢复首指数与均值之差

记 \(F(\mathbf X)=B(\mathbf X)-\bar E(\mathbf X)\)。
对 (R3) 的第一次幂和分别除以 \(k_0\) 再取对数。
每个低能指数的平方误差为 \(O_C(e^{-aR})\)，所以
\[
        2R[F(2\mathbf X)-8F(\mathbf X)]=O_C(e^{-aR}) .
\]
由同一单位四体积减法有 \(8^{-j}B(2^j\mathbf X)\to0\)，
均值项也满足该极限。沿倍距求和得 \(R F(\mathbf X)=O_C(e^{-aR})\)。
故 \(RB\) 至多为 \(O_C(e^{-aR/2})\)。若 \(k_0=1\)，均值恒为零，
则直接取得 \(RB=O_C(e^{-aR})\)。

最后对 \(R\le t\le CR\) 展开
\(\sum_{i\le k_0}\exp[t(B-E_i)]\) 至一次。常数项 \(k_0\)，一次项
\(k_0 t F(\mathbf X)=O_C(e^{-aR})\)，总二次余项与高能尾同阶。
这给 (R1)。由普通压强单调
\(0\le t^2 e_P(t)\le B(t,t,t)\)，得 (R2)。
若仅把每一项写成 \(1+O_C(e^{-aR/2})\) 后求和，就丢失了整迹的一次抵消。

## 四　只用两个矩时的反向检验

两份正根取 \((1,1-2\delta)\) 和 \((1-\delta,1-\delta)\)，
\(0<\delta<1/2\)。一次幂和相等，二次幂和差 \(2\delta^2\)，而首根差 \(\delta\)。
第二份可写成统一因子 \(1-\delta\) 乘两个首根一。
因此单靠 (R3) 中的两个矩不能把首根误差统一提升到整迹的速率。
这个例子只比较两张谱表的一个步骤，没有给出满足全部 Wilson 换轴的场。
