# 两个条件副本与谱投影后的梯度上端

本页给出一个可直接检验的充分条件，并把 [WILSON](WILSON.md)、[MOMENTUM](MOMENTUM.md) 的梯度下端补到精确阶。以下量只使用真实相邻片核与独立条件副本，不含先验的二阶导数。

## 1　二值读数的精确式

在 \(m\) 条跨缝空间边的对称核上工作，单步条件均值为 \(P\)，平稳边缘为 \(\pi\)。核的交互项为 \(e^{\beta X\cdot Y}\)，单位四元数组的内积按边相加。称
\[
      Q(v)=\beta^{-1}\int|\nabla Pv|^2d\pi,\qquad
      D(v)=\langle v,(1-P^2)v\rangle,\qquad
      \mathcal E(v)=\langle v,(1-P)v\rangle .
\]
取任意可测 \(s\in\{-1,1\}\)。给定 \(X\)，独立抽 \(Y,Y'\sim P(X,\cdot)\)，记
\[
     r(X)=\Pr(s(Y)\ne s(X)\mid X),\qquad
     F=E r,\qquad
     G=E r^2=\Pr(s(Y)=s(Y')\ne s(X)).
\]
则
\[
      \mathcal E(s)=2F,\qquad \|(1-P)s\|_2^2=4G,\qquad
      D(s)=4(F-G),\qquad 0\le G\le F/2 .                            \tag{R1}
\]
前三式由 \(Ps=s(X)(1-2r)\) 得到，最后一式用 \(P\ge0\)。

令 \(\Delta_X\) 为两种条件分支对应的 \(\Pi_X Y\) 均值之差，先取翻转分支再减未翻转分支。这里 \(\Pi_X\) 为各边到切空间的正交投影，零概率分支令差为零。原群上的协方差微分给
\[
 \begin{split}
     \nabla Ps(X)&=-2\beta\,s(X)r(X)(1-r(X))\Delta_X,\\
     Q(s)&=4\beta\,E[r^2(1-r)^2|\Delta_X|^2]
                          \le16m\beta\,G .                           \tag{R2}
 \end{split}
\]
用的是 \(|\Delta_X|\le2\sqrt m\)。因此一次翻转费用 \(F\) 和两个条件副本同翻转费用 \(G\) 的比值是一个上端检验。若 \(m\) 固定且 \(G\lesssim F/\beta\)，则 \(Q(s)\lesssim D(s)\)。若还在贡献 \(G\) 的主要区域有 \(1-r\) 与 \(|\Delta_X|\) 的正下界，则 (R2) 也直接给相应下端。只需径向的翻转时，可先按原群电核算条件概率，再对虚部方向积分，(R1) 不变。

## 2　有限分区上的算子充分条件

取标签 \(\iota(X)\in\{1,\ldots,d\}\)，令 \(S z(X)=z_{\iota(X)}\) 为标签向量的提升。写 \(r(X)=P(\iota(Y)\ne\iota(X)\mid X)\)。对各标签定义两个矩阵
\[
        A_{ij}=E[1_{\{\iota(X)=i,\ \iota(Y)=j\}}],\qquad
        B_{ij}=E[r(X)1_{\{\iota(X)=i,\ \iota(Y)=j\}}].
\]
对应无向二次型记为
\[
        L_A(z)=\tfrac12\sum_{i,j}A_{ij}|z_i-z_j|^2,\qquad
        L_B(z)=\tfrac12\sum_{i,j}B_{ij}|z_i-z_j|^2.
\]
第二个矩阵可由一对独立条件副本采样，标记另一副本发生跳变。其对称化不改变二次型。

设 \(\mathcal R\) 是 \(P\) 的谱投影，且在 \(\mathcal R^\perp\) 上 \(1-P\ge\delta I\)，\(\delta>0\)。若常数未收入投影，可先把读数中心化，并仅在常数正交补作此假设。取 \(v=S z,\ u=\mathcal R v\)。有
\[
 \begin{split}
       \mathcal E(u)&\ge L_A(z)-2\delta^{-1}L_B(z),\\
       Q(u)&\le m\beta\big(\sqrt8+2/\sqrt\delta\big)^2 L_B(z).         \tag{R3}
 \end{split}
\]

逐点设 \(d_v(X)=E[|v(Y)-v(X)|\mid X]\)。因同标签时差为零，条件 Cauchy 给
\[
          E d_v^2\le E[r(X)|v(Y)-v(X)|^2]=2 L_B(z).
\]
故 \(\|(1-P)v\|^2\le2L_B(z)\)。对 \(w=(1-\mathcal R)v\)，
\[
    \mathcal E(w)\le\delta^{-1}\|(1-P)v\|^2,\qquad
    \mathcal E(v)=L_A(z).
\]
这证明第一行。直接在协方差中减去 \(v(X)\)，得
\(|\nabla Pv(X)|\le2\beta\sqrt m\, d_v(X)\)，即 \(Q(v)\le8m\beta L_B(z)\)。又
\(Q(w)\le m\beta D(w)\le2m\beta\mathcal E(w)\le4m\beta L_B(z)/\delta\)。对 \(\nabla Pu=\nabla Pv-\nabla Pw\) 在二范数中用三角不等式即可。

因而如果同一系数子空间上有
\[
       L_B\le\epsilon L_A,\qquad 2\epsilon<\delta ,
\]
则对其全部投影读数都有
\[
             Q(u)\le
     \frac{m\beta(\sqrt8+2/\sqrt\delta)^2\epsilon}
          {1-2\epsilon/\delta}\,D(u).                               \tag{R4}
\]
这是正向的算子比较。若 \(\delta\) 固定，只需标签条件跳变的第二副本增量相对于一次增量是 \(O((m\beta)^{-1})\)。在没有第三谱隙时可令 \(\delta\) 为实际投影间距，(R4) 的代价也随之增大。这里 \(m\) 指实际跨缝边数，对于完整大体积片，该条件仍很强。本页没有证明原四维 Wilson 极限满足它。

## 3　主例的两副本费用

在 [WILSON](WILSON.md) 中取单步径向 \(P\)、第 2 节的奇号 \(s\)，则 \(F=F_\beta\)，并且
\[
                 G\asymp F_\beta/\sqrt\beta .                        \tag{R5}
\]
下端由 (W10) 的薄层得到。上端按 \(X\) 所在井分解。

* \(X\) 在两主井时 \(r(X)\le C e^{-c\beta}\)，故该部分至多 \(C e^{-c\beta} F_\beta\)。
* 当 \(X\) 在其他非中心井或球外，\(r^2\le r\)。此部分的单次翻转质量已在 (W9) 的拼接路径估计中证明比 \(F_\beta\) 指数小。中心井到非主井的翻转也服从该上端。
* 当 \(X\in I_c,\ r_0=X\cdot v_0>0\)，只计条件外点到负主井时，二次概率的积分为
\[
    \Lambda^{-2}\int_{I_c,\ r_0>0} e^{-\beta W_b(X)} B_-(X)^2\,dX .
\]
由 (W8)，\(B_-^2\le C B_+(0)^2 e^{-2\ell_\beta\beta r_0+4\beta|X|^2}\)。与 (W9) 的主积分相比，一个高斯坐标的宽度由 \(\beta^{-1/2}\) 变为 \(O(\beta^{-1})\)。负半球同理。合计时用 \((r_1+r_2)^2\le2r_1^2+2r_2^2\)。

由 (R1)、(W5)，在常数正交补去掉 \(e\) 后存在一致谱隙，故
\[
    \|e-s\|_2^2\le C G,\qquad  1-p=2F_\beta+O(G).
\]
第一式投影 \(s\) 到 \(e\) 的正交补使用 \(\|(1-P)s\|_2^2=4G\)，再用两者都是单位且内积为正。第二式按同一正交分解比较 \(\mathcal E(s)\) 与 \(\mathcal E(e)\)。反向用
\(2\sqrt G=\|(1-P)s\|\le\|s-e\|+1-p\)，及 \(F_\beta=o(\sqrt G)\)。因此
\[
      \|e-s\|_2^2\asymp F_\beta/\sqrt\beta,\qquad
      1-p=2F_\beta[1+O(\beta^{-1/2})] .                              \tag{R6}
\]
对 THERMAL 的两顶点模型同样成立，用其 (15)–(18) 与第 4 节即可。这里所有 \(P\) 均为单步平稳化的径向算子，以下恢复真实双片。

## 4　真实双片和有界动量源的精确阶

令 \(H\) 为两个实变量的函数，在本征函数值域上有统一上界和 Lipschitz 常数。对双片 \(X\) 记
\[
            V(X)=H(e(x_0),e(x_n)),\qquad
            V_s(X)=H(s(x_0),s(x_n)).
\]
由 (W12)、(R6)，\(\|V-V_s\|_{L^2(\pi_n)}^2\lesssim G\)，故 (W16) 支付的梯度平方费用至多 \(C m\beta G\)。而给定 \(X\)，两个符号标签至少有一个变化的真实条件概率至多 \(9[r(x_0)+r(x_n)]\)。其二次矩由边缘比较至多 \(C G\)。因此 \(E[|V_s(Y)-V_s(X)|\mid X]\) 的二次矩也至多 \(C G\)，用第 2 节的逐点协方差上界即得
\[
                 Q_n(V)\le C m\beta G\lesssim\sqrt\beta\,a .
\]
这里 \(m=10\) 固定，双缝的因子二并入常数。(W13) 的真预测及单时刻条件均值都是这种模板加 \(O_A(a^A)\) 误差。(W14) 的单一本征投影及相应谱窗只多花 \(O(\beta^3a^3)\)。故 WILSON 的 (W1) 中梯度比较均可加强为
\[
                        Q_n(h)\asymp\sqrt\beta\,a .
\]

对 [MOMENTUM](MOMENTUM.md) 的单本征向量，按其第 3 节的精确乘积微分即得同阶上端。原正弦预测沿用其第 4 节记号。一个位置的因子 \(G_r=1+i c_r H_l^{\otimes j}+O(c_r^2)\) 满足
\[
         Q_{\rm pos}(G_r)
                \le C(c_r^2\sqrt\beta\,a+\beta c_r^4).
\]
因子取值模至多一，故全积的费用至多
\(\sum_r Q_{\rm pos}(G_r)\le C(\sqrt\beta\,a+\beta/N)\lesssim\sqrt\beta\,a\)。空间平移保持梯度二范数，Fourier 平均不增该范数。取虚部及时间差至多损失固定常数。因此 (M2) 对原预测和严格窄带投影也均可取精确阶。

该结果还区分了两种损失。[SPECTRAL](SPECTRAL.md) 的自由同先验例在给定一个端点时，翻转竞争区的质量已与全部翻转量同阶，因而 \(G\asymp F\)。真实齐次半弧例的竞争区只保留 \(\beta^{-1/2}\) 比例。两种情形均高于 (R4) 在固定维数和固定余谱隙下所需的 \(\beta^{-1}\) 量级。

