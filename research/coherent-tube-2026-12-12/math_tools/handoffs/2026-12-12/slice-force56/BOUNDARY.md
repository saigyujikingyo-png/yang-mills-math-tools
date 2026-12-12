# 一个有光滑正密度的边界反例

下列例子保留三只真 \(SU(2)\) Haar 变量、标准电面、给定中心片的两臂独立同律、协方差导数、固定中心片的半臂极小性与有界预测预算。它说明即使 \(Q=a,\ D=o(a)\)，**整个原梯度根极限**仍可能包含大量非驻点。只能用这些条件的论证不足以去掉 [MIRROR (18)](MIRROR.md) 或等价的额外结构。

模型含固定外链接，并非 [NECESSITY](../seam-order/NECESSITY.md) 中无外钉的各向同性四维 Wilson 原族。最后一节将源移至固定物理距离使用额外的二值链。这个反例没有把受钉的模型等同于原物理构造。

## 1　原电面和一个两峰臂

取独立 Haar 基准 \(X,Y,Z\in SU(2)\)，令总作用
\[
       S=(1-X\cdot Y)+(1-X\cdot Z)
                         +4|\operatorname{Im}Y|^2+4|\operatorname{Im}Z|^2 ,
\]
按 \(e^{-\beta S}\) 加权。两个点积为单位四元数的实欧氏内积。每份臂势有精确表示
\[
    4|\operatorname{Im}Y|^2
             =\sum_{l=i,j,k}(1-\operatorname{Re}(Yl\bar Y\bar l)).
\]
因 \(l\) 的共轭作用保持该虚轴、取反另外两个虚轴，每一垂直虚分量贡献两次。取有界源 \(s_0(Y)=\mathrm{sgn}\operatorname{Re}Y\)，中心预测记 \(f_0\)，原梯度和预测预算记 \(Q_0,D_0\)。

置 \(x=\operatorname{Re}X,\ X=(x,\sqrt{1-x^2}\,n)\)，\(n\) 为三维实单位向量。按 \(\operatorname{Re}Y\) 的符号分支，记
\[
 I_\pm(x)=\int_{\pm\operatorname{Re}Y>0}
        e^{\beta(X\cdot Y-4|\operatorname{Im}Y|^2)}\,dY,\qquad
 p=I_+/(I_++I_-),\qquad
 \mathcal Z=\int(I_++I_-)^2\,dX .
\]
令 \(m_\pm\) 为给定 \(X\) 及符号后的 \(Y\) 条件均值，\(b(X)=|\Pi_X(m_+-m_-)|^2\)。严格有
\[
 \begin{split}
    f_0&=2p-1,\qquad \nabla_X f_0=2\beta p(1-p)\Pi_X(m_+-m_-),\\
    D_0&=\frac4{\mathcal Z}\int I_+ I_-\,dX,\qquad
    Q_0=\frac{4\beta}{\mathcal Z}\int I_+ I_-p(1-p)b(X)\,dX .         \tag{23}
 \end{split}
\]
这就是 [CENTER (1)](CENTER.md) 的实际有界符号源。

## 2　两种积分费用的渐近

令
\[
 B(z,s)=\max_{|v|\le1}\{z\sqrt{1-|v|^2}+s\,n\cdot v-4|v|^2\},
 \qquad \phi_\pm(x)=B(\pm x,\sqrt{1-x^2}).
\]
在 \(|z|\le1,\ 0\le s\le1\) 时，将目标减去 \(v=0\) 的值，所得至多 \(|v|-3|v|^2\)，故极大点在 \(|v|<1/2\)。这个球中 \(\sqrt{1-|v|^2}\) 的 Hessian 范数小于二，目标 Hessian 负定，负号后的本征值在 \([6,10]\)。极大点唯一并与球边界一致分离。Haar 在每支中按 \(v=\operatorname{Im}Y\) 的密度正比于 \((1-|v|^2)^{-1/2}\)，在此小球内有正上下界。小球外相对峰值有至少 \(1/4\) 的亏损。因此一致有
\[
           I_\pm(x)\asymp \beta^{-3/2}e^{\beta\phi_\pm(x)} .
\]
在 \(x\) 的紧子区间可用通常的高斯变量替换 \(v=v_{\max}+\beta^{-1/2}w\)，由上述统一 Hessian 界支配，得到连续正的首系数。正负两支在零点的首系数相同。

对 \(B\) 的极值方程隐微分给
\(0\le B_{zz}\le(1/3)/6=1/18\)，因为 \(|\nabla_v\sqrt{1-|v|^2}|^2\le1/3\)。又有 \(\sqrt3/2\le B_z\le1\)，\(B(0,s)=s^2/16\)。于是
\[
 \frac18-\frac{x^2}{8}\ \le\ \phi_++\phi_-\ \le\
           \frac18-\left(\frac18-\frac1{18}\right)x^2,\qquad
            \sqrt3|x|\le|\phi_+-\phi_-|\le2|x| .
\]
零点的 \(v_{\max}=n/8\)。令 \(r=\sqrt{63}/8\)，则当 \(\beta x\) 有界时 \(m_\pm\to(\pm r,n/8)\)，\(b(X)\to4r^2\)。由 \(p(1-p)\le C e^{-\sqrt3\beta |x|}\)，且 \(|x|\le1/\beta\) 时有共同正下端，(23) 给
\[
 D_0\asymp \mathcal Z^{-1}\beta^{-7/2} e^{\beta/8},\qquad
 Q_0\asymp \mathcal Z^{-1}\beta^{-3} e^{\beta/8}.                     \tag{24}
\]
这里 \(x\) 的未加权密度为 \(2\sqrt{1-x^2}/\pi\)。一个积分读到 \(\beta^{-1/2}\) 量级的带，另一个只读到 \(\beta^{-1}\) 量级。由于 \(\mathcal Z\le e^{2\beta}\)，当 \(\beta/\log(1/a)\to11/(3\pi^2)\) 时
\(Q_0/a\to\infty\)。事实上 \(15/8<3\pi^2/11\)。取 \(s=\sqrt{a/Q_0}\,s_0\)，则
\[
                       Q=a,\qquad D\asymp a/\sqrt\beta .
\]

## 3　选点的实际极限

归一梯度权在 \(X\) 上的密度正比于 \(I_+ I_-p(1-p)b(X)\)。令 \(v=\beta x\)。上节的逐点极限及指数支配给
\[
          p\longrightarrow p_\infty(v)=\frac1{1+e^{-2rv}},\qquad
          d\mu_{\rm root}(v)\longrightarrow
                    2r p_\infty(v)(1-p_\infty(v))\,dv .
\]
因 \(dp_\infty/dv=2r p_\infty(1-p_\infty)\)，这等价于极限的 \(p_\infty\) 在 \([0,1]\) 上均匀。给定该数，两臂符号 \(\sigma_Y,\sigma_Z\) 为成功概率 \(p_\infty\) 的独立选择。极限场为
\[
       X=(0,n),\qquad Y=(\sigma_Y r,n/8),\qquad Z=(\sigma_Z r,n/8).
\]
固定 \(X\) 时两臂均达到绝对极小，作用恰为 \(15/8\)。但中心力为 \(-\Pi_X(Y+Z)=-r(\sigma_Y+\sigma_Z)\mathbf1\)。两个符号相同的概率
\[
                   \int_0^1 (p^2+(1-p)^2)\,dp=2/3 ,
\]
故有 \(2/3\) 的原根极限不满足中心驻点方程。另 \(1/3\) 虽满足完整驻点，任取一臂作镜像都不再驻定。对 [MIRROR (8)](MIRROR.md) 的 \(t=\beta^{-1/5}\)，由 [CENTER (4)](CENTER.md) 得 \(Q_t/a\le D/(4et a)\to0\)。在该例中这笔原费用确实消失。

## 4　非消失读数和远处有界源

可以独立添一份相同三变量模型，把该份作用乘二。令其源为 \(\mathrm{sgn}\operatorname{Re}Y'\)，无需缩小，与第 2 节缩小的源相加。两份预测都因同时取负对称而中心化。第二份的 \(\log\mathcal Z(2\beta)=4\beta+o(\beta)\)，由峰值 \(X'=Y'=Z'=1\) 附近固定小球的下界和逐点上界即得。故第二份 \(D'\) 和按原 \(1/\beta\) 计的 \(Q'\) 都是 \(\exp[-(15/4+o(1))\beta]=o(a)\)。其预测平方范数为 \(1-D'\to1\)。总预测保持非零范数，总费用 \(Q_{\rm tot}=a+o(a)\)，主要原梯度权仍是第 3 节的分布。需要精确 \(Q_{\rm tot}=a\) 时将组合源除以 \(\sqrt{1+Q'/a}\) 即可。

如需把源变量放在与中心相距固定物理长度的位置，可在两臂各自的符号后接同样的二值链。令 \(T_0=\mathrm{sgn}\operatorname{Re}Y\)，每步转移
\[
         \Pr(T_{j+1}=v\mid T_j=u)
                 =e^{2\beta uv}/(2\cosh(2\beta)),\quad u,v\in\{-1,1\}.
\]
归一化的链不改变三变量边缘。对 \(m=\lfloor d/a\rfloor,\ d>0\) 固定，\(\tanh(2\beta)^m\to1\)，因为 \(m e^{-4\beta}\to0\)。终点读数 \(T_m/\tanh(2\beta)^m\) 在整个细化列上有统一上界，给定第一臂的条件均值正是所需符号。第二份同理。这里的 \(D\) 始终为最后一步预测损失，和终点读数的总方差损失区分。链与固定外链接都只是边界检验，没有提供原四维 Wilson 物理词的反例。
