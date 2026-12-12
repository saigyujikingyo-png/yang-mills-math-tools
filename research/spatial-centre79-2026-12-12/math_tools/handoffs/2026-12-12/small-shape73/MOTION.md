# 每个非零动量的快向量导数和 Born–Huang 标量

在 [FRAME (1089)](FRAME.md) 中 \(B(q)=M_q G_{\Sigma(q)}M_q\)。取
\[
 A_q=\lambda(q)^{-1/2}G_{\Sigma(q)/2}M_q,\qquad
       \varphi_q=A_q\psi_q,\qquad
          A_q^* A_q\psi_q=\psi_q,\quad\|\varphi_q\|=1 .              \tag{1098}
\]
此处 \(A_q\) 是快积分算子，规方向算子仍写 \(A_y\) 并只在商度量中使用。两端磁半权分配到端点，故实际跨步的快向量是卷积半步后的 \(\varphi_q\)。这一步在计算三阶标量时不可省。

## 1　两种快向量的导数

在 \(p\ne0\) 置
\[
 X_{\zeta,p}=-{\rm i}\operatorname{ad}\left(\sum_i\sin(p_i)\zeta_i\right),
 \qquad
 b(s)=\sqrt{s+s^2/4}=\sinh(\omega(s)),\quad
       \widetilde b(s)=2\sqrt{s/(4+s)}=2\tanh(\omega(s)/2) .
\]
对任意慢方向 \(\zeta\)，在 0 处有
\[
       D_h'[\zeta;p]=2 I_{\rm tr}\otimes X_{\zeta,p},\qquad
                       g_h'[\zeta;p]=0 .                            \tag{1099}
\]
\(I_{\rm tr}\) 为空间两份横极化的单位。第二项见 [METRIC (1091)](METRIC.md)。第一项是 [COVARIANT (C23)](../small-coulomb72/COVARIANT.md)，可从单轴平坦场独立得出。在单轴上 \(D_h=R^*\Delta_q^{\oplus3}R\)，\(R^*R=g_h\)，其中 \(R\) 为边指数微分再投到协变横向，\(\Delta_q(p)=\sum_i(2I-e^{{\rm i}p_i}\operatorname{Ad}(e^{q_i})-e^{-{\rm i}p_i}\operatorname{Ad}(e^{-q_i}))\)。在零点 \(\Delta_q=\ell I\)，故两份 \(R'\) 合并为 \(\ell g_h'=0\)，只剩 \(\Delta_q'\)。对单轴求导再线性相加得 (1099)。

在 \(g_h(q)^{1/2} z\) 坐标，归一 \(\psi_q\) 的 Gaussian 指数为 \(-z^*b(Y(q))z/2\)，这里 \(z\) 暂指新坐标。乘磁半权使宽度变成 \(b(Y)+Y/2\)，再卷积协方差 \(I/2\) 使它变成
\[
           (b(Y)+Y/2)[I+(b(Y)+Y/2)/2]^{-1}=\widetilde b(Y) .
\]
所以 \(\varphi_q\) 的宽度为 \(\widetilde b(Y)\)。在固定原坐标只需将宽度两端夹 \(g_h(q)^{1/2}\)。由 (1099) 它们在零点都不贡献一阶导。

对任一实正定宽度 \(W\)，单位 Gaussian 波函数的对数导数为
\(\operatorname{Tr}(W^{-1}W')/4-z^*W'z/2\)。在波函数平方概率下均值为零，方差为 \(\operatorname{Tr}[(W^{-1}W')^2]/8\)，由二次型的四阶矩得到。于是
\[
 \begin{split}
   \|\psi'_0[\zeta]\|^2&=\sum_{p\ne0}\Gamma^\psi_p(\zeta),&
   \Gamma^\psi_p(\zeta)
       &=\frac{C_{\rm Ad}(\ell+2)^2}{\ell^2(\ell+4)^2}
                                  \left|\sum_i\sin(p_i)\zeta_i\right|^2,\\
   \|\varphi'_0[\zeta]\|^2&=\sum_{p\ne0}\Gamma_p(\zeta),&
   \Gamma_p(\zeta)
       &=\frac{4C_{\rm Ad}}{\ell^2(\ell+4)^2}
                                  \left|\sum_i\sin(p_i)\zeta_i\right|^2 .
 \end{split}                                                        \tag{1100}
\]
因 \(\operatorname{Tr}_{E_p}(D_h'[\zeta;p])^2=8 C_{\rm Ad}|\sum_i\sin p_i\zeta_i|^2\)，只需代入 \(b'/b=(\ell+2)/(\ell(\ell+4))\) 和 \(\widetilde b'/\widetilde b=2/(\ell(\ell+4))\)。这个计算在整个实空间做。若 \(p\ne-p\)，公式中两根共轭标签的和属于同一实二次 Hermite 子空间。若 \(p=-p\)，正弦均为零，该块的一次导数消失。

## 2　跨步重叠和中点商度量

给定两个端点 \(q,q'\)，记
\[
   B_{q,q'}=
   \frac{M_q G_{\Sigma(q_m)} M_{q'}}{\sqrt{\lambda(q)\lambda(q')}} ,
     \quad
   C_p(\zeta)=\Gamma_p(\zeta)-\tfrac14 t_p\mathcal M_p(\zeta).
\]
这里 \(t_p,\mathcal M_p\) 按 [METRIC (1095)–(1096)](METRIC.md)。则
\[
       \langle\psi_q,B_{q,q'}\psi_{q'}\rangle
          =1-\tfrac12\sum_{p\ne0} C_p(\delta q)
             +O_L(|q_m||\delta q|^2+|\delta q|^4).                  \tag{1101}
\]
若把卷积协方差改成 \((\Sigma(q)+\Sigma(q'))/2\)，左侧恰为 \(\langle\varphi_q,\varphi_{q'}\rangle\)。由归一化和两端交换对称，其二次项为 \(-\|\varphi'_0[\delta q]\|^2/2\)。从这份协方差回到真实中点的改变量为
\[
      -\tfrac14 M_h(\delta q)
            +O_L(|q_m||\delta q|^2+|\delta q|^4)
\]
因为 \(\Sigma(q)=I+M_h(q)+O_L(|q|^3)\)。原点处对协方差方向 \(N\) 的标量导数为
\(\mathbb E[(d_z^*N d_z-\operatorname{Tr}N)/2]=-\operatorname{Tr}(t N)/2\)
由 (1095)，\(t\) 在各块为 \(t_p\)。这就给 \(+t_p\mathcal M_p(\delta q)/8\)。余项是两端对称的光滑函数对 \(\delta q\) 的 Taylor 余项。没有把中点换成端点并忽略它们的二阶差。

令 \(\xi\) 为标准慢 Gaussian，\(\sigma_p=\sum_i\sin^2p_i\)。在负对数中，(1101) 贡献 \(h^3\) 次标量，每个动量的值为
\[
 \boxed{\quad
    c^{\rm mov}_p=\tfrac12\mathbb E C_p(\xi)
      = d C_{\rm Ad}\left[
         \frac{2\sigma_p}{\ell^2(\ell+4)^2}
        -\frac{t_p}{8}
                \left(-\frac1{12}+\frac3\ell-\frac{\sigma_p}{\ell^2}\right)
                      \right].
 \quad}                                                            \tag{1102}
\]
方括号第一项是半步快向量本身的 Born–Huang 代价，第二项是中点协方差修正。若只求端点本征向量的通常导数范数的一半，第一项的分子 2 要换成 \((\ell+2)^2/2\)，且不含第二项。取真实一步时必须按 (1101)。标量 \(c^{\rm mov}_p\) 还未计入快非线性、Haar 等其他真空项。

## 3　回返的同一组导数

令 \(\partial_\alpha\) 枚举 \(3d\) 个正交慢坐标。定义
\[
      w(\zeta)=A_0^*\varphi'_0[\zeta],\qquad
      \mathcal W f=\sum_\alpha w(e_\alpha)\partial_\alpha f .
\]
它们垂直于快首态，因为 \(A_0\psi=\varphi_0\)。有
\[
 \begin{split}
   \left.\partial_{q'}[\zeta]\big(B_{q,q'}\psi_{q'}\big)\right|_{q=q'=0}
                       &= w(\zeta),\\
   \langle w(\zeta),\mathcal R\,w(\zeta)\rangle
                       &=\sum_{p\ne0}\frac{\Gamma_p(\zeta)}
                                                       {e^{2\omega}-1} .
 \end{split}                                                        \tag{1103}
\]
第一式因为两份协方差的一次导相同，可在求导前换成半步乘积 \(A_q^* A_{q'}\)。第二式的关键是 \(\varphi'_0\) 位于半步左侧的二次 Hermite 空间。具体地 \(A_0 A_0^*\) 分解为各实振子方向的独立自伴 Gaussian 核。某一宽度为 \(\widetilde b\) 的坐标下，把首态除出后得到线性条件均值的中心 Gaussian 转移。在一次 Hermite 子空间的本征值是 \(e^{-\omega}\)，因为正的混合核系数使其为正，且 \(A_0^*A_0\) 在此单坐标的非零谱为 \(1,e^{-\omega},e^{-2\omega},\ldots\)。等价地，直接用 \(G_{I/2}e^{-\ell z^2/2}G_{I/2}\) 作 Gaussian 积分得到同值。由 (1099) 的动量分块，\(\varphi'_0\) 每个实分量只在同一 \(\omega\) 的坐标间形成中心二次型，因而所在块的本征值为 \(e^{-2\omega}\)。用 \(A_0^*\) 搬回右侧，范数平方乘 \(e^{-2\omega}\)，再取 \((1-B)^{-1}\) 即证。对 \(\zeta\) 极化可直接得到慢动能张量。
