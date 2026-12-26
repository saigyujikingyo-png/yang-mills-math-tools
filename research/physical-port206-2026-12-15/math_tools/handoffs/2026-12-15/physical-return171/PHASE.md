# 原单份试量的非零动量费用

2026-12-17。RT138–146。沿 [RT115–125](FORCE.md)、[RT131–137](LOCAL.md)。令 \(h_0\) 为任意逐场列范数至多一的点规不变读数，取
\[
 L^2\le m\le e^{C_0\sqrt\beta L^3},\qquad
 W=\sqrt m\, D e^{-H_0}(1+mH_0)^{-1}h_0.
\]
\(C_0\) 任何固定常数，\(L\) 足够大。\(x(i)\) 为 [RT19](RETURN.md) 中边方向 \(i\) 所在粗胞，\(\theta\) 取粗格 Fourier 频率，\(M_0=V/256,\ P_\theta\) 在第 \(i\) 行乘 \(e^{-{\rm i}\theta\cdot x(i)}\)。每一行的三个球方向取相同相位。下式在**无层权的原律**上成立：
\[
 \boxed{\quad a_\theta=M_0^{-1/2} f^\top P_\theta W,\qquad
 \mathcal G_0(W)=\sum_{\theta\ne0}\omega_\theta^{-1}\|a_\theta\|^2
              \le C L^2\,d_\beta,\qquad
 d_\beta=(1+\log\beta)/\beta .
 \quad}                                                           \tag{RT138}
\]
\(f=D Y,\ Y=\beta S\)。这是 RT96 的同一个空间费用。精度仍远大于常数，因此不能单靠 RT138 完成固定两份。

## 1　有一个配置导数的项

用 [RT32](TIME.md) 加谱演算，得
\[
 \|W\|+\|DW\|\le C,\quad
 \|H_1W\|\le C/\sqrt m,\quad
 \langle W,H_1W\rangle\le C/m,\quad
 \|W\|_\infty\le C\sqrt m .
 \tag{RT139}
\]
末式可由球积热流直接证。标量热半群写 \(P_s^0=e^{-sH_0}\)，由一形式方程、\(M\ge-C\) 和最大原理，
\(|D P_s^0 g|^2\le e^{Cs}P_s^0 |Dg|^2\)。在
\(P_1^0|g|^2-|P_1^0g|^2=2\int_0^1 P_s^0|D P_{1-s}^0g|^2ds\)
中反用该下端，得 \(|D P_1^0g|\le C\|g\|_\infty\)。对 \(g=(1+mH_0)^{-1}h_0\) 用 Markov 性。向量时先合计各列平方再用最大原理。

取 \(\ell_{ij}=1+{\rm dist}(x(i),x(j))\)。对 [WF23–24](../physical-forms162/README.md) 用 \(W\) 及其 Rayleigh 商，因 \(m\ge L^2\)，
\[
             E\sum_{i,j}\ell_{ij}^2 |(DW)_{ij}|^2\le C.          \tag{RT140}
\]
WF24 原写起点间距离，粗胞距离至多其固定倍加一。取值在 Hilbert 空间的格表 \(c_x\) 有 [SH29 后](../physical-shell169/DUAL.md) 的锚点估计
\[
 \sum_{\theta\ne0}\omega_\theta^{-1}|\widehat c(\theta)|^2
             \le C\sum_x(1+{\rm dist}(x,y))^2 |c_x|^2             \tag{RT141}
\]
对每个 \(y\) 成立。应用在每个导数 \(j\)，以 \(x(j)\) 为锚。由 \(D_j f=M e_j\) 局部有界、\(\sup_i |f_i|\le C\sqrt\beta,\ \sup_i |(Rf)_i|\le C\beta\)，以及 RT140，有
\[
 \sum_{\theta\ne0}\omega_\theta^{-1}
    \left(\|D a_\theta\|^2+
      M_0^{-1}\|(D W)^\top P_\theta R f\|^2\right)\le C\beta^2.
 \tag{RT142}
\]
\(P_\theta\) 按球整块乘标量且协变导数为零。这里 \((D W)^\top\) 仅交换方向槽和导数槽，保留读数列。第一项本身可取 \(C\beta\)。若将 \(D a_\theta\) 换成 \(D(\chi\overline{a_\theta})\)，仍有此式。确实 \(D\chi\) 支撑于 RT131 的例外闭包，可直接用 \(\{D\chi\ne0\}\subset\{\chi\ne1\}\)，且 \(|a_\theta|\le C\sqrt{m\beta}\) 逐场。其指数尾吸收 \(m\) 和所有固定次 \(V,\beta\)。

## 2　保留相位重新分部

令 \(\phi_\theta=\chi\overline{a_\theta}\)。以下配对作双线性延拓，按读数列逐个求和，含场积分。将 RT122 改为测试 \(\phi_\theta P_\theta R f\)，一份配置导数落在 \(\phi_\theta\)，另一份在迹分部出现。具体写 \(b=R f,\ U_{ij}=((D_jR)f)_i,\ Z=R E\)，则
\[
 \begin{aligned}
 2\langle \phi_\theta,a_\theta\rangle
 =M_0^{-1/2}\{&
   \langle H_1W,\phi_\theta P_\theta b\rangle
  +\langle D\phi_\theta,P_\theta W-(DW)^\top P_\theta b\rangle \\
 &-\langle DW,\phi_\theta P_\theta(-\lambda R+ Z+U)\rangle
  +\langle (DW)G,\phi_\theta P_\theta R G\rangle\\
 &-\langle W,\phi_\theta P_\theta(-\lambda b+ E b+2 b/\beta)\rangle\\
 &+\langle W,\phi_\theta P_\theta GG^* b\rangle
  -\langle W,\phi_\theta [M,P_\theta] b\rangle\}.
 \end{aligned}                                                     \tag{RT143}
\]
核对首行，\(\langle DW,\phi P I\rangle=\langle f,\phi P W\rangle-\langle D\phi,P W\rangle\)；\(\langle DW,D(\phi P b)\rangle\) 的乘积项是 \(\langle D\phi,(DW)^\top P b\rangle\)，移到右边取负号。第二、三行用 \(RM\) 与 \(MR\) 的两种次序。点规项的方向不可互换。末行首项中 \(G^*W=0\)，故等于 \(\langle [G^*P_\theta] W,\phi_\theta G^* b\rangle\)，此处方括号特指 \(G^*P_\theta-P_\theta^{\rm pt}G^*\)，点分量用所在胞的同一相位。每个非零矩阵元有相位差。

令
\(X_\chi=\sum_{\theta\ne0}\omega_\theta^{-1}E\chi|a_\theta|^2\)，
\(X=\mathcal G_0(W)\)，本页 \(X\) 暂不表示物理秩。由 RT131、139，\(0\le X-X_\chi=o(1)\)。在 RT143 上乘 \(\omega_\theta^{-1}\) 求和，逐项如下。

* 带 \(D\phi_\theta\) 的两项用 RT142 和 Cauchy 至多 \(C(1+\beta^2)\)。其中
\(M_0^{-1}\sum_{\theta\ne0}\omega_\theta^{-1}\|P_\theta W\|^2\le C\)
由四维频率求和给出。这里无需 \(W\) 的远区条件可测性。
* 末行两项只付 \(C\beta\sqrt X\)。两种矩阵元都在固定邻域内用相位差，写成有限个固定偏移的和，每个偏移有 \(e^{-{\rm i}\theta\cdot z}-1\)，模长 \(\le C\sqrt{\omega_\theta}\)。不同邻边跨粗胞的偏移不恒定时，按所有可能的偏移先分组。按 \(\theta\) 作 Cauchy，另一侧的逆频由这个差消掉，再作 Parseval。每个近邻相乘时只用 \(|b_i|\le C\beta\)、\(|G^*b|_{\infty,{\rm pt}}\le C\beta\) 与 \(\|W\|\le C\)。这里的 \(M_0^{-1/2}\) 正是酉 Fourier 的归一化。
* 剩下每项按相位对**行**求和，故都是 \(\phi_\theta\) 与一张粗胞表的酉 Fourier 配对。留 \(\sqrt X\) 给 \(\overline{a_\theta}\)，在另一侧用 RT136，\(\chi\) 对所有行相同，可先乘入。按顺序，\(H_1W\) 和 \(b\) 的配对用 \(a=1\)，平方至多 \(CL^2/m\)；\(DW\) 和 \(-\lambda R+Z+U\) 的配对用 \(a=d_\beta\)，平方至多 \(C L^2 d_\beta\)。后者利用 RT132 及 \(\lambda^2 |R_{i,\bullet}|^2\le C J/\beta\)。点规项中 \(|(R G)_{i,\bullet}|^2\le C J\)，把 \(\beta^{-1/2}\) 从 \((D W)G\) 按 RT116 移到 \(R G\)，平方也是 \(C L^2 d_\beta\)。\(W\) 和 \(-\lambda b+E b+2b/\beta\) 的配对同样由 RT132 支付。所有矩阵的行可取完整欧氏范数，故没有额外的 \(V\)。

于是
\[
 2X_\chi\le C\beta^2+C\sqrt X\,(\beta+L/\sqrt m+L\sqrt{d_\beta}).
 \tag{RT144}
\]
平方吸收，\(\beta=O(\log L)\) 即给 RT138。与单独按 \(\|a\|^2\) 付 \(L^2\) 的粗界相比，RT138 多出了 \(d_\beta\)，不依赖指定裸点的能量方差。

## 3　与零动量的区别

若 \(\theta=0\)，没有相位差项。以 \(\phi=\chi\overline{a_0}\) 用 RT143，按 [RT141 另加零频](../physical-shell169/DUAL.md) 可取
\(L^2\|D a_0\|^2\le C\beta,\ L^2 M_0^{-1}\|(D W)^\top b\|^2\le C\beta^2\)。
其余项只用全格各行范数总和，得到
\[
 \|a_0\|^2\le C\big(d_\beta+1/m+\beta^2/L^2\big)
                            \le C' d_\beta .                      \tag{RT145}
\]
特别 [RT97](WIDTH.md) 的 \(J_R\) 用这个 \(W\) 时可代成
\[
           V^{-1/2} E\,1_{E_R}|D Y\cdot W|
                    \le C\sqrt{d_\beta\,\Pr(E_R)} .              \tag{RT146}
\]
此项不含时间增长，若直接按 \(m\|a_0\|^2\) 收费仍可能过大。RT138、145 只针对无层权的原试量。RT109 中的 \(\mathcal G_{\rm lay}\) 采用不同的 \(W_j\)，不能直接用 RT138 代入以删除 RT114 的 \(L^2\) 项。
