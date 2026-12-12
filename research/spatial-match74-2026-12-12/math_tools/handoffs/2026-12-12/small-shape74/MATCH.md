# 一环归一与 Lüscher 原积分的精确对照

[THETA (1169)](THETA.md) 给出了真实格上四阶的共同系数。下面先从 1983 年原公式计算相应的连续谱系数，再把差写成 1995 年 \(\overline{\rm MS}\) 配准中的两份标准格积分。所比较的是同一正规化下的一圈系数。本文不由微扰恒等式推出非微扰的连续极限或其任意阶等价。

## 1　由原热积分读 (4b)

[M. Lüscher，Nucl. Phys. B 219 (1983) 233–261](https://www.sciencedirect.com/science/article/pii/0550321383904364)，原刊第 235 页明确用 minimal subtraction，缩写 MS。其 (4b) 写的是
\[
   \alpha_2=\frac{11N}{9(4\pi)^2}
            \big[\log(\mu L_{\rm phys})^2-0.409052802\ldots\big].
\]
方括号首项表示 \(\log((\mu L_{\rm phys})^2)\)。本页 \(N\) 为 \(SU(N)\) 的颜色数，生成元按定义表示 \(\operatorname{Tr}(T_a T_b)=-\delta_{ab}/2\)。本页 \(L_{\rm phys}\) 为原文立方边长。注意 (4b) 小数末位与该文热核公式不尽相同。

原刊第 251 页 (72b)、(73)–(75b) 在 \(d_s=3-2\varepsilon\) 下给未减极点的系数为
\[
   \alpha_2(d_s)
    =\frac{N(25-d_s)}{36\sqrt\pi}
        \int_0^\infty u^{1/2}
                           (\vartheta(4\pi u)^{d_s}-1)\,du.
\]
作 \(t=4\pi u\)。在 \(t\le1\) 将
\(t^{1/2}\vartheta(t)^{d_s}=t^{-1+\varepsilon}\vartheta(1/t)^{d_s}\)
中的 \(t^{-1+\varepsilon}\) 提出。余项随 \(\varepsilon\) 在零附近全纯，小端及大端均有指数控制或只有可积的 \(-t^{1/2}\)。于是由 (1167)
\[
  \alpha_2(d_s)
   =\frac{11N}{144\pi^2}
         \left(1+\frac{\varepsilon}{11}\right)
         \left(\frac1{\varepsilon}+\mathcal S_\square+O(\varepsilon)\right).
                                                                    \tag{1174}
\]
有限项中的 \(1/11\) 来自 \(25-d_s\) 的一次导，不能在取有限部前将其换成 22。

原 (71) 里 \(\alpha_2\) 乘的是首项后的相对因子 \((g_0 L_{\rm phys}^\varepsilon)^2\)。按 MS 的一圈归一写
\[
 g_0^2=\mu^{2\varepsilon}g_{\rm MS}^2
       \left(1-\frac{11N}{48\pi^2\varepsilon}g_{\rm MS}^2+\cdots\right).
\]
在谱首项的 \((g_0 L_{\rm phys}^\varepsilon)^{2/3}\) 中该扣除恰给三分之一的极点。相加后共同首因子可直接取 \(\varepsilon=0\)。由 (1174) 得
\[
 \boxed{\quad
  \alpha_2^{\rm MS}(\mu)
   =\frac{11N}{144\pi^2}
            \left[2\log(\mu L_{\rm phys})+\mathcal S_\square+\frac1{11}\right].
 \quad}                                                            \tag{1175}
\]
因此按原文的同一公式，所印常数应与
\(-\mathcal S_\square-1/11\) 比较。[AXIAL (1172)](AXIAL.md) 由另一条逐维求和给
\[
        0.4090528031904836347
            <-\mathcal S_\square-1/11
            <0.4090528031904836348 .
\]
独立的 [同轮 HEAT (5)](../spatial-match74/HEAT.md) 直接按三维整数壳求出的 \(\mathcal T\) 也给出这一读数。与 (4b) 原印的九位小数相差约 \(1.19\cdot10^{-9}\)。这里以原刊的热积分为基准，未推断末位差异的成因。上轮 [LUSCHER (1083)](../small-shape72/LUSCHER.md) 核对的 (4d) 是另一项。

MS 到 \(\overline{\rm MS}\) 的尺度换算由
\(\mu^{2\varepsilon}=\bar\mu^{2\varepsilon}(e^\gamma/(4\pi))^\varepsilon\)
给出。故 \(\overline{\rm MS}\) 版本把 (1175) 的 \(2\log(\mu L_{\rm phys})\) 换成
\(2\log(\bar\mu L_{\rm phys})+\gamma-\log(4\pi)\)。不作这一步时，直接与格文献的 \(\overline{\rm MS}\) 系数相减会丢失一个有限项。

## 2　格上与 \(\overline{\rm MS}\) 的有限差

设
\[
     k_*=\frac{5P_1}{36}+\frac{11P_2}3+\frac1{16}
                              -\frac1{48\pi^2}.
\]
在 [THETA (1167)](THETA.md) 中的 \(P_1,P_2\) 正是 [Lüscher–Weisz，hep-lat/9505011，附录 B](https://arxiv.org/pdf/hep-lat/9505011#page=29) 的 (B.1)–(B.2)。由 [HEAT \(F_0\)](../spatial-match74/HEAT.md) 和
\[
     P_1=Z_0,\qquad P_2=(F_0-\gamma)/(16\pi^2)
\]
可直接得到两个值。第二式用
\(\int_0^\infty t H(t)^4 e^{-m^2 t}\,dt=\langle(D+m^2)^{-2}\rangle_4\)。
在 \(t\ge1\) 减 \(1/(16\pi^2t)\) 后余项绝对可积，被减一项的有限部为 \(-\gamma/(16\pi^2)\)。

用原光滑指数边坐标的 \(C,R_\rho\)，把每体积一圈共同项写成下列两份。\(a\) 是格距，\(M=V^{1/3}\)，几何平均物理边长为 \(aM\)，\(\bar\mu>0\) 是比较尺度，
\[
\boxed{\begin{split}
 \frac{11C}{24\pi^2}\log M+\mathcal W(s)
   ={}&\underbrace{\frac{R_\rho}4+C
       \left(k_*-\frac18-\frac{11}{24\pi^2}\log(a\bar\mu)\right)}
                                      _{\text{格截断项}}\\
     &+\frac{11 C}{48\pi^2}
       \left[2\log(\bar\mu aM)+\mathcal S(s)+\frac1{11}
                                +\gamma-\log(4\pi)\right].
\end{split}}                                                       \tag{1176}
\]
这是 (1169) 的代数恒等式。真正的能级系数是 (1159)–(1166) 的 \(E/3\) 倍，另有对称色迹和慢回返。立方盒下，第二行乘 \(E/3\) 正是按上述生成元单位转换的 (1175) 的 \(\overline{\rm MS}\) 版本。形状变化只影响第二行，任意给定表示的格截断项都与长宽比无关。

为和标准场论单位对接，可按 [同轮表示配准 (9)](../spatial-match74/MATCH.md) 用固定内积下的
\(C_*,\,r_\rho\) 代 \(C,R_\rho\)。此时 \(g_{\rm lat}^{-2}=b=m_\rho\beta_\rho\)。在 \(SU(N)\) 定义表示中取上面的标准基，\(C_*=N,\ m_\rho=1/(2N),\ r_\rho=(N^2-1)/(2N)\)。故格截断项为
\[
    D_1(a\bar\mu)
      =-\frac{11N}{24\pi^2}\log(a\bar\mu)
                         -\frac1{8N}+N k_* .                        \tag{1177}
\]
这个因子以 \(g^2\) 作展开变量，即
\(g_{\overline{\rm MS}}^2=g_{\rm lat}^2+D_1 g_{\rm lat}^4+\cdots\)
时，\(g^{2/3}\) 首项正好收到相对 \(D_1 g_{\rm lat}^2/3\)。这也固定了从谱系数回到耦合系数的三倍关系。

逐项核对 [Lüscher–Weisz (2.5),(2.17),(3.1)](https://arxiv.org/pdf/hep-lat/9505011#page=5) 与 [同文 (5.7)](https://arxiv.org/pdf/hep-lat/9505011#page=12)。取 \(\lambda=1\)，连续式的括号常数为 \(205/36+3/2+1/4=67/9\)，格上为 \(64/9\)。在格减连续时，其差给
\((64/9-67/9)/(16\pi^2)=-1/(48\pi^2)\)，其余三项即上式 \(k_*\) 的前三项。原文用 \(\alpha=g^2/(4\pi)\)，故 \(d_1=4\pi D_1\)，与 [同文 (7.1)–(7.3)](https://arxiv.org/pdf/hep-lat/9505011#page=27) 的 \(k_1=4\pi k_*\) 一致。由两份标准格积分的区间输入及 [axisproof.py](axisproof.py)，
\[
 \begin{split}
   .0240131811194648946&<P_2<.0240131811194648947,\\
   2.1357300740784575708&<4\pi k_*<2.1357300740784575709 .
 \end{split}                                                       \tag{1178}
\]
这些区间落在原文给出的误差内。1995 年这篇论文直接比较 \(SU(N)\) 定义表示。这里一般紧单群和可约表示的 (1176) 来自本轮原格推导，并未把文献适用范围扩大成所有群的全场非微扰结论。

## 3　基本 \(SU(2)\) 的点积张量

回到归一实迹度量 \(T_a=-{\rm i}\sigma_a\)，则 \(C=8,\ R_\rho=3\)。在这个单位下 \(a_i=\operatorname{ad} x_i=2x_i\times\)，
\(\operatorname{tr}X_i^4=32|x_i|^4\)。对它极化，
\[
  \operatorname{str}_{\rm Ad}(X_i^2 X_j^2)
   =\frac{32}3\left[|x_i|^2|x_j|^2+2(x_i\cdot x_j)^2\right]
   =32|x_i|^2 |x_j|^2-\frac{16}3 f_{ij}.
\]
立方混合角的系数 \(B\) 取 [第 72 轮 (1081)](../small-shape72/LUSCHER.md)，每个无序对一次。将 (1155) 的完全对称伴随迹替换为 \(32|x_i|^2 |x_j|^2\) 后，对 \(Q_{ij}=f_{ij}/2\) 的修正是 \(-32 B/3\)。于是在以同一格步对数扣除的极限下，
\[
 \begin{split}
    .6707334876470039583 &< W_{\rm sym}=\mathcal W(1,1,1)
                                        <.6707334876470039584,\\
    .60251969534803&<W_{\rm rad}=W_{\rm sym}-32 B/3
                                        <.60251969534805 .
 \end{split}                                                        \tag{1179}
\]
这与 [同轮直接整数周期复算 (Q9)](../small-coulomb74/FINITE.md) 相交。与 [van Baal，hep-ph/0008206 p.11 (11)](https://arxiv.org/pdf/hep-ph/0008206#page=11) 对照时，其 \(\alpha_2\) 是 \(7.5714590\cdot10^{-3}\)，对应点积形式，且与本节第一行使用不同的四次张量。将文献的系数先放回各自的公式再按同一耦合尺度换算，才能作数值比较。
