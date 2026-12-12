# 与 Lüscher 的热核系数逐项对照

这里把 [PERIODIC (1067)](PERIODIC.md) 的交换角极限与连续小体积计算用同一归一比较。用 \(N\) 表示 \(SU(N)\) 的颜色数，\(n\) 仍为第一个空间周期的格步数。只比较普通非零动量的频率势。原转移低谱还需要其他贡献。

* M. Lüscher，[Nucl. Phys. B 219 (1983) 233–261](https://www.sciencedirect.com/science/article/pii/0550321383904364)，以 (3a)–(4d)、(71)–(75)、(A.2)、(A.14)–(A.15) 为准。第 235 页 (4a)、第 251 页 (75a) 的系数和正负号按原页核对。原文用 \(d\) 表空间维数，本页改记为 \(d_s\)。
* P. van Baal，[QCD in a Finite Volume，式 (9)–(11)](https://arxiv.org/pdf/hep-ph/0008206#page=10)，用于核对 \(SU(2)\) 的生成元、坐标及数值。这里只比较其中不带额外 \(g^2\) 的一圈势系数。

## 1　热核与频率势的等价

设 \(P_m=2\pi(m_1,a m_2,b m_3)\)，
\(H_\tau(t)=\sum_{m\in\mathbb Z^3}\exp(-\tau|P_m+t|^2)\)。则
\[
 \begin{split}
  \mathscr V(t)
    &=-\frac1{2\sqrt\pi}\int_0^\infty
                \tau^{-3/2}(H_\tau(t)-H_\tau(0))\,d\tau,\\
  W(t)&=-\frac1{2\sqrt\pi}\int_0^\infty
          \tau^{-3/2}\left(H_\tau(t)-H_\tau(0)
                                      -e^{-\tau|t|^2}+1\right)d\tau .
 \end{split}                                                        \tag{1077}
\]
事实上周期 Gaussian 的 Fourier 系数给
\[
       H_\tau(t)=\frac1{ab(4\pi\tau)^{3/2}}\sum_\nu
                       e^{-|d_\nu|^2/(4\tau)}e^{{\rm i}d_\nu\cdot t}.
\]
减去 \(t=0\) 的值，按正负指标成对并乘外侧负号后所有项非负。积分用
\(\int_0^\infty \tau^{-3}e^{-r^2/(4\tau)}d\tau=16/r^4\)
得第一式。\(1-e^{-\tau|t|^2}\) 分部积分后正好给 \(|t|\)，得第二式。在零点小球内，第二式可对 \(t\) 求任意固定阶导。小 \(\tau\) 用 Fourier 式，零项取消，剩下指数小量和被扣掉的单项，其差及导数为 \(O(\tau)\)。大 \(\tau\) 用原动量表，去零后所有频率有正下端，指数可积。因此
\[
  -\mathscr D(a,b)
     =\frac1{2\sqrt\pi}\int_0^\infty\tau^{-1/2}
        \sum_{m\ne0}(1-2\tau P_{m,1}^2)e^{-\tau|P_m|^2}d\tau .
                                                                    \tag{1078}
\]
这里只对完整热核在积分前求和。直接把后式拆成两份正级数再逐项积分会产生发散。

## 2　立方盒的二次项

取 \(a=b=1\)，\(h(\tau)=\sum_{j\in\mathbb Z}e^{-\tau(2\pi j)^2}\)。令
\(R(\tau)=h(\tau)^3-1-(4\pi\tau)^{-3/2}\)。
用立方对称，(1078) 求和部分为
\(h^3-1+(2\tau/3)(h^3)'=R+(2\tau/3)R'\)。
小 \(\tau\) 由 Fourier 展开知 \(R=-1+O(\tau^{-3/2}e^{-c/\tau})\)，大 \(\tau\) 时 \(R=O(\tau^{-3/2})\)，故分部积分无端点量。得到
\[
 \boxed{\quad
     -\mathscr D(1,1)=
      \frac1{3\sqrt\pi}\int_0^\infty
         \tau^{-1/2}[h(\tau)^3-1-(4\pi\tau)^{-3/2}]\,d\tau .
       \quad}                                                       \tag{1079}
\]
这正是 Lüscher (75a) 解析延拓到 \(d_s=3\) 后除 \(N\) 的值。为直接核明，原热积分起初在 \({\rm Re}\,d_s<1\) 收敛，系数为 \(N(d_s-1)^2/(4d_s\sqrt\pi)\)。在 \((0,1)\) 先减去 \((4\pi\tau)^{-d_s/2}\) 再加回
\(2(4\pi)^{-d_s/2}/(1-d_s)\)。
被减后的积分由 Poisson 公式在 \(d_s=3\) 附近全纯。加回项在 \(d_s=3\) 正是把同一幂在 \((1,\infty)\) 积分后取负。因此 (1079) 与原规范下一圈系数是严格的解析等式。

用反 Hermitian 基 \(T^a\) 满足 \(\operatorname{Tr}_{\mathbb C^N}T^aT^b=-\delta_{ab}/2\)。设 \(q_i=\sum_a C_i^a T^a/n\)。对定义表示的归一度量，
\[
     |q_i|^2=\frac{\sum_a(C_i^a)^2}{2N n^2},\qquad
     C_{\rm Ad}=2N^2,\qquad
     -\operatorname{tr}_{\rm Ad}(\operatorname{ad}q_i)^2
                                    =\frac{N}{n^2}\sum_a(C_i^a)^2 .
\]
后式也可把 \(\operatorname{ad}X\) 表成全矩阵上的左乘减右乘来求迹，恒等矩阵方向贡献零。换忠实表示只改变 \(C_{\rm Ad}\) 与 \(|q_i|^2\) 的分配。在乘格步长度 \(n\) 后的角势中，二次系数为
\[
 \begin{split}
      \alpha_1&=-N\mathscr D(1,1),\\
      4\pi\,\mathscr D(1,1)&=1.891531652987\ldots,\qquad
       -2\mathscr D(1,1)=-0.301046612587\ldots .
 \end{split}                                                        \tag{1080}
\]
这与 [Lüscher (4a)](https://www.sciencedirect.com/science/article/pii/0550321383904364) 和 [van Baal (11)](https://arxiv.org/pdf/hep-ph/0008206#page=11) 一致。若再采用 \(C_i^a=g^{2/3}c_i^a\)，二次项在整能量中的次数为 \(g^{4/3}\)。对 \(SU(2)\) 定义表示，单个 \(i\sigma_a\) 的李代数长度是一，而 \(i\sigma_a/2\) 长度为 \(1/2\)，不能把前者的 \(C_{\rm Ad}=8\) 直接乘后者的坐标平方。

## 3　四次项的两个独立检查

用 [PERIODIC (1072)](PERIODIC.md) 的立方系数 \(A_i=A,\ A_{ij}=B\)。此处 \(B(v)\) 仍表示 [AXIS](AXIS.md) 定义的函数。由 (1054) 取四次导数、用 (1055) 的可积指数上端和 (1068) 取极限，
\[
   A=-\frac1{48\pi}\sum_{\ell\ne0}\int_{\mathbb R}
           \left[B(\sqrt{s^2+4\pi^2|\ell|^2})
                    +3 B(\sqrt{s^2+4\pi^2|\ell|^2})^2\right]ds,
           \qquad B=\frac1{24\pi^2}-3A .                           \tag{1081}
\]
零横指标的轴上四阶余项为 \(n\cdot O(n(t/n)^4)=O(t^4/n^2)\)，极限消失。对 \(SU(2)\) 交换轴，三个颜色的联合特征角为 \(0,\pm t\)。因此
\[
         \gamma_2=2A=-0.00144888469528\ldots,\qquad
         \gamma_3=2B=+0.01279008605605\ldots                          \tag{1082}
\]
按显示位数对照 [van Baal (11)](https://arxiv.org/pdf/hep-ph/0008206#page=11)。数值区间及舍入精度见 [CERTIFICATE](CERTIFICATE.md)。

在同时交换的角上，Lüscher (A.15) 的对称四次张量可直接读成相应伴随矩阵乘积的迹。他的 (3e) 中两个相应系数为 \(\alpha_3=B/2,\ \alpha_4=A-B/2\)，因为 \(\alpha_3\) 项含有序轴对求和。于是
\[
         \alpha_3=\frac{2}{15(4\pi)^2}-\frac35\alpha_4,\qquad
         \alpha_4=-\frac1{3\sqrt\pi}\int_0^\infty \tau^{5/2}
            \sum_m (P_{m,1}^4-3P_{m,1}^2P_{m,2}^2)
                                e^{-\tau|P_m|^2}d\tau .            \tag{1083}
\]
第一式由 \(72A+24B=1/\pi^2\)。第二式由 (1077) 的纯四次减交叉四次的一半，利用立方对称消掉低次矩。热积分在小 \(\tau\) 的连续主项因四次矩之差完全取消，与原文 (72d) 按 (73)–(75) 所用的热核解释相同，系数 \(-\Gamma(7/2)/(3\sqrt\pi)=-5/8\)。这给 (4c)–(4d) 的解析核对。没有在非交换背景下将标量迹与完整快模行列式等同。

有一处数值末位需要区分。[1983 年原文式 (4d)](https://www.sciencedirect.com/science/article/pii/0550321383904364) 把 \(-(4\pi)^2\alpha_4\) 写作 \(0.619331710\ldots\)。按同一原文的 (72d) 取热核积分，与本轮轴向公式 (1081) 独立复算，均给 \(0.619331708638862\) 附近的值，见 [两份区间证书](CERTIFICATE.md)。这里只记录末几位不一致，未推断其成因。二次系数 (4a) 无此差异。
