# 原 Wilson 长热圆的谱计数与有限荷截断

使用[十月固定版本的四维 Wilson 作用](SOURCES.md)，群 \(G\) 是给定的闭酉矩阵群，\(g=\dim_{\mathbb R}G\)。空间格数为 \(X_1,X_2,X_3\)，\(V=X_1X_2X_3\)，普通时间周期是 \(n\) 格，所有方向使用同一非负裸耦合 \(\beta\)。令 \(A\) 为含全规范投影、全部磁面及全部电扇区的对称一步转移，记
\[
 \lambda=\|A\|,\quad \mathcal Z(n)=\operatorname{Tr}(A/\lambda)^n,\qquad
 S_2(n)=2\log\mathcal Z(n)-\log\mathcal Z(2n).
\]
所有常数可依赖群及固定表示，均与格数和裸耦合无关。以下是纸面证明，附有[有限算术校验](check.py)。

## 1. 任意长时距的上端

置
\[
 b=1+\beta,\quad h=\log(2+\beta),\quad
 \epsilon=b^{-1/4}h^{5/4},\qquad m=\max(3,\lfloor \epsilon^{-1/4}\rfloor).
\]
假定 \(\min_i X_i\ge\max(4,\lceil(b/h)^{1/4}\rceil)\)。对每个整数 \(n\ge3\)，有
\[
 \boxed{\displaystyle
 0\le\log\mathcal Z(n)\le S_2(n)
 \le C_G V\big[n^{-3}+b^{-3/16}h^{15/16}\big] .}                        \tag{1}
\]
更具体地，写 \(\omega(p)=2\operatorname{arsinh}(\sqrt{\sum_i\sin^2(p_i/2)})\)，
\[
 J_n=\int_{[-\pi,\pi]^3}-\log(1-e^{-n\omega(p)})\,\frac{d^3p}{(2\pi)^3}.
\]
则
\[
 \left|\frac{\log\mathcal Z(n)}{V}-2g J_n\right|
                         \le C_G\min(n\epsilon,\epsilon^{3/4}).           \tag{2}
\]
在 \(n\to\infty,\ n^4\epsilon\to0\) 时，\(n^3\log\mathcal Z(n)/V\to g\pi^2/45\)，且 \(n^3 S_2(n)/V\to g\pi^2/24\)。特别地 \(n=\lfloor\beta^\alpha\rfloor\) 可取 \(0<\alpha<1/16\)。与[旧的基本表示 \(SU(2)\) 短圆计算](../../../../scalar/weak_thermal_pressure.md) 的 \(1/104\) 相比，主要改动是沿一个空间轴解规范，分出每条线的均值，对其余模作有背景的行列式比较。原时间圆始终闭合。

令 \(H_{\rm lat}=-\log(A/\lambda)\)，只计正转移谱，零谱能量视为无穷。对任意 \(0\le E\le V\)，有
\[
   \log\operatorname{rank}{\bf1}_{[0,E]}(H_{\rm lat})
      \le C_G\left[V^{1/4}E^{3/4}+V\epsilon^{3/4}\right] .              \tag{3}
\]
真实物理能量窗 \(E_{\rm phys}\) 对应 \(E=aE_{\rm phys}\)。沿十月序列，固定物理周期 \(R\) 先细化，无论空间盒有多大，任意固定物理能窗都只含 \(\exp(o(V))\) 个态。下节还在真实有限荷矩阵中给出带余项的热迹和半圆态近似。

**边界。** 用 \(\beta\asymp_G\log(1/a)\) 和 \(n\asymp t_R/a\) 代入，(1) 的第二项仍有量级
\[
 (R/a)^3 [\log(1/a)]^{-3/16}[\log\log(1/a)]^{15/16}.
\]
因此这项体积系数虽趋零，固定 \(R\) 时整项上界仍发散。它没有证明[第 54 轮需要的 \(R^{\delta+o(1)},\ \delta<1\) 上端](../thermal-entropy/ENTROPY.md)，也没有证明物理质量隙。

## 2. 从两个普通配分到归一迹

令 \(Z^{\rm raw}\) 保留每面 \(e^{-\beta(1-\phi)}\)，\(\phi=\operatorname{ReTr}\rho/\dim\rho\)，取 \(f_n=\log Z^{\rm raw}(n)/(nV)\)。用原一步的常数约定令 \(f_\infty=\log\lambda/V\)。在[空间分块证明](BLOCKS.md) 中得到，对充分大 \(\beta\) 及 \(3\le n\le r\)，
\[
 \begin{split}
      r&=\left\lfloor c_G(\beta/h)^{1/4}\right\rfloor,\\
      f_n&=3a_G-\tfrac{3g}{2}\log\beta-g I_n+O_G(\epsilon),\\
      I_n&=\int_{[-\pi,\pi]^3}\frac1n\sum_{j=0}^{n-1}
           \log\left[4\sum_i\sin^2(p_i/2)+4\sin^2(\pi j/n)\right]
                                                \frac{d^3p}{(2\pi)^3}.
 \end{split}                                                          \tag{4}
\]
\(c_G>0\) 取足够小，\(a_G\) 由单位元处 Haar 密度决定。有限时间模乘积给
\(I_n=I_\infty-2J_n/n\)，其中 \(I_\infty=\int\omega(p)d^3p/(2\pi)^3\)。对非零 \(p\) 将每一项写成 \(2\cosh\omega-2\cos(2\pi j/n)\) 即得。由于 \(\omega(p)\asymp|p|\)，有 \(J_n\le C n^{-3}\)。作变量代换 \(k=np\) 和支配收敛，\(n^3 J_n\to\pi^2/90\)，积分值用 \(\sum_{\ell\ge1}\ell^{-4}=\pi^4/90\)。

由 \(2m\le r\) 及普通谱单调性，
\[
  0\le f_m-f_\infty=\frac{\log\mathcal Z(m)}{mV}
            \le\frac{S_2(m)}{mV}=2(f_m-f_{2m})
            \le C_G(m^{-4}+\epsilon)\le C'_G\epsilon.
\]
这消去未知的绝对真空值，给 \(f_\infty=3a_G-3g\log\beta/2-gI_\infty+O_G(\epsilon)\)。对 \(3\le n\le m\) 相减得 (2) 的第一种误差。对 \(n\ge m\) 两个非负函数 \(\log\mathcal Z(n)\) 与 \(J_n\) 各自不增，故得第二种误差。再用 \(S_2\le2\log\mathcal Z\) 得 (1)。在剩下的有界 \(\beta\) 区间，原单步 \(\lambda\ge e^{-12\beta V}\) 由常函数给出，且对角积分 \(\operatorname{Tr}A\le1\)。故放大 \(C_G\) 即可让 (1)、(2) 全部成立。式 (3) 取
\(\log\operatorname{rank}\le nE+\log\mathcal Z(n)\)，在 \(E>0\) 时选 \(n=\max(3,\lceil(V/E)^{1/4}\rceil)\)。\(E=0\) 用首值单重性。

## 3. 全紧群的有限荷投影与原热权

以下比较对任意有限格和 \(\beta>0\) 成立。将电边统一除以
\(z_\beta=\int e^{-\beta(1-\phi)}\)，其余归一按比例同步改变。令 \(K\) 为归一电卷积张量积，\(P_{\rm G}\) 为规范平均，\(M\) 是完整空间磁面权的平方根。写
\[
              D=K^{1/2}P_{\rm G}M,\quad A=D^*D,\quad G_*=DD^* .
\]
\(K\) 与 \(P_{\rm G}\) 对易。令 \(P\) 为保留的荷投影，\(B=D^*PD\)。下面给出对所有紧矩阵群可用的一个选择，也可以换成已有的 \(SU(2)\) 精细选择。

对单边不可约表示 \(\sigma\)，令 \(\ell_\sigma\) 为它在
\((\rho\oplus\bar\rho)^{\otimes j}\) 中出现的最小 \(j\ge0\)。忠实表示的矩阵元及其共轭分点，Stone–Weierstrass 和特征标正交保证每个 \(\ell_\sigma\) 有限。记 \(B_e=3V\) 为单片空间边数。给定 \(s>1,\ u>0\)，取
\[
 P={\bf1}_{\{\sum_e\ell_{\sigma_e}\log s\ \le\ B_e\beta(s-1)+u\}},
       \qquad \eta=e^{-u}.
\]
\(P\) 与规范平均对易且秩有限。记 \(K^{\rm raw}_\beta\) 为未除 \(z_\beta\) 的乘积。由 \(\phi\) 本身是 \(\rho\oplus\bar\rho\) 的归一特征标，所有张量幂的特征标系数非负，故
\[
        K^{\rm raw}_\beta (I-P)\ \preceq\
                         e^{-u} K^{\rm raw}_{s\beta}.                   \tag{5}
\]
确实每个排除标签的最低总次满足阈值的严格反向，逐项从 \(\beta\) 改到 \(s\beta\) 所得倍数至少 \(e^u\)，已计入 \(e^{-(s-1)B_e\beta}\)。另一方面 \(K^{\rm raw}_{s\beta}\) 在配置核上逐点不大于 \(K^{\rm raw}_\beta\)。前者夹上相同的规范平均、磁半权并同除 \(z_\beta^{B_e}\) 后记为 \(A_s\)。于是
\[
 0\preceq A-B\preceq\eta A_s,\quad
 \|A-B\|\le\eta\lambda,\qquad
 \operatorname{Tr}[(A-B)A^{n-1}]\le\eta\operatorname{Tr}A^n .            \tag{6}
\]
后两项分别对向量取绝对值、利用 \(A^{n-1}\) 非负积分核得到。\(n=1\) 用对角积分。这里不假定 \(A_s\preceq A\)。

由 (6)、Schatten Hölder 和有序谱单调，
\[
 (1-\eta)\lambda\le\lambda_B:=\|B\|\le\lambda,\qquad
 (1-\eta)^n\le\frac{\operatorname{Tr}B^n}{\operatorname{Tr}A^n}\le1 . \tag{7}
\]
在 \(G_*\) 表象，\(\operatorname{Tr}[(I-P)G_*^n]/\operatorname{Tr}G_*^n\le\eta\)。而且在 \(G_*\) 的任意能量 \(\le E\) 的谱子空间中，单位向量 \(x\) 同时满足
\[
               \|(I-P)x\|^2\le e^E\eta .                              \tag{8}
\]
因 \((I-P)G_*(I-P)\) 的范数等于 \(\|A-B\|\)，且 \(G_*\) 大于该谱投影乘 \(\lambda e^{-E}\)。这控制整个能窗里的相干叠加。

基本表示 \(SU(2)\) 时，可直接改用[第 51 轮总荷投影](../../2026-12-10/charge-window/WINDOW.md)及其[单切口热权](../../2026-12-10/charge-window/CIRCLE.md)，\(3V\ge192\) 时取 \(\eta=e^{-3V/1200}\)。该选择利用完整 Bessel 乘子，通常比 (5) 省。以下只依赖 (6)、(7)。

## 4. 从保留块中只取少量热态

对 \(n\ge2m\) 取
\[
 S=2\log\operatorname{Tr}B^m-\log\operatorname{Tr}B^{2m},\quad
 c=\left(\operatorname{Tr}B^{2m}/\operatorname{Tr}B^m\right)^{1/m},
 \quad t=\frac{S+v}{n-m},\quad v>0 .
\]
这些量只用有限荷矩阵的两个幂迹。令 \(\Pi={\bf1}_{[c e^{-t},\infty)}(B)\)，\(B_0=B\Pi\)。非零谱可在 \(P G_* P\) 中计算。因 \(c\le\lambda_B\)，首值保留。\(\sum_j(\lambda_j(B)/c)^m=e^S\)，故
\[
 \begin{split}
  \log\operatorname{rank}\Pi
      &\le S+mt=\frac{nS+mv}{n-m},\\
  0\le\operatorname{Tr}(B/\lambda_B)^n-\operatorname{Tr}(B_0/\lambda_B)^n
      &\le e^{S-(n-m)t}=e^{-v},\\
  S&\le S_2(m)-2m\log(1-\eta)
                \le C_G V\epsilon^{3/4}-2m\log(1-\eta).
 \end{split}                                                           \tag{9}
\]
因此一条适用于任意 \(n\ge2m\) 的归一热迹夹逼为
\[
 (1-\eta)^n\,\operatorname{Tr}(B_0/\lambda_B)^n
 \le\mathcal Z(n)
 \le(1-\eta)^{-n}\!\left[\operatorname{Tr}(B_0/\lambda_B)^n+e^{-v}\right].
                                                                         \tag{10}
\]
对偶数 \(n=2j\)，半圆态还满足
\[
 \left\|\frac{A^j}{\sqrt{\operatorname{Tr}A^n}}
       -\frac{B_0^j}{\sqrt{\operatorname{Tr}B_0^n}}\right\|_{\rm HS}^2
 \le 2\left(1-\sqrt{(1-\eta)^n(1-e^{-v})}\right)
 \le 2(n\eta+e^{-v}).                                                  \tag{11}
\]
在 \(B_0\) 的本征基逐向量用标量 Jensen 及 \(A\succeq B_0\) 得 \(\operatorname{Tr}(A^j B_0^j)\ge\operatorname{Tr}B_0^n\)。再用 (7)、(9) 即可。这一步没有对非对易算子的幂使用单调性。

例如固定 \(R\) 及物理 \(t_R>0\)，取 \(n\sim t_R/a\)，取 (5) 的 \(s=2,\ u=3V,\ v=\sqrt V\)，或 \(SU(2)\) 的上述专用投影及同一 \(v\)。则 (9) 的对数秩为 \(O_G(V\epsilon^{3/4})=o(V)\)，而 (10) 两端的**绝对差**也趋于零，因为 \(n\) 在此按 \(V^{1/3}\) 增长，\(\mathcal Z(n)=\exp(o(V))\)，\(n\eta\) 指数小。此处只筛掉了可以证明对热迹无足轻重的方向，未将这个秩视为质量隙。保留的低谱仍需真实的空间动力学估计。构造有限矩阵并计算其幂迹的工作量也可能远超可用算力。
