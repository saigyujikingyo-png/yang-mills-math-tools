# 标签响应、有限调权区间和三圆覆盖

## 1　独立开关

沿 [COUNT](COUNT.md) 的真实圆布置 \(N=2m\) 个可删块。这一页逐处用 \(1+e^\lambda O_i\)。删片标签给场的后验是 \(u_i=e^\lambda O_i/(1+e^\lambda O_i)\)。只在这一混合律中计算。积分后表的归一为
\[
    \sum_{j=0}^N {N\choose j} e^{j\lambda} Z(R-ja)
      =\sum_E e^{-RE}(1+e^{\lambda+aE})^N .
\]
故所有标签按能量条件独立，概率 \(p=e^{\lambda+aE}/(1+e^{\lambda+aE})\)，这里及下文按上式倾斜热谱。令 \(\mu=E u_i=E p\)，\(v=\operatorname{Cov}(u_i,u_j)=\operatorname{Var}p\)，其中 \(i\ne j\)。给场后逐位独立，从而 \(v\) 与位置无关。一个臂上先平均再与另一臂交乘仍给 \(v\)，须保留全部非对角项。
\[
 \begin{split}
   \mu'&=\mu(1-\mu)+(N-1)v,\\
   \frac d{d\lambda}(\operatorname{logit}\mu-\lambda)
        &=(N-1)\frac v{\mu(1-\mu)} .
 \end{split}                                                       \tag{7}
\]
首式是一个标签与总计数的协方差。令 \(F_j=F(R-ja)\)，则两端截距分别为 \(F_1-F_0\) 和 \(F_N-F_{N-1}\)。故
\[
  \sum_{j=1}^{N-1}d_j=(N-1)\!\int_{\mathbb R}\frac v{\mu(1-\mu)}d\lambda,
 \quad d_j=F_{j-1}+F_{j+1}-2F_j\ge0,\quad
 J=\sum_{j=1}^{N-1}\min(j,N-j)d_j\le m\sum_{j=1}^{N-1}d_j .            \tag{8}
\]
不要将最后的 \(m\) 因子省略。若 \(\log O_i\in[L,U]\)，在 \([-U-A,-L+A]\) 外，右边积分本身的两尾之和至多 \(2e^{-A}\)。例如左尾中 \(0\le u_i\le t=\operatorname{logistic}(\lambda+U)\)，对不同 \(i,j\) 有 \(v\le \mu(t-\mu)\)。所以比值不超过 \(t\le e^{\lambda+U}\)。右尾用补事件。任意内部区间的积分乘 \(N-1\) 等于其两端截距差，可按有符号端点界核算。

## 2　同中心的一格

在上述二项式先验中，每臂全零或全一的先验为 \(2^{-m}\)。若仅求中心 \(\tau=R-ma\) 的一格，用下式可避免这一小权。
\[
 z=4[v+(\mu-1/2)^2],\qquad
 F(\tau-a)+F(\tau+a)-2F(\tau)\le 4\operatorname{atanh}z .            \tag{9}
\]
取 \(x=(\lambda+aE)/2\)。当前热谱是 \(\nu_\tau\) 以 \(\cosh^N x\) 改权。其 \(\tanh^2 x\) 的均值就是 \(z\)，至少为改权 \(\cosh^2 x\) 时的均值，因为两者均随 \(|x|\) 增加。后一均值为 \((D-1)/(D+1)\)，\(D=E_{\nu_\tau}\cosh(2x)\)。两个相反指数的算术平均不低于几何平均，故 \(D\ge\exp([F(\tau-a)+F(\tau+a)-2F(\tau)]/2)\)。这给 (9)。当 \(N=2\) 且平衡时取等。为控制物理方差，上式的 \(z\) 仍需按 \(a^2\) 计。[COUNT (4)](COUNT.md) 使用不同的计数先验，可改用固定物理宽度。

## 3　真实的双向弯曲

两臂可取不同参数 \(\lambda,\gamma\)。混合配分记为 \(Z_{\lambda,\gamma}\)。各自一个标签率在给能量后为 \(p_\lambda,p_\gamma\)。由两者同随能量递增，
\[
 \partial_{\lambda\gamma}\log Z_{\lambda,\gamma}
     =m^2\operatorname{Cov}(p_\lambda,p_\gamma)
     =m^2\operatorname{Cov}(u_{\rm left},u_{\rm right})\ge0,
\quad
 J=\int_{\mathbb R^2}\partial_{\lambda\gamma}\log Z_{\lambda,\gamma}
                              \,d\lambda\,d\gamma .                 \tag{10}
\]
右边各取一处相应开关。最后一式在有限矩形上用四角，令两端趋于正负无穷，线性项抵消。这只适用于这里的独立混合开关，不能据此给一般 \(O^\lambda\) 幂插值的非对角协方差定号。

## 4　短圆到长圆的有限覆盖

目标为 \(J_R(t)=F(t)+F(2R-t)-2F(R)\)，记 \(U=2R-t\)，\(0<t<R\)。先设 \(U\ge2t\)，\(t/a,U/a\) 为八的倍数。取
\[
 \mathcal S=\{2^j t,\ (3/2)2^j t:j\ge0\}\cap[t,U/2]\quad
                  \text{再并入 }U/2 .
\]
依次排序，相邻之比至多 \(3/2\)。只用同一空间同一转移，
\[
     J_R(t)\le 4\sum_{s\in\mathcal S}
             [F(s)+F(2s)-2F(3s/2)].                               \tag{11}
\]
右边每项可从 \(2s\) 普通圆用 \(m=s/(2a)\) 处不交删除得到。式 (11) 比较的是对数配分，不能把一项的带标记分布用来给另一项读数。

证明。离散二阶差的权为 \(\min(x-t,U-x)/a\) 及 \(\min(x-s,2s-x)_+/a\)。首个中心 \(3t/2\) 前和最后中心 \(3U/4\) 后已直接覆盖。两相邻中心间 \(3s/2\le x\le3s'/2\)，两条权的和乘 \(a\) 为 \((2s-x)_++x-s'\)。若 \(x\le2s\)，其值 \(2s-s'\ge s/2\ge x/4\)。若 \(x\ge2s\)，则 \(s'\le3x/4\)。二阶差非负，结论成立。对未整除的端点，可向外取满足上述条件的正整数端点，使原三角权逐点不增于扩大的三角权，保持空间格和物理参数不变。若 \(U<2t\)，可直接扩大到 \([t,2t]\) 或在原格允许时用整个 \([t,U]\) 一次删除。
