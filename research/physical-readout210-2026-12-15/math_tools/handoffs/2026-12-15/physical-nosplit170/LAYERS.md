# 逐层改阈值、逐层改平均权，有限圆的下界仍在

这是 [NS30](MODEL.md) 的加强。仍只讨论 NS20–21 的有限正圆，取同一几何，\(m\ge3,\ L\ge C m^3\)，\(n=o-i\asymp L/m\)。常数可以依赖固定 \(\kappa\)。每个号 \(j\)、每条短带 \(h\)、每个径向层 \(d\in[i,o)\) 任选 \([0,1]\) 值的 Lipschitz 函数 \(\psi_{hd}\)，再选确定的 \(\lambda_{hd}\ge0,\ \sum_d\lambda_{hd}=1\)。可令大多数权为零。这里省略号下标，保留 \(Y_h=|\partial_h\widetilde f(x)|^2\)，令
\[
 \begin{split}
 x_h&=\sum_d\lambda_{hd}E_{\theta,N_{\rm G}\mid U}
                  \psi_{hd}(\pi^d_{hj}),\qquad F_j=\widetilde f(x),\\
 \mathcal E_j^\lambda&=\frac{XL^2}{2\beta'}
   \sum_{h,d}\lambda_{hd}^2 E\!\left[
       Y_h|\psi'_{hd}(\pi^d_{hj})|^2|\nabla_Z\pi^d_{hj}|^2\right].
 \end{split}                                                      \tag{NS35}
\]
\(\theta\) 在本页只指桥参数，\(N_{\rm G}\) 是两根桥噪声。多仿射 \(\widetilde f\) 可按号任取，顶点值在 \([0,1]\)。均匀权、逐层同一函数时 \(\mathcal E_j^\lambda=(L^2/n^2)\mathcal L_j\)。这项是拉回原边并逐根用 Cauchy 时所付的桥费用，含几何系数。若 \(\sum_j E|F_j-I_j|^2=o(1)\)，则
\[
 \boxed{\quad \mathcal E_j^\lambda\ge \frac{c}{N\log(Nm)}
      \quad\text{对 }N-o(N)\text{ 个原号},\qquad
       \sum_j\mathcal E_j^\lambda\ge\frac{c'}{\log(Nm)} .\quad}   \tag{NS36}
\]
没有用原梯度的反向比较。允许斜坡及平均权随径向层变化，不允许同一层上再按 \(\theta\)、实际场或其余号的即时报告改斜坡。NS1 的等号要在每层的整个热区间上用同一个凸函数。

## 1　逐层的同墙与异墙

沿 NS30 固定一好号 \(j\)，再取 \(a(k,j)=k,\ k\ne j\)。在第 \(h\) 带给最外两墙为 \((j,k)\)，记这条真桥的期望为 \(E_{jk}\)。用 NS30 的记号，令
\[
 \begin{split}
 p_d&=P_d(j,j),\quad r_d=P_d(k,k),\quad
 v_d(t)=\min(t-r_d,p_d-t),\\
 G_d(t)&=E_{jk}\big[(P_d-t)_+-(P_{d+1}-t)_+\big],\\
 \rho_d&=(o-1-d)/n,\qquad b_*=(mLN^2)^{-1}.
 \end{split}
\]
\(p_d,r_d\) 是全表极值，\(p_d-r_d\ge c>0\)。在 \(r_d\le t\le p_d\)，有
\[
 \boxed{\quad G_d(t)\ge c\left[
      n^{-1}v_d(t)+\rho_d\min\{v_d(t),b_*\}\right].\quad}         \tag{NS37}
\]
第一项来自第 \(d+1\) 层两墙为 \((j,k)\)，其条件概率至少 \(u_{2(d+1)/L}/u_{2o/L}\ge c\)。再给这对墙，第 \(d\) 层取 \((j,j),(k,k)\) 的概率各至少 \(u_{1/L}/u_{2(d+1)/L}\ge c/n\)。对这两头用 NS23 前的条件 Jensen 差公式即可。

第二项来自第 \(d+1\) 层两墙为 \((j,j)\) 或 \((k,k)\)。二者在给最外墙后各有概率至少 \(c\rho_d\)，因为只须在一条余隙内取一份异号矩阵元。给定这两种墙中的任一种，第 \(d\) 层保持同一对墙的概率有固定正下端，改为 \((j,k)\) 的概率至少
\[
       \frac{u_{1/L} u_{2d/L}}{N^2(1+u_{2(d+1)/L}/N)}
                           \ge c b_* .
\]
第 \(d\) 层在异号墙上的 \(P_d(j,k)\) 与两个极值均有固定正距。确实，让内短源的两端都保持 \(j\) 或都保持 \(k\)，各只须在一侧余隙内转移一次，概率下端为 \(u_{(d-a_0)/L}/u_{2d/L}\)，其中 \(a_0=\lfloor L/(10m)\rfloor\)。故在 \(t\) 距上端小于某个固定常数时，给 \((j,j)\) 的 Jensen 差至少为 \(c\min(p_d-t,b_*)\)。距下端同理用 \((k,k)\)。中间段第一项已经支配 \(b_*\)。这给 NS37，包括 \(\rho_{o-1}=0\) 的末层。若只用异墙项，下面的倒数积分会多出裸格的 \(\log L\)。

## 2　后验离极值的微小余量

有统一 \(\eta=\exp[-C_0m\log(NLm)]\)，使给任一原路径后，每个固定层的桥后验在
\[
             [r_d+\eta,p_d-\eta]
\]
之外的概率至多 \(1/(128m)\)。核对如下。删去 \(\theta<1/(256m)\)。对两根独立 \(N\) 维噪声，删去某一分量模超过 \(\sqrt{2\log(1024Nm)}\) 的事件，后者概率至多 \(1/(256m)\)。由 NS21，\(\beta'\asymp\log(NL)\)，故余下的 \(Z\) 每一分量绝对值有常数上界。给 \(Z\) 后内端点 \((x,y)\) 的相对权正比于
\[
 T_{2d/L}^{\rm raw}(x,y)\,
     \exp\!\left[\frac{\beta'}{\theta}(Z_{-,x}+Z_{+,y})\right].
\]
因为各嵌入向量等长，外卷积与端点无关。任两项比值至多 \(C m N\exp(Cm\log(NL))\)，共有 \(N^2\) 项。因而 \((j,j),(k,k)\) 两项的后验质量各至少 \(\exp[-C'm\log(NLm)]\)。桥后验正是 \(P_d(x,y)\) 的加权均值，两个极值相隔固定正距，取足够大的 \(C_0\) 得证。

在上述闭内段记
\[
  R_d=\int_{r_d+\eta}^{p_d-\eta}\frac{dt}{G_d(t)} .
\]
关键是
\[
             \sum_{d=i}^{o-1}R_d\le C n^2\log(Nm).                \tag{NS38}
\]
当 \(\rho_d>0\) 时，按 \(v=v_d(t)\) 分两半。对 \(v\le b_*\) 用第二项付 \(\rho_d^{-1}\log(1/\eta)\)。对 \(v\ge b_*\) 积分 \((v/n+\rho_d b_*)^{-1}\)，至多 \(n\log(1+1/(n\rho_d b_*))\)，且 \(n b_*\asymp (mN)^{-2}\)。最后一层只付 \(C n\log(1/\eta)\)。故总和至多
\[
 C\left[n^2\log(Nm)+n\log(2n)\,m\log(NLm)\right].
\]
这里用 \(\sum_{l=1}^{n-1}\log(n/l)\le n\) 和调和和式上界。因 \(L\asymp mn,\ n\ge c m^2\)，第二项被第一项支配。具体地，\(\log(NLm)\le C[\log(Nm)+\log(2n)]\)，而 \(m\log^2(2n)/n\) 有统一上界。

## 3　位置权重的消去

用 \(v_h(z)\) 表示本页新 \(x_h\) 在该带整段常为 \(z\) 时的值。令 \(L_{hd}\) 为 \(\psi_{hd}\) 在上述闭内段的振幅。给两种原路径后都只损失 \(1/(128m)\)，故
\[
 |v_h(j)-v_h(k)|\le\sum_d\lambda_{hd} L_{hd}+1/(64m).
\]
若 \(h\in\mathcal H_k\)，即左侧至少 \(1/(8m)\)，对每层的两点差用加权 Cauchy，再在层间用一次，得
\[
 \sum_d\lambda_{hd}^2\int G_d(t)|\psi'_{hd}(t)|^2dt
 \ \ge\ \frac{(\sum_d\lambda_{hd}L_{hd})^2}{\sum_d R_d}
 \ \ge\ \frac{c |v_h(j)-v_h(k)|^2}{n^2\log(Nm)}.                 \tag{NS39}
\]
这里零权层照样计入分母，只会放宽估计。

NS30 的各循环起点和外侧常值段事件仍可使用，事件给第 \(h\) 带两墙为 \((j,k)\)，内桥律与起点无关。逐层 NS1 取等，将每个非负的外事件贡献在真实条件桥上保留。对每个给定 \(h\)，各 \(s,k\) 事件不交，单个概率至少 \(c/(m^2 N^3)\)，外权为 \(d_{s,h,k}^2\)。因此
\[
 \mathcal E_j^\lambda\ge
 \frac{cXL^2}{m^2 N^3 n^2\log(Nm)}
     \sum_{k,s}\sum_{h\in\mathcal H_k}
       d_{s,h,k}^2 |v_h(j)-v_h(k)|^2 .
\]
所用对手仍只计战胜 \(j\) 的 \((N-1)/2\) 个。按 NS30 的逐路径望远镜，三重和至少 \(cN\)，结合 \(L/n\asymp m,\ X\asymp N\)，即得 NS36。这项下界已允许每个 \(N\) 先择任意固定带数再送 \(L\to\infty\)。它没有把物理热时长、桥的插值参数和原辅助扩散时间互换。
