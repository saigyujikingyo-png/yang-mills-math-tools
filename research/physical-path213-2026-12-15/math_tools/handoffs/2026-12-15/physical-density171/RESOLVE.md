# 从一只柱表重建总值和原号的联合律

2026-12-17。ND29–36。记号见 [ND11–21](SUM.md)。原格分辨率 \(0<h\le1\) 作用在 \(Y_i=\beta S/\sqrt V\) 上。只给同一份原圆上的柱表
\[
   w_{j,s}=\Pr\{A_i=j,\; Y_i\in[sh,(s+1)h)\}.
\]
第一节直接对两份整数格号求和，第二节使用固定的线性滤波。两者的误差均不乘总箱数、总能量跨度、标签数或名单长度。以下是确定性误差，抽样误差另计。

## 1　整数和的命中率有二次误差

在 [XC30–31](../physical-exchange170/PAIR.md) 的条件下，
\[
 \boxed{\displaystyle
       \sup_r|D_r-D_r^B|\le C h^2+C e^{-c\beta V}.}
 \tag{ND29}
\]
还可用单份矩形密度的**真实三角卷积**，有相同误差。此处只用一次总变差。先删去好外部 \(\mathcal H\) 的补，影响每个命中率至多 \(2e^{-c\beta V}\)，只需对每个最优名单用原事件概率作差。以下 \(u_j\) 和 \(w_{j,s}\) 暂用好子律，不归一，记 \(V_j=|D u_j|(\mathbb R)\)。XC30 给 \(V_j\le C p_j\)。

令 \(\bar u_j\) 是逐箱取均值，\(R_j\) 是 \(u_j-\bar u_j\) 从负无穷起的原函数。逐箱积分为零，故
\[
 |D\bar u_j|(\mathbb R)\le V_j,\qquad
 \|u_j-\bar u_j\|_1\le h V_j,\qquad \|R_j\|_1\le h^2 V_j .
\]
第一式也由 \(\|u_j(\cdot+h)-u_j\|_1\le hV_j\) 给出。分布导数与卷积对易，于是
\[
 u_j*u_k-\bar u_j*\bar u_k
       =R_j*D u_k +D\bar u_j*R_k,\qquad
 \|u_j*u_k-\bar u_j*\bar u_k\|_1\le 2h^2 V_j V_k .
 \tag{ND30}
\]
对无序列乘二求和再用 Top 的一范收缩，即给三角卷积的结论。

再记 \(b_{i,n}=2(w_j*w_k)_n,\ i=(j,k),\ j<k\)，卷积在整数上。三角卷积的第 \(i\) 列密度是各结点 \((n+1)h\) 上取 \(b_{i,n}/h\) 的分段仿射插值。它的实值命中率 \(\bar D_r\le D_r^B\)，因为给 \(n\) 后可独立加同一三角噪声。反向在以每结点为心、长度 \(h\) 的箱里使用该结点的最优名单。该列在此箱的积分为
\(b_{i,n}+(b_{i,n-1}-2b_{i,n}+b_{i,n+1})/8\)。因此
\[
 0\le D_r^B-\bar D_r
   \le \tfrac18\sum_i\|\Delta^2 b_i\|_1
   \le \tfrac14\sum_{j<k}\|\Delta w_j\|_1\|\Delta w_k\|_1
   \le C h^2 .
 \tag{ND31}
\]
\(\Delta\) 为一次整数差分，用 \(\|\Delta w_j\|_1\le h V_j\) 即可。两次差分分别落在两份上。ND30–31 合起来证明 ND29。没有将真实总值除以 \(h\) 的取整当作两份格号和。

## 2　指数级精度及稳定性

存在一个与格、号、\(h\) 和 \(\beta\) 无关的实 Schwartz 核 \(K\)，\(\int K=1\)，用单份柱表直接作
\[
 (\mathcal R_h w)_j(x)=
    \sum_s w_{j,s}\frac1h K\left(\frac{x}h-s-\tfrac12\right).
\]
重新使用完整原密度 \(u_j\)。对任意测量表 \(\widehat w\)，有
\[
 \boxed{\displaystyle
 \sum_j\|u_j-(\mathcal R_h\widehat w)_j\|_1
  \le C\left[
      e^{-c\min(V,h^{-2})}
       +e^{-c\beta V}+\sum_{j,s}|w_{j,s}-\widehat w_{j,s}|
       \right].}
 \tag{ND32}
\]
重建值可能带符号。逐项取正部不增左边，合并后再按总质量归一至多多付同一误差。若使用核的空间截断 \(|t|\le J\)，另付 \(\|\widehat w\|_1\int_{|t|>J}|K(t)|\,dt\)。

**按外部取多阶导数。** 给定 [SC20](../physical-scales159/README.md) 的同一好外部，至少 \(V/3\) 根未读的零色边满足 \(h_e\ge4\)。对任意 \(2\le k\le c_0 V\) 将这些根分成 \(k\) 组，每组至少 \(c V/k\) 根且至少两根，组别可随外部依固定边序选择。每组的 \(\beta\) 倍作用和除以 \(\sqrt V\)，特征函数用 SC20 的同一分解，在原频率绝对值不超过一的部分积 \(e^{-c(V/k)t^2}\)，其余部分留两项作平方可积，得到峰高至多 \(C\sqrt k\)。各组密度为对数凹卷积，故一阶导测度总变差至多 \(C\sqrt k\)。其余根只卷积概率测度。给 \(k\) 阶导数各组分一次，再按外部混合，得好子密度 \(u_j^+\) 满足
\[
      \|D^k u_j^+\|_{\mathcal M}\le p_j(C\sqrt{k})^k,
      \qquad 2\le k\le c_0 V .
 \tag{ND33}
\]
这里 \(\mathcal M\) 是有限带符号测度的全变差范数。\(A_i\) 在已给外部中可读，混合前不需对这个硬指示求导。

**带限近似。** 用 \(\widehat f(\xi)=\int e^{-i x\xi} f(x)\,dx\)。选实偶光滑截断 \(\chi\)，在 \([-\pi/4,\pi/4]\) 为一，在 \([-\pi/2,\pi/2]\) 外为零。用 \(v\) 表任一好子密度，令 \(\widehat v_0=\chi(h\xi)\widehat v\)。有
\[
       \|v-v_0\|_1\le (Ch)^k\|D^k v\|_{\mathcal M}.
 \tag{ND34}
\]
确实 \(m_k(\xi)=(1-\chi(\xi))/(i\xi)^k\) 在零附近延为零，对 \(k\ge2\) 有 \(\|m_k\|_1+\|m_k''\|_1\le C^k\)。远离零的幂函数直接积分，过渡段微分至多带 \(k(k+1)\)，可收入指数。由两次分部 \(\|\check m_k\|_1\le C^k\)。于是 \(v-v_0\) 为 \(D^k v\) 卷积这一逆变换的 \(h\) 尺度版本，再乘 \(h^k\)。

**从箱积分恢复带限密度。** 再取实偶光滑截断 \(\eta\) 在 \([-\pi/2,\pi/2]\) 为一，紧支于 \((-\pi,\pi)\)。取
\[
 \widehat K(\xi)=\frac{\eta(\xi)}{\sin(\xi/2)/(\xi/2)}.
 \tag{ND35}
\]
若 \(b_s=\int_{sh}^{(s+1)h}v_0\)，则对 \(|\xi|<\pi/h\) 有
\[
 \sum_s b_s e^{-i h(s+1/2)\xi}
     =\widehat v_0(\xi)\frac{\sin(h\xi/2)}{h\xi/2}.
\]
在基本频率段用基 \(e^{-ih(s+1/2)\xi}\) 比较 Fourier 系数即可。逆变换先乘箱宽的矩形核，系数恰为 \(b_s\)，且 \(\sum|b_s|\le\|v_0\|_1\)，故可逐点使用。乘 ND35 的 \(\widehat K(h\xi)\) 后全轴恢复 \(\widehat v_0\)。这一步只对带限近似用，没有假设原密度带限。

从密度到柱表的一范算子范数至多一，\(\|\mathcal R_h\|_{\ell^1\to L^1}\le\|K\|_1\)。故先作 ND34，再恢复 \(v_0\)，在原 \(v\) 上的总重建误差至多 \((1+\|K\|_1)\|v-v_0\|_1\)。在 ND33–34 取 \(k=\lfloor c_1\min(V,h^{-2})\rfloor\)，\(c_1\) 小使 \(Ch\sqrt k\le1/2\)。不足二时用一范粗界并放大常数。按 \(j\) 求和，坏外部按算子范数一次收费，得 ND32。

**回到谱。** 设校正为概率密度后的表是 \(\widehat u_j\)，误差总和为 \(a\)，按它的真实卷积算 \(\widehat D_r\) 和 \(\widehat L_r(y)\)。则
\[
 \sup_r|\widehat D_r-D_r|\le2a,\qquad
  \int f(y)\sup_r|\widehat L_r(y)-L_r(y)|\,dy\le4a.
 \tag{ND36}
\]
用两份张量的一范三角和 [ND10](LAW.md) 的分母处理。由 [ND13](SUM.md)，每格只需一只单份联合柱表就能给按壳的最优低维平方损失分布作双侧容差比较。若要求确定性加法误差 \(\epsilon\)，充分大格上 \(h=c/\sqrt{\log(C/\epsilon)}\) 已足够。实际计算时还须另计柱表抽样误差、数值积分和核截断。没有给任意固定稀有壳的一致归一化误差。

