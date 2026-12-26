# 任意路径上的确定截断和原律上的总误差

设 \(H=H_{X(\omega)}\) 来自任一真实空间片，可先读原路径再选片。
[PRICE](PRICE.md) 的逐场恒等式不要求独立。以下第 1 节同样适用于
任意正交运输的三维六邻格；若运输由长路产生，局部长度须乘实际路长。
第 2 节的原律结论只用于未改权 Wilson 圆的原三维伴随链接。
本页 \(a\) 为谱截断，物理格距另记 \(a_{\rm lat}\)。

## 1　逐路径的指数误差

给 \(0\le a<b=12,\ s>0\)，置
\[
 y(x)=(a+b-2x)/(b-a),\quad
 q_s=\frac{\sqrt{b+s}-\sqrt{a+s}}{\sqrt{b+s}+\sqrt{a+s}},\quad
 \eta_{k,s}=\frac{2q_s^{k+1}}{(k+1)(1-q_s)} .
\]
按 [SEWING (52)](../physical-holonomy99/SEWING.md) 在相同变量取
\[
 \begin{aligned}
 P_{k,s}(x)&=2\log[(\sqrt{b+s}+\sqrt{a+s})/2]
                     -2\sum_{j=1}^k q_s^j T_j(y(x))/j,\\
 r_{k,s}(x)&=T_k(y(x))/T_k(y(-s)),\qquad
 C_{k,s}(x)=\frac{1-r_{k,s}(x)}{x+s},\qquad
 \delta_{k,s}=\frac{2q_s^k}{1+q_s^{2k}} .
 \end{aligned}                                                       \tag{30}
\]
\(T_j(\cos u)=\cos(ju)\)，\(k\ge1\)。
\(C_{k,s}\) 是 \(k-1\) 次多项式，因分子在 \(-s\) 消失。
在 \([a,b]\) 上
\[
 |P_{k,s}-\log(x+s)|\le\eta_{k,s},\qquad
 |1-(x+s)C_{k,s}|\le\delta_{k,s}<1 .                               \tag{31}
\]
第一式展开 \(\log(1-2q_s\cos u+q_s^2)\)，第二式用
\(T_k((q_s+q_s^{-1})/2)=(q_s^k+q_s^{-k})/2\)。
取 \(a=0\) 即为每张真实片的无条件保证，
\(|D_s-\tfrac12\operatorname{Tr}[P_{k,s}(H)-P_{k,s}(H_0)]|
 \le3V\eta_{k,s}\)。在 \(D_{s}-D_h\) 时同时展开，
\(q_s^j-q_h^j\ge0\)，故同样上端只用 \(\eta_{k,s}\)。
在 [BOSON (19)](BOSON.md) 的全部交错根求和时，
逐阶差的和至多 \(q_{s_1}^j\)，仍只用 \(3V\eta_{k,s_1}\)。
每个迹只要长度至多 \(k\) 的带权闭路。
两处改动若任何同时访问两处的闭路都长于 \(k\)，
四个布局对数行列式的混合差中这些多项式精确相消。
单处改动一般没有这项抵消。若算 \(D_s\) 而 \(a>0\)，
自由零模不可代入截断界，宜保留精确自由 Fourier 常数。

\(G_s=(H+s I)^{-1}\)。以 \(\mathcal D\) 表任意一条可微路径方向，
只要 \(H\) 的全谱在 \([a,b]\) 即有
\[
 \begin{aligned}
 \|C_{k,s}(H)-G_s\|_{\rm op}&\le\delta_{k,s}/(a+s),\\
 \|\mathcal D(C_{k,s}(H)-G_s)\|_{\rm HS}
   &\le \delta_{k,s}
      \left[\frac{2k^2}{(b-a)(a+s)}+\frac1{(a+s)^2}\right]
                           \|\mathcal D H\|_{\rm HS}.                \tag{32}
 \end{aligned}
\]
用 \(|T'_k|\le k^2\) 先证标量导数界。
在本征基内矩阵微分的每项是标量一阶差商乘 \((\mathcal D H)_{ij}\)；
多项式逐幂展开，逆项用 \(\mathcal D G_s=-G_s(\mathcal D H)G_s\) 即可。
没有把重根分裂或把一般路径上的两个矩阵当作可交换。
[正有理函数 (15)](BOSON.md) 由各 \(C_{k,s}\) 等权替换对应逆项，
得到相对谱误差至多 \(\max_j\delta_{k,s_j}\)，权重不必均匀。
对于真实路径的 \(B\)，还须对 \(B\) 和各读入链接求导，不能固定其隐藏部分。
若该路径带动极点或权重，另加相应导数，(32) 左侧只计矩阵的变化。

## 2　任意小移位，在原格所有片同时计费

在对数裸轨道固定任一物理形状，令各周期均远大于 \(\sqrt\beta\)，
片数 \(N_t\) 与每片格点数满足 \(\log(N_t V)=O(\beta)\)，
\(\beta\asymp\log(1/a_{\rm lat})\)。下述结论不需要固定 \(s_{\min}\)。
取 [TILT §4](TILT.md) 分盒证明中的 \(a=c/\beta\)，
\(k=\lceil\beta^{7/4}\rceil\)。
对满足 [TILT (6)](TILT.md) **上端**的非负行列式组合，
每片只将真实 \(H\) 的 \(\log(x+s)\) 换成 (30)，
自由常数保留原值。各片可有不同参数。
记每片对数改变量为 \(\varepsilon_t\)，则对任意固定 \(p\ge1\)，
\[
 \log E_{\rm W}\exp\{p\sum_{t=1}^{N_t}|\varepsilon_t|\}
   \le C_p N_t V\left[\frac{\sqrt\beta}{k+1}e^{-c k/\sqrt\beta}
                                 +e^{-c'\beta^{3/2}}\right].         \tag{33}
\]
这个总误差小于任意固定 \(a_{\rm lat}\) 幂。若原场只按有限个确定时刻
或路径自选的子集读片，右端仍适用。单一有效协方差 (19)
可以逐阶用极点交错性，把系数代价压至一。

证明在 \(x<a\) 用 \(T_j(y)=\cosh(j\,\operatorname{arcosh} y)\)。
\(q_s e^{\operatorname{arcosh} y(x)}<1\) 对 \(x\ge0,\ s>0\)。
丢掉的尾均为负，所以
\[
    0\le P_{k,s}(x)-\log(x+s)
           \le \eta_{k,s}+\log(a/x)\qquad(0<x<a).
\]
此尾随 \(s\) 非增，差与交错和也有同样的界。
在 \(x\ge a\) 用 (31)，所有 \(q_s\le q_0\)。
由 [TILT §4](TILT.md) 的有序根比较，低根的
\(\sum_{\lambda<a}\log(a/\lambda)\) 在每片至多
\(2M\sum_B\log(1/w_B)\)。同一时间颜色中只取互不相邻的时间片，
私边不共面，原律上联合尾乘积的证明逐字适用。
时间圈至多三色，再用 Hölder 合并，得到 (33)。
因此若先有归一条件扩张，只把指定对数归一中的片上行列式
改为上述有限程近似，边缘相对原律的未归一密度在 \(L^p\)
趋于一且超任意格距幂。确实
\(|e^x-1|^p\le e^{p|x|}-1\)。这一步不覆盖额外的任意原路径重权。

**试流本身也可截断。** 对每个固定 \(p<\infty\)，所有片的
\(\max_t\|H_t^{-1}\|_{\rm op}\) 有 \(L^p\) 范数 \(O_p(\beta)\)。
用 \(H_t\succeq a \min_B w_{t,B}^2 I\) 和
\(\Pr(\exists t,B:w_{t,B}<1/z)\le C N_t V e^{-c\beta^{3/2}}z^{-c\beta^{3/2}}\)
于 \(z\ge1\) 积分即可。无坏盒时用 (32)。
在全部场上 \(0<C_{k,s}(x)\le\min(1/s,2k^2/(b-a))\) 于 \(0\le x<a\)。
第二界来自差商及 \(T'_k(y)/T_k(y)\le k^2\) 于 \(y\ge1\)，
可由 \(\tanh(ku)\le k\tanh u\) 得到。
所以 \((b+s)\|C_{k,s}\|_{\infty,[0,b]}\le C k^2\) 对本节的 \(a,k\) 一致。
其标量导数有多项式上端，例如把它在 \([0,b]\) 重新作余弦展开，
每个系数至多两倍上确界，逐项求导给 \(C k^5\)。
再用 (32) 的差商方法，及
\((b+s)\|G_s\|_{\rm op}\le b\|H^{-1}\|_{\rm op}\)，
即可对坏集用 Hölder。由此若 \(f(b)\) 至多按 \(1/a_{\rm lat}\)
的固定幂增长，则 \(f(H)\) 及其一阶矩阵微分（从 HS 到 HS）
用上述正多项式替换，在所有片最大值的 \(L^p\) 中误差均超任意固定格距幂。
这里对确定的有理数据取矩阵微分。系数阈值来自
\(c+\sum_j w_j/(b+s_j)=f(b)\)。与其它至多幂增且有足够高矩的因子
作固定次乘积、至多幂多个求和，结论由 Hölder 保持。
未对任意增长次数的深层复合作统一估计。

## 3　如何放入共同预测平方

对 [CUT (2)](../physical-tensor103/CUT.md) 的原后验密度 \(L_b(X|Y)\)，
在给定真实隐藏路径及已读报告后附归一高斯密度 \(\phi(z|X,Y)\)。
\(Y\) 仍是已读报告，辅助量不作新的观测。
取可积可微的试流 \((v_X,v_z)\)，保证高斯边界项为零；
有限格正移位及 \(z\) 的多项式即足够。依 [ANGLE (7)](../physical-tensor103/ANGLE.md)
对积底测度用散度 \(\mathcal D\)，有精确式
\[
 E_\phi\mathcal D_{L_b\phi}(v_X,v_z)=\mathcal D_{L_b}E_\phi v_X .
\]
左侧的 \(X\) 微分包含归一行列式导数，右侧先积分再求导。
辅助方向积分为零。因而在 \(h_s\) 只看报告且两圆共用时，
\[
  1-e^{-J}\le\frac1{4\log2}\sum_b\int_0^\beta
       E_b|W-h_s(Y)+\mathcal D_{L_b} E_\phi v_X|^2\,ds
  \le\frac1{4\log2}\sum_b\int_0^\beta
       E_b E_\phi |W-h_s(Y)+\mathcal D_{L_b\phi}(v_X,v_z)|^2\,ds.   \tag{34}
\]
同样可对单短圆比较 \(W\) 和第二缝置换后的 \(W\)，
终值根核由同一平移等变的半步核生成，亲和度是
\(\operatorname{Tr}(U T^l)/Z_l=e^{-b}\)。
两份均要用对应实际信号及各自的后验导数。
若原本保留的流列是 \(z\) 的多项式，先按条件高斯矩消去辅助量，
即可直接形成确定的逆核列。比如 \(E_\phi[zz^*]=f(H)\) 于中心化情形。
这样既不需要独立采样 257 张噪声表，也没有 (18) 的裸积分偏差。
微分时先固定 \(Y\)，再把 \(Y=\sqrt s\,W+N\) 代回。
对上述固定次数并有幂增长控制的试流，用第 2 节可在原律上将 (34)
变成 [MATRIX §4](../physical-tensor103/MATRIX.md) 的多项式平方，
所费为超任意格距幂的总误差。系数还须满足该处所需的强度积分和可计算条件。
这一步没有证明存在使 (34) 足够小的两圆共同预测。

## 4　固定项数的谱宽障碍

仅在**目标确为 \(x^{-1/2}\)** 时使用此项。
若 [BOSON (15)](BOSON.md) 在 \([a,b]\)，\(0<a<b\)，满足
\(1-\epsilon\le\sqrt{x}f(x)\le1+\epsilon,\ 0\le\epsilon<1\)，则
\[
              \log(b/a)\le\frac{1+\epsilon}{1-\epsilon}(2\pi m+2).
                                                                        \tag{35}
\]
写 \(x=e^t\)，则
\(\sqrt{x}f(x)=c e^{t/2}+
  \sum_j(w_j/(2\sqrt{s_j}))\operatorname{sech}((t-\log s_j)/2)\)。
每项均非负，峰在区间内者的积分至多 \(2\pi(1+\epsilon)\)；
峰在外时，从最靠峰的端点向内以 \(2e^{-r/2}\) 控制相对值，
积分至多 \(4(1+\epsilon)\)。常数项贡献至多 \(2(1+\epsilon)\)。
与整段积分下端比较即得 (35)。因此固定项数即使随格调参，
也不能支付无界对数谱宽上的固定相对精度。
此必要条件没有否定有限窗口、离散谱、源加权误差或随格提高项数。

