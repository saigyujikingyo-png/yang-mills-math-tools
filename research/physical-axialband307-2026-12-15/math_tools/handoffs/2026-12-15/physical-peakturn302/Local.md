# 多个长度读数、固定倾斜及局域投影

沿 [平方根率](Zero.md) 的同格记号。先固定一个短轴及同一对完整墙。以下各个常数可依赖固定的阶数、紧参数集及测试函数族。格极限和物理层次序不变。

## 一　同一读数可逼近一组谱插入

记 \(T b\) 为墙空间中谱系数 \(\sqrt{p_j} b(z_j)\) 的向量，\(D_b=T b/Q_0\)。在同一格有
\[
 E_P D_b=E_p b,\qquad E_P[D_b\overline{D_c}]=E_p[b\bar c].
\]
固定 \(D>D_0+1\)，其中 \(D_0\) 为 DS2 的热谱尾界常数。写 \(d_*=[d]_{-D}^D\)。对任何固定光滑函数 \(b\)，若实轴上至多为固定指数增长，则
\[
 E_P|D_b-b(d_*)|+E_P|D_b-b(d_*)|^2\le C_b/N .                       \tag{S10}
\]
对统一增长界及紧段上前四阶导一致有界的族，可用同一常数。因 DS2 的稍宽热迹界，先以固定光滑截断使 \(b\) 在更大紧段外为零，谱端 \(L^2\) 误差指数小。S1 与谱端尾给 \(E_P[(1+d^2)\mathbf1_{|d|>D}]\le C/N\)，故可把紧支撑测试的 \(b(d)\) 换成 \(b(d_*)\)。对 \(|u|\le\sqrt N/2\)，S7 给
\[
 |g(2iu/\sqrt N)-e^{iud}|
   \le C\min\{B^2u^2/N, B|u|/\sqrt N\}.
\]
在 \(|2u|B/\sqrt N\le1/2\) 内用二阶零点，余段用虚轴模上端。故 Fourier 反演及 \(E B^2\le C\) 分别给一范 \(C_b/N\)、二范 \(C_b/\sqrt N\)。高频尾用 \(E|g(2iu/\sqrt N)|^2=1\) 和 \(\widehat b\) 的衰减。任意虚频的 \(g\) 在这里可按谱 \(L^2\) 版本定义。

因此对任意事件 \(E\)，
\[
 E_P[\mathbf1_E |D_b|^2]\le C_b(P(E)+N^{-1}).
\]
对任意预定的 \(b_1,\ldots,b_k\)，取 S1 的同一个实标量耦合，再按 \(d\) 条件补入这组实或复墙读数。由紧段 Lipschitz 界和谱尾，
\[
 W_2^2\big(\mathcal L_P(d,D_{b_1},\ldots,D_{b_k}),
            \mathcal L_p(z,b_1(z),\ldots,b_k(z))\big)
 \le (C+\textstyle\sum_j C_{b_j})/N.                               \tag{S11}
\]
这是同一实坐标的一组函数。不同短轴的真实得分可以共同观测，但这里没有给它们配成三轴共同热谱。

## 二　移中心以及多次真实读数

令 \(|s|\le S\) 固定，\(K_s=E_p e^{s z}\)，\(r_s=Q_s/Q_0\)，\(D_s=2\partial_s Q_s/Q_0\)，\(P_s=r_s^2P/K_s\)。中心换到该实位移时的得分记为 \(d_s=D_s/r_s\)。实际使用的每个 \(s\) 先选相容整步，\(K_s\) 在紧段有一致正下端。把 S10 用于 \(e^{s z/2},z e^{s z/2}\)，得
\[
 \begin{split}
 E_P|r_s^2-e^{s d_*}| &\le C_S/N,\\
 E_{P_s}|d_s-d_*|+E_{P_s}|d_s-d_*|^2 &\le C_S/N,\\
 E_P|[d_s]_{-D}^{D}-d_*|+
 E_P|[d_s]_{-D}^{D}-d_*|^2 &\le C_S/N .                           \tag{S12}
 \end{split}
\]
确实 \(r_s-e^{s d_*/2}\) 和 \(\Delta_s=D_s-d_* r_s\) 的一范及二范平方均至多 \(C_S/N\)。展开平方得第一行，第二行的一阶项用
\(E|r_s\Delta_s|\le C_SE|\Delta_s|+\|r_s-e^{s d_*/2}\|_2\|\Delta_s\|_2\)，二阶项直接消去 \(r_s^2\)。第三行先去掉 \(r_s<e^{-SD/2}/2\)，其原概率至多 \(C_S/N\)，余部直接除。故同一 \(P\) 下任意预定有限批**经截断**的异中心得分可以和同一 \(z\) 作 S11 型耦合。没有将第二行的未截断结论直接搬到 \(P\)。

另由 S10 对 \(r_sD_s\) 展开，\(E_P|r_sD_s-d_* e^{s d_*}|\le C_S/N\)。因此对 \(|s|,|t|\le S\)，
\[
 \left|\|P_s-P_t\|_{\rm TV}-\|p_s-p_t\|_{\rm TV}\right|
       \le C_S |s-t|/\sqrt N,\qquad dp_s=e^{s z}\,dp/K_s.            \tag{S13}
\]
先对 \(r_s^2/K_s-e^{s d_*}/K_s\) 沿实参求导，导数的一范至多 \(C_S/N\)。这一步是同格谱向量的解析恒等式，无须中间实参是整步，两个实端点才取实际读数。再用 \(y\mapsto|e^{s y}/K_s-e^{t y}/K_t|\) 在 \([-D,D]\) 的 Lipschitz 常数至多 \(C_S|s-t|\) 及 S1。谱端余尾由实参中值定理至多 \(C_S|s-t|e^{-cN}\)。这里 \(s,t\) 是原稿移量乘 \(m\) 后的坐标，S13 不声称常数在 \(S\to\infty\) 时一致。

## 三　只公开一部分原记录

令 \(\mathcal G\) 为与位移无关的任意局部墙记录，允许随格改变。也可以是对墙施加的固定随机通道。令 \(d_{\mathcal G}=E_P[d\mid\mathcal G]\)，\(\delta_{\mathcal G}=E_P[(d-d_{\mathcal G})^2]\)。对实际墙或包含两端的固定保留半弧，需要明确选择被改变的边。下列公式首先针对两墙共同移动的密度 \(Q_s^2/K_s\) 及其通道。
\[
 \begin{split}
 \text{归一得分}_{\mathcal G}&=m(d_{\mathcal G}-E d),\\
 I_{\mathcal G}/m^2&=\operatorname{Var}_p z-\delta_{\mathcal G},\\
 \sqrt{\operatorname{Var}_p z}-\sqrt{\operatorname{Var}_p z-\delta_{\mathcal G}}
 &\le W_2(\mathcal L_P(d_{\mathcal G}),\mathcal L_p(z))
       \le \sqrt{\delta_{\mathcal G}}+C/\sqrt N,\\
 |E_P f(d_{\mathcal G})-E_p f(z)|
 &\le \operatorname{Lip}(f')(\delta_{\mathcal G}/2+C/N).
 \end{split}                                                       \tag{S14}
\]
得分及 Fisher 信息按原 \(a\) 参数。有限格平方密度可以在 \(L^1\) 内微分，通道给条件期望。若保留一条固定半弧而只改变补弧，密度乘子为 \(Q_{2s}/Q_0\) 再除 \(K_s\)，其在零点的一阶导恰同，故零点的 S14 仍可用。最后一行用条件 Taylor。由 \(\operatorname{Var}_p z=O(1)\)，局部读数能以 \(o(1)\) 运输误差读回换轴律当且仅当 \(\delta_{\mathcal G}=o(1)\)。

若想恢复整组 S11，给定 \(\mathcal G\) 后，\(E_P[D_b\mid\mathcal G]\) 与 \(E_P[b(d_*)\mid\mathcal G]\) 的一范及二范平方仍至多 \(C_b/N\) 的误差，条件 Jensen 即得。另有 \(E_P[b(d_*)\mid\mathcal G]\) 与 \(b([d_{\mathcal G}]_{-D}^{D})\) 的二范平方至多 \(C_b\delta_{\mathcal G}\)。这区分了条件谱读数与直接把后验均值代入非线性函数。

## 四　只看一堵墙时有精确正耦合，也可能丢光信息

令实正交本征函数为 \(\psi_j\)，定义一堵墙和谱标记的正联合律 \(p_j\psi_j(x)^2dx\)。积分另一堵墙利用正交性给
\[
 \rho(x)=\sum_j p_j\psi_j(x)^2,\qquad
 E_P[D_b\mid x]=\frac{\sum_j p_j b(z_j)\psi_j(x)^2}{\rho(x)} .
\]
因此单墙情形 \(\delta_{\mathcal G}\) 就是这张正联合律上的平均后验方差。任一单墙局域投影继续成立。不能对同时固定两堵墙的坐标直接作同一正分解。

反查取 \(N=n\log4,\ M=4^n+1\)，计数测度上 \(J\) 为 \(M\) 阶常数投影，\(R_x=J+e^{-Nx}(I-J)\)。这是严格正、实对称、全实时间半群，稍宽正实段上 \(\log Z=O(N)\)。在 \(x=1\)，\(p\) 对 \(z=0,-1\) 各一半，而每个长度的单墙律都均匀，故 \(d_{\rm 单墙}\equiv-1/2\)，\(\delta_{\rm 单墙}=1/4\)。两墙联合读数在端点相等时是 \(-2^n/(1+2^n)\)，不等时为 \(1/(2^n-1)\)。两墙归一得分保持全部 Fisher 信息。这仅是针对单轴正核和热迹输入的反查，未实现四维 Wilson 同史。
