# 计重与热权在零点都能减去同一个平台

沿[本轮下穿峰](Turn.md)普通正谱和同史限序。本页不需要指数窄核心、标记、下穿导数或 \(S\) 与 \(\log h_n\) 的大小关系。取 \(x\) 在固定正紧段，\(A=A_n(x)\ge a_0>0\)，\(S\to\infty\)。对每个固定 \(R>0\)，同时有
\[
 \boxed{\quad
 \left|\sum_{|\mu_i(S)|\le R} e^{x\mu_i(S)}-h_n\right|
 +\left|\#\{|\mu_i(S)|\le R\}-h_n\right|
          \le C_R S^{-1/2} e^{SA} .
 \quad}                                                           \tag{Z1}
\]
开、闭窗均可。在原 A277.9 峰 \(S=T,\ x=1\)，所有固定中心窗若另有与平台同质量的指数窄全零核心，扣去它后，原权至多 \(O_m(T^{-1/2})\)。活跃部分的额外质量仍可在 \(\mu/T\to0\) 而 \(|\mu|\to\infty\) 上出现。

## 1　消去零斜率的零曲率支

任取候选反例列，沿 [#302 Negative L2–3](../physical-peakturn302/Negative.md) 提取。具体地，\(x=x_n\to x_*>0,\ A\to A_*>0\)。固定小盘内有固定次数、系数全纯一致有界且收敛的首一多项式，根组为 \(\alpha_{nj}(z)\)，在实轴全实。对所有大 \(S\) 有
\[
 G_S(z):=e^{-SA}[Z_n(S,x_n+z)-h_n]
 =\sum_j e^{S(\alpha_{nj}(z)-A)}+O(e^{-cS}),\qquad
 \max_j\Re\alpha_{nj}(iv)\le A.                                   \tag{Z2}
\]
极限根是实解析芽
\(\alpha_j(z)=A_*+s_jz+b_j z^2/2+\cdots,\ b_j\ge0\)。负斜率者有 \(b_j>0\)，见所引 L4。下面证明
\[
                   s_j=0\quad\Longrightarrow\quad b_j>0 .          \tag{Z3}
\]
这里包括只在碰撞点触顶、在两侧均被其他支盖住的根。

仅为判定极限芽，另取 \(S=S_n'\to\infty\) 足够慢，使盘内最佳根组配对误差和 \(|A-A_*|\) 各乘 \(S+1\) 后仍趋零。于是对 \(S,S+1\) 都可在固定小实频段用
\[
              G_S(iv)=\sum_j e^{S(\alpha_j(iv)-A_*)}+o(1)
\]
且一致，由 Z2 的模界即得。令 \(J=\{s_j=b_j=0\}\)。若其中有非常数芽，记最早非线性阶 \(\ell\ge3\)，\(z^\ell\) 系数 \(c_j\) 允许为零。则在每个有界 \(u\) 段的分布意义下
\[
             G_S(iu/S^{1/\ell})\longrightarrow
                       F(u)=\sum_{j\in J}e^{c_j(iu)^\ell}.
\]
同斜率正曲率项除零点外趋零，非零斜率项对平滑测试用完整复指数分部积分，因 \(\alpha_j'\) 离零有距离，代价 \(O(S^{-1+1/\ell})\)。每个极限加项模不超过一。

取任意非负偶平滑紧支撑函数与自身卷积，归一积分为一，再压到零点，记所得近似单位为 \(\phi_\epsilon\)。其 Fourier 变换非负。对 \(G_S(iu/S^{1/\ell})\) 先在 \(u\) 上卷积 \(\phi_\epsilon\)，记结果为 \(F_{S,\epsilon}\)。在
\(F_{S,\epsilon}(0)-\Re F_{S,\epsilon}(v)\)
中平台完全消失，余下是正权乘 \(1-\cos(v\mu/S^{1/\ell})\) 的和。对每个正整数 \(N\)，把 \(v\) 换成 \(Nv\) 后此非负差至多乘 \(N^2\)。先 \(S\to\infty\) 再 \(\epsilon\downarrow0\) 得
\[
    0\le F(0)-\Re F(v)\le N^2 [F(0)-\Re F(v/N)].
\]
右侧随 \(N\to\infty\) 趋零。每项模至多一，全部只能恒为一，矛盾。故 \(J\) 内只可能有常数芽。

## 2　频率测试在平台处精确相切

取足够小 \(\eta>0\)，
\[
 K(y)=\left(\frac{\sin(\eta y)}{\eta y}\right)^6,\qquad
 f_{\pm}(y)=(1-\xi y\pm C y^2)K(y),\qquad \xi=0\text{ 或 }x_n .
\]
取 \(\eta R<1\)，并使 \([-6\eta,6\eta]\) 在 Z2 小段内。选固定 \(C\) 充分大，则
\[
           f_-(y)\le e^{-\xi y}{\bf1}_{|y|\le R}\le f_+(y).
                                                                    \tag{Z4}
\]
确实窗内 \(e^{-\xi y}/K(y)=1-\xi y+O_R(y^2)\)，窗外两多项式取相应符号。两函数在零的值都精确为一。\(K\) 的频率权是六份 \([-\eta,\eta]\) 均匀密度的卷积，故 \(f_\pm\) 可写为 \(\int e^{ivy}g_\pm(v)\,dv\)，权是该密度及前两阶导数的线性组合，在间距 \(2\eta\) 的各段均为多项式。

在刚才的慢长轴及其加一处，\(G_S(iv)\) 在该频段弱趋常数 \(|J|\)。正曲率零斜率芽除零点外消失，非零斜率芽分段积分，代价 \(O(1/S)\)。由 Z4 两侧积分和 \(\int g_\pm=1\)，取 \(\xi=x_n\) 得
\[
        \#\{|\mu_i(S)|\le R\}=h_n+e^{SA}(|J|+o(1)).
\]
对每个固定宽度成立。由 [#85 R2](../../2026-12-12/physical-thermal85/ROOTS.md) 取 \(\tau=1\)，在 \(S+1\) 满足 \(|\mu|\le1\) 的每个序号，其 \(q_n(S+1)+B_n(1)-\mu=O(S)\)，两长边的倍率至多 \(S/(S-1)\)，故在 \(S\) 处均落入某一固定宽窗。晚窗的计数至多早窗的计数，两侧先减掉完全相同的 \(h_n\)，给出 \((e^{A_*}-1)|J|\le0\)。这就证了 Z3。

## 3　回到原长轴

回到一开始的任意反例列，无需根的收敛速率。对固定小 \(\gamma>0\)，可使所有 \(j\) 同时满足 \(-\gamma s_j-b_j/2<0\)，因正斜率项只需 \(b_j\ge0\)，其余用 L4 和 Z3。于是有 \(c,r>0\)，充分晚时
\[
 \max_j\Re\alpha_{nj}(-\gamma v^2+iv)\le A-c v^2
                      \qquad (|v|\le r).                          \tag{Z5}
\]
为核碰撞处的统一性，用 [PK11](../physical-peak142/README.md) 在小盘把根组配到实轴厄米的多项式矩阵 \(H_n(z)\)，误差 \(O(|z|^4)\)，取列 \(H_n\to H\)。有 \(H(0)=A_*I\)，\(H'(0)\) 的谱为各 \(s_j\)，\(H''(0)\) 压到斜率 \(s\) 子空间的谱为同组 \(b_j\)，见 [#302 L9 前的实轴投影](../physical-peakturn302/Negative.md)。若 Z5 失败，取 \(v\to0\) 的坏根和对应矩阵单位右特征向量 \(f_n\to f\)。令 \(D_n=A I-H_n(0)\succeq0,\ \|D_n\|\to0\)。特征方程实部给 \(\langle D_n\rangle=O(v^2)\)，故 \(\|D_nf_n\|=o(|v|)\)。除方程以 \(iv\) 后得 \(H'(0)f=sf\)。实部的二次系数上极限不超过 \(\max_{s_j=s}(-\gamma s_j-b_j/2)<0\)，矛盾。

取 \(6\eta<r\)。把 Z4 各段的 \(G_S(iv)g_\pm(v)\) 积分沿 \(v\mapsto v+i\gamma v^2\) 移路，弧上由 Z5 为 \(O(S^{-1/2})\)。各非零折点 \(v_0\) 的竖段也有 \(O(S^{-1})\) 上端。令
\[
       F(z)=\max_j\Re\alpha_{nj}(z)-A
\]
在 \(z=-y+iv,\ |v-v_0|\le b,\ 0\le y\le h_0\) 取 \(h_0=\gamma v_0^2/2,\ b=|v_0|/8>h_0\)，故 \(\gamma v^2/4\le h_0\le\gamma v^2\)。Z5 的证明对 \(\gamma/4\le u\le\gamma\) 一致，故 \(F(-h_0+iv)\le-\delta\) 于该底宽。由 Z2 实频段 \(F(iv)\le0\)。对极限根 \(\alpha_j\)，正斜率者由 \(\partial_y\Re\alpha_j(-y+iv)\le-s_j/2\) 得 \(\Re\alpha_j-A_*\le0\)。其余者用 Taylor 展开、严格曲率和足够小的 \(\gamma,r\) 得 \(\Re\alpha_j(-y+iv)-A_*\le-c'v^2\)。根组一致收敛，故整个矩形有 \(F\le\epsilon_n\to0,\ \epsilon_n\ge0\)。取 \(0<\delta'\le\delta\)，用调和上端
\[
    F(-y+iv)\le
      \epsilon_n\left(\frac{2y}{b}+\frac{(v-v_0)^2-y^2}{b^2}\right)
      -\delta'\frac{\sinh(\pi y/(2b))}{\sinh(\pi h_0/(2b))}
                    \cos\!\frac{\pi(v-v_0)}{2b}.
\]
逐边比较即可。中心线因此有 \(F\le-c''y\) 于 \(0\le y\le h_0\)，其余竖段直接用 Z5 的一致版本。折点零无竖段。次调和性同 [L9 末段](../physical-peakturn302/Negative.md)，用全根组实部最大值，不需逐根延拓穿过碰撞。合并各段再用 Z4，\(\xi=0,x_n\) 分别给热权与计数，即得 Z1。
