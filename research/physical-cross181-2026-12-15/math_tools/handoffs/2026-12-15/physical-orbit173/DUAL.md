# 固定两份的时空对偶检验

2026-12-17，主控 OR25–42。沿狄拉克 [ZR1–5](../physical-zero173/CURRENT.md)、[ZR53–55](../physical-zero173/LIFT.md)、[ZR70–76](../physical-zero173/FREQUENCY.md)。本页的检验保留频率间相消，只读原单份和公平符号。最后回到同名固定整色的真实 (29)，步数恰为第一次达到单份阈值的 \(m=m_A\)。这里 \(M=V/256\) 为粗胞数，不用 OR2 的字母 \(M\)。

## 1　输入与输出

在 \(4^4\) 胞的周期网上，\(\nabla\) 表示未缩放格差分，\(\omega_\theta=4\sum_i\sin^2(\theta_i/2)\)。记原场 \(Y=\beta S,\ D=\beta^{-1/2}d,\ H=D_\rho^*D\)。独立取硬号上的公平符号 \(b=\sigma_A\)，令
\[
 g=e^{-H}(1+mH)^{-1}b,\quad W=\sqrt m\,Dg,\qquad
 \frac{d}{dt}h(X_t)=\sqrt m\, (Dh\cdot W)(X_t),\quad X_0\sim\rho .
 \tag{OR25}
\]
每个 \(0\le t\le1\)，测向量 \(a(t)=(\sum_{x(i)=x} D_iY\cdot W_i)_x(X_t)\)。其中 \(x(i)\) 按正边起点归胞。以下向量范数为平方和开根，不除胞数。由 ZR5、ZR50–51、ZR74 可用
\[
 T=\int_0^1\nu(X_t)\,dt\ge1+\int_0^1 |a(t)|^2dt,\qquad E_*T\le C .
 \tag{OR26}
\]
星号是按 ZR74 的有界 \(I_\gamma^2/E I_\gamma^2\) 改权。该权的分母有绝对正下端。星号律可由原律以有界代价上控，下面不需要直接测 \(\nu\)。

固定 \(0<\epsilon\le1\)。令 \(P\) 为实正交投影到 \(\omega_\theta\le\epsilon^2\) 所有格动量，**含零动量**。按
\[
 B=\int_0^1(1+|Pa|)\,dt,\quad N=\lceil\epsilon\sqrt m\rceil,\qquad
   \int_{t_{i-1}}^{t_i}(1+|Pa|)\,dt=B/N,\quad
 d_i=t_i-t_{i-1},\quad y_i=\int_{t_{i-1}}^{t_i}Pa(t)\,dt               \tag{OR27}
\]
分 \(N\) 段。允许每条线有自己的网。所有 \(d_i>0\)，每段输入的总变差至多 \(B/N\)。取 \(b_i\in{\rm ran}P,\ b_0=b_{N+1}=0\)，这里下标表示格向量试验，区别于原标量符号。定义
\[
 {\cal R}_\epsilon =
 \max_{(b_i)\ne0}
 \frac{\left|\sum_{i=1}^N\langle b_i,y_i\rangle\right|}
 {m^{-1/2}\sum_{i=0}^N |b_i-b_{i+1}|+
            (\sum_{i=1}^N d_i|\nabla b_i|^2)^{1/2}} .                 \tag{OR28}
\]
端点两跳都必须计入。若只读空间零模，结果**精确**为端点序列
\((Y(X_{t_i})/\sqrt M)_{0\le i\le N}\) 极差的一半。一般情形是实向量的二阶锥规划，只需一套 \(b_i\) 对整个频带同时作证。

对任意 \(D_0\ge0\)，令 \(\delta=\Pr_*\{{\cal R}_\epsilon\le D_0\}\)。有
\[
 \boxed{\quad
 1-\Gamma_m\ \ge\
 \frac{c\delta}{1+D_0^2+\delta^{-1}\epsilon^{-2}}\,
      e^{-C(D_0^2+\delta^{-1}\epsilon^{-2})} - C e^{-cV}.
 \quad}                                                            \tag{OR29}
\]
\(\delta=0\) 时首项按零。特别对任何固定 \(\epsilon>0\)，若 \(1-\Gamma_m\to0\)，则 \({\cal R}_\epsilon\) 在星号律下**依概率趋向无穷**。这要求存在能看整线、可随线选择的相干试验。逐个固定波数的估计未必排除它。

## 2　原时间平方与各时刻峰值的混合代价

令 \(r_\infty\) 是在 \(a=\dot p/\sqrt m+\nabla^*J\) 下
\(\max(\|p\|_\infty,\|J\|_{L^2(dt)})\) 的下确界。允许任意实中心，即 \(\sum p=Y-c\) 不限制 \(c\)，此等式由总导数自动给出。则逐线有
\[
 \boxed{\quad
     {\cal R}_\epsilon\le r_\infty\le
     {\cal R}_\epsilon+ 4\sqrt T/\epsilon .
 \quad}                                                            \tag{OR30}
\]
首先在投影后的低频网格上精确有
\[
 {\cal R}_\epsilon=
 \min_{p_i,J_i}
 \max\left\{\max_{0\le i\le N}|p_i|,\,
                  (\sum_i d_i|J_i|^2)^{1/2}\right\},\qquad
 y_i=\frac{p_i-p_{i-1}}{\sqrt m}+d_i\nabla^*J_i .                  \tag{OR31}
\]
可令各 \(p_i,J_i\) 只读低频。用 \(J_i\) 的加权内积，约束算子的伴随分别是 \((b_i-b_{i+1})/\sqrt m\) 与 \(\nabla b_i\)。最大范数的对偶是二者代价之和。线性像包含全部 \(y\)，例如取 \(J_i=0\) 即可递推。故像单位球是含零于内部的紧对称凸体，支撑超平面给 OR31。零模只有第一项，最佳中心是最大值和最小值的中点。对任意连续时间可行 \(p,J\)，取低频端点值和各段低频流的时间均值，Jensen 给 OR30 左式。

反向用 OR31 极小解。令 \(J\) 的低频部分为分段常数 \(J_i\)，高频用 \(\nabla(\nabla^*\nabla)^\dagger(1-P)a\)，二范至多 \(\sqrt T/\epsilon\)。令 \(p\) 为各端值的线性插值加上
\[
 \sqrt m\left(\int_{t_{i-1}}^{t}Pa(v)\,dv
              -\frac{t-t_{i-1}}{d_i}y_i\right).
 \tag{OR32}
\]
这是连续且绝对连续的。分段微分给原时间等式，修正项逐点至多 \(2\sqrt m B/N\le 4\sqrt T/\epsilon\)。此处 \(\int |J|^2\) 是原 \(dt\) 收费，未把变网换成等距而漏权。实中心可在 OR31 极小值不变下选成网点总作用的凸包内的数，因将所有 \(p_i\) 的同一零频偏移裁到此区间只减其模。

用 [ZR15](../physical-zero173/CURRENT.md) 删去 \(\int Y>A_0 M-\sqrt M\) 的 \(Ce^{-cV}\) 例外。重取最接近 \(\int Y/\sqrt M\) 的允许整数 \(l\)。调整后 \(p\) 的零模是原零模减时间均值再加不超过 \(1/2\) 的常数。因而
\[
 |p|_\infty\le 2{\cal R}_\epsilon+8\sqrt T/\epsilon+1,\qquad
        \int |J|^2\le 2{\cal R}_\epsilon^2+2T/\epsilon^2.
 \tag{OR33}
\]
由此 [ZR75](../physical-zero173/FREQUENCY.md) 中费用
\[
 C_\gamma\le C(1+{\cal R}_\epsilon^2+T/\epsilon^2)
                    \exp\{C({\cal R}_\epsilon^2+T/\epsilon^2)\}.
 \tag{OR34}
\]
选取近似极小解只须在固定实低频基上枚举有理 \(p_0,J_i\)，用线性等式补齐 \(p_i\)，故可测。由 OR26 在所测事件中再舍 \(T>4C/\delta\)，剩余至少 \(\delta/2\) 或 \(\delta\le Ce^{-cV}\)。代 ZR76 即 OR29。OR30 没有说 \(r_\infty\) 同指数带权积分等价，短暂高峰可能被后者放过。

**有界代价所需的量化检验。** 固定 \(\epsilon\)。若 \(1-\Gamma_m\to0\)，任取常数 \(A>0\)，星号律下以趋一概率存在一列低动量 \(b_i\)，使
\[
 \sum_i\langle b_i,y_i\rangle=1,\quad
 \sum_i|b_{i+1}-b_i|\le\sqrt m/A,\quad
                    \sum_i d_i|\nabla b_i|^2\le A^{-2}.
 \tag{OR35}
\]
此处 \(m=m_A\) 随格变。取反时可直接用 OR31 提供全部试验共同的上界。若已知端点序列极差紧，零频项单独只贡献一个紧的误差，故上述必要条件还可限零均值试验。该极差紧性不由 ZR15 推出。

## 3　逐个时间系数取绝对值会损失多少

给出**一列**确定性流线输入，OR30 的右边可统一有界，而 [ZR86](../physical-zero173/LOW.md) 的 \(\mathcal S_\epsilon\) 对每个固定 \(\epsilon>0\) 都发散。这个例子只对照两种充分判据，未断言来自 Wilson 场。

取 \(K=2^j,\ m=K^2\)。向量沿单位零模。在每段 \([j'/K,(j'+1)/K]\) 前一半取 \(\sigma_{j'}=\pm1\)，后一半取 \(-\sigma_{j'}\)。则
\[
 |a|=1,\quad J=0,\quad
   p(t)=\sqrt m\int_0^t a(v)dv,\qquad\|p\|_\infty\le1/2 .
 \tag{OR36}
\]
取 \(T=2\)，作用零模按所给原函数，ZR85 时间参数即 \(u=t\)。所有网格上 \({\cal R}_\epsilon\le1/2\)。写
\[
 C_k=\sum_{j'=0}^{K-1}\sigma_{j'}
      \cos(\pi k(j'+1/2)/K),\qquad
 A_k=-\frac{4\sqrt2}{\pi k}\sin^2\!\frac{\pi k}{4K}\ C_k .          \tag{OR37}
\]
\(A_k\) 为单位零模的时间正弦系数，由分段积分即得。对 \(1\le k\le K\) 有 \(\sqrt m |A_k|/(\pi k)\ge c |C_k|/K\)。

先暂抽独立公平符号。固定 \(0<\epsilon<1\)，取 \(\mathcal I=\{k:\epsilon K/2\le k\le\epsilon K\}\)，忽略有限个小 \(K\)。由几何和余弦矩阵的这些行两两正交，平方长 \(K/2\)，令 \(P_{\mathcal I}\) 是对应行空间正交投影。于是
\[
 \frac2K\sum_{\mathcal I}C_k^2=\sigma^\top P_{\mathcal I}\sigma ,
 \quad E[\sigma^\top P_{\mathcal I}\sigma]=|\mathcal I|,\quad
 {\rm Var}[\sigma^\top P_{\mathcal I}\sigma]\le2|\mathcal I| .         \tag{OR38}
\]
最后一式展开后只余无序异对的平方。又
\(\Pr\{\max_{1\le k<K}|C_k|>3\sqrt{K\log K}\}\le2K^{-8}\)，由各行的指数矩 \(\prod\cosh(\theta c_j)\le e^{\theta^2K/4}\) 得。故沿二幂同时对全部 \(\epsilon=2^{-l},l\ge1\) 最终成立
\[
 \sum_{\mathcal I} C_k^2\ge K|\mathcal I|/4,\qquad
 \sum_{\mathcal I}|C_k|\ge c_\epsilon K^{3/2}/\sqrt{\log K}.             \tag{OR39}
\]
使用二次矩尾的可和性后固定一次符号。也可只强制 \(l\le\tfrac12\log_2 K\)，联合失败率 \(O(K^{-1/2})\) 下按字典序挑选。故对每个固定 \(0<\epsilon\le1\)
\[
          {\cal S}_\epsilon\ge c_\epsilon K/\log K\longrightarrow\infty .
 \tag{OR40}
\]
本例没有遗漏总作用约束，\(\int a=0\) 且 \(|p|\le1/2\)。亦可在等间距的换号点附近将标量向量做光滑过渡，取 \(L^1\) 误差 \(O(K^{-5})\) 且模仍 \(\le1\)。参数 \(u\) 与 \(t\) 的差 \(O(K^{-5})\) 使 ZR85 每个 \(k\le K\) 的时间系数只变 \(O(K^{-4})\)，不影响发散。

## 4　可从单份提取的矩阵检验

允许给每条线选择非负 \(\mu_i,\ \sum_{i=0}^N\mu_i=1\)。先取严格正，端点项 \(\mu=0\) 以极限处理。令 \({\cal L}=\nabla^*\nabla\)，\(B_0p\) 为不除时间长度的向前差。精确有
\[
 \begin{split}
 {\cal H}(\mu)&=m^{-1}B_0{\rm diag}(\mu_i^{-1}) B_0^*
                    +{\rm diag}(d_i){\cal L},\\
 {\cal R}_\epsilon^2
 &\le \sup_{\mu_i>0,\ \sum\mu_i=1}
       \langle y,{\cal H}(\mu)^{-1}y\rangle
      \le 2{\cal R}_\epsilon^2 .                                     \tag{OR41}
 \end{split}
\]
在各动量分别求一个正定三对角逆，**所有动量共用同一 \(\mu\)**。因为对任意 \(b_i\)
\[
 \inf_{\mu_i>0,\ \sum\mu_i=1}\sum_i\frac{|b_i-b_{i+1}|^2}{\mu_i}
                         =\left(\sum_i|b_i-b_{i+1}|\right)^2,           \tag{OR42}
\]
用上确界相互交换，OR28 分母两正项的平方和与和的平方在两倍内。将 OR41 中的总质量改为 \(\sum\mu_i=r\)，空间项改为 \({\rm diag}(d_i){\cal L}/(1-r)\)，再对 \(0<r<1\) 取上确界，得到精确的 \({\cal R}_\epsilon^2\)。这一步也能证明优化是凹最大化。给定 \(r,\mu\) 后逆矩阵的二次型恰为 OR31 约束下
\(\min\{\sum\mu_i|p_i|^2+(1-r)\sum d_i|J_i|^2\}\)，是仿射函数的下包络。故任一可行存储和流给全局上证书，任一正权或对偶试验给下证书。没有使用随机抽若干条曲线的最大值代替整批上界。
