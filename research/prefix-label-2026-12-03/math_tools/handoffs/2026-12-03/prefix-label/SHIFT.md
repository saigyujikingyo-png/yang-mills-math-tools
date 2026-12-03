# 单个预定的随机平移也保留全部正隙判别力

与 [主控位移稿](../strip-gram/ONE_SHIFT.md) 的事件在同一普通原圆上比较。先固定 q，逐布局取原格细化和扩盒，再增大 q。保留该稿的全部源、旋转、支撑相条件及真实两张相对片。下文只改事件，完全不动源和总分母。

## 1　有界事件和原符号

沿第一轴把 R 取整为格平移 U，\(T=R\cot(2\pi/q),\ \epsilon=R/\sqrt T,\ k=\lfloor s/\epsilon\rfloor\)，其中 \(s>0\) 预定。以 i 同时标记源和实虚分量，吸收正权的平方根。令 \(m_i=E[F_i\mid\zeta]\)，\(D=\sum_i E m_i^2\)，密度 \(p_i=m_i^2/D\) 对共同截面律乘计数测度。所有 \(0\le w_i\le1\) 的事件行是
\[
 \mathcal B(w)=\frac1D\sum_i E[(w_i-U^{-k} w_i)(\Theta F_i) F_i]
       =\sum_i E[w_i(p_i-U^k p_i)],\qquad
 V=\sup_w\mathcal B(w)=\tfrac12\|p-U^k p\|_1.                  \tag{1}
\]
先给定两片，再用两开臂条件独立和反射识别乘积。虚部先取实随机变量，再反射这个实变量。第二项只平移事件即可。任意随机标签抽样须乘回抽取概率的倒数。若只保留标签集 I，则该部分至多 \(\sum_{i\in I}E p_i\)。最小非零动量的单独比值 \(1/\pi\) 仍乘该模真实权重。

独立核对上游 (20)–(23) 得 \(V\) 的上极限至多 \(g_\Delta(s)=\sqrt{1-e^{-\Delta s^2}}\)，且 \(\Delta>0\) 时 V 下极限严格正。上端来自平方差 Cauchy 和固定倍位移 Gram。下端中在每个样本取 \(2n+1\) 个点各自的较小号，至少 \(n+1\) 个同号。选中的点间极限间隔至少 \(s/(2n)\)，插值只用事先固定的极限网格。以 1 和该符号合并两个端点，目标是 \(X_0-X_{2k}\)。对每种确定选择在原 Gram 下算误差，再对全部 \(2\binom{2n+1}{n+1}\) 种付平方和。若 l=n+1，余项平方随 n 增长的相邻比为
\[
 \frac{(2n+3)(2n+2)}{(n+2)(n+1)}
      \frac{(2n+3)\Delta s^2}{(n+2)^2}\ \longrightarrow0 .
\]
左端趋于严格正的 \(\sqrt{2(1-e^{-2\Delta s^2})}\)。先选一个有限 n，再沿原两极限，足够排除 V 的零子列。逐点选符号后只付单个确定残差会破坏这一步。

## 2　固定长度的随机平移

对任意事先给定的 \(\lambda>0\)，令
\[
 A=2I-U-U^{-1},\quad K_\lambda=(I+\lambda^2 A/\epsilon^2)^{-1},\quad
 V_\lambda=\sup_{0\le w_i\le1}\mathcal B(K_\lambda w)
       =\tfrac12\|K_\lambda(p-U^kp)\|_1 .
\]
K 是对称的概率平均。取 \(t=\lambda^2/\epsilon^2\)，以 \(1/(1+2t)\) 的概率停，否则向两侧等概率走一步并重复。也可直接在整数轴上抽取
\[
 \Pr(J=j)=\frac{1-r}{1+r}r^{|j|},\qquad
 r=\frac{2t}{1+2t+\sqrt{1+4t}},\qquad E|J|=\frac{2t}{\sqrt{1+4t}} .
\]
将 j 按原空间周期回绕，有限算子相等由 \((1+2t)K_j-tK_{j-1}-tK_{j+1}=\mathbf1_{j=0}\) 得到。故只要在原圆上读
\[
               (U^J w_i-U^{J-k}w_i)(\Theta F_i)F_i                 \tag{2}
\]
并用 (1) 的总分母。两次事件共用 J，独立于场。宏观尺度为 \(\lambda\sqrt T\)。没有改裸作用、反射分离距离或共轭标签。

**等价定理。** 固定任意 \(s,\lambda>0\)，仍有
\[
 \boxed{\Delta>0\quad\Longleftrightarrow\quad
       \liminf V_\lambda>0 .}                                      \tag{3}
\]
方向之一由 \(V_\lambda\le V\) 即得。反向在有限格上对任意 \(0<\tau\le\lambda\) 记 \(c_1=\sum_i E[m_i U m_i]/D\)。一次平移的总变差至多 \(\sqrt{2(1-c_1)}\)。用三角不等式与 \(\tau\) 核的平均步数，得
\[
 V\le V_\tau+2(\tau/\epsilon)\sqrt{2(1-c_1)} .
\]
又有**精确**恒等式
\[
 K_\tau=\frac{\lambda^2}{\tau^2}K_\lambda+
            (1-\lambda^2/\tau^2)K_\tau K_\lambda .
\]
所以
\[
 V\le(2\lambda^2/\tau^2-1)V_\lambda+
                  2(\tau/\epsilon)\sqrt{2(1-c_1)} .                \tag{4}
\]
固定 R 的一步角读数给 \(2(1-c_1)/\epsilon^2\to\Delta\)。若 \(\liminf V>0\)，先选小而固定的 \(\tau\) 即可。这里没有让实际测量的 \(\lambda\) 随精度降到零。底层 w 可读整张截面，发生卷积的只有它的平移坐标。

## 3　带上限的反演

另有一个在信号接近满量时更紧的正向常数。令 \(\kappa=1-e^{-s/(2\lambda)}\)。则
\[
 \boxed{\limsup V_\lambda\le\kappa\sqrt{1-\exp[-\Delta(s/\kappa)^2]},
 \qquad
 \Delta\ \ge-\frac{\kappa^2}{s^2}\log(1-\eta^2/\kappa^2)}
                                                                    \tag{5}
\]
右式用同一无界子列上的下端 \(0<\eta<\kappa\)。

证明先在整数轴上比较 J 和 J+k 的质量，公共部分抵消。余量在 \(j<k/2\) 上为 \(d_j=\Pr(J=j)-\Pr(J=j-k)\)，另一半由 \(j\mapsto k-j\) 给出。总正部 \(\kappa_q=\sum d_j\) 满足 \(\sum d_j(k-2j)=k\)。因此
\[
 V_\lambda\le\sum_{j<k/2} d_j\operatorname{TV}(p,U^{k-2j}p).
\]
回绕只会使此运输上端更宽。在 \(\epsilon j\) 坐标，核趋于尺度 \(\lambda\) 的双指数律，故 \(\kappa_q\to\kappa\)。指数尾一致可积。对紧集上的 \(\epsilon(k-2j)\)，上游固定倍位移 Gram 极限一致，任一反例子列都能再取位移收敛的子列。于是可在右侧用 \(g_\Delta(\epsilon(k-2j))\) 取上界。函数 \(g_\Delta(x)\) 在 \(x\ge0\) 递增凹。对 \(v=\Delta x^2>0\)，二阶导数符号为 \(1-2v-v/(e^v-1)<0\)，在 \(v<1/2\) 用 \(1-e^{-v}\le v\) 即见。对归一余量用 Jensen 得 (5)。当 \(\Delta=0\) 直接取零。此上端不宣称可以取等。

若预先只允许一把事件、一个截断支撑或有限谐波字典，只保留正向。下一页给出[有隙自由场中的受限失效](BLIND.md)。反向等价没有支付 Wilson 事件的实际下端。
