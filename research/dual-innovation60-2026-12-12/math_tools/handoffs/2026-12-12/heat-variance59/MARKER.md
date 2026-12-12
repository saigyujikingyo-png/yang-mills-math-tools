# 一个真实切口标记表近似全部热响应

沿用 [BLOCK (1)–(4)](../coherent-tube/BLOCK.md) 的同一有限圆、内臂有界中心源及向外扩张的两道切口。令 \(b\ge1\)，两带不交。写
\[
 \Delta_i=C_i-C_{i+1},\quad D=\sum_{i=0}^{b-1}\Delta_i=C_0-C_b,
 \qquad F=b^{-1}\sum_{i<b}h_i,\qquad V=E|F|^2\ge C_b.
\]
所有条件期望均在真实四维 Wilson 律及独立辅助变量上计算。时间 \(t\) 表示整格独立群热观测 \(Y_t\) 的噪声时间，生成元 \(\Delta/2\)。所有结论对实表的任意线性组合成立，复表可作实化处理。

## 1　单一联合标记

给 \(1\le r\le b\)，将 \(0,\ldots,b-1\) 顺次切成长度至多 \(r\) 的 \(\lceil b/r\rceil\) 段。每个奇数段取中点，偶数段以公平硬币取两个中心之一，独立于原场和各噪声。记所取位置为 \(m\)，所在段长度为 \(l_m\)。在每个被选位置只保留
\[
        G_m=\sqrt\beta (X_m+Y_m^{\rm next})+\xi_m
\]
的共同顶点框架轨道。这里 \(Y_m^{\rm next}\) 是用原时间键搬回的下一片，\(\xi_m\) 是独立实标准高斯。记 \(J\) 为中心选择和这些轨道的整张表。给定原场 \(q\)，其分布规范不变，且与附加热观测独立。不同物理源使用同一个 \(J\)。下式对每个源都成立，
\[
 \boxed{\quad E\operatorname{Var}(F\mid J)
         \le E\left|F-\frac1b\sum_m l_m H_m\right|^2
         \le \frac{r^2}{4b^2}D,\qquad
      I(J;q)\le C_G\lceil b/r\rceil L^3\log(1+C_G\beta).\quad}      \tag{44}
\]
\(H_m=E[f_m\mid G_m]\) 可选为共同框架不变函数，故确是 \(J\) 的读数。这个标记在少数实际相邻双切口上构成，不需要额外选择某个热频率、预测方向或热终点。

**证明。** 同时在全部位置抽独立中介噪声，设
\[
    P_i=H_i-f_{i+1},\qquad Q_i=f_i-H_i,\qquad
    D_i=E\operatorname{Var}_{\xi_i}H_i .
\]
不同位置的 \(P_i,Q_i\) 相互正交。事实上给定 \(X_{i+1}\) 及其外弧、以后各中介噪声，\(H_i,f_i\) 的条件均值都是 \(f_{i+1}\)。同一位置也有
\(\langle P_i,Q_i\rangle=T_i-T_i-C_{i+1}+C_{i+1}=0\)。故
\[
     p_i=\|P_i\|^2=T_i-C_{i+1},\qquad
     q_i=\|Q_i\|^2=C_i-T_i,\quad p_i+q_i=\Delta_i,\qquad
     D_i\le p_i q_i/\Delta_i .                                      \tag{45}
\]
分母为零时右端取零。最后一式是 BLOCK (2) 在最后一步之前的精度。

先将 \(bF\) 换成 \(\sum H_i\)。在一段长度 \(l\) 内用相对位置 \(0,\ldots,l-1\)，令
\(a_i=i+1-l{\bf1}_{m\le i}\)，\(a_{-1}=0\)。则
\[
         \sum_{i=0}^{l-1}H_i-l H_m
                    =\sum_{i=0}^{l-1}(a_i P_i+a_{i-1}Q_i).
\]
这是把 \(H_i=P_i+f_{i+1}\)、\(f_i-f_{i+1}=P_i+Q_i\) 依次展开，相邻段之间的右端也正交。因此各位置交给平方误差的贡献恰为 \(a_i^2p_i+a_{i-1}^2q_i\)。

换回真实 \(bF=\sum h_i\) 后，必须另计噪声差。给定原场，各 \(H_i-h_i\) 独立且中心，故对任意固定选择，平方误差改变的量逐项为
\[
                  (2l{\bf1}_{m=i}-1)D_i .
\]
非中心位置的这部分非正。若 \(l=2s+1\)，则 \(|a_i|,|a_{i-1}|\le s\)，在中心使用 \(D_i\le\Delta_i/4\)。于是每个位置费用至多
\([s^2+(2l-1)/4]\Delta_i=l^2\Delta_i/4\)。

若 \(l=2s\)，在两个可能中心之外同样有 \(|a_i|,|a_{i-1}|\le s\)。在左中心 \(i=s-1\)，两种选择的 \(a_i^2,a_{i-1}^2\) 均为 \(s^2,(s-1)^2\)，平均噪声差为 \((2s-1)D_i\)。令 \(x=p_i/\Delta_i\)，由 (45) 得总费用除以 \(\Delta_i\) 后至多
\[
          s^2 x+(s-1)^2(1-x)+(2s-1)x(1-x)
                          =s^2-(2s-1)(1-x)^2\le s^2.
\]
右中心将 \(p_i,q_i\) 交换即可。这样无需强行在偶数段固定一个中心。对所有位置求和再除 \(b^2\) 得 (44) 的误差界。也可固定奇数段长，末段为偶数时拆成两个奇数段，这样无需硬币，标记数至多多一组。

对信息上端，先保留完整高斯中介再取轨道。给定中心选择，所用高斯环境的实维数 \(d\le C_G\lceil b/r\rceil L^3\)，信号总平方长至多 \(C_G d\beta\)。以协方差 \((1+C_G\beta) I_d\) 的中心高斯为共同参考，逐原场计算平移标准高斯的相对熵，取平均得到 \(d\log(1+C_G\beta)/2\) 的上界，必要时增大 \(C_G\)。选择本身与原场独立，取轨道不增加信息量，完成 (44)。

## 2　把整张响应表投到同一个标记上

对任意 \(J-q-Y_t\) 的辅助标记和平方可积 \(F=F(q)\)，记
\[
   m_t=E[F\mid Y_t],\qquad S_t^J=\nabla_y\log p_t(y\mid J),\qquad
   B_t^J(F)=\operatorname{Cov}(S_t^J,F\mid Y_t).
\]
\(p_t(y\mid J)\) 是在全部热观测边上的真实条件密度。有限格正时刻核光滑且有正下界，即使某个标签的原条件律奇异，也可直接对输出微分。对 \(0\le T<T'\le\infty\)，有
\[
 \begin{split}
 \nabla m_t-B_t^J(F)&=
             E[\nabla_y E[F\mid Y_t,J]\mid Y_t],\\
 \int_T^{T'} E\|\nabla m_t-B_t^J(F)\|^2\,dt
     &\le E|E[F\mid Y_T,J]|^2-E|E[F\mid Y_{T'},J]|^2
         \le E\operatorname{Var}(F\mid J).                         \tag{46}
 \end{split}
\]
第一式由对混合后的条件均值求导。第二式先用条件 Jensen，再在每个固定标签下使用 \(-w'=I\)。在零时间或无穷时间以单调极限理解，零时刻输出就是 \(q\)，正无穷时刻只剩标签条件均值。对一般平方可积函数可先在原格上取光滑逼近，再用条件期望收缩。选择 (44) 的标签后，右端至多 \(r^2D/(4b^2)\)。任意输出边、时间或可测事件的删选都可直接施加在 (46) 左端。

令
\[
   \mathcal H_t(J)=E[\operatorname{Cov}(S_t^J\mid Y_t)] .
\]
由于输出边缘的对数导数就是 \(E[S_t^J\mid Y_t]\)，同 [JOINT (25)](JOINT.md) 有
\[
         \int_T^\infty \operatorname{tr}\mathcal H_t(J)\,dt
                            =2 I(J;Y_T).                            \tag{47}
\]
对 \(k\) 维中心表 \(\mathbf F\)，记 \(C_t(y)=\operatorname{Cov}(\mathbf F\mid Y_t=y)\)，\(B_t^J\) 的列为各 \(B_t^J(F_i)\)。条件协方差的 Schur 补逐点给
\[
       B_t^J C_t^\dagger (B_t^J)^*\preceq
                     \operatorname{Cov}(S_t^J\mid Y_t).
\]
所以全表按逐点条件协方差归一后的梯度费用，由 (47) 一次支付。式 (46) 的误差则按实际物理损失矩阵控制，不能在该式左端再插入无界的 \(C_t^\dagger\)。若需要完全以确定范数计费，可用
\(\mathbf F_J=E[\mathbf F\mid J]\) 和
\[
 \begin{split}
  \nabla E[\mathbf F_J\mid Y_t]
           &=\operatorname{Cov}(S_t^J,\mathbf F_J\mid Y_t),\\
 \int_0^\infty E\|\nabla E[F-F_J\mid Y_t]\|^2 dt
           &\le \|F-F_J\|^2\le r^2D/(4b^2).                        \tag{48}
 \end{split}
\]
其中第二式在每个方向成立。全时间积分的首个不等号允许 \(J\) 本身含独立噪声。用 (48) 时，应按 \(\operatorname{Cov}(\mathbf F_J\mid Y_t)\) 对标记响应归一，若该矩阵的最大特征值有共同上端 \(M\)，则未归一化的整表迹至多花 \(2M I(J;Y_T)\)。尚未对所有低谱表证明这个附加上端。

## 3　真实作用给多通道标记的共同费用

对 \(N=L^4\) 采用 [UNIFORM](UNIFORM.md) 的固定 \(0<\alpha<1/3\) 与
\[
 T=\frac{\log N-(2+2\alpha)\log\beta-\log b_R}{4c},
\]
\(b_R>0\) 在每个固定物理周期先固定。为避免混同，此处用 \(r\) 表本页的物理抽样间距，UNIFORM 的壳尺度为 \(\lfloor\beta^\alpha\rfloor\)。当 \(b=O(L)\) 时，由 [JOINT (24)](JOINT.md) 及 (44)，
\[
      I(J;Y_T)\le C_{G,\alpha} b_R
         \left[1+\frac{\beta^{2+6\alpha}\log(1+C_G\beta)}{L}
                         \lceil b/r\rceil\right]+o_R(1).             \tag{49}
\]
例如 \(r=\lceil\beta^5\rceil\le b\) 或 \(r\) 为 \(b\) 的固定正比例时，方括号内的附加项趋零。若选择 \(r=\lceil\beta^5\rceil\) 和 \(b=\lfloor h/a\rfloor\)，(46) 的误差相对于 \(D\) 同时趋零。可直接按空间面积 \(b_R=R^2\) 支付一次联合信息。若取 \(b_R=o(\log R)\)，还可在 [JOINT (29)](JOINT.md) 的假设下排除正比例的确定恢复迹。固定 \(\alpha<1/3\) 的这些热时间也能选稍大的 \(\alpha'<1/3\) 再应用 UNIFORM (21)，直接得到按原协方差归一的收缩。这里保留 (49) 是为了逐项区分物理采样和热壳的费用，避免将非零预算本身当作临界阈值。

## 4　从有限格标记到一个可验充分条件

令 \(t_*\) 是 \(w(t_*)=V/2\) 的首次时间，取一切实标量方向。由 (44)–(46) 的平方根三角，
\[
    \left|\left(\int_0^{t_*}E\|B_t^J(F)\|^2dt\right)^{1/2}
                   -\sqrt{V/2}\right|\le\frac r{2b}\sqrt D .        \tag{50}
\]
若能以同一 \(K\) 对所有候选块证明左端积分本身不超过 \(K D\)，就有
\(C_b\le 2(\sqrt K+r/(2b))^2D\)。这给 [CURVATURE 第 4 节](../grid-innovation/CURVATURE.md) 的同一物理乘积所需的正系数。采用 \(\operatorname{Cov}(S_t^J,\mathbf F_J\mid Y_t)\) 时由 (48) 得同样结论。

式 (47)–(49) 在大噪声端有真实共同预算，未提供半衰期以前的 \(K D\) 上界。尤其 \(I(J;Y_0)\) 本身可以达到 (44) 的体积阶。将这笔上端直接代入 (50) 不产生物理正隙。
