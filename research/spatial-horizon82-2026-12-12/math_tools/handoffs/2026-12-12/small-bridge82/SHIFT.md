# 不移动实际时间端点的平坦化

沿用 [GAUSS](GAUSS.md) 的势 \(U\) 和 [ORBIT](ORBIT.md) 的空间、时长范围。令 \(\tau=nh\)，取
\[
         B=\lceil\tau h^{-1/3}\rceil,\qquad d=\tau/B.
\]
则 \(h^{1/3}/2\le d\le h^{1/3}\)。取站点规变与中心平移的复合 \(\mathcal O X=g\cdot(\zeta X)\)。它在实际矩阵环境中是一个**固定正交变换**。给任意序列 \(X_j\in\mathcal X\)，满足 \(X_{j+n}=\mathcal O X_j\) 及 \(W(X_{j+1},X_j)\le P_1\)。以 \(X(t)=X_{\lfloor t/h\rfloor}\) 延长到整条实线。对同样扭转的平方可积表函数 \(Z\)，记
\[
   \mathcal K_l(Z)=\int_0^\tau \frac{|Z(t+l)-Z(t)|^2}{2l^2}\,dt .
\]
则任一给定序列都有
\[
 \boxed{\quad
       \mathcal K_d(X)+\int_0^\tau U(X(t))\,dt
             \ \ge\ \mathcal I_\zeta(\tau)-O_*(h^{2/3}).
 \quad}                                                             \tag{U13}
\]
只在一份分支内取近似平坦表时，右边可用该分支的 \(\mathcal I_{A,\zeta}\)。

## 1　先消去与最近平坦表的差

逐个格时刻取一份最近平坦表 \(Y_j\)，并以同样的 \(\mathcal O\) 扭转延长，定义阶梯函数 \(Y(t)\)。由 \(S(X_j)\le 2h^2 P_1\) 及 [CLOSE (1462)](../small-shape80/CLOSE.md)，
\(\eta(X_j)\le P_*\sqrt h\)。相邻实际表相距至多 \(P_* h\)，故相邻最近表也相距至多 \(P_*\sqrt h\)。由 [FIELD (1458)](../small-shape80/FIELD.md) 的分支间隔，最近表的轨道全在同一被 \(\zeta\) 保持的分支。若有多份最近表，任取一份即可。

取 \(\theta=9/4\)。由 \(F\) 对弦长的 Lipschitz 界、\(|X-Y|\le\eta(X)\) 和四次势，逐时有
\[
 U(X)\ge D(Y)+\frac{\theta}{2d^2}|X-Y|^2-O_*(h^{2/3}).
\]
确实令 \(\eta(X)=h^{2/3}u\)。将右边移到左边再除以 \(h^{2/3}\)，下端为
\(c_0 u^4/V-C u^2-C\sqrt N u\)，其最小值的绝对值至多 \(P_*\)。

在一周期的实环境 \(L^2\) 空间上，\(S Z=Z(\cdot+d)\) 为正交算子，因延长条件正交。记 \(\mathcal L=2I-S-S^*\)。用平方配方，即使向整个线性空间放开 \(X\)，也有
\[
 \begin{split}
 \mathcal K_d(X)+\frac{\theta}{2d^2}\|X-Y\|^2
    &\ge \frac1{2d^2}
         \langle Y,\theta\mathcal L(\theta I+\mathcal L)^{-1}Y\rangle\\
    &=\sum_{p\ge1}\alpha_p\,\mathcal K_{pd}(Y),\\
 \alpha_p&=\frac{(1-q)^3}{1+q}\,p^2 q^{p-1},\qquad q=\tfrac14,\qquad
                         \sum_{p\ge1}\alpha_p=1 .
 \end{split}                                                        \tag{U14}
\]
第一行的无约束极小点为 \(\theta(\theta I+\mathcal L)^{-1}Y\)。第二行用
\[
 2+\theta=q+q^{-1},\qquad
 (\theta I+\mathcal L)^{-1}
       =\frac{q}{1-q^2}\sum_{k\in\mathbb Z} q^{|k|} S^k .
\]
级数按算子范数绝对收敛，直接相乘可验。取
\(\theta I-\theta^2(\theta I+\mathcal L)^{-1}\) 的各阶系数即可。每个权都非负。直接将每个 \(X_j\) 在动能内换成 \(Y_j\)，会额外出现一次差的交叉项，(U14) 避免了这项估计。

## 2　每种跳长都只绕一周

令 \(P=\lceil 20(1+|\log h|)\rceil\)，(U14) 中 \(p>P\) 的总权为 \(O(h^{10})\)。\(B/P^2\to\infty\)。对 \(2\le p\le P\)，取
\[
      J_p=\lceil B/p\rceil,\qquad r_p=pJ_p-B,\qquad
      \sigma_p=\frac{(p-1)r_p}{B}.
\]
使用 \(J_p-r_p\) 个长度 \(pd\) 和 \(r_p\) 个长度 \((p-1)d\)，按任一固定顺序恰铺一周。因 \(r_p<p\ll J_p\)，两类计数均非负。\(p=1\) 用 \(B\) 个 \(d\)，\(\sigma_1=0\)。这些时间长度比至多二，适合 (U5)。

给定一个如此划分，先任取起点 \(s\in[0,\tau)\)。在各节点 \(s+t\) 取 \(Y(s+t)\) 的规商，末点规商恰为首点经 \(\zeta\) 的平移。对任一长度 \(l\) 的边，有
\[
 \begin{split}
  |Y(t+l)-Y(t)|&\le P_*(\sqrt h+l+h)\le P_*l,\\
 \rho([Y(t+l)],[Y(t)])^2&\le d_E(Y(t+l),Y(t))^2\\
                  &\le |Y(t+l)-Y(t)|^2+P_* l^4 .
 \end{split}
\]
第一行只用了最近表误差和逐步真实电价，第二行由 [SPEED (1480)](../small-shape81/SPEED.md) 及小弦的四阶误差。每边除 \(2l\) 后全周总误差至多 \(P_*(pd)^2\)。由 (U5)，实际弦长的动能加节点势梯形和至少为 \(\mathcal I_{A,\zeta}(\tau)-O_*(h^{2/3})\)，对全部 \(p\le P\) 一致。

对 \(s\) 在一周作均匀平均，每段的动能变成 \(l\mathcal K_l(Y)/\tau\)。每份节点势的平均为 \(\tau^{-1}\int D(Y)\)，梯形系数和为 \(\tau\)。于是
\[
 \begin{split}
 E_1&=\mathcal K_d(Y),\\
 E_p&=(1-\sigma_p)\mathcal K_{pd}(Y)
            +\sigma_p\mathcal K_{(p-1)d}(Y)\qquad(p\ge2),\\
 E_p+\int_0^\tau D(Y(t))dt
     &\ge \mathcal I_{A,\zeta}(\tau)-O_*(h^{2/3})\qquad(1\le p\le P).
 \end{split}                                                        \tag{U15}
\]
若直接用单一 \(pd\) 作步长而忽略整除性，可能绕多周并把标号改为 \(\zeta\) 的幂。这里始终是原标号。

## 3　恢复正权

设 \(\sigma_{P+1}=0,\ c_{P+1}=0\)，从 \(p=P\) 向下定义
\[
     c_p=\frac{\alpha_p-\sigma_{p+1}c_{p+1}}{1-\sigma_p}.
\]
因 \(\max_{p\le P}\sigma_p\le P^2/B=o(1)\)，且
\(\alpha_{p+1}/\alpha_p=(1+1/p)^2/4\le1\)，逐次得
\(0<c_p\le2\alpha_p\)。代回即有
\[
 \sum_{p=1}^P c_p E_p=\sum_{p=1}^P \alpha_p\mathcal K_{pd}(Y),
       \qquad \sum_{p=1}^P c_p=\sum_{p=1}^P\alpha_p=1-O(h^{10}).     \tag{U16}
\]
用 (U15) 逐个相加，\(D\ge0\)，且 \(\mathcal I_{A,\zeta}(\tau)\le P_*\)，所以丢弃尾部的损失至多 \(O_*(h^{10})\)。结合 (U14) 和 §1 的逐时估计得 (U13)。
