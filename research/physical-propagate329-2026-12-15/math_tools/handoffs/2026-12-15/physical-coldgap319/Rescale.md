# 真实换时谱在伸长空间时的一阶斜率

2026-12-31。此处的斜率是 **长边作空间** 时的 \(d_i=\partial_Y\mu_i(Y)\)。它与短边作空间时 \(\partial_x\lambda_j(x)\) 是两种读数。在 [#318](../physical-peaklaw318/Turn.md) 和 [移动短边](../physical-peaklaw318/Vary.md) 的同一列上，前者在去平台热权下趋于 \(1/m\)。在非零纵动量上和离开极小中心窗后，偏差是 \(T^{-1/2}\) 量级的上界，在中等偏差范围有高斯尾。无需首根单重，也无需 \(\Gamma=0\)。

## 一　定量结论

沿 [#277 A277.1–9](../physical-peakrelay277/README.md) 与 [#302 (13)](../physical-peakturn302/Heat.md)，先固定充分大的 \(m\)，再取晚层下穿峰。记
\[
 Z(Y,x)=\sum_j e^{Y\lambda_j(x)}=\sum_i e^{x\mu_i(Y)},\quad
 A(x)=\max_j\lambda_j(x),\quad a=A(1)\to a_*=1/m,\quad
 h=X+O(1),\quad aT=\log h+O_m(1).
\]
长边 \(Y=\tau T\)，\(R_i=2\pi k_i/(Y\sqrt T),\ V_i=\mu_i/T\)。同一根只随 \(Y\) 作局部变化，保留真实平移整数及其重数。碰撞点在每个平移角色内取全部解析实支的一阶导数多重集。这里不需要在两种时间的谱之间配对。

固定 \(1\le\tau\le M\)，允许 \(\tau\) 随层变化。存在固定 \(\epsilon,c,C>0\)，对于 \(|x-1|\le\epsilon\)，令
\[
 d\omega_i=\exp(x\mu_i(Y)-Y A(x)),\qquad
 \mathcal A=\{i:k_i\ne0\ \text{或}\ |\mu_i(Y)|>e^{-c_0 T}\},
 \qquad c_0>0\ \text{充分小且固定}.
\]
则对所有 \(t\ge0\)，
\[
 \boxed{\quad
  \sum_{i\in\mathcal A}d\omega_i\,
       \mathbf1_{\{\sqrt T|x d_i-A(x)|>t\}}
       \le C\exp[-c\min(t^2,t\sqrt T)] .\quad}                    \tag{1}
\]
若 \(Y\ge(1+d)T\)，任给固定 \(d>0\)，可缩小 \(\epsilon,c\) 后对全体副本成立。这里 \(d\omega_i\) 是质量，不能把其总量预先当一。固定 \(x\) 略大于一时，归一后的平台可很大。

以下恢复 \(x=1\)。由 [#313 E1](../physical-plateau313/Exponential.md)，在 \(T\le Y\le(1+d_0)T\) 取至多 \(\lfloor h\rfloor\)、至少 \(h(1-e^{-\sigma T})\) 份全零且 \(|\mu|\le e^{-\sigma T}\) 的核心，\(d_0,\sigma>0\) 充分小。更远处取空核心。记余部为 \(I\)，总权按 \(e^{aY}\) 归一。除指定小中心窗后即有 (1)。计入中心窗时，对任意固定 \(p>0\)，
\[
 e^{-aY}\sum_{i\in I} e^{\mu_i}|d_i-a|^p
       \le C_p(T^{-p/2}+T^{-1/2}),\qquad
 e^{-aY}\sum_{i\notin I}e^{\mu_i}|d_i|^2\le C T^{-1/2}.          \tag{2}
\]
第二式允许在指数窄窗内部任意选核心。两式涉及小中心窗时另用 [PlateGap387 Z1](../physical-peaklaw318/Central.md)，该引理沿用同史普通正谱，[独核](Audit.md) 见 Z3–7 处。(1) 自身不依赖 Z1。

因此，沿 移动短边 的同一子列，若 \(\tau\to\tau_0\in[1,M]\)、\(he^{-aY}\to H_0\)，则按原一时热概率
\[
 \boxed{\quad
 \mathcal L(R,V,d)\ \Rightarrow \frac{H_0\,\delta_{(0,0,0)}+\nu_{\tau_0}(dR,dV)\,\delta_{a_*}(dd)}
 {H_0+\operatorname{Tr}e^{-\tau_0\Gamma}} .\quad}                 \tag{3}
\]
在原峰 \(H_0=\operatorname{Tr}e^{-\Gamma}\)。在固定 \(\tau_0>1\) 时 \(H_0=0\)。这也区分了 \(V=0\) 处可能重叠的两类质量。有限实偏置 \(e^{wV}\) 按同一权重倾斜 (3) 即可，由更大实偏置的一致积分界得出。这里的 \(d_i\) 是从真实热指数在相邻长边的变化得到的数。它不提供群速度 \(dE/dP\)。

## 二　两处近零子空间可以同时选取

令 \(N=\lceil T\rceil\)。在 [#313 U3](../physical-plateau313/Return.md) 取模数一，得到辅助算子 \(B_S\)，实轴正紧，非零特征值正是 \(e^{\mu_i(S)/N}\)。在 \(|S/T-1|\) 的固定小邻域内
\[
        \|B_S\|+T\|\partial_S B_S\|+T^2\|\partial_S^2 B_S\|\le C.  \tag{4}
\]
在 \(S\asymp T\) 的任意实中心也有相应局部版本。需要读 \(k_i\) 时，用 [#308 Transfer §3](../physical-rootmarks308/Transfer.md) 的有限平移群各行。按 [#313 Inner §1](../physical-plateau313/Inner.md)，在非零特征值 \(b_i=e^{\mu_i/N}\) 的空间上对 \(B_Y'\) 作厄米压缩，可取正交基使
\[
             \langle f_i,B_Y' f_i\rangle=b_i d_i/N .
\]
各角色合并后的导数多重集恰为总行的多重集，因实谱在整段一致，固定非零碰撞簇取一阶差商即可。任意有限能窗可先外扩再取模数分离真整数。[Transfer (6)](../physical-rootmarks308/Transfer.md) 在长边取左端 \(Y/2\)，给
\[
                 |d_i|\le C(1+|\mu_i|/T).                         \tag{5}
\]
所以不需要给无穷谱同时选一个无混叠的模数。

**双点选择。** 存在 \(d_1,\beta>0\)。任意 \(S_0,S_1\in[(1-d_1)T,(1+d_1)T]\) 可在同一个 (4) 上取等秩正交投影 \(P_0,P_1\)，使
\[
 \begin{split}
 h(1-e^{-\beta T})\le\operatorname{rank}P_j\le h,\qquad
 \|(B_{S_j}-1)P_j\|\le e^{-\beta T},\\
                  \|P_0-P_1\|\le C|S_1-S_0|/T.                   \tag{6}
 \end{split}
\]
这比逐点引用 E1 多最后一项。直接回到 E3–8 的构造。两点在同一参数段 \(1\le z\le3\)，\(z=(S/T-1+2d_1)/d_1\)。E7–8 给从同一空间 \(E\) 出发的多项式映射
\(U(z)f=f+\sum_{j=1}^K z^j y_j(f)\)，各 \(y_j\perp E\)，\(\|y_j\|\le8^{-j}\)。故最小伸长至少一，\(\|U'(z)\|\le C\)。在 E8 末步同时取两条 \(J F(z_l)U(z_l)f=0\) 的核，余维至多 \(2\operatorname{rank}J\)，仍为 \(O(he^{-cT})\)。必要时把源空间截到 \(\lfloor h\rfloor\)。在该同一子空间上取两个像投影，E8 给第一行。用同一 \(f\) 的两个像互相逼近，得 \(\|(1-P_1)P_0\|,\|(1-P_0)P_1\|\le C|z_1-z_0|\)，即 (6)。这里只比较辅助谱空间，未识别原场在不同格子上的本征向量。

## 三　先扣近零子空间，再逐份用凸性

固定较大 \(D\)。先限 \(-DT\le\mu_i\le CT\)，上端由 #310 L1。取 \(S_0=Y,\ S_1=Y+u,\ |u|\le c_1T\)，缩小 \(c_1\)，先设 \(Y\le(1+d_1/2)T\)。对 \(|\mu_i|>e^{-c_0T}\) 取 \(0<c_0<\beta/3\)，则
\[
       \|P_0 f_i\|\le e^{-\beta T}/|b_i-1|\le e^{-\beta T/2}.
\]
设 \(g_i=(1-P_1)f_i,\ \delta_i=\|P_1 f_i\|\le C|u|/T+e^{-\beta T/2}\)。\(\|g_i\|^2\ge1/2\)。在 \(B=B_{Y+u}\) 下，\(BP_1=P_1+O(e^{-\beta T})\)，故
\[
 \frac{\langle g_i,B g_i\rangle}{\|g_i\|^2}
 =\langle f_i,B f_i\rangle+O(\delta_i^2+e^{-\beta T})
 =b_i+u b_i d_i/N+O_D(u^2/T^2+e^{-\beta T}).
\]
误差是二阶的，直接用两向量距离只能给一阶。因 \(b_i\) 有固定正下界，\(xN\ge1\)，对 \(t^{xN}\) 用 Jensen，再对上式取对数，得到
\[
 \langle g_i,B^{xN} g_i\rangle\ge
 \tfrac12\exp\{x\mu_i+u x d_i-C_Du^2/T-O_D(Te^{-\beta T})\}.
\]
投影后的向量满足 \(\sum |g_i\rangle\langle g_i|\preceq1-P_1\)，无需把它们当正交基。另一方面
\[
 \begin{split}
 \operatorname{Tr}((1-P_1)B^{xN})
 &\le Z(Y+u,x)-h+O(he^{-\beta' T})\\
 &\le C e^{(Y+u)A(x)} .
 \end{split}                                                       \tag{7}
\]
第一行对 \(P_1\) 的正交基用同一个凸性下估。第二行用 [#318 (3)](../physical-peaklaw318/Turn.md)，由 \(A(x)\) 一致 Lipschitz 和 \(h\asymp_m e^{aT}\)，先缩小 \(\epsilon,c_1\) 使平台误差可吸收。若 \(Y\ge (1+d_1/2)T\)，两点均可令 \(P_j=0\)，因为此时 \(h\le C e^{(Y+u)A(x)}\)。同理可用任一给定 \(d>0\) 代替 \(d_1/2\) 处理远段。

对 \(k_i\ne0\)，包括 \(|\mu_i|\le e^{-c_0 T}\) 的部分，另在纵向非平凡余类行的直和上作 (4)，全用 \(P_j=0\)。从 E1 得到 \(Z(Y+u,x)\) 的非平凡行之和至多为 (7) 的右端，因为 E1 的全零核心均在平凡行。各行范数和导数上端一致，取模数分离中心有限窗内整数即可。两次估得
\[
 \sum_{i\in\mathcal A,\ \mu_i\ge-DT}
    d\omega_i\, e^{u(xd_i-A(x))}\le C_D e^{C_D u^2/T},
                       \qquad |u|\le c_1T .                       \tag{8}
\]
对 \(\mu_i<-DT\) 的热尾用 (5)，再缩小 \(c_1\) 后，
\(x\mu_i+u(xd_i-A(x))\le x\mu_i/2-cD T\)。半时总迹至多 \(e^{C T}\)，先取 \(D\) 充分大即可将此尾加入 (8)。对两侧分别用指数 Markov，取 \(|u|=\min(c_1T,t\sqrt T/(2C_D))\)，得 (1)。

## 四　中心窗内的斜率

把 \(c_0\) 再缩到比 E1 的指数小。记 \(Q\) 为 \(|\mu_i|\le e^{-c_0T}\) 的总行谱投影，\(T\le Y\le(1+d_1/2)T\)。由 Z1 的固定宽窗计重
\[
     \operatorname{rank} Q\le h+C e^{aY}/\sqrt T .                 \tag{9}
\]
因此 (1) 与 (5) 已给 (2) 第一式。为证明第二式，要控制 \(Q\) 内真正导数，不能把平台直接设成不动。

在 (6) 中令 \(S_0=Y,\ S_1=Y+T e^{-\beta T/3}\)。由 (6) 有
\[
 \|P_0(B_{S_1}-1)P_0\|\le C(e^{-\beta T}+\|P_1-P_0\|^2).
\]
这是按 \(P_1\) 和补空间分块的二次型估计，交叉项含 \(e^{-\beta T}\)。用 (4) 差商得 \(\|P_0 T B_Y'P_0\|\le C e^{-\beta T/3}\)。同时 \(\|(1-Q)P_0\|\le e^{-\beta T/2}\)，因为 \(Q\) 外的 \(|b_i-1|\ge c e^{-c_0T}/T\)，辅助零根也满足。故 \(Q\) 中投到 \(QP_0\) 像上的正交投影 \(P\) 仍有原秩，与 \(P_0\) 的范数差为 \(O(e^{-\beta T/2})\)，可用 \(QP_0(P_0QP_0)^{-1}P_0Q\) 其中逆取在原投影的像空间上，直接核查。记 \(C_*=T B_Y'\)。在 \(Q=P+(Q-P)\) 上分块，用 (4)、(6)、(9) 得
\[
  \|QC_*Q\|_{\rm HS}^2
      \le C h e^{-cT}+C\operatorname{rank}(Q-P)
      \le C h e^{-c'T}+C e^{aY}/\sqrt T .
\]
取前面按特征空间对角化的基，读对角平方和，\(d_i=(N/T)b_i^{-1}\langle f_i,C_* f_i\rangle\)。这给整个中心窗上的 (2) 第二式。取 \(d_0=d_1/2\)，远段直接用 (1)。由 (2) 和 移动短边 的余律取极限即得 (3)。

在此证明里 (4) 与 (6) 只把真实标量谱装入共同空间，未在原场引入连续旋转、斜层自伴或跨轴的单根同一性。原四维各向同性纯基本表示 \(SU(2)\) Wilson，时间键、全 Gauss 迹、真实平移、整数重数、通量、实际四体积共同减法及指定支撑相均沿上游。每批先定有限物理布局、误差、相容分母和偶步，在固定前缀加细扩盒，最后在同史实表上求导和取晚层。没有验证普通 S1，没有排除 A277.4，也没有证明 \(R\) 有正方差。
