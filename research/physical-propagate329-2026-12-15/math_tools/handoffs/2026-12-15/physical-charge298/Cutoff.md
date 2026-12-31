# 在 \(C_K\sqrt{\log m}\) 截断，尾小于任意固定负幂

沿 [主证明 (S3)–(S13)、(S17)](Smooth.md) 的几何、记号和原律。固定 \(0<\tau_0\le q/(6\beta m)\le T\)，\(\beta\ge1\)。无需比较 \(\beta\) 和 \(\log m\)。对 \(\bar\delta\le1/16\) 的每份 \(\mathcal B\)，存在只依赖于 \(\tau_0,T\) 的常数 \(c,C>0\)，对**每个**整数 \(1\le N\le cm\) 同时有
\[
 \boxed{\quad
 \left(E[\|\hat P_{jk}\|_{\rm op}^2\mid\mathcal B]\right)^{1/2}
 \le \min\left\{1,\left(\frac{C\sqrt N}{1+j+k}\right)^N\right\}.
 \quad}                                                         \tag{T1}
\]
这里 \(\hat P_{jk}=E[\pi_j(Z)\otimes\pi_k(Z')\mid\mathcal O]\)，给完整的 \(\mathcal O\) 后已把两条预留线都固定。\(E[\cdot\mid\mathcal B]\) 只再平均这两条预留线。令
\[
 \mathcal T_r(L)=\sum_{J=1+j+k>L}
              (j+1)^2(k+1)^2 J^r\,\|\hat P_{jk}\|_{\rm op}.
\]
对任意固定 \(K>0,\ r\ge0,\ 1\le p<\infty\)，存在 \(A=A(K,r,p,\tau_0,T)\)，使充分大 \(m\) 时
\[
 \boxed{\quad
 \left(E[\mathcal T_r(A\sqrt{\log m})^p\mid\mathcal B]\right)^{1/p}
                        \le m^{-K}.
 \quad}                                                         \tag{T2}
\]
这直接控制双群密度的 \(C^r\) 反演尾，也控制两只条件边缘乘积、双共轭平均及各自的差，常数可增大。只取边缘时令 \(j\) 或 \(k\) 为零。对边缘乘积，若 \(1+j+k>L\) 则一只边缘的频率至少为 \(L/2\)，另一只的整个加权级数有一致的各固定阶矩上端，见下文。

## 1　把每段费用精确到该段热时间的平方根

将所有 \(\delta_t\le1/4\) 的层按序均分为 \(N\) 组并切成连续段，段间保留所有未合格层和空档，如 (S17)。各段合格表 \(G\) 的大小 \(g\ge q/(2N)\)。记 \(a=gd\)。由 \(q/\beta\ge6\tau_0m\)，取 \(c>0\) 充分小便使 \(g\ge8(24+1)(\lceil16\beta\rceil+1)\)。同时
\[
                 \tau_0/(2N)\le a\le T .
\]
在该段的 (S6)–(S13) 中**只对 \(G\) 的方向微分**，其余层的角当作已给常量，真实有序积仍含全部插入。具体地，\(H\) 只保留 \(G\) 的列，\(S=\sum_{t\in G}s_t^2\)。前缀 \(A_t,B_t\) 仍含此前所有插入。由 (S6)–(S8) 直接有
\[
 E[\lambda_{\min}(HH^\top)^{-4}\mid\mathcal B]\le C\, a^{-4}.     \tag{T3}
\]
这里网和时标元组中的常数固定，\(K=24\) 仅在 (S8) 的计数中使用，与本页指定的尾幂无关。

由六钉角积分，单键在整数 \(1\le v\le4\) 有 \(E[|F_e|^{2v}\mid\mathcal B]\le C_v\beta^{-v}\)。确实模为 \(\sigma\) 的钉均值给上端 \(C_v\sigma^{2v}(1+6\beta\sigma)^{-v}\)，见 [#298 (6)](Charge.md) 的积分。独立中心化的 \(m\) 个向量相加，按坐标展开 \(2v\) 次矩，每个不同指标至少出现两次才有贡献，故至多 \(C_vm^v\) 个非零项，每项由 Hölder 至多 \(C_v\beta^{-v}\)。除以 \(m^{2v}\) 即得 \(E[|X_t|^{2v}\mid\mathcal B]\le C_v d^v\)。因此
\[
                    E[S^v\mid\mathcal B]\le C_v a^v,\qquad
                                 1\le v\le4.                     \tag{T4}
\]
在 (S12) 用 (T3)–(T4) 得
\[
 E[|\mathcal D U|^2\mid\mathcal B]
    \le C\{a^{-1}+a^{-2}(a+a^2)\}\le C_T/a .
\]
故单段 (S13) 的均方根上端为 \(C_T/(\sqrt a\,J)\)。\(a\) 可以趋零，段内实际层数可远多于 \(g\)。按 (S17) 逐段去掉外部前缀共轭后，算子范在 \(\mathcal B\) 下独立。相乘给出 (T1)。

## 2　求和、记录事件和异常记录

取 \(N=\lceil\log m\rceil\)，它最终满足 \(N\le cm\)。因矩阵算子范不超过一，令 \(\alpha=\min(1,2/p)\)，则 (T1) 的右端取 \(\alpha\) 次幂便控制 \(L^p\) 范。\(J\) 上至多 \(J\) 对频率。对 \(L\ge2\)、\(\alpha N\ge r+8\)，用三角不等式及积分比较得
\[
 \|\mathcal T_r(L)\|_{L^p(\cdot\mid\mathcal B)}
       \le C_r\,L^{r+6}\left(\frac{C\sqrt N}{L}\right)^{\alpha N}.
                                                                    \tag{T5}
\]
例如将首个整数项单列，其余以从首个整数起的积分上界。取 \(L=A\sqrt{\log m}\)，使 \((\sqrt2 C/A)^\alpha<e^{-(K+1)}\) 即可。固定 \(N>(r+7)/\alpha\) 则整个级数一致有界。也可在 \(J^2\lesssim m\) 时逐个取 \(N\asymp J^2\) 且比例充分小，得到 \(C e^{-c' J^2}\) 的均方根上界，超过该窗后改用 \(N=\lfloor cm\rfloor\)。

若要求**给定完整 \(\mathcal O\) 后**一个上端，可对指定 \(K,M\) 先在 (T2) 取更大的幂 \(K+M\) 及 \(p=1\)。于是存在 \(\mathcal O\) 可测事件，在每份好 \(\mathcal B\) 下失败概率至多 \(m^{-M}\)，事件上 \(\mathcal T_r(A\sqrt{\log m})\le m^{-K}\)。原场只再付 \(e^{-qm}\) 的坏 \(\mathcal B\) 概率，见 (S22) 后。不能把这一断言升级为给每份 \(\mathcal O\) 都成立，见主体第 7 节的对角带。

若希望直接在原律下平均，(S19)–(S22) 的证明同样控制**绝对 Fourier 级数**。在异常事件上取固定 \(N>(r+7)/\alpha\)，用全部实测层的均分表。(S13)、(S17) 与插值给
\[
 \left(E[\|\hat P_{jk}\|_{\rm op}^p\mid\mathcal B]\right)^{1/p}
      \le C_{r,p,\tau_0,T}J^{-\alpha N}
               \prod_{\nu=1}^N\mathcal H_{I_\nu}^{\alpha/4}.
\]
故 \(E[\mathcal T_r(0)^p\mid\mathcal B]\le
C_{r,p,\tau_0,T}\prod_\nu\mathcal H_{I_\nu}^{1/2}\)，这里 \(\alpha p\le2\) 且 \(\mathcal H_{I_\nu}\ge1\)。乘异常事件指标，再由 (S22) 得原律平均至多 \(C_{r,p,\tau_0,T}e^{-c'qm}\)。因此对 \(\beta\ge\beta_0\)，(T2) 去掉对 \(\mathcal B\) 的条件仍成立，可略微增大 \(A\)。只在好记录上选择增长段数，异常记录的多项式费用仅依赖固定 \(r,p\)。这避免了任何 \(\beta,m\) 相对速率要求。

## 3　与两级条件信息量的接口

两条方向各自给 \(\mathcal O\) 的边缘都只依赖 \(\mathcal B\)，因每个 \(h_t\) 旋转不变。令 \(Q_{\mathcal B}\) 为这两个真实条件边缘的乘积。在 \(\bar\delta\le1/16\) 下，\(\tau_*=d\sum_t(1-\delta_t)\ge15\tau_0/16\)。沿 (S23) 只取单边，(S14) 的交项恒为零，单步系数纯量，逐项付 \(O(J^4d^2)\)。固定分段用 (T1) 的单段估计对其余段付幂尾，得到边缘对 \(k_{\tau_*}\) 的逐 \(\mathcal B\) 一致误差 \(O_{\tau_0,T}(d)\)。因此 \(Q_{\mathcal B}\) 在好记录上一致有正下端。求 \(1/m,1/m^2\) 级别的条件信息量时可直接保留 \(Q_{\mathcal B}\) 为参照，避免把 \(\beta^{-1}\) 当成 \(o(1/m)\)。

异常 \(\mathcal B\) 无需估计边缘的对数下端。对任一密度 \(p\) 和它的真实边缘乘积 \(Q\)，
\[
        D(p\Vert Q)\le D(p\Vert1)
                  \le\int p^2-1 .
\]
故 (S19)–(S22) 已给两级条件互信息在坏 \(\mathcal B\) 上的均值指数小，进一步给 \(\mathcal B\) 后混合预留线可用 Jensen。若第二级是两只半迹，各自作独立 Haar 共轭平均再取半迹，信息量不增。共轭平均后的群密度是半迹的充分表示，给定半迹时共轭轨道的条件律与参照相同。

在好 \(\mathcal B\) 上，记 \(R=p-Q_{\mathcal B}\)。有
\[
 \left|D(p\Vert Q_{\mathcal B})-\frac12\int
                    \frac{R^2}{Q_{\mathcal B}}\right|
       \le C_{\tau_0,T}\|R\|_\infty^3 .
\]
只用 \(|(1+x)\log(1+x)-x-x^2/2|\le C|x|^3\) 于 \(x\ge-1\)，端点取连续值。该不等式在零附近由 Taylor 公式得到，远离零按连续性与无穷远增长阶得到。故对真密度可直接估计三阶余项，截断级数无须另外证明非负。
