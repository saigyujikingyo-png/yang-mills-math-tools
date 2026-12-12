# 慢动能对数、原常边价格和时间对称化

见 [PROJECT (1106)–(1110)](PROJECT.md)。先算 \(K_{N_f}\) 的对数，再计算 \(-\log\mathcal A_h\)。记
\[
       \mathcal S_L=\sum_{p\ne0}\chi(|p|)|p|^{-3}
                     =\frac{V}{2\pi^2}\log L+O_A(V),              \tag{1111}
\]
其中 \(p\in(-\pi,\pi]^3\)，\(\chi\) 为原点附近等于一、支在 \(0\le |p|<1\) 的固定光滑径向函数。本页的对数项在比例上端 \(A\) 固定时使用。有限阶算子恒等式不要求该条件。

若 \(b\) 在单位球上有界且连续可微，(1111) 的被加数再乘 \(b(p/|p|)\)，则主系数乘球面均值，余项为 \(O_A(V\|b\|_{C^1})\)。证明是半径 \(C_A/L\) 内的非零点只有有界个，费用至多 \(C_A V\)。从该半径到 1 以格心小盒比较积分，导数至多 \(C\|b\|_{C^1}|p|^{-4}\)，格径至多 \(C_A/L\)，故积分总误差折回求和为 \(O_A(V\|b\|_{C^1})\)。连续积分乘 \(V/(2\pi)^3\) 即给主系数。同理 \(O(|p|^{-2})\) 的求和只为 \(O_A(V)\)。

## 1　快变量留下的动能系数

对于 \(r=|p|,\ \theta=p/r\)，写 \(\theta\cdot\zeta=\sum_i\theta_i\zeta_i\)。由 [METRIC (1096)](METRIC.md)、[MOTION (1100)](MOTION.md)，
\[
 \begin{split}
 \mathcal M_p(\zeta)&=C_{\rm Ad}r^{-2}
                    (|\zeta|^2-|\theta\cdot\zeta|^2)+O_G(|\zeta|^2),\\
 \Gamma_p(\zeta)&=\tfrac14 C_{\rm Ad}r^{-2}
                        |\theta\cdot\zeta|^2+O_G(|\zeta|^2).
 \end{split}
\]
在 (1109) 中 \(\coth\omega=r^{-1}+O(r)\)，\(R_{\rm el}\) 由 (1097) 处理。故
\[
        N_f=\tfrac14 C_{\rm Ad}\mathcal S_L I_{3d}+O_{A,G}(V).
                                                                    \tag{1112}
\]
更精细地，快中点的商度量给
\((|\zeta|^2-|\theta\cdot\zeta|^2)/2\)，球均值为 \(|\zeta|^2/3\)。
快向量导数的回返给 \(-|\theta\cdot\zeta|^2/4\)，球均值为 \(-|\zeta|^2/12\)。共同乘 \(C_{\rm Ad}\mathcal S_L\)。直接的跨步重叠在动能上只花 \(O_A(V)\)，必须读回返中的 \((e^{2\omega}-1)^{-1}\) 才产生对数。

## 2　常边的真实磁价

设
\[
    Q_6(x)=-\frac1{24}\sum_{i<j}
       \left(|[x_i,[x_i,x_j]]|^2+|[x_j,[x_i,x_j]]|^2\right).
\]
则 (1106) 的端点势为
\[
              U_h=h Q+h^2 V_2+h^3 Q_6+h^4 V_4+O_{\rm f}(h^5).
                                                                    \tag{1113}
\]
用原表示的弦距，两条方向边 \(e^A,e^B\) 的面价是矩阵交换子 \([e^A,e^B]\) 实模平方的一半。该平方为
\[
      \langle e^B,(2-e^{\operatorname{ad}A}
                           -e^{-\operatorname{ad}A})e^B\rangle
       =|[A,e^B]|^2-\tfrac1{12}|[A,[A,e^B]]|^2+\cdots .
\]
这里 \(\operatorname{ad}\) 作用于整体矩阵环境。将第一项对 \(B\) 做同一展开，到六次为
\(|[B,A]|^2-|[B,[B,A]]|^2/12\)，第二项只需保留一个 \(B\) 的线性变化再平方。面价在任一条方向边单独取逆时不变，故无奇次。每张面计一次，共有每个方向对 \(V\) 个位置。代入 \(A=h x_i,\ B=h x_j,\ \tau^2=Vh^3\) 即得 (1113)，其余来自 (1090)。

## 3　慢中点与精确的时间步系数

以 \(\nabla,\partial_\alpha\) 表慢微分，设 \(e_a\) 是李代数正交基，
\[
 \begin{split}
   L_{ia}&=\langle[e_a,x_i],\nabla_{x_i}\rangle,\qquad
   K_m=-\tfrac12\operatorname{div}(M_0(x)\nabla)
                       -\tfrac18\operatorname{divdiv} M_0(x)\\
      &=-\tfrac1{24}\sum_{i,a} L_{ia}^2+\frac{d C_{\rm Ad}}{32}I .
 \end{split}                                                        \tag{1114}
\]
由 (1091)，\(M_0=\frac1{12}\sum v_{ia}\otimes v_{ia}\)，\(v_{ia}\) 是 \(L_{ia}\) 对应的线性向量场。它们散度为零，故首项为各方向转动平方的负和除 24。又 \(\sum_a(\operatorname{ad}e_a)^2=-C_{\rm Ad}I\)，对每个方向有 \(\operatorname{div}M_{0,i}=-C_{\rm Ad}x_i/12\)。再取散度得 (1114)。同时共轭约束只会消掉全部方向转动之和，不能直接删掉单轴平方和。

把 (1106) 的两个端点势去掉，记中间算子为 \(G_h^0\)。对常矩阵用 Fourier 变换，对中点用 Weyl 量子化，即核按 \((x+x')/2\) 取符号。动量写 \(k\)，置 \(k_0=|k|^2/2,\ m=k^*M_0(x)k/2\)。归一 Gaussian 给符号
\[
   \exp[-h\, k^*g_0(hx)^{-1}k/2]
      =e^{-h k_0}-h^3 m+h^4 k_0 m+O_{\rm f}(h^5).
\]
这里 \(x\) 是符号中的中点变量。Weyl 规则只用于读有限阶多项式系数，由 Fourier 核或对标准位移 Taylor 均可得到。对 \(m\) 的量子化正是 (1114)。对 \(k_0m\) 有
\[
   \operatorname{Op}^W(k_0m)
       =\tfrac12(KK_m+K_mK)+\tfrac18\operatorname{Op}^W(\Delta_x m).
\]
直接对核的一端用 \(-\Delta/2\) 再平均两端，奇数次落在 Fourier 指数上的交叉抵消，全部落在中点时给 \(-\Delta_x/8\)，故上式成立。由 \(\Delta_x M_0=C_{\rm Ad}I/6\)，得到
\[
                 -\log G_h^0=hK+h^3K_m-h^4 C_{\rm Ad} K/48
                                                   +O_{\rm f}(h^5).
                                                                    \tag{1115}
\]

令 \(W=Q+h V_2\)，定义交换子 \([A,B]=AB-BA\)。对两侧 \(e^{-U_h/2}\) 与中间 (1115) 的乘积作有限阶对数。到 \(h^4\) 的分步修正为
\[
 h^3\left(-\frac1{24}[W,[W,K]]-\frac1{12}[K,[W,K]]\right)
       = h^3\left(-\frac{|\nabla W|^2}{24}
                          -\frac1{12}[K+W,[W,K]]\right).
\]
左侧可把两个形式指数与 \(\log(1+X)\) 直接乘到三次得到。把 \(W\) 固定时，纯对称乘积在 \(h\mapsto-h\) 下取逆，故四次只来自把 \(W\) 的 \(hV_2\) 代入三次式。三阶以上的势或动能修正进入交换子至少五次。右式用 \([W,[W,K]]=-|\nabla W|^2\)。

依 [FRAME §3](FRAME.md) 作慢空间形式酉共轭 \(e^{-S}\cdot e^S,\ S=h^2[W,K]/12\)。一次交换子抵消上式含 \(K+W\) 的部分，二次交换子至少五阶。与 [PROJECT (1110)](PROJECT.md) 合并，得到与慢块负对数形式等价的算子
\[
 \boxed{\begin{split}
    \mathcal D_h&=hH+h^2 V_2+h^3(D_3-sI)+h^4 D_4+O_{\rm f}(u^9),\\
    D_3&=Q_6+K_m-\tfrac1{24}|\nabla Q|^2,\\
    D_4&=V_4+K_{N_f}-\tfrac{C_{\rm Ad}}{48}K
                          -\tfrac1{12}\nabla Q\cdot\nabla V_2 .
 \end{split}}                                                      \tag{1116}
\]
\(s\) 是 (1105) 的原真空标量。式中 \(D_3,D_4\) 为本页的算子，和轴系数 \(D_i(\mathbf L)\) 以是否带尺寸参数区分。三阶中的 \(Q_6\)、时间步修正和转动平方均无空间形状依赖。真实能级差还要取 \(H\) 簇及其慢回返。[MAGNETIC](MAGNETIC.md) 给 \(V_4\) 的真实对数。
