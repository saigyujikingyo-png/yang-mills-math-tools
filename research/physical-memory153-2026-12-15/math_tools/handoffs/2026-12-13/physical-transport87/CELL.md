# 一个固定物理小盒，丢掉任意固定秩仍读到同一指数

本页与 [LAYER](LAYER.md) 一样，取第 86 轮同一塔的一份 \(\lambda\in\Omega,\ \Phi(\lambda)=\xi\)。使用 [TOWER](../physical-block86/TOWER.md) 的读取锥、[VACUA §3](../physical-block86/VACUA.md) 的一步正谱、[INFRARED (B38)–(B41)](../physical-block86/INFRARED.md) 的空间协方差和 [SPARSE §2](../physical-block86/SPARSE.md) 的小盒检测。所有下传都沿真实核。

取一个固定开盒 \(C\)，位于一个物理单位胞的开正时部分，含 [SPARSE §2](../physical-block86/SPARSE.md) 中小盒词及读锥所需的略大邻域。取第 \(m\) 层的全部正边起点中，按 TOWER 统一上读半径 \(\epsilon_m\) 留出严格余量且闭邻域包含于 \(C\) 者为 \(C_m\)，选择半径时已经计入终点。取其允许的相容上端，使从 \(m\) 读到 \(j>m\) 的半径加 \(\epsilon_j\) 至多 \(\epsilon_m\)。下文只读 \(X_m|_{C_m}\)。记 \(J\) 为不含复共轭的实际镜像，\(\tau\) 为一个物理整数时间平移，\(T\) 为该塔正侧空间上的正自伴收缩。对一切这样的单层有界读数 \(V\)，记其 \(T\) 谱测度为 \(\eta_V\)。定义局部指数
\[
       g_C=\inf_{m,V}\ \inf\{-\log z:z\in(0,1),\
                                    z\in\operatorname{supp}\eta_V\}.
                                                                    \tag{E1}
\]
空集下确界为 \(+\infty\)。[SPARSE §2](../physical-block86/SPARSE.md) 保证
\[
                            \Delta_\xi\ge g_C.                     \tag{E2}
\]
任一指定物理低正窗都被该小盒内的某一固定层有界代理检测。这里不假定塔内每个额外的低能模式都属于指定物理空间。若不使用小盒稠密性，取逐渐增大的正时盒族并对 \(g_C\) 再取下确界即可用 [VACUA (B6)](../physical-block86/VACUA.md)。

## 1　有限表和结论

对每个大正整数 \(s\)，任选 \(m=m(s)\to\infty\) 如此缓慢，使
\[
                    d_m^4\log(2+d_m)=o(s).
\]
在 \(C_m\) 上将每根本层边按弦距至多 \(d_m^{-6}\) 的同一规则分箱，箱数取 \(O_G(d_m^{6c_G'})\)，可由环境矩阵实坐标等分得到。记整个盒内箱号词为 \(Z\)。将它分别作实际反射与时间平移，取两词联合概率矩阵与其共同边缘
\[
      P_s(a,b)=\lambda\{JZ=a,\ \tau^s Z=b\},\qquad
      p_a=\lambda\{Z=a\},\qquad D_p=\operatorname{diag}(p_a).
\]
反向边先按实际方向取逆再读箱。去掉零概率词。写
\(K_s=D_p^{-1/2}P_sD_p^{-1/2}\)。它半正、自伴、范数一。给固定 \(h\ge2\)，\(r=h-1\)，记
\[
       \mathcal B_h(P_s)=h!\max_{\mathcal A}
                           \det P_s[\mathcal A,\mathcal A].
\]
最大值遍历把整词确定地归为 \(h\) 类的全部规则，可允许空类。方括号指按同一规则对两边聚合成 \(h\times h\) 的联合表。由 [RANK (R1)](RANK.md)，这是只输出 \(h\) 个符号时的最优匹配奇偶辨别率。用该页的一范数实秩误差 \(e_r\)。以下各极限都存在，
\[
 \boxed{\begin{split}
 g_C&=\lim_{s\to\infty}-s^{-1}\log\lambda_h(K_s)
     =\lim_{s\to\infty}-s^{-1}\log e_r(P_s)\\
    &=\lim_{s\to\infty}-(rs)^{-1}\log\mathcal P_h(P_s)
     =\lim_{s\to\infty}-(rs)^{-1}\log\mathcal B_h(P_s).
 \end{split}}                                                       \tag{E3}
\]
零值按无穷读。即使先丢掉任意预定数目的主方向，也不会错过一个真实低正窗。原粗层可以任意慢地升高。给任意预定的 \(M(s)\to\infty\)，可再令完整词表的状态数在充分大 \(s\) 不超过 \(M(s)\)。这是因为每级箱数有限，且
\(\log |\operatorname{range} Z|\le C_C d_m^4\log(2+d_m)\)。
该说法没有给出在有限 \(s\) 上某个未知低窗必已可见的统一阈值。

## 2　所有读数的上端

对任意单层词函数 \(f,g\)，
\(\lambda[\overline{Jf}\,\tau^s g]=([f],T^s[g])\)。
\(T=1\) 的贡献恰为均值积，因为按 [INFRARED (B38)、(B41)](../physical-block86/INFRARED.md)，两边分离时普通协方差趋零。由 (E1)、反射二范数不大于普通二范数，
\[
     0\preceq K_s-\sqrt p\,\sqrt p^{\,\mathsf T}
                               \preceq e^{-s g_C}\,1 .             \tag{E4}
\]
若 \(g_C=\infty\) 则正时贡献只含常数。由 (E4) 有 \(\lambda_h(K_s)\le e^{-s g_C}\)。又
\[
    \|P_s-pp^\mathsf T\|_1
       \le\|K_s-\sqrt p\sqrt p^{\,\mathsf T}\|_{\rm HS}
       \le \sqrt{|\operatorname{range} Z|}\, e^{-s g_C}.
\]
第一步为对条目绝对值求和时以 \(\sqrt{p_a p_b}\) 作 Cauchy。得 \(e_r(P_s)\le e^{-s g_C+o(s)}\)。在 (R1) 的行列式中按 \(pp^\mathsf T\) 与余项展开，保留至少两行首项的行列式都为零，所以
\[
      \mathcal B_h(P_s)\le\mathcal P_h(P_s)
               \le (h+1)\max(1,\epsilon)\,\epsilon^{h-1},
          \qquad\epsilon=\|P_s-pp^\mathsf T\|_1 .
\]
各项只需将独立变量的乘积先按位置积分。得到 (E3) 中各衰减指数的下端 \(g_C\)。

## 3　同一低窗给任意多条独立方向

若 \(g_C<g<\infty\)，有一份固定层实读数 \(V,\ |V|\le1\)，在
\(I=(e^{-g},1)\) 有正反射谱。把它按真实核回拉至一个更高但固定的 \(k\)，仍落在 \(C_k\) 且有固定正余量。每个反射距离的矩因两侧锥互离而保留，故此谱质量不变。取 \(k\) 足够大，使沿一根空间轴的 \(0,1,\ldots,r-1\) 个**本层格步**平移均仍在 \(C_k\)。记这些读数为 \(V_i\)。

在第 \(k\) 层自己的正侧反射空间，沿该轴一个格步给酉算子 \(S\)，与物理时间 \(T\) 对易。由 [TOWER §2](../physical-block86/TOWER.md) 的单层全格不变性和 [INFRARED](../physical-block86/INFRARED.md) 的上端，\(V-\lambda V\) 对 \(S\) 的谱无原子。确实，沿 \(N\) 个本层格步的反射配对，在每个模 \(d_k\) 余类中都是两固定读数在整数物理远移后的中心化配对，故趋零。对任一频率再作调制 Cesàro 平均即排除原子。投到 \(T\) 的 \(I\) 窗后该结论保持，因谱测度被原者支配，常数被杀掉。于是
\[
       G_{ij}=([V_i],{\bf1}_I(T)[V_j])\quad(1\le i,j\le r)
                         \quad\text{严格正定}.                      \tag{E5}
\]
否则一个非零次数小于 \(r\) 的多项式会在一份非零无原子测度上几乎处处为零，有限根数不允许。这里在同层空间讨论 \(S\)，并未要求全塔按任意细格步平移。全部 \(T\) 矩只用整数时间，和塔空间相同。

取连续 \(0\le\varphi\le1\) 支在 \(I\)，使把 (E5) 中的指示换成 \(\varphi\) 后仍大于 \(2c\,1\)，其中 \(c>0\)。可按紧内逼近及有限矩阵连续性选择。到每个 \(m\ge k\)，把 \(V_i\) 各自按真实下行核取条件均值拉到第 \(m\) 层。它们模至多一，支于 \(C_m\)，所有反射矩保留。随后在本级的每个整词箱内用参考 Haar 平均这些函数，得箱函数 \(v_{i,m}\)。

**只需消失误差，不需 \(e^{-gs}\) 的精度。** 在任意固定反射距 \(t\ge0\)，两盒互离，联合密度在共同箱内的对数振幅为 \(O_C(b_{m+1}d_m^4 d_m^{-6})=o(1)\)，由 [LAYER §2](LAYER.md) 的最后真实噪声。故 \(v_{i,m}\) 的各个固定矩相差 \(o(1)\)。把 \(\varphi\) 一致逼近成一个固定多项式，误差用反射范数上端。于是对充分大 \(m\)，
\[
         (([v_{i,m}],\varphi(T)[v_{j,m}]))_{ij}\succeq c\,1 .
\]
先固定低谱窗及有限个矩，再增大 \(m\) 即可。因为 \(T^s\) 在去掉常数贡献后仍不小于 \(e^{-gs}\varphi(T)\)，用 \(v_{i,m}\) 减去均值，得在所有相应的整数 \(s\) 上
\[
            (\operatorname{Cov}(Jv_{i,m},\tau^s v_{j,m}))_{ij}
                               \succeq c e^{-gs}\,1 .              \tag{E6}
\]
此处正谱使我们无需用一次很小的绝对余项去逼近一份已经极小的远距协方差。

## 4　恢复各项下端和只读 \(h\) 类的检验

把常数一和这 \(r\) 个中心化函数 \(u_i=v_{i,m}-\lambda v_{i,m}\) 放成 \(h\) 列的词表矩阵 \(U\)。每行范数至多 \(\sqrt{1+4r}\)，
\[
                U^\mathsf T P_s U
                        \succeq 1\oplus c e^{-gs}1_r .
\]
\(D_p^{1/2}U\) 算子范数至多 \(\sqrt{1+4r}\)。由极小极大，\(\lambda_h(K_s)\ge c' e^{-gs}\)。任一秩 \(r\) 的核经 \(U\) 测试仍秩至多 \(r\)，一范数误差在测试后至多放大 \(1+4r\)，故 \(e_r(P_s)\ge c'e^{-gs}\)。

先允许对每个词随机归类，取概率列
\[
      v_i^*=\frac1h+\frac{u_i}{4hr}\quad(1\le i\le r),
           \qquad v_h^*=1-\sum_{i\le r}v_i^*.
\]
这是 \(U\) 的固定可逆列变换 \(V_*=U L\)，每行是概率向量。因此
\(\det(V_*^\mathsf T P_s V_*)\ge(\det L)^2 c^r e^{-rgs}\)。
可取确定性归类而不减小这个行列式。对每行按所给概率独立取一类，得随机 0–1 矩阵 \(B\)。因 \(P_s\succeq0\)，考察 \(P_s^{1/2}B\) 所有列的外积。其均值等于 \(P_s^{1/2}V_*\) 的列外积。事实上，将列外积展开，来自相同行的列向量重复时为零，其余项关于行选择独立。该外积模方恰为相应 Gram 行列式，故 Jensen 给某份 \(B\) 的行列式至少为上述值。由 (R1)，恰好 \(h\) 类的奇偶辨别率为 \(h!\) 乘联合表行列式绝对值。得到 \(\mathcal B_h(P_s)\ge c''e^{-rgs}\)。任取 \(g>g_C\)，完成 (E3)。

这给出一项允许**固定秩例外**的充分目标。只要在每个指定相某一原像上，以任意固定 \(h\) 给上述一种剩余量正指数上端，就有该相物理正隙。较小的有限格数或较少的类别本身不会保证这个指数为正。
