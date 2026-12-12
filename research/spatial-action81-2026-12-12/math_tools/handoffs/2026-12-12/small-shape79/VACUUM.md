# 一般紧连通剩余群的真实真空

取 [TWIST (1393)](TWIST.md) 的任一固定 \(H\)。其原价格 \(p_H\) 按固定忠实酉表示的归一实迹取 Wilson 价格，允许再乘正常数。用 \(p_H\) 的单位 Hessian 作内积。设三空间周期 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod_i L_i,\ E=3V\)。各群都按 [STEP (1315)](../small-shape78/STEP.md) 的概率 Haar 及每根电边的本群积分归一。若价格乘常数，等价于同步调整其 \(h\)。记 \(\lambda_H\) 为原转移的首值。因严格正核、规对称和首态唯一，它等于全边范数、物理范数和物理首值。

对每个简单因子 \(K_a\)，选任一忠实 Wilson 价格并乘 \(c_a>0\)，使 Hessian 等于 (1393) 的限制度量。简单代数上两种不变内积仅差常数。令 \(\lambda_a\) 为该匹配价格的首值。中心环面 \(T\) 取实际限制的任意内积及主角二次价格 \(p_2\)，\(\lambda_T\) 为其首值。空积取一。写
\[
      \kappa=(h^2/V)^{1/3},\quad
      \Lambda_U=\exp(-\dim U\, D_0)\quad(U=H,T,K_a),\quad
      \mathfrak k=[\mathfrak h,\mathfrak h] .
\]
有以下两侧比较
\[
 \boxed{\qquad
     \left|\log\frac{\lambda_H}{\lambda_T\prod_a\lambda_a}\right|
                   \le C h^2 (1+L+|\log h|)^{16}.
 \qquad}                                                           \tag{1399}
\]
并且对逐因子限制内积的慢真空 \(E_{\mathfrak k}\)，
\[
 \boxed{\qquad
     -\log\frac{\lambda_H}{\Lambda_H}
        =\kappa E_{\mathfrak k}+O_*(h^{4/3}).
 \qquad}                                                           \tag{1400}
\]
零半单代数时 \(E_{\mathfrak k}=0\)。中心因子不收常值慢振子真空。这里 \(O_*\) 的多项式允许依 \(H\) 和表示。

## 1　逐片配对和电归一

在 \(\widehat H\) 取直积价格
\(\widehat p=p_2+\sum_a c_a p_a\)，其中 \(p_a\) 是尚未乘常数的忠实 Wilson 价格。其每边归一常数 \(\widehat z\) 为逐因子常数乘积。两种价格在小球中满足
\[
   \widehat p(s(g))=p_H(g)+O(\operatorname{dist}(g,1)^4),\qquad
   \widehat z=|C|^{-1} z_H\,(1+O(h^2)).
                                                                    \tag{1401}
\]
首式因为度量匹配且价格为偶，次式因为单位附近的一张提升片在概率 Haar 下占基底小球质量的 \(1/|C|\)。在球内以 \(h\) 缩放，四次价格之差除 \(h^2\) 后积分只给相对 \(O(h^2)\)，可用插值指数和两者统一的二次下端。球外两个群分别有严格的价格下端。此处比较的是每群自身的电归一，未把 \(H\) 的价格直接拉回至有多个零点的覆盖群。

取 \(R_*=(1+L+|\log h|)^4,\ r=h R_*\)。在 \(H\) 端保留总磁测地距、另一端总磁测地距和总电步测地距都 \(\le r\) 的核 \(B_H^<\)。总距离都按平方和开根，磁距离逐面到单位。其余部分有范数上端 \(\exp(-c R_*^2+CV)=\Lambda_H O(h^\infty)\)。证明同 [TORUS (1380)](TORUS.md)，只用价格与群测地距平方可比及单边归一常数之比有界。直积群相同。

小面域按 (1394)–(1395) 分成 \(X_\tau\)，取 \(\widehat X_\tau\) 为其 \(c=\tau\) 的相容提升集。由 [TWIST (1396)](TWIST.md)，\(B_H^<\) 在类之间严格为零。在 \(\widehat H\) 上用 \(\widehat B_\tau\) 表直积价格的转移，磁面参数为 \(\tau_f^{-1}P_f(\widehat X)\)，电步不扭转。对每个配对的近步，(1401) 给
\[
  e^{-\epsilon}|C|^E B_H(X,Y)
    \le\widehat B_\tau(\widehat X,\widehat Y)
    \le e^\epsilon |C|^E B_H(X,Y),\qquad
  \epsilon=C_1(Eh^2+r^4/h^2).
                                                                    \tag{1402}
\]
四次距离总和不超过总二次距离的平方。因而 \(\epsilon\le C_2 h^2 R_*^4\)。相容提升后扭转磁面正好等于短提升，所以这里没有对非小的覆盖群面直接作价格展开。

令 \(f\) 支于 \(X_\tau\)。按全边概率 Haar 取等距映射
\[
    {\cal L}_\tau f(\widehat X)=
           \left(\frac{|C|^E}{n_C}\right)^{1/2}
              1_{\widehat X_\tau}(\widehat X)\,f(\pi\widehat X).
                                                                    \tag{1403}
\]
逐个边值上的提升按均匀计数 \(1/|C|\) 分配。记 \(\widehat B_\tau^<\) 为限制两端在 \(\widehat X_\tau\) 且提升间距离 \(\le r\) 的核。对非负 \(f,g\) 有
\[
 e^{-\epsilon}\langle f,B_H^< g\rangle
   \le\langle{\cal L}_\tau f,\widehat B_\tau^<{\cal L}_\tau g\rangle
   \le e^\epsilon\langle f,B_H^< g\rangle .
                                                                    \tag{1404}
\]
一对近步的提升只保留 \(n_C\) 对。双端测度、两个函数、核和配对次数给出的总因子为
\[
             |C|^{-2E}\cdot (|C|^E/n_C)\cdot |C|^E\cdot n_C=1 .
\]
反向，每一对被保留的近提升必为其投影的唯一短步配对，因为覆盖半径固定。由此得逐对的双向比较。

## 2　不为磁通类数或平坦提升数收费

上端对 \(f,g\) 先取绝对值。由 (1397)，各 \(\tau_f\) 在环面上的投影都是单位，故 \(\widehat B_\tau\) 是真主角环面转移与各简单扭转转移的张量积。由 (1398)，
\[
        \|\widehat B_\tau\|\le\lambda_T\prod_a\lambda_a .
\]
从 \(\widehat B_\tau^<\) 扩大到 \(\widehat B_\tau\) 只在非负函数上比较。用 (1404) 的左端，再用直和范数取各类最大值，得
\[
       \lambda_H\le e^\epsilon\lambda_T\prod_a\lambda_a
                                             +\Lambda_H O(h^\infty).
\]

下端只取零磁通。令 \(\widehat\psi\) 为 \(\widehat B_1\) 的正归一首函数。任意平坦 \(C\) 值边表的平移在覆盖群保持每个磁面，并在双侧同时平移时保持电核，故由首态唯一性保持 \(\widehat\psi\)。将 \(\widehat\psi\) 截在覆盖群总磁距 \(\le r\) 的域上，得 \(\widehat f\)。该域恰为 \(\widehat X_1\)，因为 \(r\) 小于固定短提升半径。任一点投影的所有相容提升只相差平坦 \(C\) 值边表，因而 \(\widehat f={\cal L}_1 f\)，其中 \(f\ge0\) 且 \(\|f\|\le1\)。覆盖群真空不需要先在一个选定的局部提升片上有正质量。

覆盖群近核与完整核的范数差为 \(\Lambda_H O(h^\infty)\)，因 \(\Lambda_H=\Lambda_T\prod_a\Lambda_{K_a}\)。用 (1404) 的右端以及原核逐点正，
\[
 \begin{split}
    \lambda_T\prod_a\lambda_a
       &\le \langle\widehat f,\widehat B_1^<\widehat f\rangle
                                                +\Lambda_H O(h^\infty)\\
       &\le e^\epsilon\langle f,B_H^< f\rangle+\Lambda_H O(h^\infty)
        \le e^\epsilon\lambda_H+\Lambda_H O(h^\infty).
 \end{split}
\]
这同时说明下端所用测试自动符合全部中心下降条件。若要求测试在 Gauss 物理空间，\(\widehat\psi\) 和磁截断均规不变，逐站提升规变即可见 \(f\) 也规不变。

## 3　真空常数

由 [TORUS (1383)](TORUS.md)，\(\lambda_T=\Lambda_T(1+O(h^\infty))\)。对每个简单因子用 [REDUCE (12)](../spatial-shape72/REDUCE.md) 的 \(N=1\) 和真空簇。若归一实迹度量为 \(g_a\)，实际匹配为 \(c_a g_a\)，那么原因子的步长为 \(h/\sqrt{c_a}\)，故
\[
     -\log\frac{\lambda_a}{\Lambda_{K_a}}
       =\kappa\,c_a^{-1/3} E_{\mathfrak k_a,g_a}
                          +O_*(h^{4/3})
       =\kappa E_{\mathfrak k_a,c_a g_a}+O_*(h^{4/3}).
\]
度量换算可由三矩阵算子上的线性伸缩验证，见 [ORBITS (R2)](../small-bridge79/ORBITS.md)。简单因子两两交换且正交，慢算子为各自算子之和，共轭不变基态的乘积亦为全体不变基态，故这些能量之和是 \(E_{\mathfrak k}\)。因此上下两端的 \(\lambda_T\prod_a\lambda_a\) 都与 \(\Lambda_H\) 相比趋于一，吸收超幂尾得 (1399)，再取对数得 (1400)。

这个结果没有从扭转迹的上端推断扭转空间与真空空间等谱。它只比较正首值。任意中心商下的通量分裂需要更高的相对精度，不能从 \(O_*(h^2)\) 的价格误差直接读取。
