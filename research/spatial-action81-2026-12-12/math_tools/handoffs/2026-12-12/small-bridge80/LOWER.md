# 每一三轴中心缝的真实正桥

## 1　结论

采用 [GEODESIC](GEODESIC.md) 的群、空间周期和 \(S(\zeta)\)。写 \(h=\beta^{-1/2}\)，
\(T=P B_h P/\lambda_0\) 为 [第 71 轮 TRANSFER (1002)](../small-flat71/TRANSFER.md) 的原物理 Wilson 转移除其真空首值，\(\psi>0\) 为归一真空。磁作用另记 \(\mathcal S(X)\)。按 [ROOTS (1019)](../small-flat71/ROOTS.md) 取
\[
 \mathcal H_\eta=\{d_\eta\le M_0 L^4 h^{2/3},\ \mathcal S(X)\le M_0 Vh^2\},
 \quad \mu=\psi^2dX,\quad m=|\mathcal Z|.
\]
固定 \(M_0\) 充分大，\(\mu(\mathcal H_\eta)\ge 7/(8m)\)。固定 \(0<a<1/9\)，\(4\le L_i\le L\le h^{-a}\)。对每个 \(\zeta\ne1\) 有一个仅依标号、周期及参数的整数 \(n_\zeta\le C L/h\)，使
\[
 \boxed{\begin{split}
 T^{n_\zeta}(X,Y)&\ \ge\
    \psi(X)\psi(Y)\exp[-(S(\zeta)+C E(h,L))/h],\\
 E(h,L)&=\sqrt h\,L^{7/2}\log(2L/h)+h^{2/3}L^6,\\
 &(X,Y)\in\mathcal H_\eta\times\mathcal H_{\eta\zeta}.
 \end{split}}                                                       \tag{K9}
\]
于是 \(Y_n(\zeta)=m^{-1}\operatorname{Tr}(U_\zeta T^n)\) 对所有整数 \(n\ge n_\zeta\) 均有
\[
 Y_n(\zeta)\ge c\min\{1,\lfloor n/n_\zeta\rfloor
                        \exp[-(S(\zeta)+CE(h,L))/h]\}.              \tag{K10}
\]
特别 \(L=h^{-o(1)}\) 时，取 \(n_0=\lceil h^{-7/4}\rceil\) 得
\[
              -h\log Y_{n_0}(\zeta)\le S(\zeta)+O_*(\sqrt h).
\]
这个下端不依赖 [AGMON](../spatial-joint80/AGMON.md) 的另一方向，也不预设混合对数谱的 Fourier 系数已为正。

## 2　常边主段

取 (K1) 的一条最短路并在环面作从零出发的实提升 \(u_i(t)\)。每一时刻取整表第 \(i\) 向的常边为 \(\Gamma_{v,i}(t)=\exp u_i(t)\)。全时刻严格平坦，且
\[
    |\dot\Gamma|^2=V|\dot u|^2=2W,\qquad
    \mathcal D(\Gamma)=\operatorname{Tr}\omega(\Delta_\Gamma)-F_0=W.
\]
不管绕数，终点的轴积都是 \(\zeta_i\)。终点可由逐点规变改成指定中心缝，因为这三份常边交换。具体取基本域上 \(g_v=\prod_i\exp(v_i u_i(T_\zeta))\)。若边按 \(g_v X_{v,i}g_{v+\hat i}^{-1}\) 变换，内边为单位，跨第 \(i\) 周期的边就是 \(\exp(L_i u_i(T_\zeta))=\zeta_i\)。换规方向时取逆。这是同一份规变，保留三个轴的真实相对色框架。

按步 \(h\) 采样，终点停至 \(\lceil T_\zeta/h\rceil h\)，再于首末各加一步原位，写中段总步数 \(b=\lceil T_\zeta/h\rceil+2\)。[第 76 轮 BLOCK (B1)](../small-bridge76/BLOCK.md) 中的离散动能
\(K=(2h)^{-1}\sum|\Gamma_j-\Gamma_{j-1}|^2\)
不超过连续动能，由 Cauchy 即得。离散弧长同样不增。频率差的取样误差由 (B2) 至多 \(C h\sqrt V\,\ell_\zeta\)。所以
\[
        K+h\sum_{j=0}^{b-1}\mathcal D(\Gamma_j)
                     \le S(\zeta)+C h\sqrt V\,\ell_\zeta .
\]
两份原位步不增势。由 (K1)、(K6)，时长、弧长至多 \(CL\)，动能至多 \(CL^2\)。取块宽 \(\lceil\sqrt{L/h}\rceil\)，直接应用 (B6)。对距指定主段端表的乘积弦距之和 \(R\)，有
\[
   -h\log[B_h^b(X',Y')/\Lambda^b]
       \le S(\zeta)+C\big(\sqrt h L^{7/2}\log(2L/h)+R^2/h\big) .
\]
这里 \(\Lambda=e^{-F_0}\)。两端原位消掉 \(R\sqrt{K/h}\)，另用 \(h\,\lceil\sqrt{L/h}\rceil\sqrt V R\le C(R^2/h+h^2LV)\)。没有对沿途核的零模秩作任何假定。

## 3　两端及真空归一

同时移走起点中心缝 \(\eta\)。终点再用上节的固定规变识别相应端表。按 [CENTRE §2.2 (C5)–(C7)](../small-bridge76/CENTRE.md) 处理真实近井两端。为核对费用，置
\(\rho_0=M_0 L^4h^{2/3},\ k=\lceil\rho_0/(lh)\rceil\)。
每端在所有顶点规变中取距对应中心表的乘积测地距离最小者，移去中心后写成 \(e^p\)。有 \(|p|\le C\rho_0\sqrt V/l,\ L|p|=o(1)\)，故 (C6) 的径向估计
\(\mathcal S(e^{tp})\le C\mathcal S(e^p)\) 成立。它用的是移去中心后的普通格旋度，与中心来自几条轴无关。

每端各用 \(k\) 步走到指定中心代表。半径 \(c h\) 的逐边球上，每步电弦平方和和两端磁作用均为 \(O(Vh^2)\)。在最外两个端片保留站点半径 \(h\) 的独立规变球，这是 \(P B_h^{b+2k}P\) 的下界。两端共 \(2k\) 个额外电归一，抵消 \(2k\) 份新增球体积，作用误差至多 \(C(hkV+hV|\log h|)\)。主段接头 \(R=O(h\sqrt V)\)。因
\[
            hkV\le C(\rho_0 V/l+hV)\le C h^{2/3}L^6 ,
\]
可取 \(n_\zeta=b+2k\)，\(n_\zeta h\le CL\)。最后按 [GAP (1035)](../small-flat71/GAP.md)，
\[
 n_\zeta h\,|\log(\lambda_0/\Lambda)|\le CL^4 h^{2/3},\qquad
           \log\|\psi\|_\infty\le CV(1+|\log h|).
\]
后式由真空正本征式和电归一。由 (1032) 及真磁端半权，和 [CENTRE §3](../small-bridge76/CENTRE.md) 相同可取 \(M_0\) 使各井有上述质量，井并的质量由中心对称等分。即得 (K9)。

将 \(T\) 作真空 Markov 变换后，(K9) 给从 \(\mathcal H_1\) 到 \(\mathcal H_\zeta\) 的秩一逐核下端。由 [RATES (F4)–(F5)](../small-bridge79/RATES.md) 得 (K10)，把 \(1/m\) 收入常数。其证明只要求指定缝的端井下端，余下的步在同一井上按正半定谱取二次型。无需假设长时间核逐点大于真空投影。

## 4　相对作用的较大尺寸区间

若只需 \(-h\log Y_n(\zeta)\le(1+o(1))S(\zeta)\)，可允许任一固定 \(0<a<1/6,\ L\le h^{-a}\)。此时真空质量集改用 [SIXTH §3 (32)–(33)](../spatial-flux76/SIXTH.md) 的 \(\mathcal H_\eta\)。存在 \(n_\zeta\le CL/h\)，同样对所有 \(n\ge n_\zeta\) 成立。这里说明 (K1) 足以使那里的单轴主路替换成三轴路。

记 \(A_*=\sqrt V/L^{3/2}\)。两端各自按 SIXTH §3–5，用原步先接到严格交换的小常边，再以时长 \(\sqrt{V/L}\) 接到对应中心。端部的额外原步为 \(O(L^2+h^{-1/2})\)，固定的时间规平均仍只在两端。该构造先移去各自的中心标号，依赖的只有以均匀根选取的三份常边和小磁，故三个缝同时存在也成立。各端的平坦尾与主段在中心处用一份固定规变对接。即使两段不在同一极大环面内，接头是同一张中心代表，等距规变不改变尾段的速度或势。主段连同两尾使用一条随时间平坦的表列，(B1) 允许换基或过奇异表。尾段 (35)、(37) 的费用各为 \(o(A_*)\)。

置 \(S_*=S(\zeta)\ge c A_*\)。全平坦段满足
\[
 T'\le CL,\quad T'/S_*\le CL,\quad
 K\le C S_*,\quad \ell\le C\sqrt{L S_*},\quad
                  V/S_*\le C L^3 .
\]
前两项正是 (K1) 和 \(A_*\) 的选择，后两项由 Cauchy 及 (K6)。用 \(4a<q<2/3\)，\(m_b=\lceil h^{-q}\rceil\) 取块。接头逐边误差 \(O(h)\)，(B1) 的误差除以 \(S_*\) 后按 [SIXTH (38)](../spatial-flux76/SIXTH.md) 至多
\[
 C\left[(hL^3+L^4/m_b)\log(2m_b)
         +hm_b L^2+h^2 m_b L^3+h^2 m_b^3+h^2m_b^2 L^4+hL^3\right]=o(1).
\]
取样误差同样由 \(Ch\sqrt V\,\ell/S_*\le ChL^2\) 吸收。真空改归一的相对费用为 \(O(L^4 h^{2/3})=o(1)\)。故在这组质量集上 (K9) 的作用可换成 \((1+o(1))S(\zeta)\)，再取正迹得到本节结论。对这一幂律体积范围，本页不从单向下端推出混合速率相对式。

