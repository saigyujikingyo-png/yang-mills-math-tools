# 只给两张真实横片的条件恢复

沿用 [SPREAD](SPREAD.md)，\(G\) 紧连通半单，\(Z=Z(G)\)，\(\bar G=G/Z\)。固定整数 \(k\ge1\)，下上横片分别为 \(X_0,X_k\)，中间横片和所有垂直边均不报告。记
\[
  \mathcal H_k=\sigma(X_0,X_k),\qquad
  H_z=h_{0,z}\cdots h_{k-1,z},\qquad
  m_{z,j}=E[R_j(H_z)\mid\mathcal H_k].
\]
这里 \(H_z\) 从下片的 \(z\) 指向上片的 \(z\)，\(R_j\) 为 [SPREAD §3](SPREAD.md) 的各简单理想伴随表示。取 \(P_z\in\bar G\) 使每个 \(R_j(P_z)\) 为 \(m_{z,j}\) 最近的群元矩阵。各因子在伴随像中独立可取，非唯一处任选可测值。以下只用此可见选择。

对固定有限横向表 \(D_0\)，取确定的固定有限路径，沿 \(X_0\) 从共同根 \(o\) 走到各 \(z\in D_0\)，所得群元记作 \(g_z\)。可见估计器为 \(P_z\)，真正残差为
\[
       \xi_z=\sqrt\beta\,\ell\big(\bar g_z\,
                \bar H_z P_z^{-1}\bar g_z^{-1}\big).
\]
\(\ell\) 用 [BLOCK](BLOCK.md) 的截断对数，固定在小邻域等于对数。则
\[
 \boxed{\quad E W_2^2\!\left({\cal L}\big((\xi_z)_{z\in D_0}
                  \mid\mathcal H_k\big),
            N\big(0,k[\mathscr G_3(z-z')]_{z,z'\in D_0}
                                      \otimes I_{\mathfrak g}\big)
                                    \right)\longrightarrow0 .\quad} \tag{884}
\]
另外对每一固定 \(j\)，归一 Frobenius 范数下
\[
 \begin{split}
 \beta E\|R_j(H_z)-m_{z,j}\|^2
                   &\longrightarrow k\mathcal C_j\mathscr G_3(0),\\
 \beta E\|R_j(P_z)-m_{z,j}\|^2&=o(1),\\
        \beta E\,d_{\bar G}(P_z,\bar H_z)^4&=o(1).
 \end{split}                                                       \tag{885}
\]
定理是原样本平均的条件运输结论。各根的标架必须同步。独立把每个根旋到随机不同的框后，不可再沿用 (884) 的标量交叉协方差。

## 1　从上端到条件律的通用步骤

本节暂假设对每个固定 \(z,j\) 已有第一式的上极限，且存在可见的矩阵估计器 \(\widehat R\) 满足
\(E\|R_j(H_z)-\widehat R\|^4=o(1/\beta)\)。对 \(k=1\)，[SPREAD (862)](SPREAD.md) 正好给出两个条件。上端用条件期望的正交最小性，先对固定 \(B\) 再令 \(B\to\infty\)。四次矩只需一份固定 \(B\)，按任意小常数 \(\delta\) 内外分别用 \(\delta^2\) 乘二次矩与群元有界性，再令 \(\delta\downarrow0\)。

Jensen 先给 \(R_j(H_z)-m_{z,j}\) 同一四次矩上端。最近点的三角不等式和伴随直积的紧嵌入给 (885) 最后一行。对 \(r=R_j(P_z)\) 的法空间投影 \(\Pi_r^\perp\) 有
\[
 \|m_{z,j}-r\|=
   \|\Pi_r^\perp E[R_j(H_z)-r\mid\mathcal H_k]\|
          \le C_G E[\|R_j(H_z)-r\|^2\mid\mathcal H_k].
\]
这是最近点的一阶条件和紧光滑子流形的法向弦长二次界，远离对角时由有界性补齐。故第二行成立。

取固定横盒 \(D\supset D_0\)，\(\mathcal O\) 给出除 \(k\) 层 \(h_{l,z},z\in D\) 外所有原边，包含 \(\mathcal H_k\)。用 [BLOCK (882)](BLOCK.md) 的条件坐标，**直接选取** \(A_{0,z}=g_z\) 于所测位置。其余位置和各片的路径只需来自同一下根，沿下片走到域外 \(b\)，沿域外时间链再走该片即可。改变这有限份路径只改固定短圈，高矩和 Hessian 不变。于是
\[
     V_z=g_zH_z A_{k,z}^{-1},\qquad
   E W_2^2\big({\cal L}(L-E[L\mid\mathcal O]\mid\mathcal O),
        N(0,k[G_D(z,z')]_{D_0}\otimes I_{\mathfrak g})\big)=o_D(1),
                                                                     \tag{886}
\]
其中 \(L_z=\sqrt\beta\,\ell(V_z)\)。由 (880) 可用真实条件均值替换所给中心，因为二者的均方差受相同运输费用控制。\(L\) 仍有各固定阶矩。

令 \(m'_{z,j}=E[R_j(H_z)\mid\mathcal O]\)。由 (886) 和固定坐标 Taylor，
\[
  \beta E\|R_j(H_z)-m'_{z,j}\|^2
                        \longrightarrow k\mathcal C_jG_D(z,z).
\]
这里两侧的外部旋转均已知。令 \(D\uparrow\mathbb Z^3\)，杀死游走单调收敛给出第一行 (885) 的下端。由正交分解还得
\[
   \lim_\beta\beta E\|m'_{z,j}-m_{z,j}\|^2
                   =k\mathcal C_j(\mathscr G_3(0)-G_D(z,z)).         \tag{887}
\]

为把 (886) 传到只给两片的条件律，令 \(J_R\) 为从伴随矩阵直和到 \(\mathfrak g\) 的固定线性映射，先正交投影到 \(dR(\mathfrak g)\)，再取 \(dR^{-1}\)。单理想上的微分无核，整个核只在群层面为有限中心。简记 \(m\) 为上述伴随矩阵直和。由 (885) 后两行，
\[
 \xi_z=
 J_R\!\left(\sqrt\beta\,R(g_z)(R(H_z)-m_z)
                       R(P_z)^{-1}R(g_z)^{-1}\right)+o_{L^2}(1).
\]
确实切向线性化的误差至多 \(C\sqrt\beta\,d_{\bar G}(P_z,\bar H_z)^2\)，在小邻域外扩大常数仍成立。改 \(m_z\) 为 \(m'_z\) 所需的均方费用由 (887) 控制。此时括号中变成
\[
   \sqrt\beta\big(R(V_z)-E[R(V_z)\mid\mathcal O]\big)
                        R(A_{k,z})R(P_z)^{-1}R(g_z)^{-1}.
\]
最后三个矩阵的积按概率趋于单位，因为 \(V_z\to I\) 和 \(d_{\bar G}(P_z,\bar H_z)\to0\)。第一因子有一致四阶矩，故可在 \(L^2\) 中删去最后三项。按 Taylor 及 (840) 对 \(V_z\) 的高矩，施加 \(J_R\) 后余下的正是 \(L_z-E[L_z\mid\mathcal O]+o_{L^2,D}(1)\)。

对同一概率空间的变量，条件 \(W_2^2\) 费用至多为其条件平方差。将 (886) 的条件代数从 \(\mathcal O\) 缩小到 \(\mathcal H_k\)，目标 Gaussian 固定，平方运输费用由混合凸性不增加。可先对有限分格上的最优运输取混合，再取有限二次矩逼近。于是 (887)、有限表三角不等式和 \(G_D\to\mathscr G_3\) 就给 (884)。此证明对 \(k=1\) 已完整。

## 2　固定 \(k\) 的标记和逐层正交

给出第一节所需的多层上端。用 [MARKER](MARKER.md) 的 \(j,K\)，将上片替为第 \(k\) 片，并把 \(c\) 换为
\[
                 c_k=\langle\mathscr G_4 j,\tau_i^k j\rangle>0 .
\]
在 (845) 的证明中取第 \(k\) 个 Fourier 系数即可，展开第 \(k\) 项已经严格正。定义 \(T_z=c_k^{-1}A_z(X_0)B_z(X_k)^\mathsf T\)，在证明中 \(C_z=R(H_z)B_z\)。公式 (846)–(854) 全部保持。具体地，树路先走 \(k\) 根时间边，\(Z^a C_z^b/\sqrt\beta\) 的常数项用 \(\tau_i^k j\)，方向与 \(L_\gamma\) 的乘积求导只增固定 \(2k\) 根边。截尾、奇性、两处极限及各固定矩均可保持，常数允许依赖 \(k\)。因此用 (860) 的同一份路径表，存在只读 \(X_0,X_k\) 的 \(M_k\)，使
\[
 \left\|M_k-\sum_\gamma p_\gamma
            R((X_0)_\gamma H_z (X_k)_\gamma^{-1})\right\|_{L^2}
                              =o_{B,k}(\beta^{-1/2}).
                                                                     \tag{888}
\]
这里 \(z\) 是路径终点。中间片只在验证上端时出现。

以下在任一伴随因子 \(R_j\) 上写。令 \(U_l=R_j(h_{0,o}\cdots h_{l-1,o})\)，\(U_0=I\)，取
\[
 K_{l,\gamma}=R_j((X_l)_\gamma h_{l,z}(X_{l+1})_\gamma^{-1}h_{l,o}^{-1}),
       \qquad K_l=\sum_\gamma p_\gamma K_{l,\gamma}.
\]
逐路的真实 \(k\) 步偏移乘 \(U_k^{-1}\) 是按 \(l\) 递增相乘的 \(\operatorname{Ad}_{U_l}(K_{l,\gamma})\)，这里 \(\operatorname{Ad}_{U} M=UMU^{-1}\)。每因子距单位的 \(L^4\) 范数至多 \(C_B\sqrt{r/\beta}\)，由 (861) 的逐路直段证明。展开至一次项，任意含至少两个偏差的项的 \(L^2\) 范数为 \(O_{B,k}(r/\beta)=o_{B,k}(\beta^{-1/2})\)。故 (888) 对角块满足
\[
       (M_k)_j U_k^{-1}-I
          =\sum_{l=0}^{k-1}\operatorname{Ad}_{U_l}(K_l-I)
                                          +o_{L^2,B,k}(\beta^{-1/2}).
                                                                     \tag{889}
\]

令 \(m_l=E[R_j(h_{l,o})\mid X_l,X_{l+1}]\)，并写
\(W_l=(m_l-R_j(h_{l,o}))R_j(h_{l,o})^{-1}\)。
有
\[
      \limsup_\beta \sqrt\beta\|K_l-I-W_l\|_2
              \le C_G\sqrt{\left|E_B+C/n-\mathscr G_3(0)\right|}.
                                                                     \tag{890}
\]
事实上，因每个 \(K_{l,\gamma}\) 为正交矩阵，\(K_l-I\) 的对称部分由各偏差平方平均控制，故其 \(L^2\) 范数为 \(O_B(r/\beta)\)。对反对称部分用 (859)–(860)，再按 (854) 把 \(K_l R_j(h_{l,o})\) 换为可见 \(M_{1,j}\)。由第一节的单层结果与条件正交，
\[
     E\|M_{1,j}-m_l\|^2=
       E\|M_{1,j}-R_j(h_{l,o})\|^2-E\|m_l-R_j(h_{l,o})\|^2 .
\]
这就得到 (890)，其中 \(C\) 按 (860) 取足。特别右端随固定盒放大趋零。

给定**全部**横片 \(\mathcal X\)，各层垂直边表的条件律相互独立，且每层只依该层两片。故
\[
 E[W_l\mid\mathcal X]=m_lm_l^*-I,\qquad
                 \sqrt\beta\,\|m_lm_l^*-I\|_2=o(1).
\]
后式由 (885) 第二行和 \(\|m_l\|_{\rm op}\le1\) 得到。令 \(\widetilde W_l=W_l-E[W_l\mid\mathcal X]\)，按层逐次揭露垂直边，\(\operatorname{Ad}_{U_l}\widetilde W_l\) 为鞅差。因此
\[
    \beta E\left\|\sum_l\operatorname{Ad}_{U_l}\widetilde W_l\right\|^2
           =\sum_l\beta E\|\widetilde W_l\|^2
                    \longrightarrow k\mathcal C_j\mathscr G_3(0) .
\]
将 (890) 和 (889) 合并，先对原格取上极限，再放开 \(B\)，即可见 \(M_{k,j}\) 给第一节所需锐上端。为得到第四矩，固定一份 \(B\) 即可。真实平均距真值的四次矩为 \(O_{B,k}((r/\beta)^2)=o(1/\beta)\)，(888) 的二次误差给固定半径管外概率 \(o(1/\beta)\)。将 \(M_{k,j}\) 投至最近群元，二次矩仍为 \(O_{B,k}(1/\beta)\)，第四矩用第一节的半径切分得 \(o(1/\beta)\)。这补齐任意固定 \(k\) 的证明。未把一个矩阵投影的误差粗乘四用于锐系数。

## 3　中心、表示和锚点

在任意固定一层同时给每根 \(h\) 乘相同中心元，保留全部横片和真实原概率，故给定 \(\mathcal H_k\) 后 \((H_z)_z\) 具有共同中心对称。对任一中心作用非平凡的不可约 \(\pi\)，\(E[\pi(H_z)\mid\mathcal H_k]=0\) 精确成立。若只考察同一中心陪集中最靠近 \(H_z\) 的 \(P_{z,*}\)，则 (884)、(885) 和 [SPREAD §3](SPREAD.md) 的理想度量给
\[
       \beta E\|\pi(H_z)-\pi(P_{z,*})\|^2
                        \longrightarrow k\mathcal C_\pi\mathscr G_3(0).
                                                                     \tag{891}
\]
中心作用平凡时该矩阵只用报告，任一理想在 \(\pi\) 的核中时对应 Casimir 为零。中心作用非平凡时 \(P_{z,*}\) 只作分析用途。固定小邻域外概率 \(o(1/\beta)\)，任一歧义选择无影响。

若另给一个**准确** \(H_w\)，则是在 \(\mathcal H_k\) 外增加连续信息，不能仅当作中心标签。特别 \(w\) 本身的条件方差归零。若只需一个离散根标签，可以给定 \(\bar H\) 和任一站点 \(w\) 上相对可测截面的 lift 编号，该编号在给定 \(\bar H,\mathcal H_k\) 后仍精确均匀。因而增加这个编号不改变 (884) 的商群律。若取 \(H_z^{-1}\) 作为方向，应用上片路径并作相应的反号及共轭，或直接以反向轴使用定理。沿错误端点的独立标架搬移没有这个保证。
