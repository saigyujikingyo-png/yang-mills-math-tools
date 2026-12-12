# 真谱簇的第三、四阶及共同对数

采用 [FRAME](FRAME.md) 及 [KINETIC (1116)](KINETIC.md) 记号，\(h=(\beta V)^{-1/3}\)。所有真实谱结论使用 [第 72 轮 SERIES](../spatial-shape72/SERIES.md)、[REDUCE (8)–(12)](../spatial-shape72/REDUCE.md) 及其第 71 轮原场谱簇输入。假定 \(L=\beta^{o(1)}\)。系数的逐格等式允许任意 \(L_i\ge4\)，对数及剩余 \(O_A(V)\) 估计另固定比例上端 \(A\)。

## 1　不分裂重谱的有限矩阵

对慢 \(H\) 的一个固定本征值 \(E\)，取完整等能投影 \(P_E\)，
\(R_E=(1-P_E)(H-E)^{-1}(1-P_E)\) 在补空间取逆。写 \([B]_E=P_EBP_E\) 为在簇内的矩阵，\(\{A,B\}=AB+BA\)。令
\[
 \begin{split}
    B_{2,E}&=[V_2]_E,\\
    B_{3,E}&=[D_3-V_2R_E V_2]_E,\\
    B_{4,E}&=[D_4-V_2 R_E D_3-D_3 R_E V_2+V_2 R_E V_2 R_E V_2]_E\\
       &\hspace{3em}-\tfrac12\{[V_2 R_E^2 V_2]_E,B_{2,E}\}.
 \end{split}                                                        \tag{1125}
\]
这里 \(V_2,V_4\) 由 [FRAME (1090)](FRAME.md)，\(D_3,D_4\) 由 (1116)，\(N_f\) 由 [PROJECT (1109)](PROJECT.md)。真空标量 \(s\) 由 [PROJECT (1105)](PROJECT.md) 保留。对每一中心角色 \(\chi\)，记 \(\lambda^{[E]}_{b,\chi}\) 为第 71 轮 [SPECTRUM (19)](../spatial-well71/SPECTRUM.md) 给出的这个簇中第 \(b\) 个真实转移谱值，按降序含重数。下文 \(\operatorname{eig}_b\) 取升序。则
\[
 \boxed{\quad
 -\log\frac{\lambda^{[E]}_{b,\chi}}{\Lambda}
   =h E-h^3 s+
      \operatorname{eig}_b(h^2 B_{2,E}+h^3 B_{3,E}+h^4 B_{4,E})
                        +O_E(\operatorname{poly}(L) h^5).
 \quad}                                                             \tag{1126}
\]
即使两份 \(B_{2,E}\) 的本征值异常接近，(1126) 不需额外分离假设。

为证明 (1125)，从 (1116) 提掉共同标量，再除 \(h\)。设慢算子的形式不变列为 \(P_E+Y\)，\(Y=(1-P_E)YP_E\)，以 \(P_E\) 限制为恒等。把 \(H+hV_2+h^2D_3+h^3D_4\) 作用在该列并比较补空间，有
\[
  Y=-h R_E V_2 P_E
     +h^2\big(R_E V_2 R_E V_2 P_E
              -R_E^2 V_2 P_E B_{2,E}-R_E D_3 P_E\big)+O_{\rm f}(h^3).
\]
以 \(P_E\) 左乘读矩阵，再用列 Gram
\(I+h^2[V_2 R_E^2 V_2]_E+O_{\rm f}(h^3)\)
的平方根共轭。三次项的单侧乘积变成 (1125) 的反对易子。这是慢的等距归一，独立于快首态的归一。

该计算只用了有限阶的 Schwartz 表及快 Hermite 表。[PROJECT (1104)](PROJECT.md) 的实旋转将常快首态放到移动向量，(1108) 以后的快补消元和上述慢消元都是 [REDUCE](../spatial-shape72/REDUCE.md) 所允许的形式酉选择。每阶若需继续，只须在快补用 \(\mathcal R\)，在慢补用 \(R_E\)。奇偶性也保持，因为 \(u\mapsto-u\) 对应快反射，\(\eta\) 是奇的，\(\psi_q\) 是偶的，(1116) 的慢生成元只含 \(u\) 偶次。故 \(O_{\rm f}(u^9)\) 的纯慢对角可提高到 \(O_{\rm f}(u^{10})\)，第九次非对角另作一次消元。系数费用见 [FRAME §3](FRAME.md)。在 [REDUCE §3](../spatial-shape72/REDUCE.md) 取 \(N=4\)，将到 \(u^9\) 的等距列接回原格并用谱投影与极小极大，即给 (1126)。这一步用的是原核统一余项，未对坐标 Laplacian 或规范轨道的形式级数断言收敛。

## 2　三阶非标量及四阶对数

在固定比例上端 \(A\) 下，
\[
 \begin{split}
  \|B_{2,E}\|&\le C_{A,E}L,\qquad
                 \|B_{3,E}\|\le C_{A,E}(1+L^2),\\
  B_{4,E}&=
      \frac{11 C_{\rm Ad}}{72\pi^2}\, V\log L\, E I_E
                                     +O_{A,E,G}(V) .
 \end{split}                                                        \tag{1127}
\]
其中三阶由
\[
  B_{3,E}=
     \left[Q_6-\frac{|\nabla Q|^2}{24}
             -\frac1{24}\sum_{i,a}L_{ia}^2
             - V_2 R_E V_2\right]_E+\frac{d C_{\rm Ad}}{32}I_E .
                                                                    \tag{1128}
\]
三阶的非标量项只有最后的 \(V_2 R_E V_2\) 依空间形状。共同标量 \(-s\) 可依格，在所有真实能级差中消去。特别不能把两次 \(V_2\) 经慢激发的回返当成 Born–Huang 的快标量。

证明 (1127) 时，先由 [AXIS (1056)](../small-shape72/AXIS.md) 给 \(V_2\) 的每个二次型系数 \(O_A(L)\)。在每个固定簇的有限基上，所有慢预解、微分、乘坐标作用后仍是固定数量的 Schwartz 函数，见 [REDUCE §2](../spatial-shape72/REDUCE.md)。因此两次 \(V_2\) 费用至多 \(C_{A,E} L^2\)，三次至多 \(C_{A,E} L^3=O_{A,E}(V)\)。与 \(D_3\) 的交叉至多 \(C_{A,E} L\)。原真空常数已在 (1126) 单独提出，和约化预解夹 \(P_E\) 的交叉亦严格为零。

慢算子四阶的可能对数由 [KINETIC (1112)](KINETIC.md)、[MAGNETIC (1117)](MAGNETIC.md) 给出，
\[
    D_4=C_{\rm Ad}\mathcal S_L
                        \left(\tfrac14 K+\tfrac5{12} Q\right)
                           +\mathcal E_L,\qquad
            \|[\mathcal E_L]_E\|\le C_{A,E,G} V .                   \tag{1129}
\]
此处的 \(O(V)\) 也可逐个固定慢微分单项式的多项式系数理解，未声称这些微分算子在全 \(L^2\) 上有界。令
\(A_{\rm dil}=x\cdot\nabla+3d/2\)。在 Schwartz 域有
\[
  [H,A_{\rm dil}]=2K-4Q,\qquad
      [K]_E=2E I_E/3,\qquad [Q]_E=E I_E/3.
\]
因为 \(P_E[H,A_{\rm dil}]P_E=0\)，等式对重谱的全部交叉矩阵元成立。故 (1129) 压簇后收到
\(\tfrac14\cdot\tfrac23+\tfrac5{12}\cdot\tfrac13=11/36\)
倍 \(C_{\rm Ad}\mathcal S_L E\)。代 (1111) 证 (1127)。

若只需能级差中的对数精度，取慢首能 \(E_0\) 及对应真首值 \(\lambda_0\)。慢首能简单，令 \(b_{j,0}=B_{j,E_0}\) 为标量，\(j=2,3\)。于是
\[
 \begin{split}
 -\log\frac{\lambda^{[E]}_{b,\chi}}{\lambda_0}
   ={}&h(E-E_0)+
      \operatorname{eig}_b\!\left(h^2(B_{2,E}-b_{2,0}I)
                                      +h^3(B_{3,E}-b_{3,0}I)\right)\\
     &+\frac{11 C_{\rm Ad}}{72\pi^2} h^4 V\log L\,(E-E_0)
                              +O_{A,E,G}(h^4V).
 \end{split}                                                        \tag{1130}
\]
用自伴矩阵加法的特征值 Lipschitz 上界即可。因为 \(L=\beta^{o(1)}\)，(1126) 的余项比 \(h^4V\) 小。若 \(L\) 固定，(1126) 保留全部四阶矩阵，(1130) 不足以单独分辨常数项。

## 3　与连续 Hamiltonian 的两种慢表示

[Lüscher，Nucl. Phys. B 219 (1983) pp. 250–251，式 (67)–(72b)](https://www.sciencedirect.com/science/article/pii/0550321383904364) 中的空间维数取 3。用其基 \(\operatorname{Tr}T^aT^b=-\delta^{ab}/2\)，颜色二次型为 \(N\sum |C^a|^2\)，与本文 \(C_{\rm Ad}|X|^2\) 的转换见 [LUSCHER (1080)](../small-shape72/LUSCHER.md)。先统一提取颜色因子和相应的 \(\sum |p|^{-3}\) 后，原文 (69) 两项相对系数为 \(K/3+Q/4\)。本页的移动正交快基态写法为 \(K/4+5Q/12\)。恰有
\[
   \frac13 K+\frac14 Q
      =\frac14 K+\frac5{12}Q+\frac1{24}[H,A_{\rm dil}],\qquad
   \frac{11}{36}H
      =\frac14 K+\frac5{12}Q+\frac1{36}[H,A_{\rm dil}].              \tag{1131}
\]
所以只需对慢变量作阶 \(h^3 C_{\rm Ad}\mathcal S_L\) 的酉伸缩，便能在这些表示间变换。两式都与 (72b) 的 \((25-3)/72=11/36\) 一致。单看重标以前的动能与磁能系数没有这种不变性。这里所有物理谱结论仅在所列短盒区域内，没有推出固定物理长度细化的共同质量隙。
