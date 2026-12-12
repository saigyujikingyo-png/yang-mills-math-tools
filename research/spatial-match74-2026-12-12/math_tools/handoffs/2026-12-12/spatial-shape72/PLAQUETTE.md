# 从一枚基本方环到首个张量谱簇

以前一轮的绕盒交换子为对照。本页**只用一个顶点处三个正向基本面**，最后可以只读其中一个面。代价是原来常阶的归一谱权变小。用 [SERIES (1)](SERIES.md) 的空间尺寸及记号。在定义算子的李代数中固定正交基，\(P_{\mathfrak g}\) 表实矩阵内积对它的投影。取同一基点 \(o\) 的三枚有向方环，按 \((i,j,k)\) 循环置换定义
\[
 Y_i=P_{\mathfrak g}(U_{jk}(o)-I),\qquad
 O_W=\sum_{i,l}W_{il}\langle Y_i,Y_l\rangle,\qquad
 B_i=[x_j,x_k],\quad Q_W(x)=\sum_{i,l}W_{il}\langle B_i,B_l\rangle .
\]
\(W\) 为实对称三阶矩阵，\(\|W\|_{\rm HS}=1\)。它给出有界、规范不变和中心中性的局域观测。在 \(SU(2)\) 基本表示中 \(Y_i=(U_{jk}-U_{jk}^{-1})/2\)，所有乘积均可由该点出发的一至两枚面组成的闭路半迹线性表示。

记 \(\Omega\) 为归一真空，\(f(O)=(O-\mathbb E_\Omega O)\Omega/\sqrt{\operatorname{Var}_\Omega O}\)，用原中性空间。令 \(P_{\beta,E}\) 为与慢问题某一固定 \(E>E_0\) 对应的整个原谱簇，\(v_0\) 是 \(H\) 的归一首态。

## 1　快方差和慢投影

取单颜色普通动量上的矩阵
\[
 \delta_i=e^{ip_i}-1,\quad [C(p)z]_i=\delta_j z_k-\delta_k z_j,\qquad
 A=\frac1V\sum_{p\ne0}\frac{C(p)C(p)^*}{2\sinh\omega(\ell_p)} .
\]
\(A\) 为实对称，用复频率时按共轭对成组。它正是 \(F_i=(d_1z)_{jk}(o)\) 在 \(\mu\) 下的单颜色协方差。旋度消灭纵向梯度，故无需另在 \(C\) 右侧补投影。按 \(p\) 平均 \(CC^*\) 得对角 4、非对角 \(-1\)，且逐项有 \(CC^*\preceq\ell_p I\)。于是
\[
       \tfrac1{4\sqrt3}I\preceq A\preceq \tfrac{\sqrt3}{2}I.       \tag{22}
\]
这里用了 \(2\sinh\omega(\ell)=\sqrt{\ell(4+\ell)}\)，以及每个方向有至少四格。

对 \(d=\dim G\)，有一致估计
\[
 \begin{split}
 \tau^{-4}\operatorname{Var}_\Omega O_W
       &=2d\operatorname{tr}(WAWA)+O(\operatorname{poly}(L)u^2),\\
 \frac{V^2}{\kappa^2}\|P_{\beta,E} f(O_W)\|^2
       &=\frac{\|P_E Q_W v_0\|^2}{2d\operatorname{tr}(WAWA)}
                    +O_E(\operatorname{poly}(L)\kappa).
 \end{split}                                                       \tag{23}
\]
这里 \(\operatorname{poly}(L)\) 与 [SERIES](SERIES.md) 同义。矩阵不要求与 \(A\) 对易，
\(\operatorname{tr}(WAWA)=\|A^{1/2}WA^{1/2}\|_{\rm HS}^2\) 有严格公共下端。

证明在 (3) 的测试向量上作乘子展开。单位面群元的矩阵指数乘积在真空图给
\[
   Y_i/\tau=F_i+\frac u{\sqrt V}B_i+u^2 C_i(x,z)
                          +O(\operatorname{poly}(L)u^3),           \tag{24}
\]
其中 \(C_i\) 对 \(x,z\) 各一次。事实上常边一次旋度为零，两个常边的二次项为交换子，混合常边和快边的项给 \(C_i\)，两快边和三常边项从 \(u^3\) 开始。矩阵余项与高阶矩的控制用 (5) 同一截尾，面乘子本身有界，除以 \(\tau\) 只损失有限幂。中心平移不改观测。由 Wick 公式，首阶均值为 \(d\operatorname{tr}(WA)\)，方差正是 (23) 第一行的主项。

为核对矩阵元，在 [REDUCE §3](REDUCE.md) 的两种谱簇 \(E_0,E\) 中都取 \(N=10\) 的正式波，经真谱投影并正交化。每一列到正式波的误差至多 \(\operatorname{poly}(L)u^{20}\)。就算乘以两份 \(\tau^{-2}O_W\) 仍余至少 \(u^8\) 的精度。由 (7)、(9)、(11)，在原图还原每一列，零阶是 \(v(x)\) 乘快常数，无一阶，二阶为
\[
            v^{(2)}(x)+\mathscr R B_1(x)v(x),
\]
\(v^{(2)}\) 来自慢簇的旋转。若先从 \(\tau^{-2}O_W\) 减去常数 \(d\operatorname{tr}(WA)\)，首项在快基态的压缩为零。因此与 \(v^{(2)}\) 的两项全消。与 \(\mathscr R B_1(x)\) 的两项在快基态取矩阵元后均为同时共轭下不变的线性函数 \(x\mapsto\mathbb R\)，故为零。这里使用李代数简单。由同一理由，(24) 中 \(C_i\) 与 \(F_l\) 的混合均值为零。余下的两慢边乘积给 \(u^2 Q_W/V\)。所有奇次项由 \(u,z\) 同时变号而消失。故每个与 \(E_0\) 相异的簇，原列上的矩阵元为
\[
 \langle v_{\beta,E},\tau^{-2}O_W\Omega\rangle
     =\frac{u^2}{V}\langle v_E,Q_W v_0\rangle+O_E(\operatorname{poly}(L)u^4).
\]
这里 \(v_{\beta,E}\) 取上述真谱正交标架，未要求其中每列都是精确本征函数。由固定维数、(22) 及 \(u^2=\kappa\) 得 (23)。若只取对角 \(W=e_i e_i^\top\)，把 \(O_W\) 换成 \(\|U_{jk}-I\|^2=2(1-\operatorname{Re}\operatorname{tr} U_{jk}/\dim\rho)\) 同样成立，因被投掉的法向分量是面弦长的二阶，故差除以 \(\tau^2\) 后从 \(u^6\) 起。

## 2　一枚半迹的定量检测

在基本 \(SU(2)\) 下，令 \(E=2^{2/3}e_T\)，\(\delta_{b,\beta}=-\log(\lambda_{b,1}/\lambda_{0,1})\)。由 [OVERLAP (29)](../small-numeric72/OVERLAP.md)，对每个单位无迹 \(W\)，有
\(\|P_E Q_Wv_0\|>0.928\)。将 \(W=e_i e_i^\top\) 分解成无迹和标量，只有无迹部分在此簇有响应，其范数为 \(\sqrt{2/3}\)。由 (22)–(23)，对充分大的 \(\beta\)，
\[
 \begin{array}{rcll}
 \|P_{\beta,E} f(O_W)\|^2&>&0.19\,\kappa^2/V^2&
                           (\operatorname{tr}W=0),\\
 \|P_{\beta,E} f(\operatorname{tr}U_{jk}/2)\|^2
                         &>&0.127\,\kappa^2/V^2.&
 \end{array}                                                       \tag{25}
\]
任一固定空间位置、方向和两种面取向均适用。平移只改变整个算子与谱测度的等价表示。对后一枚半迹的中心化归一态 \(f\)，同时对全部整数 \(n\ge0\)，原时间真空满足
\[
  0.127\,\frac{\kappa^2}{V^2}\,e^{-n\delta_{5,\beta}}
      \ \le\ \langle f,(T_\beta/\lambda_{0,1})^n f\rangle
      \ \le\ e^{-n\delta_{1,\beta}} .                               \tag{26}
\]
证明是保持五条正谱权。若允许选取依赖尺寸和 \(\beta\) 的无迹 \(W\)，五维投影映射由 (23) 有一致最小奇异值下端（在自然未归一尺度），选像平行于第一激发即可用 \(0.19\) 及 \(\delta_{1,\beta}\) 代入左侧。无需假定五个真实能量全相同。与 [OVERLAP (31)](../small-numeric72/OVERLAP.md) 的绕盒词相比，本页的读数支撑固定在原格，代价 \(\kappa^2/V^2\) 趋零。该估计未把任何裸观测认作固定物理宽度的 Ward 归一场。
