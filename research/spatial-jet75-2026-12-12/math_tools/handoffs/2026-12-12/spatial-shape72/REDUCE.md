# 从测试展开到真实谱的任意固定阶

接 [SERIES (1)–(7)](SERIES.md)。等式若冠以“形式”，只表示逐个有限阶的系数恒等。\(H\) 作用于 \(\mathcal K=L^2(\mathfrak g^3)^{\operatorname{Ad}G}\)，用 [第 71 轮 (18)](../spatial-well71/SPECTRUM.md) 的归一。用 \(P=\mathscr P\) 表快基态投影，\(Q_f=I-P\)。下面用到
\[
        P\mathcal T_2P=-H,\qquad
        \mathscr R=Q_f(1-B)^{-1}Q_f,\qquad
        \|\mathscr R\|\le C L .                                    \tag{8}
\]
第一式由 [快模计算](SECOND.md) 推得，亦可在 (6) 的 \(u^2\) 阶直接验证。除常值磁项和慢平移外，只有快磁 Hessian 的线性项，其压缩为零。逆作用在补空间，每个有界次数的 Hermite 空间不变。

## 1　先分离快模

用形式酉共轭 \(e^{-u^j S_j}\mathcal T e^{u^j S_j}\) 递增消除 \(P,Q_f\) 间的非对角系数。初始 \(j=2\)。设当前 \(j\) 阶自伴系数为 \(C_j\)，取
\[
          S_j=\mathscr R C_j P-P C_j\mathscr R .
\]
在 \(Q_f,P\) 块，\([B,S_j]=-Q_f C_jP\)，另一块由对称性得到。这里各阶系数只在 (3) 上作用，形式乘积每阶有限。未对无界微分算子取真实指数。每个 \(S_j\) 在核上反对称，系数保持空间 (3) 且只花多项式费用。由 (7)，各 \(S_j\) 在快反射下仍有第 \(j\) 阶的奇偶性。于是变换后的 \(P,P\) 块仅含 \(u\) 的偶次，写成
\[
   {\cal B}(\kappa)
       =I-\kappa H+\kappa^2 F_2+\cdots,\qquad
   F_2=P\mathcal T_4P+P\mathcal T_2\mathscr R\mathcal T_2P .
 \tag{9}
\]
特别地，\(u^3\) 阶纯快奇项虽可作用到快激发，但不进入 (9) 的二次系数。取慢空间上的形式对数
\[
         {\cal D}(\kappa)=-\kappa^{-1}\log{\cal B}(\kappa)
              =H+\kappa(\tfrac12H^2-F_2)+\cdots .
 \tag{10}
\]
对数在常项为单位的单个形式算子处展开，不涉及将不同阶系数当成对易量。

## 2　再分离一个连续谱簇

取 \(H\) 的任一固定本征值 \(E\)，\(P_E\) 为整个重谱的投影，\(Q_E=I-P_E\)。这里“连续”指变量 \(x\) 取连续值，\(H\) 的谱本身为离散谱。约化预解
\[
           R_E=Q_E(H-E)^{-1}Q_E
\]
在慢空间有界，并将 Schwartz 的不变函数送入相同空间。说明如下。\(H\) 的型支配 \(c|x|\)，见 [READOUT (38)](../spatial-well71/READOUT.md)。给 \((H-E)v=f\)，\(v\in\operatorname{Dom} H\)，先对本征函数取 \(f=0\)，再取 Schwartz 的 \(Q_E f\)。以 \(w=\min(\langle x\rangle^m,A)\) 将等式配 \(w^2 v\)，得到
\[
 \langle wv,(H-E)wv\rangle
   =\operatorname{Re}\langle wv,wf\rangle+
                           \tfrac12\||\nabla w|v\|^2.
\]
因 \(|\nabla w|\le C_m w/\langle x\rangle\)，大球外由线性下端吸收，在固定球内权有统一上端。故每个 \(m\) 下 \(\|\langle x\rangle^m v\|<\infty\)。对 \(-\Delta v=2(f+Ev-Qv)\)，\(Q\) 为四次势，在单位球用内部 \(H^2\) 估计，乘任意固定多项式权后按有限重叠求和可得全部二阶导数的各阶矩。微分方程后归纳，并用 Sobolev 嵌入即可。所有常数均只与固定慢问题和输入有关。对 (3) 中多项式依赖 \(L\) 的线性组合逐项做，慢函数基随阶改变，数量仍与 \(L\) 无关。

对 (10) 从 \(\kappa^1\) 起重做第 1 节的共轭，在第 \(j\) 阶系数 \(C\) 取
\(S=-R_E C P_E+P_E C R_E\)。此处主算子是 \(H\)，故符号与第一步相反。得到在 \(\operatorname{im}P_E\) 上的有限阶自伴矩阵
\[
  \mathsf D_{E,L}(\kappa)=E I+
       \sum_{j\ge1}\kappa^j \mathsf D_{E,L,j},\qquad
  \mathsf D_{E,L,1}=P_E(\tfrac12H^2-F_2)P_E ,
 \tag{11}
\]
每个固定阶系数的范数为 \(\operatorname{poly}_{E,j}(L)\)。构造中没有在某个 \(L\) 的二次分裂内求逆，允许各向异性尺寸改变甚至使形状系数相等。

## 3　投到原格，不用级数收敛

取 \(N\ge1\)，令
\[
  D^{[N]}=\kappa E I+\sum_{j=1}^{N-1}\kappa^{j+1}\mathsf D_{E,L,j}.
\]
设 \(\lambda^{[E]}_{b,\chi}\) 为第 71 轮 (19) 对应于 \(E\) 的真实第 \(b\) 个谱值，按转移谱值降序。记 \(\operatorname{eig}_b\) 为自伴矩阵从小到大排列的第 \(b\) 个值。则
\[
 \boxed{\qquad
 -\log\frac{\lambda^{[E]}_{b,\chi}}{\Lambda}
       =\operatorname{eig}_b(D^{[N]})
            +O_{E,N}\big((1+L)^{C_{E,N}}\kappa^{N+1}\big) .
 \qquad}                                                           \tag{12}
\]
这对 (1) 的任意序列和全部特征标成立，系数不随 \(\chi\) 改变。

证明取两次形式酉变换的合成，在 \(\operatorname{im}P_E\) 上从有限慢表送到快慢全表。保留 \(u^0,\ldots,u^{2N+1}\) 后接 \(\mathcal I_{\beta,\chi}\)，记该有限列为 \(U\)，令 \(M=\exp(-D^{[N]})\)。由 (4)–(11) 的逐阶消元，
\[
        U^*U=I+O(\epsilon),\qquad
        \|\mathcal T U-U M\|\le C\epsilon,\qquad
        \epsilon=\operatorname{poly}_{E,N}(L)\kappa^{N+1}.
\]
因 \(M\) 是有限维矩阵，取真指数时余项亦在此界内。以 \(P_\beta\) 表原等型空间内所选的整个簇。由第 71 轮 (19) 对该簇及相邻序号的结论和 (1)，余谱与 \(M\) 中任意谱值距离均至少 \(c_E\kappa\)，且 \(P_\beta\) 的秩等于 \(\operatorname{rank}P_E\)。对 \(M\) 对角化，逐列用谱定理，
\[
         \|(1-P_\beta)U\|\le C_E\epsilon/\kappa,\qquad
         G=U^*P_\beta U=I+O(\epsilon+\epsilon^2/\kappa^2).
\]
\(U^*P_\beta\mathcal T P_\beta U=G M+O(\epsilon)\)。故用 \(P_\beta U G^{-1/2}\) 作真正交标架，压缩为 \(G^{1/2}MG^{-1/2}+O(\epsilon)\)。由 \(\|M-I\|=O_E(\kappa)\)，该式等于 \(M+O(\epsilon+\epsilon^2/\kappa)\)。因 \(\epsilon=o(\kappa)\)，极小极大和正区间上的对数 Lipschitz 估计证明 (12)。

固定 \(L_i\) 时，(12) 还给单个有序谱值的全部整数阶渐近系数。对矩阵形式表先去掉前面共有的标量级，提出首次分裂的幂，按其不同常本征值作第 2 节一样的有限维消元。每次真分裂降低剩余重数，永远不分裂的部分所有系数均标量。固定截断的形式计算用有限维矩阵 Taylor 和谱比较即给有序系数。这里只断言逐有限阶的余项，不断言级数求和或由它恢复中心通量的指数小分裂。
