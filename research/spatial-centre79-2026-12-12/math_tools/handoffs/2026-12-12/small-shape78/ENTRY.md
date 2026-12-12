# 内域给高谱和剩余群的接口

沿 [LINE (1299)–(1301)](LINE.md) 的固定 \(SU(N)\) 及任意固定忠实酉表示。内域 \(\mathscr X\) 全规不变，要求每根轴圈的跨簇角隙 \(\ge c h_0\)，同簇圆角径 \(\le C\eta\)，且 \(R(X)\le C_0\delta\)。给定的一根圈上满足加强了常数的条件即可。额外两轴的同簇投影角径上限 \(4\eta\) 也可加上，按 [LINE §3](LINE.md) 传至 \(H\) 表后取 \(5\eta\)。内域中 \(k=1\) 对应后块为孤立一维空间。下式也适用于任意 \(k\)，但没有预先指定 \(k\ne1\) 时应该加入哪一份慢真空。

记 \(H=S(U(n)\times U(k)),\ n=N-k,\ Q=2nk\)，
\(\mathscr A\) 是 [JACOBIAN (1308)](JACOBIAN.md) 中有非空纤维的 \(H\) 表。对一般可测域，只取纤维体积为正的表即可，由 Fubini 可测，丢掉的表对二次型无贡献。可将它换为含有这些表的任一可测 \(H\) 规不变上集，只在上端利用核的非负性。使用 [STEP (1315)](STEP.md) 的真实核 \(B_{H,h}\)，其中概率 Haar、电归一、磁半权都在原表示限制到 \(H\) 后取。对非空纤维上的每个 \(A\)，定义
\[
 \begin{split}
  \mathscr V(A)&=\tfrac Q2 w(t_A)^2-
                \operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A),\\
  {\cal T}_H&=1_{\mathscr A}\,e^{\mathscr V/2}
                      B_{H,h}\,e^{\mathscr V/2}1_{\mathscr A} .
 \end{split}                                                       \tag{1341}
\]
\(w=\ell'\) 用 [SLOPE (1335)](SLOPE.md) 的未平滑公式，\(t_A\) 取 \(A\) 任一指定轴圈的两簇实角均值之差。若在上集使用，按所需下游估计定义该上集的延拓。频率迹用 [FREQ (1324)](FREQ.md) 的 \(\mathfrak m\) 站点协变 Laplace，包含全部 \(Q\) 个实颜色。它保持 \(H\) 规不变。对 \(H\) 的物理子空间可以直接用 \(\Pi_H{\cal T}_H\Pi_H\)。

给原两端任意 \(f_j\in L^2(G^E)\)，按 [SHIFT](SHIFT.md) 先取
\(F_j=(1_{\mathscr X} f_j)^\sharp\)。用 [JACOBIAN (1313)](JACOBIAN.md) 取 \(v_j=v_{F_j}\)，则 \(v_j\ge0\) 为 \(H\) 物理表，且 \(\|v_j\|_2=\|1_{\mathscr X} f_j\|_2\)。令
\(K_\pm(X,Y)=B_{G,h}(X,Y)e^{\pm(\phi(Y)-\phi(X))/h}\)，
\(K_{\rm s}=(K_++K_-)/2\)。对 \(K=K_\pm,K_{\rm s}\)，
\[
 \boxed{\begin{split}
 |\langle f_1,1_{\mathscr X}\Pi K\Pi1_{\mathscr X} f_2\rangle|
 &\le e^{P(L)h^{797/1000}}
          \sqrt{\langle v_1,{\cal T}_H v_1\rangle
                 \langle v_2,{\cal T}_H v_2\rangle}
              +e^{-c h^{-1/50}}\|f_1\|\,\|f_2\| .
 \end{split}}                                                      \tag{1342}
\]
拿掉 \(\Pi\) 同样成立。保留或丢掉更小的支架只用于非负核上界。若使用归一于 \(\Lambda=e^{-F_0},\ F_0=O(V)\) 的物理谱，加性项除 \(\Lambda\) 仍是负指数尾。

证明。由 [SLOPE (1337)](SLOPE.md) 取
\(M_2=P(L)/\sqrt\theta,\ \theta=c h_0\)，作 [SHIFT (1332)](SHIFT.md) 两侧配方。这只需原 \(\phi\) 在短步上的二阶控制。再分别对两份近步的真二次型应用 [STEP (1323)](STEP.md)，其中端乘子 \(e^{b(X)/2}\) 按
\[
   v_{e^{b/2}F_j}(A)\ \le\
      \exp\big[Q w(t_A)^2/4+P(L)h^{797/1000}\big]\,v_j(A)
\]
移到底表，由 [SLOPE (1339)](SLOPE.md) 逐纤维成立。对每个非空纤维按 [FREQ (1325)](FREQ.md) 把 \(F_b(A)\) 换为 (1341) 的迹。各项对数费用依次至多
\[
        P(L)\left(
        h^{1957/2000}+h^{241/250}+h^{797/1000}+h^{1971/1000}
              \right).
\]
这证明 (1342)。特别在 \(L=h^{-o(1)}\) 下，上式是 \(o(h^{0.72})\)。对 \(\phi=0\) 则将 (1341) 的第一项设为零，无须同簇小径条件，且乘性误差可改为 \(e^{P(L)h^{241/250}}\)。

本结果止于真实 \(H\) 核。由 \(\operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A)\) 到单轴角势的估计以及 \(H\) 与其简单因子、圆因子的分离，须在后续分析中另行给出。本目录没有把中心商的 Haar 体积或剩余的慢真空预先消去。

## 角隙阈值 \(h^{1/15}\)

将 \(h_0\) 改为 \(h^{1/15}\)，并保持 (1335) 的导数假设，就可将 (1342) 的指数误差改为 \(P(L)h^{11/15}\)。具体地 \(\mu\ge h^{1/15}/P(L)\) 仍有 \(\delta=o(\mu^5)\)。四处费用重新核算为
\[
  M_2\delta^2/h\le P(L)h^{71/75},\quad
  \epsilon_h\le P(L)h^{251/300},\quad
  \eta^2/\theta+\delta/\mu\le P(L)h^{11/15},\quad
  R(A)^2/\mu^3\le P(L)h^{89/50}.
\]
其中 \(71/75=0.98-1/30\)。单独的 (1340) 中心行误差是 \(O(P(L)h^{7/10})\)，故要保留 (1338) 的 \(\sqrt{d(t)}\) 因子作平方比较，或先在原场用 (1337)。这样得到的对数上端仍为 \(o(h^{0.72})\)。
