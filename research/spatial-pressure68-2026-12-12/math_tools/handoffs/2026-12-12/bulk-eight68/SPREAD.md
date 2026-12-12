# 不同终点的同一份噪声与三维锐上端

在 [LOCAL](LOCAL.md) 和 [MARKER](MARKER.md) 的同一原场上取一个固定紧群酉表示 \(\pi\)，先假设不可约。归一 Frobenius 范数仍用该表示自身的维数，李代数度量保持为 \(\rho\) 的度量。令
\[
 -\sum_a d\pi(E_a)^2=\mathcal C_\pi I,\qquad
 \mathscr G_3(x)=\int_{[-\pi,\pi]^3}
         \frac{e^{ipx}}{4\sum_{j=1}^3\sin^2(p_j/2)}\,\frac{d^3p}{(2\pi)^3}.
\]
\(X,Y\) 是相邻真实横片，\(h_z\) 为由 \(X\) 指向 \(Y\) 的原边，\(o\) 是横向根。全篇没有对每个端点单独选择独立的时间规。以下第一节对任意紧连通矩阵群可用，第三节起假设半单。

## 1　各路先乘回自己的逆矩阵

取从 \(o\) 到各 \(z\) 的横向确定路径表，权 \(p_\gamma\) 总和为一。每路不重复无向边，长度至多 \(m_\beta=o(\beta)\)。记
\[
   a_e=\sum_{\gamma\ni e}p_\gamma,\quad
   N_\pi=\sum_\gamma p_\gamma \pi(X_\gamma h_z Y_\gamma^{-1}),\qquad
   K_\pi=N_\pi\pi(h_o)^{-1}.
\]
定义 \(\operatorname{skew}M=(M-M^*)/2\)。有
\[
 \boxed{\quad
      \beta E\|\operatorname{skew}K_\pi\|^2
                \le(\mathcal C_\pi+o(1))\sum_e a_e^2 .
       \quad}                                                      \tag{859}
\]
这是 [COST (3)](../spatial-perimeter67/COST.md) 的一项变体，允许自由终点。若直接对变动终点的开放矩阵求平均，顶点规变会影响不同路的交叉项。

沿这一格真实 \(i\) 边同时搬运第二横片，记 \(\tilde Y\) 为搬运后的原片，则
\(\tilde Y_\gamma=h_o Y_\gamma h_z^{-1}\)。按 [COST §2](../spatial-perimeter67/COST.md) 的环境实向量与标准 Gaussian \(\xi\)，每条路径的有界光滑延拓记为 \(g_\gamma\)，满足
\[
   E_\xi g_\gamma(X+\xi/\sqrt\beta)=\pi(X_\gamma).
\]
具体是将每个正边矩阵换为靠近群时的最近点投影再取 \(\pi\)，乘平滑距离截断，最后除以 \(\alpha_\beta\)，\(\alpha_\beta=1+O(1/\beta)\)。逆向则取伴随。左右酉等变指输入的 \(\rho\) 群乘对应输出的 \(\pi\) 群乘，反演保持。独立噪声只在各根不同无向边上使用。

设 \(z'\) 为电核特征中的环境变量，取矩阵值函数
\[
       H_X(z')=\operatorname{skew}\sum_\gamma
                     p_\gamma g_\gamma(z'/\sqrt\beta-X)
                                      \pi(X_\gamma)^* .
\]
与电核的真实两半 \(v_X,v_{\tilde Y}\) 及磁半权同用，给定两个横片后
\(z'/\sqrt\beta=X+\tilde Y+\xi/\sqrt\beta\)。故两个 \(H\) 的条件均值分别是 \(-\operatorname{skew}K_\pi\) 与 \(\operatorname{skew}K_\pi\)。将带 \(H_X,H_{\tilde Y}\) 的 Gram 核与补弧的真实正算子 \(P B^{T-1}\) 取迹，得到
\[
   E\|\operatorname{skew}K_\pi\|^2
               \le\tfrac12 E\big(\operatorname{Var}_\xi H_X+
                              \operatorname{Var}_\xi H_{\tilde Y}\big).
\]
条件方差均指以上同一改权后的 Gaussian，使用 Cauchy 后可分别估计。这里没有扩展 Gauss 免投影点的数目，整段只经过一份未投影电核。

对每个条件方差使用 Gaussian Poincaré。固定一根 \(e\) 被命中，每条经过的路在该边的一阶环境导数，其平方和的 Gaussian 期望至多
\[
                \alpha_\beta^{-2m_\beta}(\mathcal C_\pi+o(1))
                            =\mathcal C_\pi+o(1).
\]
这是因为最近点投影在群上的导数为切向正交投影，按环境正交基取平方和恰为 \(\mathcal C_\pi\)，光滑截断与紧性给统一误差。其余各矩阵的算子范数最多贡献整条路的 \(\alpha_\beta^{-m_\beta}\)。右侧的逆矩阵只有酉因子，不随特征坐标变化。先在这一根边上用 \(L^2\) 三角即得到 \(a_e\sqrt{\mathcal C_\pi+o(1)}\)，再按 \(e\) 的平方求和，证明 (859)。

## 2　三维体积终点表

取固定整数 \(B\)，\(n=2B+1\)。在横向开盒 \([-B,B]^3\) 按 [FLOW (7)](../spatial-perimeter67/FLOW.md) 取从根至前方面的最小能量流和简单路径分解，面上概率为 \(n^{-2}\)。其能量记作 \(E_B\)，\(E_B\to\mathscr G_3(0)\)。将该表延长到三维体积终点。令 \(r=n2^q\asymp\beta^{2/5}\)，不超过 \(\beta^{2/5}\)。取两横坐标 \(y,z'\) 独立均匀于 \(\{0,\ldots,r-1\}\)。在面处使用
\((\lfloor ny/r\rfloor-B,\lfloor nz'/r\rfloor-B)\)，按对应条件概率抽开盒路径。在 \(s=n,2n,\ldots,r/2\) 的每一级，沿剩下一根横轴向前 \(s\) 步，走到独立均匀的切点 \(1,\ldots,s\) 时按序把两坐标换到
\((\lfloor 2s y/r\rfloor-B,\lfloor 2s z'/r\rfloor-B)\)，再走完此级。最后多走独立均匀的 \(1,\ldots,r\) 步。这个额外段不改变前面任何转弯，终点恰有 \(r^3\) 个等可能值。

全部路径长度至多 \(C r+C_B\)，直段数至多 \(C\log(2r)+C_B\)，不重复无向边。开盒外各级的最大单边命中率为 \(C/s^2\)，因为纵边的两横坐标需同时命中，横边则需命中切点和另一坐标。每级总长度至多 \(3s\)，且边集在各级间不交。最后纵段贡献至多 \(1/r\)。因而
\[
      \sum_e a_e^2\le E_B+C/n,\qquad
          \|\mu\|_2=r^{-3/2}=o(\beta^{-1/2}) .                     \tag{860}
\]
\(C\) 与 \(B\) 无关。以 (52) 沿每个直段作宽一的带状比较，再用 Minkowski，得
\[
             \|\|K_\pi-I\|\|_p
                  \le C_{p,B}\sqrt{r/\beta},\qquad p<\infty .
                                                                     \tag{861}
\]
各二进级的段长平方根之和至多 \(C\sqrt r\)，固定开盒的余量另计。这里 \(K_\pi\) 是所有终点搬回同一根后的平均，不要求其本身是群元。

## 3　从可见表恢复模中心

先取单李理想 \(\mathfrak g_j\) 上的实伴随表示 \(R_j\)。\(G\) 连通，每个理想不变。该实表示的复化不可约，因为其任一不变子空间是单李代数复化的理想。令 \(g_j=\dim\mathfrak g_j\)，\(\mathcal C_j\) 是 \(R_j\) 的 Casimir。\(R(G)\) 是各 \(R_j(G)\) 的直积，因其李代数即各理想直和且各因子连通。由此在每块上可分别对 [MARKER (851)](MARKER.md) 的 \(M\) 的对角块作最近群元投影，得一份只读两横片的 \(\widehat h\in G/Z(G)\)。非唯一时可按任一可测规则选。管状邻域内唯一且光滑。

由 (854)、(860) 以及 (861)，在 \(L^2\) 中
\[
 R_j(\widehat h) R_j(h_o)^*-I
     =\Pi_j\operatorname{skew}K_{R_j}
                          +o_B(\beta^{-1/2}) ,
\]
其中 \(\Pi_j\) 为到 \(dR_j(\mathfrak g_j)\) 的正交投影。确实，近单位的参照 \(K_{R_j}\) 作 Taylor 时，二阶余项在 \(L^2\) 中至多为 \(C_B r/\beta=o(\beta^{-1/2})\)。在共同管状邻域中替换 \(N\) 为 \(M\) 只收固定 Lipschitz 因子。管外事件由 (861) 的任意固定高矩和 (854) 的二次矩给 \(o_B(1/\beta)\) 概率，足以处理两群元的有界误差。故
\[
  \beta E\|R_j(\widehat h)-R_j(h_o)\|^2
                         \le\mathcal C_j(E_B+C/n)+o_B(1),\qquad
  \Pr\{d_{G/Z}(\widehat h,h_o Z)>\epsilon\}
                              =o_{\epsilon,B}(1/\beta).             \tag{862}
\]

令 \(\widehat h_*\) 为该中心陪集中最靠近**实际** \(h_o\) 的代表，固定歧义规则。它可在分析中使用，但有非平凡中心时并非由两片可读。对任意固定不可约表示 \(\pi\)，
\[
    \boxed{\quad
      \beta E\|\pi(\widehat h_*)-\pi(h_o)\|^2
                \le \mathcal C_\pi(E_B+C/n)+o_B(1).
           \quad}                                                   \tag{863}
\]
为证在小邻域取 \(L=\log(\widehat h_*h_o^{-1})=\sum L_j\)。由简单理想上的不变内积唯一性及不同理想正交，
\[
  \|d\pi(L)\|^2
       =\sum_j\frac{\mathcal C_{\pi,j}}{g_j}\|L_j\|^2,\qquad
   \|dR_j(L)\|^2=\frac{\mathcal C_j}{g_j}\|L_j\|^2,\qquad
             \sum_j\mathcal C_{\pi,j}=\mathcal C_\pi .
\]
常数由分别在各理想正交基上求和得出。固定小邻域内将切向量改为群弦，二阶后误差由该邻域半径乘 \(\|L\|^2\) 控制。由 (862) 先固定半径再令其趋零，可去掉误差。邻域外按固定半径的 \(o_B(1/\beta)\) 支付即可，故得到 (863)。特别对中心平凡作用的 \(\pi\)，(863) 的估计器完全可见。以上均是先对每个 \(B\) 给出一份表再让 \(B\) 增大，不需假定各 \(o_B(1)\) 已对 \(B\) 一致。
