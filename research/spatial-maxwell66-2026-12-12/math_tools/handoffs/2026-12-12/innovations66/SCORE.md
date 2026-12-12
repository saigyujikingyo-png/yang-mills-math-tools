# 真实原盒中有紧支撑的闭流方向

本页的估计用于两种不同精度。高精度的真实粗边或原边记录只需下文不加记录时的 (1) 和 [FIBER](FIBER.md) 的平方和。低精度的整带估计另用 (2) 消去每个同色收缩的三次项。

## 1　原律、盒及记号

取十月给定的紧连通简单矩阵群，以下也适用于有相同真格输入的紧连通半单群。表示维数 \(q\)，实内积 \(\langle X,Y\rangle=\operatorname{ReTr}XY^*/q\)，Lie 基正交。固定普通周期的物理边长 \(R\)，格距 \(a\)，\(L=R/a\)，\(\beta\asymp_G\log(1/a)\)。按给定的概率 Haar 正边乘积和原权 \(\exp[-\beta\sum_p s_p]\) 取期望，其中 \(s_p=1-\langle U_p,I\rangle\)。令
\[
 \epsilon=\beta^{-1/2},\quad \ell=\log(2+\beta),\quad
 n=\lfloor\epsilon^{-1}\ell^{-12}\rfloor,\quad J=\lceil\ell\rceil .
\]
在任意指定中心取顶点方盒 \(D\) 半宽 \(20Jn\)，给出至少一端在 \(D\) 的正边 \(I_D\) 以外的所有原边 \(\omega\)。在以下每个应用中，所有小盒都先在同一个周期内选取。常数不依赖物理位置，充分细的阈值可依赖 \(R\)。

用 [LOG (205)](../bulk-loop61/LOG.md) 及[固定外框架切片 (260)–(262)](../bulk-loop61/DIRICHLET.md)。壳上的框架只据 \(\omega\) 选取，可先取使壳上最大边偏差最小的框架，再以固定坐标逐次选最小值打破并列。紧性和可测选取给 Borel 版本。切片取
\[
 U_e=k_x^{-1}e^{A_e}k_y,\qquad d_0^*A=0,\quad
       |A_e|<\alpha=C_*\epsilon\ell^3,\qquad B=A/\epsilon .
\]
\(d_0\) 以零壳值取顶点差分，\(d\) 为下一阶面差分。外壳 \(k\) 已固定，内部 \(k\) 保留。以充分大的固定 \(C_*\)，除概率 \(C e^{-c\ell^2}\) 外，原场在此图中且所有 \(|A_e|\le\alpha/4\)。这使用 \(Jn=O(\epsilon^{-1}\ell^{-11})\) 和固定外框架的延拓。若壳本身不合格，就令以下截断为零。

写 \(\tau=\prod_{e\in I_D}\psi(|A_e|^2/\alpha^2)^2\)，\(\psi\) 光滑取值在 \([0,1]\)，在 \([0,1/16]\) 等于一，在 \([1/4,\infty)\) 上为零。图外置零。切片积分在其像上有准确的未再归一化密度
\[
  c(\omega)e^{-\Phi(B)}\,dB\prod_{x\in D}dk_x,\qquad
  \Phi=\beta S_\omega(e^{\epsilon B})-\mathcal J(\epsilon B),\qquad
  \mathcal J(A)=\sum_e\log j(A_e)+\log\det N(A).
\]
这里 \(c(\omega)\) 包括原条件归一，\(S_\omega\) 包括穿墙原面，\(N\) 是 (261) 的相对换元矩阵。直接用该式的两组微分列，故即使后面原边记录没有规范不变性，固定内部 \(k\) 积分也正确。每个下用方向的 \(|\partial\tau|^2/\tau\) 在零点置零，逐场为 \(\beta\) 的固定幂上界，且支撑在上述例外事件内。原因是可对 \(\sqrt\tau\) 的光滑乘积直接求导。\(O(\beta^{-\infty})\) 表示小于任意指定的负幂，常数可依赖该幂。只在单个局部估计中使用这种错误，未在 \(a^{-4}\) 个盒子上取成功事件交集。

## 2　两个得分结论

取盒中一张定向正面 \(p\)，以下沿选定颜色 \(i\)，\(X_{pi}=(dB)_p^i\)。在全格上用
\[
 G(x)=(2\pi)^{-4}\int_{[-\pi,\pi]^4}
      \frac{e^{ik\cdot x}}{4\sum_j\sin^2(k_j/2)}\,dk,\qquad
 h_p=d^*(\chi G\delta_p),\qquad \partial_{pi}=D_{h_p\otimes i}
\]
对 \(B\) 求导。\(G\) 逐分量作用。截断可取以 \(p\) 为中心的光滑函数，在半宽 \(n/3\) 内为一，半宽 \(n/2\) 外为零，差分阶 \(j\) 上端 \(C_j n^{-j}\)。对距盒心不超过 \(n/20\) 的所有 \(p\)，也可共用以盒心为中心的同一截断。因 \(d_0^*h_p=0\) 且支撑在内点，方向严格保留切片。以下 \(C\) 在对数幂中表示某个固定常数。

**无附加记录的得分。** 置 \(R_{pi}=X_{pi}-\partial_{pi}\Phi\)。对中央半宽 \(n/20\) 内的每一面有
\[
             \left(E\tau |R_{pi}|^4\right)^{1/4}
                      \le C\epsilon\ell^C .                         \tag{1}
\]
亦可在似然中加入小精度的记录。设 \(Y_f=t W_f+\sqrt t\,\xi_f\)，各 \(\xi_f\) 为独立标准实环境高斯，\(0\le t\le1\)。信号可为原正边，或相同方向上无重叠的直粗边矩阵积，或每个位置至多固定次数使用的固定长度路径之和。最后一种同时要求每根原边的总使用次数有界、系数有界。取
\[
 \mathcal L=\sum_f(\langle Y_f,W_f\rangle-t|W_f|^2/2),\qquad
 R_{pi}^{Y}=X_{pi}-\partial_{pi}(\Phi-\mathcal L).
\]
则 (1) 对 \(R_{pi}^Y\) 仍成立。由图外不使用 \(X\)，下文一切含 \(\tau X\) 的量均按零延拓。

**同色条件二次矩。** 给 \(\mathscr C=\sigma(\omega,Y)\)，\(p,q'\) 均在中心半宽 \(n/20\) 内，记 \(P=dGd^*\) 为全格面投影。则
\[
 \begin{split}
 \|E[\tau X_{pi}\mid\mathscr C]\|_2
      &\le C\epsilon\ell^C,\\
 \|E[\tau X_{pi}X_{q'i}\mid\mathscr C]-P_{pq'}\|_2
      &\le C\epsilon^2\ell^C .                                     \tag{2}
 \end{split}
\]
这里是同一颜色。任意颜色的三个 \(X\) 坐标的截断乘积的条件期望有 \(C\epsilon\ell^C\) 的 \(L^2\) 上界。若 \(B_f,B_g\) 为局部的任意两个边坐标组成的 Lie 元，另有
\[
       \|E[\tau X_{pi}\langle i,[B_f,B_g]\rangle
                                      \mid\mathscr C]\|_2
                               \le C\epsilon\ell^C .                \tag{3}
\]
这些条件界在真实边缘上取范数。没有对所有固定边界或所有记录值断言同一个点态界。

## 3　确定性核和换元

写 \(U_j(x)=(1+|x|_\infty)^{-j}\)。对 \(0\le k\le3\) 有 \(|\nabla^kG|\le C_k U_{2+k}\)。在频率半径 \(\lambda\) 的二进环上，任意 \(m\) 次分部积分给 \(C_m\lambda^{2+k}(1+\lambda|x|)^{-m}\)，对环求和即可。由全格差分交换，\(\Delta=dd^*+d^*d\) 逐分量为正标量 Laplace 算子，故
\[
 \begin{split}
 |h_p(x)|&\le C U_3(x-p),\quad |dh_p(x)|\le C U_4(x-p),\\
 \|h_p\|_1&\le C n,\qquad \|h_p\|_2\le C,\qquad
                    \|dh_p\|_1\le C\ell,\\
 v_p&=d^*d h_p-d^*\delta_p,\qquad
           \|v_p\|_1\le C/n,\quad\|v_p\|_2\le C n^{-3}.             \tag{4}
 \end{split}
\]
最后一行的误差是 \(d^*[\Delta,\chi]G\delta_p\)，在截断环上逐项至多 \(Cn^{-5}\)。在 (2) 的中心盒内，\(\partial_{pi}X_{q'j}=\delta_{ij}P_{q'p}\) 精确成立，尤其 \(P_{pp}=1/2\)，这是各频率 \((\sin^2(k_r/2)+\sin^2(k_s/2))/\sum_j\sin^2(k_j/2)\) 的平均，\(r,s\) 为面方向。

换元需用逐边上端
\[
        |D_h\mathcal J(A)|\le C\alpha\|h\|_1,\qquad
        |D_hD_{h'}\mathcal J(A)|\le C\|h\|_2\|h'\|_2 .               \tag{5}
\]
第二式由 (262) 极化。为证第一式，写 (261) 的 \(P(A)\) 为 \(P_0+C_A\)，\(P_0=d_0\)，\(\|C_A\|_{2\to2}\le C\alpha\)。令 \(K_0=(d_0^*d_0)^{-1}d_0^*\)，\(K=(I+K_0 C_A)^{-1}K_0\)。由 (259)，\(K_0\) 的各行、列二范数有界，且 \(\|K_0\|\le C Jn\)。故 \(K\) 各列二范数有界，\(K-K_0=-K_0 C_AK\) 逐项至多 \(C\alpha\)。在 \(\operatorname{tr}(K D_h P(A))\) 中每边只用两端的矩阵项，替为零点值的误差至多 \(C\alpha\|h\|_1\)。零点一阶迹为零，可由每行的伴随交换子迹为零或同时共轭不变性得出。单边 Haar 项同理。

## 4　用较大的盒逐次控制三次作用

在所有用到的内部面，写 \(b_1,\ldots,b_4\) 为带有向号的 \(B\) 边值，令 \(Q_p(B)=\tfrac12\sum_{j<k}[b_j,b_k]\)。由有序积对数及 \(\operatorname{ReTr}e^X/q=1-|X|^2/2+O(|X|^4)\)，
\[
 \beta s_p=\tfrac12|(dB)_p|^2+\epsilon\langle(dB)_p,Q_p(B)\rangle
                         +O(\epsilon^2\ell^{12}) .
\]
在当前图内，余项的一、二阶边导数分别至多 \(C\epsilon^2\ell^9,C\epsilon^2\ell^6\)。下文只用图中间的紧支方向，故这些展开不需要外面是平坦场。

暂不加记录。由 (4)–(5)，将 \(p,i\) 合记为 \(u\)，\(q',j\) 合记为 \(v\)，得
\[
 \begin{split}
 R_u &= E_u-\epsilon\sum_v b_{uv} X_v,\qquad
             b_{uv}=\partial_u Q_{q'}^j,\quad
             |b_{uv}|\le C\ell^3 U_3(p-q'),\quad\partial_v b_{uv}=0,\\
 |E_u|&\le C\epsilon\ell^C,\\
 |\partial_v R_u|&\le C\epsilon\ell^C U_2(p-q')+
                         C\epsilon^2\ell^C+C n^{-3},\\
 |\partial_{q'i}R_{pi}|&\le C\epsilon^2\ell^C .                     \tag{6}
 \end{split}
\]
在第一式中只计 \(b_{uv}\ne0\) 的位置。\(E_u\) 的费用分别是 \(C\ell^3/n\)、\(C\epsilon\ell^6\|dh_p\|_1\)、\(C\epsilon^2\ell^9\|h_p\|_1\) 及 \(C\epsilon\alpha\|h_p\|_1\)。对 \(b\) 的导数恰为零，因为 \(\langle j,[i,j]\rangle=0\)。第三式用 \(\sum_x U_3(x-p)U_3(x-q')\le C U_2(p-q')\)，由半距内及倍距环直接求和。第四式的三次 Hessian 全为零，因两个变化均在同一颜色上，\([i,i]=0\) 且 \(\langle i,[i,b]\rangle=0\)。其余各项用 (4)–(5) 及四次余项。该处保留了 Wilson 作用和真实换元。

在固定 \(\omega,k\) 的切片上，以下按未再归一密度积分，之后对真边缘平均。对可用的 \(f\)，精确地
\[
                 E[\tau X_v f]
             = E[\tau\partial_v f+(\tau R_v+\partial_v\tau)f].
                                                                    \tag{7}
\]
对 \(R_u^4\) 使用 (6)，把含 \(X_v\) 的项用 (7) 展开，\(f=b_{uv}R_u^3\)。记 \(r_u=(E\tau |R_u|^4)^{1/4}\)。由 Hölder、\(\partial_v b_{uv}=0\)、\(\sum U_3U_2\le C\) 和 (6)，
\[
 r_u^4\le
     C\epsilon\ell^C r_u^3+
     C\epsilon n\ell^3\,r_u^3\max_{|q'-p|\le n,\,j} r_{q'j}
                   +C\epsilon^2\ell^C r_u^2+O(\beta^{-\infty}).    \tag{8}
\]
截断导数项只乘固定多项式，用第 1 节估计。含 \(\partial_vR_u\) 的项先对位置求和，其系数上端是
\(C\epsilon\ell^3[\epsilon\ell^C+n(\epsilon^2\ell^C+n^{-3})]\)。
递推项前的幂只需 \(\ell^3\)，来自 \(b_{uv}\) 本身。若 \(r_u\le\epsilon\) 已足够，否则除以 \(r_u^3\)，吸收二次项。逐次向外扩 \(n\)，最多 \(J\) 次。中心半宽 \(n/20\) 用共同截断，其余需要的方向用各自中心截断，均在 \(D\) 内。每次递推系数至多 \(C\ell^{-9}\)，最后剩余的粗多项式界乘 \((C\ell^{-9})^J\) 比任意负幂都小。此即 (1)。该证明没有用各盒条件均值为零的假设。

## 5　附加记录和同色收缩

在给定 \(\omega,Y\) 后，(7) 按条件期望照写，将 \(R_v\) 换成 \(R_v^Y\)。固定 \(k\) 时以 \(Y\) 为常数微分。真实联合边缘下
\[
 \partial_u\mathcal L
           =\sum_f\langle Y_f-tW_f,\partial_u W_f\rangle .
\]
给真场后它是方差 \(t\sum_f|\partial_u W_f|^2\) 的中心高斯。在本页的低精度条件下有
\[
 \Big\|\sqrt[4]{\tau}\,\partial_u\mathcal L\Big\|_4\le C\epsilon,\qquad
           \|\tau\partial_v\partial_u\mathcal L\|_2\le C\epsilon^2 .
                                                                    \tag{9}
\]
固定长度、有限重复直接由 (4)。对无重叠直段，沿任一整直线求 \(\sum |h_p|\) 至多 \(C(1+\rho)^{-2}\)，\(\rho\) 为三维横距。对同方向所有直线取平方和有限。按段分割只会使平方和减小。酉因子等距，故所有一阶导数的平方和至多 \(C\epsilon^2\)，二阶导数的绝对和用两份这样的界与 Cauchy，至多 \(C\epsilon^2\)。在固定外原边和内部框架时，含导数的因子位置有限，原环上可沿已嵌入的支撑盒分割。二次似然求导还含 \(-t\sum\langle\partial_uW,\partial_v W\rangle\)，也满足此界。

(1) 与 (9) 给有记录版的 (1)。现在所有 (7) 都条件于 \(\mathscr C\)。首次取 \(f=1\)。再对 \(X_u X_v\) 先取 \(f=X_v\) 沿 \(u\) 方向，随后 \(f=R_u^Y\) 沿 \(v\) 方向，得
\[
 E[\tau X_u X_v\mid\mathscr C]=
 (\partial_u X_v)E[\tau\mid\mathscr C]+
 E[\tau R_u^Y R_v^Y+\tau\partial_v R_u^Y
            +(\partial_v\tau)R_u^Y+(\partial_u\tau)X_v\mid\mathscr C].
\]
同色时用 (6) 最后一行、(9) 和条件 Jensen，得 (2)。图中所有 \(X\) 有 \(C\ell^3\) 上端，对三坐标乘积用一次 (7) 和 (2) 第一行即够。对 (3) 使用同一方向 \(u\) 求导，两个交换子导数的颜色内积均为零。记录项含高斯时，坏集上界按 Cauchy 和 (9) 的同样高阶矩估计。全部条件积分中未要求原内部框架在给定 \(Y\) 后仍服从 Haar。
