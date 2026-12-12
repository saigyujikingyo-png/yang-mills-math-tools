# \(A\) 型的加强　一个时间切口与一颗孤立原子

沿 [NEAR (1624)–(1631)](NEAR.md) 的物理角，时长和长宽比任意。取 \(1<|C|<n\)，给定 \(\zeta\in Z(SU(n)/C)^3\)。对于任一不可提升分支，
\[
 \boxed{\quad
 I_{A,\zeta}(T)-I_{{\rm tor},\zeta}(T)
  \ \ge\ \frac{c_G T}{L(M/m+\log(L/m))}
                    \ \ge\ c'_G VT/L^4 .
 \quad}                                                            \tag{1632}
\]
故 [WINDING (1547)](WINDING.md) 和 [THEOREM (1614)](THEOREM.md) 中所有群均可取 \(B_G=0\)。

## 1　精确切口不移动任何一根角

按 (1631) 取总测度至少 \(T/2\) 的时间集。在其中按 \(r_{jk}=0\) 的等价关系对块分组。因为分组至多有固定有限份，存在一份分组 \(\mathcal P\) 和测度至少 \(c_G T\) 的时间集 \(E\subset[0,T]\)，使得每个 \(t\in E\) 有
\[
 \begin{cases}
         r_{jk}(t)=0,&j,k\text{ 同组},\\
         r_{jk}(t)\ge \epsilon_G r_*,&j,k\text{ 异组}.
 \end{cases}                                                       \tag{1633}
\]
取 \(t_0\in E\) 使 \(E'=E\cap[t_0,T]\) 仍有测度至少 \(|E|/2\)。用扭周期延长将原最优路的时间窗改为 \([t_0,t_0+T]\)。它的作用精确不变，且 \(E'\) 在此窗内。这个步骤使后面的竞争路只需在一个切口选择置换。

在 \(t_0\) 使用 [CYCLES §1](CYCLES.md) 的有向图，顶点为 \(\mathcal P\)，边 \(j\) 从 \(j\) 所在组到 \(\pi_0(j)\) 所在组。按顶点不重复的有向循环分解，得到后继置换 \(\pi\)。每个循环的各块属于不同组，且 \(\pi(j)\) 与 \(\pi_0(j)\) 同组。因此可以**精确地**写
\[
       \alpha_j(t_0+T)=z+\alpha_{\pi(j)}(t_0)+d_j
                                       \pmod{2\pi},\qquad d_j\in D.
\]
由 (1557)–(1558) 选实际单位分支竞争路，\(\widetilde\alpha=\alpha\)，每循环另取独立均匀的整段常 \(D\) 平移。所有选择具有相同原动能，并实现同一指定 \(\zeta\)。全段每词的比较均由 (1559) 给出，不需要在剩余时间维持 (1633)。

## 2　椭球测试和三维 Fourier 下端

固定一个循环 \(J\)，在 \(t\in E'\) 考虑 (1559) 对应的原子测度
\[
       \mu=\sum_{j\in J}\sum_{s\in S_j}
                            \delta_{\alpha_j(t)+s}
                \qquad\text{于 }\mathbb T^3 .
\]
由 (1633)，每份 \(D\) 轨上只来自一个 \(j\)，且只有 \(p\) 个点，计重数。因 \(p<|D|=p^2\)，对任一正质量点 \(\lambda\)，均可选 \(a\in D\) 使 \(\tau_a\mu\) 在 \(\lambda\) 处质量零。令 \(\nu=\mu-\tau_a\mu\)，于是 \(\nu\{\lambda\}\ge1\)。在 \(\mathsf L^{-1}\) 缩放的平坦环面度量中，\(\nu\) 的任意两个不同支撑点相距至少 \(\epsilon_G r_*\)，因为同一块内不同点的间距也至少 \(c_G/L\)。这里的 \(\lambda,a\) 只用于检验估计，可随 \(t\) 选取，不改变已选的竞争路。

取 \(\phi\in C^\infty_c(\mathbb R^3)\)，支架在单位球内，\(\phi(0)=1\)。取 \(s_0=c_2 r_*\)，\(c_2\) 充分小，只依群。在 \(\mathbb T^3\) 上将
\[
       f(\theta)=\phi\left(\frac{\mathsf L^{-1}(\theta-\lambda)}{s_0}\right)
\]
周期化。因 \(L s_0\) 充分小，各像支架无交，\(\int f\,d\nu\ge1\)。以归一 Haar 作函数 Fourier 系数，以未归一总质量作测度系数。则
\[
 \begin{split}
   \sum_b|\mathsf L b|^4|\widehat f(b)|^2
    &=\left\|\sum_i L_i^2\partial_i^2 f\right\|_{L^2}^2
                =C_\phi V/s_0 ,\\
   \widehat\nu(b)&=0\quad (b\in\mathcal R),\qquad
                       |\widehat\nu(b)|\le2|\widehat\mu(b)|.
 \end{split}                                                       \tag{1634}
\]
第一行用体积元 \(V s_0^3\) 与二阶导的 \(s_0^{-2}\)，第二行用平移和 (1554)。由 Fourier 展开及 Cauchy 不等式，
\[
    1\le 4 C_\phi\frac{V}{s_0}
                 \sum_{b\notin\mathcal R}
                       |\mathsf L b|^{-4}|\widehat\mu(b)|^2 .
\]
因此由 (1548)、(1559)，逐个 \(t\in E'\) 有
\[
   \mathbb E\{\mathcal D(B(t))-\mathcal D(B'(t))\}
    \ge V\sum_{b\notin\mathcal R}a_{\mathsf Lb}|\widehat\mu(b)|^2
                             \ge c_G r_* .                         \tag{1635}
\]
其余时刻左边非负。于是积分后至少有一个整段固定的选择使作用下降 \(c_G T r_*\)，证毕。三维测试用到真实绕数的全尾，不把固定有限个频率的下端当作与间距无关。

## 3　为何原末置换上的零点检验不够

给一个有限代数检验。取 \(n=4,p=2,\ C=\{\pm1\}\)，\(D=\pi\{(a,b,0):a,b\in\mathbb F_2\}\)，\(W_1,W_2\) 为 Pauli 对角和交换矩阵，\(W_3=I\)。两块初角为 \((0,0,-\delta),(0,0,\delta)\)。取
\[
      z=(\pi/2,0,0),\quad
      \pi_0=(12),\quad d_1=(0,\pi,0),\quad d_2=(\pi,\pi,0).
\]
(1556) 给出的实末角可取总和为零，各轴在两端的总角均为零模 \(2\pi\)。实线性插值给有此扭转的原型路。若沿原二循环直接选 (1557)，则 \(S_1\) 可为第一轴的二元子群，\(S_2=S_1+d_1\)。当 \(\delta=0\)，初时 \(\mu\) 恰为整份 \(D\)，核外每个 Fourier 系数都为零。当 \(\delta\to0\)，任一固定有限份这样的系数同时趋零。不能由一个循环包含少于 \(p^2\) 个**块**就推出严格下端。这里代数例没有声称是最优路。(1633) 只在真实最优路上保证正比例的可用切口，并用组与循环的交至多含一个块，排除这种相消。
