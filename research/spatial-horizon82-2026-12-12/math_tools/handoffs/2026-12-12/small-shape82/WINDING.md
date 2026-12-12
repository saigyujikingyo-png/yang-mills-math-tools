# 指定三轴中心标号时不可提升分支的严格代价

固定紧连通群 \(G\)，李代数非阿贝尔简单，\(\pi:\widehat G\to G\) 是单连通覆盖，核 \(C\) 是有限中心子群。取同一价格 Hessian 及其拉回。空间三周期 \(4\le L_i\le L=\max L_i,\ m=\min L_i,\ V=L_1L_2L_3\)。真实平坦表、规商、势、[自由末规变定时问题 (1485)](../small-shape81/SPEED.md) 均沿用第 81 轮。指定一个 \(\zeta\in Z(G)^3\)，不对其它标号取小。

## 1　分支、障碍和主式

在真交换三元组的连通分支 \({\cal C}_A\) 中任取 \(B=(B_i)_i\)，每个 \(B_i\) 取任意一份上层提升，定义
\[
             c_{ij}(A)=[\widehat B_i,\widehat B_j]\in C,\qquad
       [u,v]=u v u^{-1}v^{-1}.                                     \tag{1546}
\]
提升的不同选择只差中心元，所以 \(c_{ij}\) 与选择无关，局部连续且取离散值，故整支恒定。按 [FIELD (1456)](../small-shape80/FIELD.md) 树规，存在逐根空间边的平坦上层提升，当且仅当三个 \(c_{ij}=1\)。称至少一个 \(c_{ij}\ne1\) 的分支为不可提升分支。可提升的分支仍可能含不能共同共轭入同一极大环面的三元组。

令 \(I_{A,\zeta}(T)\) 为该分支上的定时最小作用，若 \(\zeta\) 不保持它，按 \(+\infty\) 读取。\(I_{{\rm tor},\zeta}\) 是含单位三元组的分支上的最小作用。该支由 [COMPONENT (1474)](../small-shape81/COMPONENT.md) 给出，是共同环面型的全部三元组。对任意 \(T>0\)，每个不可提升分支满足
\[
 \boxed{\qquad
    I_{A,\zeta}(T)-I_{{\rm tor},\zeta}(T)
      \ \ge\ c_G\frac{VT}{L^4}\left(\frac mL\right)^{B_G}.
 \qquad}                                                           \tag{1547}
\]
\(c_G>0,\ B_G\ge0\) 只依固定群和归一，可对所有中心扭转和所有分支同时取。由 [NEAR](NEAR.md) 和 [ATOM](ATOM.md) 的加强，所有群均可取 \(B_G=0\)。对有界长宽比，右端总是 \(cT/L\) 量级。若一开始规定的是中间有限中心覆盖，对该覆盖不可提升的表一定也对单连通覆盖不可提升，(1547) 同样成立。

若 \(\zeta=1\)，单位常表给零代价，所有非单位分支由 [POTENTIAL (1505)](../small-shape81/POTENTIAL.md) 已有 \(cT/L\) 下端。若 \(|C|=1\)，则无 (1546) 意义下的障碍。其余需 \(1<|C|<|Z(\widehat G)|\)。由 [单连通中心表](../small-bridge79/ORBITS.md) 只余以下几类。

* \(G=SU(n)/C\) 用 [TYPEA](TYPEA.md)、[NEAR](NEAR.md)、[ATOM](ATOM.md)。[CYCLES](CYCLES.md) 另给不依赖碰撞估计的多项式界。
* \(G=SO(2l)\) 用 [ORTHOGONAL](ORTHOGONAL.md)，包括 \(D_3=A_3\)。
* \(G=\operatorname{Spin}(4r)/\langle\omega\rangle\)，其中 \(\omega\) 是两份体积元之一，用 [HALF](HALF.md)、[BLOCKS](BLOCKS.md) 和 [PAIRED](PAIRED.md)。这里 \(r\ge2\)，\(D_4\) 也在证明内。

## 2　比较所用的原频率和

令
\[
 \Omega(p)=2\operatorname{arsinh}
         \Big(\sqrt{\textstyle\sum_i\sin^2(p_i/2)}\Big),\qquad
 d=\dim G,\qquad B(b)=B_1^{b_1}B_2^{b_2}B_3^{b_3}.
\]
若换到投影表示计算 \(B(b)\)，总按上述固定顺序相乘。伴随表示不见中心交换子。由 [POTENTIAL (1504)](../small-shape81/POTENTIAL.md) 和 [SHAPE (G25)](../spatial-joint80/SHAPE.md) 的标量傅里叶系数，采用 \((2\pi)^{-3}\) 归一，
\[
 \begin{split}
 {\cal D}(B)&=V\sum_{0\ne b\in\mathbb Z^3}
        a_{Lb}\big(d-\operatorname{Tr}\operatorname{Ad} B(b)\big),\\
  Lb&=(L_i b_i)_i,\qquad a_u=-\widehat\Omega(u),\qquad
               c|u|^{-4}\le a_u\le C_0|u|^{-4}\quad(0\ne u\in\mathbb Z^3).
 \end{split}                                                       \tag{1548}
\]
这里 \({\cal D}(B)\) 指根处三圈为 \(B\) 的任一真平坦表的势。每个方向的正、负绕数都计，绝对收敛。逐轴网格求和只保留 \(Lb\)，零次项被单位真空消去。两端界对大 \(|u|\) 由 (G25) 的首项 \(1/(\pi^2 |u|^4)\) 立即成立，小指标只需下节的严格正性。特别地，任一固定有界的非零 \(b\) 的系数 \(V a_{Lb}\) 至少为 \(c_b V/L^4\)。

所需的两类真实迹公式为
\[
 \begin{split}
 G=SU(n)/C:\quad &\operatorname{Tr}\operatorname{Ad} B(b)
                  =|\operatorname{Tr}U|^2-1,\\
 \mathfrak g=\mathfrak{so}(N):\quad
        &\operatorname{Tr}\operatorname{Ad} B(b)
                   =\tfrac12\left((\operatorname{Tr}U)^2-
                                              \operatorname{Tr}(U^2)\right).
 \end{split}                                                       \tag{1549}
\]
第一行 \(U\) 为上层基本表示中的有序积，用全矩阵共轭去掉一维标量。第二行 \(U\) 是上层经 \(SO(N)\) 向量表示的积，由 \(\mathfrak{so}(N)\simeq\bigwedge^2\mathbb R^N\) 得到。即使向量表示本身不能下降到 \(G\)，改 \(U\) 的整体符号也不改第二行。价格未改用这些辅助表示，不同简单型上的给定不变内积只是相应迹度量的固定正倍数。

## 3　各绕数的热核及奇偶和

置
\[
 p_t(j)=\int_{-\pi}^{\pi}e^{-2t(1-\cos s)}e^{-\mathrm i j s}
                                      \frac{ds}{2\pi}\quad(j\in\mathbb Z).
\]
对 \(t>0\) 它为严格正的对称概率质量函数，直接展开
\(e^{-2t}\exp(t e^{\mathrm i s})\exp(t e^{-\mathrm i s})\)
即可。由 [SPECTRAL §1](../small-flat71/SPECTRAL.md) 的标量对数积分和
\(\log(1+s/v)=\int_0^\infty(1-e^{-ts})e^{-tv}\,dt/t\)，有
\[
       a_u=\int_0^\infty p_t(0)\prod_{i=1}^3 p_t(u_i)\,
                       \frac{dt}{t}>0\qquad(u\ne0).                 \tag{1550}
\]
取 Fourier 系数前，原非负积分核对角变量的总积分有限，故可交换积分。原点指标的常数项不能单独按此式计算。

对任意整数 \(a>0\)，还成立
\[
 \begin{split}
   H_{a,t}(\psi)
   &:=\sum_{n\in\mathbb Z}p_t(a n)e^{\mathrm i n\psi}
      =\frac1a\sum_{j=0}^{a-1}
             e^{-2t(1-\cos((2\pi j+\psi)/a))},\\
     &\hspace{22mm}0<H_{a,t}(\psi)\le H_{a,t}(0).
 \end{split}                                                       \tag{1551}
\]
有限采样得等式，第一行的两种写法分别给上端和严格正性。特别地
\(\sum_{n\ {\rm even}}p_t(a n)-\sum_{n\ {\rm odd}}p_t(a n)=H_{a,t}(\pi)>0\)。
对非零 \(e\in\mathbb F_2^3\) 定义
\[
  W_e=\sum_{b\bmod 2=e}a_{Lb},\qquad
  \varnothing\ne\operatorname{supp}e\subseteq\operatorname{supp}f
       \quad\Longrightarrow\quad W_e\ge W_f\ge c L^{-4}.
                                                                    \tag{1552}
\]
这是 (1550) 中按三轴独立作相应奇偶和的结果。最后一个下端保留 \(b=f\) 的零一代表。还可加强至 \(VW_f\ge c/L\)，因为取同一奇偶类中 \(|b_i|\le L/L_i\) 的全部词，每轴至少有 \(cL/L_i\) 种选择，且每份 \(a_{Lb}\ge c/L^4\)。全偶类包含原点，若用于比较，在每个 \(t>0\) 先做**两背景迹之差**，原点相消后再积分。

## 4　极小路和共同末标号

只需对被保持的分支比较。由 [SPEED (1482)–(1485)](../small-shape81/SPEED.md) 和 [SHORT §5](../small-shape81/SHORT.md)，有平坦分支的最优实路
\[
 \begin{split}
 \widehat B_i(t)&=\widehat A_i\exp x_i(t),\qquad 0\le t\le T,\qquad
            x_i(t)\in\mathfrak a,\qquad |\dot x_i(t)|\le C L_i/m^2,\\
 \widehat B_i(T)&=z_i\,n\widehat B_i(0)n^{-1},\qquad
     z_i\in Z(\widehat G),\quad\pi z_i=\zeta_i,\quad
     n\in N_{\widehat G}(\widehat K),\\
  I_{A,\zeta}(T)&=\int_0^T
     \left\{\frac V2\sum_i|\dot x_i|^2/L_i^2+{\cal D}(B(t))\right\}dt .
 \end{split}                                                       \tag{1553}
\]
这里 \(\widehat K\) 是共同中心化子单位分支的极大环面，\(\mathfrak a\) 为其李代数。下层的环面 \(K\) 取上层原像的单位分支即 \(\widehat K\)。确实沿连通提升，与各 \(\widehat A_i\) 的交换子在离散的 \(C\) 中且初值为一，故恒一，反向由局部等距即可。下层 (1478) 的共同正规化元取一份上层提升就得到 \(n\)。提升末端差值只差 \(C\)，吸收在各 \(z_i\) 中。由于 \(\pi^{-1}Z(G)=Z(\widehat G)\)，这些 \(z_i\) 都是中心元。后文构造的比较路必须实现同一个下层 \(\zeta\)，允许选择另一组上层提升。动能只需比较 (1553) 中的带权李代数速度。
