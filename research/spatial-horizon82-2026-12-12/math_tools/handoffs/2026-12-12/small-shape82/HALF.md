# 两种半旋商群　先按交换形式的核比较

取 \(N=4r,\ r\ge2\)。从 \(\widehat G=\operatorname{Spin}(N)\) 到 \(SO(N)\) 的向量投影记为 \(v\)。取 \(\omega\) 为 \(-I\) 的两份 Spin 提升中任意一份，它在 Spin 中是中心元且 \(\omega^2=1\)。本页取
\[
     G=\operatorname{Spin}(N)/\langle\omega\rangle,\qquad
       \zeta_i=\pi((-1)^{z_i}),\quad z\in\mathbb F_2^3 .
\]
此处 \(-1\) 是向量投影 \(v\) 的非平凡核元。计算任何向量表示的词时用选定的 Spin 提升，始终按 [WINDING (1549)](WINDING.md) 返回伴随迹。

## 1　核外的词与静止上端

对不可提升分支使用 (1553) 的最优路。将 (1546) 及末标号写为
\[
 \begin{split}
 [\widehat B_i,\widehat B_j]&=\omega^{M_{ij}},\qquad
         \widehat B_i(T)=(-1)^{z_i}\omega^{u_i}\,
                                n\widehat B_i(0)n^{-1},\\
     U_i&=v(\widehat B_i),\qquad U_i U_j=(-1)^{M_{ij}}U_j U_i ,
                       \qquad u\in\mathbb F_2^3 .
 \end{split}                                                       \tag{1578}
\]
\(M\) 是 \(\mathbb F_2^3\) 上的非零交错形式，秩二。唯一非零核向量
\(k=(M_{23},M_{31},M_{12})\)
满足 \(\ker M=\{0,k\}\)。以下按 \(b\bmod2\) 在核内或核外区分各词。

对核外的词，向量有序积 \(U(b)\) 至少与一个 \(U_i\) 反交换，故迹零。于是令 \(d=N(N-1)/2\)，有
\[
  \operatorname{Tr}\operatorname{Ad}B(b)
       =-\tfrac12\operatorname{Tr}(U(b)^2)\le N/2,\qquad
  d-\operatorname{Tr}\operatorname{Ad} B(b)
                              \ge A_N:=N(N-2)/2 .                   \tag{1579}
\]
取 [ORTHOGONAL (1577)](ORTHOGONAL.md) 的静止竞争路，指标为 \(z\)。只有 \(z\cdot b=1\bmod2\) 时它有损失 \(B_N:=4(N-2)\)。扭转只需在 \(G\) 中准确，故可用 \((-1)^{z_i}\) 的这一份提升。

若 \(z\cdot k=0\)，核内的词上竞争损失均为零，核外的词上 \(A_N\ge B_N\)。还存在一个非零奇偶类 \(f\notin\ker M\) 使 \(z\cdot f=0\)，因 \(z^\perp\) 至少二维。该类有严格优势，故按 (1552)
\[
       z\cdot k=0\quad\Longrightarrow\quad
            I_{A,\zeta}(T)-I_{{\rm tor},\zeta}(T)\ge c_G V T/L^4 .
                                                                    \tag{1580}
\]
特别地这一步也覆盖 \(N=8\) 时 \(A_N=B_N\) 的相等边界。

## 2　核向量含两根以上原轴

设 \(z\cdot k=1\)，则核内只有 \(b\bmod 2=k\) 可能产生逆向损失。若 \(r\ge3\)，有 \(A_N-B_N\ge B_N/2\)。若 \(k\) 的支撑至少含两轴，选其中两个不同单位向量 \(e_i,e_j\)。它们均在核外，且 (1552) 给 \(W_{e_i},W_{e_j}\ge W_k\)。所以按逐时刻比较，原势减静止竞争势至少
\[
     V\left\{(A_N-B_N)\sum_{f\notin\ker M}W_f-B_N W_k\right\}
                                        \ge c_G V/L^4 .             \tag{1581}
\]
两种选定的核外奇偶类已补偿 \(k\) 类，剩余四类给严格正差。此步用的奇偶和是原三轴几何权重，未作斜坐标下的频率近似。

## 3　余项所需的分类

为同时处理 \(N=8\) 与 \(k\) 为单轴的情形，选 \(i,j\) 使 \(M_{ij}=1\)。则 \(k\) 在剩下的第三轴上坐标为一。两根标准基及 \(k\) 的零一代表构成一份整基，行列式为 \(\pm1\)。按此基取 Spin 中的三根有序词 \(\widehat P,\widehat Q,\widehat R\)，投影为 \(P,Q,R\)。它们满足
\[
 \begin{gathered}
  [\widehat P,\widehat Q]=\omega,\qquad
           [\widehat P,\widehat R]=[\widehat Q,\widehat R]=1,\\
       PQ=-QP,\qquad PR=RP,\quad QR=RQ,\\
  \widehat R(T)=(-1)^{z\cdot k}\omega^{u\cdot k}
                                    n\widehat R(0)n^{-1}.
 \end{gathered}                                                     \tag{1582}
\]
第一行由中心交换子的双线性，最后一行由 (1578) 同一共轭及中心标号直接相乘。此基变换只用于分解共同中心化子。若 \(k\) 恰为单轴，它只需作一次原轴排列。下一页 [BLOCKS](BLOCKS.md) 证明在未解决的情形中，必有 \(r\) 奇且 \(r\ge3\)，并且该单轴的向量末端整体翻号。最后用 [PAIRED](PAIRED.md) 做保留动态轴的比较。
