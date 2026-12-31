# 同一时刻能读多少个横向交区

2026-12-17。用 [PC61](WALK.md) 在 [EW87–100](../physical-correlation175/AUTONOMY.md) 的真实转移表上施加新限制。两页始终使用同一初号 \(A\)、原平稳辅助扩散及 [PC1、2](COUNT.md)。置 \(R_c=1+Xc^2,\ \ell=\log X,\ v_0=XL^2\ell\)。

## 1　两种端点下的条件律

对任意 \(0\le v\le C_0v_0\)，取
\[
 J=A(U_0),\quad K'=A(U_v),\quad
 w_{jk}=\Pr(J=j,K'=k),\quad
 \mu_j=\mathcal L(C\mid J=j).
\]
这里的 \(J\) 为起点号。\(C\) 为 EW89 的一份**共同**交区报告，读 \(U_0\)。即在时间半宽 \(w=o(L)\) 内再与 \(k_0\) 张横向整片各自厚化 \(w\) 格的带取交，约定
\[
         \log(\lfloor L/64\rfloor/\max(1,w))
                      \ge k_0 X^2\ell^4 .
 \tag{PC76}
\]
几何见 [EW27](../physical-correlation175/WINDOWS.md)。允许在给定物理前缀后选有限多个横向位置，也可直接读区内全部原边。使用同一份报告，故预先为每个号对设计的测试可并成一份，但 \(k_0\) 要用并集的总数。若不加短时包络，在 \(R_c=O(1)\) 时有
\[
  \boxed{\qquad \sup_{v,C}\sum_{j,k}w_{jk}
                      \operatorname{TV}(\mu_j,\mu_k)^2=o(1).\qquad}
 \tag{PC77}
\]
确实，先用 PC61 对任意小误差取同一张图。距离不超过 \(D\) 的关系在每行每列中均有有界项。EW93 的证明 EW94 正是对这样的关系成立。图外至多付预设误差，最后把误差送零。这里不要求 \(H(K'\mid J)=O(1)\)，因为少量未覆盖项本身可能带有很大熵。

在 [EW97–100](../physical-correlation175/AUTONOMY.md) 的短时前提和充分细条件下，对任意固定 \(\epsilon>0\)，同样有
\[
 \boxed{\qquad \sup_{v,C}\sum_{j,k}w_{jk}
        \operatorname{TV}(\mu_j,\mu_k)^2
         \le\epsilon+C_{\epsilon,C_0}\,
                        {\log(2+Xc^2)\over \ell^{1/3}} .\qquad}
 \tag{PC78}
\]
取 \(Z=(J,K')\) 于上述图距离以内，其他情况编码为一个字母。给任一端点，字母数至多 \(1+(1+D R_c^2)^{\lceil D\rceil}\)，也可用 \(M+1\)。按 EW98–99 先付字母数的对数，再用 EW94。其两条条件互信息中一条在起点，另一条在终点，终点还要用 EW90 付 \(\mu_k\) 与给定终点号的报告律之间的差。故 \(\log(2+Xc^2)=o(\ell^{1/3})\) 时 PC77 同样成立。不存在在整个网格上给定原号后强行作独立乘积的步骤。

## 2　不需要每个号对都能分开

给一份报告，按初号定义最难区分的对手距离
\[
 a_j(C)=\min_{k\ne j}\operatorname{TV}(\mu_j,\mu_k).
\]
置 \(m_A\) 为 PC16 的首个换号率达四分之一的整数辅助时长。若 \(m_A\le C_0v_0\)，在 PC77 条件下，对任一固定 \(\delta>0\) 必有
\[
       \inf_C\sum_{j:a_j(C)<\delta}p_j\ \ge\ 1/4-o(1).
 \tag{PC79}
\]
因为其余起点的非对角部分已经由 PC77 除 \(\delta^2\) 控住。还可预先给每对指定检测区，合并后在 PC76 的预算中使用。故若有一份报告使得
\(\sum_{a_j(C)<\delta}p_j\le 1/4-\kappa\)，其中 \(\delta,\kappa>0\) 固定，则下列限制成立。在一条保持 \(m_A\le C_0v_0\) 的子列上，按短时前提
\[
                    1+Xc^2\ge\exp(\eta\ell^{1/3})
 \tag{PC80}
\]
对某个 \(\eta>0\) 成立。反之，若小于此增长尺度，即
\(\log(2+Xc^2)=o(\ell^{1/3})\)，必有 \(m_A/v_0\to\infty\)。取 PC78 中 \(\epsilon=\delta^2\kappa/2\) 足够。首达时间存在，因为每个有限原格有严格正光滑密度，连通紧流形上椭圆半群收敛到均值，独立错率 \(1-\sum p_j^2>1/4\) 于充分大的层成立。

还可以给出不交的号对。画无向边于 \(\operatorname{TV}(\mu_j,\mu_k)<\delta\)。在 PC77 下按 PC79 的证明，\(m_A\le C_0v_0\) 时，可取
\[
             \text{两两不交的边数}\ \ge M/8-o(M).
 \tag{PC81}
\]
证明先取阈值 \(\delta/2\) 的图，按其连通分量 \(D\) 求和。\(w\) 是自伴非负算子 \(e^{-vH_0}\) 在原指示上的 Gram，故主块的迹至少是全一单位向量上的二次型。分量有 \(n_D\) 个号，则
\[
 \sum_{j\ne k\in D}w_{jk}\le
            (1-1/n_D)\sum_{j\in D} p_j .
\]
根据 [B11](../physical-bands140/README.md) 的边缘平方误差，\(\sum|p_j-1/M|=o(1)\)。由 PC77，\(\sum_D(n_D-1)\ge M/4-o(M)\)。每个分量沿生成树从最深一层向上，将同父的子节点两两配对，若有单剩子节点就和父节点配对，删去已经配好的节点。最终至多余一个根。每对的树距至多二，因 TV 的三角不等式得到 PC81。如果仅用 EC4 的区间边缘而不用 B11，同一证明给 \(M/10-o(M)\)。
