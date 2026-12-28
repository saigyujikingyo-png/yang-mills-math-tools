# 固定层停止与严格的三维体积上端

本页进一步改进 [B13](RECURSION.md)。在 [BRIDGE](BRIDGE.md)、[LOCAL](LOCAL.md)、[TOPOLOGY](TOPOLOGY.md)、[MARKED](MARKED.md) 和 [RECURSION](RECURSION.md) 的同一条证明上，改取 **\(x_j=b_j\)**。所有宽度和阈值按此替换，\(m\) 的下端不再依赖 \(R\)。所需的 (B7) 只对指定延拓律，改为
\[
  \sum_i I_{\nu_*}(B_i:Y_i\mid C_i)
        \le b_j^A D_\nu+C R^4 e^{-c b_j^2}.                       \tag{V1}
\]
全场相对误差可以很大。下文核对各个曾经使用 \(n_j\le e^{C x_j}\) 的位置，其中 \(n_j=R d_j\)。局部参数仍满足 \(L_{j-1}\le\log b_j,\ M_j=(\log b_j)^{\log\log b_j}\)。因 \(d_j\le e^{C b_j}\)，带任意固定多项式因子的 \(n_j^4 e^{-c b_j^2}\) 均可上控为 \(C R^4 e^{-c' b_j^2}\)。

## 1　有符号长标签对数的线性体积上端

沿用 [MARKED §2](MARKED.md) 已合格的模板场，略记 \(x=b_j=b\)。此时每个超阈面组均为小分支。无尺寸上端时仍有
\[
        \left|\log\mathcal G-\sum_i\log g_i\right|
                         \le C n_j^4 e^{-b^5}.                     \tag{V2}
\]
先按 [SPARSE §2](SPARSE.md) 逐一取得 \(e^{-b^{21}}\le g_i\le e^{b^{21}}\)。这一步只需对本组的修补体积付 [P11](../physical-rg83/GAS.md) 的单边费。与其他组修补数量无关，大盒也成立。下文给出同时取对数的证明，以免把一个超过一的绝对余项当作乘法下端。

对直径 \(>R_g=\lceil b^{35}\rceil\) 的强制标签 \(\alpha\) 记其支集 \(P_\alpha\)、库存、上界 \(k_\alpha\) 及覆盖数 \(m_\alpha\) 如 [P9](../physical-rg83/INPUT.md)。记 \(I_\alpha\) 为距其支集 \(\le2R_g\) 的全部小旗组。两个长标签若支集相交，或 \(I_\alpha,I_\beta\) 有交，记为相邻（包括自身）。先列出一批彼此支集不交的长标签，余下短标签只能在各小旗组内补足库存；不同小旗组的短标签不会接触。除以 \(\prod g_i\) 后，不受影响的短标签和恰消掉。对每一组受影响的旗，分子取不与已有长标签冲突、并恰好覆盖该组剩余库存的所有短标签之和。若覆盖不可能，项为零。该比值绝对值至多 \(e^{2b^{21}}\)，因为未除以前的短标签绝对和至多 \(e^{w|F_i|}\)。所有测试始终在同一场上进行。

按长标签的上述相邻关系取连通分支。不同分支受影响的旗组不交，故总比值精确等于一个不相容聚合物配分。聚合物 \(\gamma\) 是非空有限连通长标签集，权 \(z_\gamma\) 为其全部长标签及上述受影响组比值的乘积，内部支集有冲突者权为零。聚合物间不相容表示跨两组有相邻标签。按 [GAS §3](../physical-rg83/GAS.md) 的生成树往返计数，\(\#I_\alpha\le 1+C(B+1)m_\alpha/b^{60}\)，\(B=\lceil(\log b)^2\rceil\)，且 \(m_\alpha\ge R_g/(2B+1)\)。令 \(s_0>0\) 为原支持指数下端，故
\[
     |z_\gamma|\le\prod_{\alpha\in\gamma}k_\alpha e^{s_0m_\alpha/4}.
\]
令 \(v_\alpha=k_\alpha e^{3s_0m_\alpha/4}\)，则
\[
      \sum_{\beta\sim\alpha}v_\beta\le e^{-b^6} m_\alpha,
      \qquad \sum_\alpha v_\alpha\le n_j^4e^{-b^6}.                 \tag{V3}
\]
的确，相邻必使 \(P_\beta\) 接触 \(P_\alpha\) 的 \(C b^{65}\) 邻域，因为旗组直径 \(\le Cb^{63}\)。该邻域点数至多 \(b^{a}m_\alpha\)，由 \(\# P_\alpha\le C(B+1)^4m_\alpha\) 得到。在每一点用 (P9) 和长标签余下四分之一指数，足以吸收所有固定多项式。全体求和则只需遍历全部细站点。

取 \(h_\gamma=(s_0/8)\sum_{\alpha\in\gamma}m_\alpha\)。固定长标签 \(\alpha\) 有
\[
       \sum_{\gamma\ni\alpha}|z_\gamma|e^{2h_\gamma}\le v_\alpha .
\]
每一连通集选一棵以 \(\alpha\) 为根的生成树，去掉不同孩子子树不得重叠的限制。按树高归纳，孩子根各不相同，因此树和上端为 \(k_\alpha e^{s_0m_\alpha/2}\prod_{\beta\sim\alpha}(1+v_\beta)\le v_\alpha\)。这也给
\(\sum_{\gamma'\not\sim_{\rm comp}\gamma}|z_{\gamma'}|e^{2h_{\gamma'}}\le h_\gamma/2\)，这里求和取不相容者，含自身。

为直接核对对数，先限有限聚合物族。对任意子族 \(\mathcal A\) 的配分 \(\Xi(\mathcal A)\)，移除 \(\gamma\) 后有
\[
 \frac{\Xi(\mathcal A)}{\Xi(\mathcal A\setminus\{\gamma\})}
      =1+z_\gamma\,\frac{\Xi(\mathcal A\setminus N[\gamma])}
                         {\Xi(\mathcal A\setminus\{\gamma\})}.
\]
按族大小归纳，逐个移除其余邻居，用先前各对数绝对值上端 \(2|z_{\gamma'}|e^{h_{\gamma'}}\)，上述第二项绝对值至多 \(|z_\gamma| e^{h_\gamma}\le1/2\)。最后一个不等式用 \(h_\gamma\gg1\) 和自身项界。故比值为正且对数绝对值至多 \(2|z_\gamma|e^{h_\gamma}\)。逐个求和由 (V3) 得到 (V2)。可数族由绝对收敛过限，短标签和仍使用完整原值。

据此 [M4、M5](MARKED.md) 中 \(\varepsilon\) 统一换成 \(C n_j^4 e^{-b^4}\)，因为 [P12](../physical-rg83/GAS.md) 的作用截断在每一细起点有 \(C b^3 e^{-c b^5/(1+\sigma_j^{-1}+B)}\) 上端。条件交换中此处的全场对数误差只在 (M6) 出现一次。

## 2　稀疏计数与顶层的边界

[原 (P14)–(P16)](../physical-rg83/CELLS.md) 的棋盘法按占用比例消去总体积，单点费用没有 \(\log R\)。其后每个指定 \(l\) 点同时坏的 \(e^{-M l}\) 界不变。在 (L1) 计算指数矩时，将所有不交点集族的正和放大到全部点集的乘积。每个候选连通点集大小 \(u\ge Q\)，收费 \(e^u 2^u e^{-Mu/2}\)，因为原来不交，指定的坏点数可以直接相加。由根和树往返得
\[
  \log E_{P_*}e^{M_{\rm all}}
      \le n_j^4\sum_{u\ge Q}(2D_0+1)^{8u} e^u 2^u e^{-M u/2}
      \le C n_j^4 e^{-c b^2}.
\]
这里 \(M=b^{o(1)}\)，只用 \(Q\ge b^2\) 和 \(M/\log b\to\infty\)。由变分原理，\(E_{\nu_*}M_{\rm all}\le D_\nu+C n_j^4 e^{-c b^2}\)。同样，(M3) 中的记录熵余项换为 \(C n_j^4 e^{-b^3}\)。

顶层 \(N\) 上无需全空间不存在大分支。按 [TOPOLOGY §4](TOPOLOGY.md) 同一量词，对任一指定起点属于 \(\mathcal D_N\) 大分支的概率至多 \(e^{-20 b_N^2}\)，可任意增大 20。选含该点的 \(Q_1\) 个连通起点即可，故没有全局选根系数。此处 \(\nu\) 仍是第 \(j\) 步选择的延拓律，在顶层只用每个弧的精确边缘。

令 \(s=\lceil e^{b_N^2}\rceil\)。若 \(n_N<4s\)，直接按全格点并集和 \(m_N\le C n_N^4\) 得 \(E_\nu m_N\le C n_N^4 e^{-c b_N^2}\)。否则把每条周期切为 \([s,2s]\) 的段。删除距所有分界面两层以内的边、面和必要邻面，数量至多 \(C n_N^4/s\)。把有大分支起点的盒内边、面也全删，每个这样的点至多支付 \(Cs^4\)。剩余各实心内盒的基准场有完整小面资料。用 [TOPOLOGY §1](TOPOLOGY.md) 的局部平凡化，各自与整环全一参考数据完全匹配。具体地，规变边到单位分支并取匹配小面的边提升后，用覆盖群路径逐边连到一，各面比较沿路径自动匹配。不同盒的顶点不相交，盒外不要求匹配。由此
\[
       E_\nu m_N\le C n_N^4/s+C n_N^4 s^4 e^{-20 b_N^2}
                   \le C n_N^4 e^{-c b_N^2}.                       \tag{V4}
\]
(T1) 是逐样本的局部计数，各尺度仅要求 \(d_k\gg b_k^{a}\)，故原样成立。代入 (V4) 和新的 (L1)，得
\[
           E_\nu m_j\le C b_j^{a_2}
                             (D_\nu+R^4e^{-c' b_j^2}).
\]
于是 (M2)、(M3)、(M6) 也都有至多 \(C R^4\exp(-c''b_j^2)\) 的余项。

## 3　交换只收局部积分体积

[PIN (P21)–(P22)](../physical-rg83/PIN.md) 行和、质量与距离全为局部常数。只须在 (M7) 的远组混合差中将 (P23) 的全盒 \(n_j^4\) 换成带体积。令 \(l_i\) 为 \(J_i\) 内细边数加粗胞数。每次插值只涉及接触自由区的好变量，均在 \(J_i\)，速度范数至多 \(C\sqrt{l_i}\)。用 Hessian 行和 \(b^3\) 得两个梯度范数各至多 \(C b^3\sqrt{l_i}\)。所以 (M7) 中独立于模板的对数费用是
\[
   C b^6 l_i e^{-D_0/(5 b^{11})},\qquad
                     \sum_i l_i\le C n_j^4.
\]
没有在这里再用一次全场 (M5)。其余步骤按标记点计数或用条件散度，故 (V1) 成立。

## 4　结算及所有格距

[递推](RECURSION.md)中 \(p=R/(2\lambda_j)\)，故 (B8) 右端现在为
\[
        D_j=2 b_j^A\lambda_j H_t/t+C R^3\lambda_j e^{-c b_j^2}.
\]
(B9) 对后项求和至多 \(C R^3\)，(B11) 对前项仍然可吸收。给定 \(\tau>0\)，取 \(v\) 使 \(t=4/d_v\le\tau\)，再固定充分大的 \(m\ge2v\)，使所有要求成立。该层和全部常数均与 \(R,N\) 无关。由 (B10) 得 \(H_\tau\le H_t\le C_\tau R^3\)，对 \(N\ge m\) 成立。

对 \(N<m\) 用一层电核。令 \(n=R d_N\)，\(k_\beta(g,h)=e^{-\beta s_G(gh^{-1})}\)。由 \(T=P M k_\beta^{\otimes 3n^3} M P\) 且左右乘的是收缩，各奇异值至多为该电核张量积的相应奇异值。常函数检验给 \(\|T\|\ge e^{-C\beta n^3}\)。\(\beta\) 在这批有限层统一有界。对每个固定 \(\alpha>0\)，\(\operatorname{Tr} k_\beta^\alpha\) 一致有界。把指数中的矩阵点积展开，截到 \(l\) 阶的核秩至多 \(C_0^{l+1}\)，算子范数尾至多 \(C_1^{l+1}/(l+1)!\) 乘一常数。按相邻截断秩之间的指标对奇异值的 \(\alpha\) 次幂求和即得。用 \(\alpha=\tau d_N/2\) 得 \(S(\tau/2)\le C_{\tau,m}R^3\)。由热权的 Jensen 不等式
\[
         H_\tau\le 2\log\operatorname{Tr}\rho_\tau^{1/2}
                      =2S(\tau/2)-S(\tau).
\]
合起来得到
\[
 \boxed{\qquad\sup_N\sup_{u\ge\tau}H_u\le C_\tau R^3 .
        \qquad}                                                  \tag{V5}
\]
同格 \(S(u)\le H_u\)，\(0<u\le R\) 时 \(J_R(u)\le S(u)\)。任何固定 \(u\) 的常数允许依赖该时长，未给 \(u\to\infty\) 的热压指数。
