# 只读相邻两片的动量投影能否检测质量隙

远参考片的方环探针在八步圆上已经很弱。另一种读法是在每个固定物理时距块上，重新判别入口与出口两片之间的相对平移。这个读法有精确投影公式，并容许直接在正 Wilson 圆上测量一项有界的倾斜平均。它的适用性取决于空间扩盒后，两张完整空间片合计还储存多少平移信息。[对称性投影的格点多层计算](https://arxiv.org/abs/1012.2562) · [六至十步原热圆中远端探针的表现](mixed_odd_deeper_slice.md)

## 精确投影及相邻块的正量

取空间两方向平移生成的有限群 \(G\)，如 \(\mathbb Z_d^2\)，非平凡字符记为 \(\chi\)。选厚为 \(k\) 个格步的完整动态块，定义
\[
 K_{\chi,k}(x,y)=|G|^{-1}\sum_{g\in G}\overline{\chi(g)}\, T^k(x,U_g y),
 \quad K_{0,k}(x,y)=|G|^{-1}\sum_{g\in G}T^k(x,U_g y)>0 .
\]
两核分别表示 \(T^kP_\chi,T^kP_0\)，采用平移算子作用于密度的相应约定；反号约定仅将字符共轭。\(Z_\chi=\operatorname{Tr}(P_\chi T^N)\) 是该空间动量扇区的热迹，\(Z_0\) 是在 \(G\) 下平移不变的热迹。令 \(N=Jk\)、\(m_j=|K_{\chi,k}|/K_{0,k}\) 在第 \(j\) 对相邻片取值。由投影幂等和循环积分，
\[
 \frac{Z_\chi}{Z_0}
  = \mathbb E_0\prod_{j=1}^J\frac{K_{\chi,k}}{K_{0,k}}
  \le \mathbb E_0\prod_{j=1}^J m_j,\qquad 0\le m_j\le1 .             \tag{1}
\]
\(\mathbb E_0\) 的正密度正比于各段 \(K_{0,k}\) 的乘积。若 \(N=Jk+r\)，\(0<r<k\)，最后一小段同样放入投影，在上界中用其相对模至多 1，仍用原 \(N\) 的分母。要经已有混合平移量传给连续谱，须一致控制两选定方向字符均非平凡的各扇区。求和的代价至多为 \(|G|\)，在原物理位移固定的盒上是次指数。[原构造的周期作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87) · [稠密场族与纯相的谱传递](thermal_momentum_transport.md)

这个正乘积在固定空间的谱分辨率可以检验。设 \(M_k\) 为逐点取模的核 \(|K_{\chi,k}|\)。正性比较与 Hilbert–Schmidt 界给
\[
  \lambda_{*,\chi}^{k}\le r(M_k)\le
        \|K_{\chi,k}\|_{\rm HS}
        =[\operatorname{Tr}(P_\chi T^{2k})]^{1/2}.
\]
第一项可从 \(|K_{\chi,k} f|\le M_k|f|\) 迭代得到。对固定有限空间取 \(k\) 次方根，右端收敛到该扇区的最高转移本征值 \(\lambda_{*,\chi}\)。对于固定物理厚度与不断增长的空间，这个有限空间极限不能交换使用。

## 测量真实接缝重叠，并保留困难整圈的权重

给定两端，令 \(\pi_g=T^k(x,U_g y)/\sum_{g'} T^k(x,U_{g'} y)\)。为该字符选平移 \(h\)，置 \(\gamma_\chi=1-|1+\chi(h)|/2\)。将相对位移为 \(h\) 的两份相量相加并取三角不等式，得到
\[
        1-m_j\ \ge\ \gamma_\chi
                \sum_g\min(\pi_g,\pi_{g+h}).                          \tag{2}
\]
具体地，取任意两个非负模长 \(b,c\)，有 \(|b+\chi(h)c|\le b+c-2\gamma_\chi\min(b,c)\)，再对所有 \(g\) 成对平均。可在 \(\chi\) 的有限像中取最接近 \(-1\) 的相位，使每个非平凡字符都有 \(\gamma_\chi\ge1/2\)。为此采用的实际空间位移可能随盒长增长。

式 (2) 的右端可用真实路径权测下界。令 \(\Phi_h\) 为将带标签 \(g\) 的一条固定端点块路径改接为 \(g+h\) 的保 Haar 双射，\(w_g\) 为原路径的正 Wilson 权重。在该正块律上定义
\[
 a_j=\min\{1,w_{g+h}(\Phi_h\omega)/w_g(\omega)\}\in[0,1] .
\]
对逆向提议取平均亦可。对每个标签，两个正密度的逐点较小值的积分不超过两个积分的较小值，故 \(\mathbb E(a_j\mid x,y)\le\sum_g\min(\pi_g,\pi_{g+h})\)。允许先把部分辅助量条件平均。各块内部连同标签在给定界面片后独立。在完整正扩展圆上取 \(A=\sum_{j=1}^Ja_j\)，用 \(e^{-sA}\) 重新加权并归一，记所得律为 \(\mathbb P_s\)。对 \(0<s\le\gamma_\chi\)，有
\[
  \frac{Z_\chi}{Z_0}\le\mathbb E_0\prod_j(1-\gamma_\chi a_j)
                   \le\mathbb E_0 e^{-sA},\qquad
  -J^{-1}\log(Z_\chi/Z_0)\ge s\,\mathbb E_s(A/J).                    \tag{3}
\]
第二个界来自 \(\partial_s[-\log\mathbb E_0e^{-sA}]=\mathbb E_s A\)，该导数随 \(s\) 的导数为 \(-\operatorname{Var}_s(A)\)。所以固定 \(s=1/2\) 的一个正平均已经计入全圈都容易辨认平移的路径。若在原物理极限中此平均对所需的字符有共同下端 \(\epsilon>0\)，厚度 \(ak\to t>0\)，热指数至少为 \(\epsilon/(2t)\)。普通热圈的一阶均值缺少这个稀有路径控制。

另有一个直接的全圈检验。对于相同厚度、偶数 \(J\)，给定 \(\delta>0\)，称 \(m_j>1-\delta\) 为坏块。记 \(L=K_{0,k}\mathbf1_{\rm bad}\) 的逐点核。它是实对称的，且逐点非负。Schatten Hölder 不等式给任意指定块集合 \(S\)
\[
 \mathbb P_0(\text{\(S\) 内全坏})\le q_J^{|S|},\qquad
 q_J=\mathbb P_0(\text{全圆都坏})^{1/J}.
\]
证明在圆迹的 \(J\) 个位置分别使用 \(L\) 或 \(K_{0,k}\) 的 Schatten \(J\) 范数；\(J\) 偶保证 \(\|L\|_J^J=\operatorname{Tr}L^J\)。展开 \(\prod_j(1-\delta+\delta\mathbf1_{\rm bad})\) 即得 \(Z_\chi/Z_0\le[1-\delta(1-q_J)]^J\)。这里必须控制全圆受限后的正配分。低维规范模型的精确逐态和可复核字符相位、坏块之间的相关以及这个上界。[有限规范盒计算](mixed_character_blocks.py) · [数值](mixed_character_blocks.json)
