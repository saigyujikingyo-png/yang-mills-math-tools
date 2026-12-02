# 开放 Wilson 时间盒的精确倍增与探针外的传播

取有限周期空间格，所有空间面与时间面都开着，两个时间端面固定为同一平坦构型。两端各留 \(r\ge1\) 层动态传播，内侧两张测量切片相距 \(n\) 步。把中心切片间距加倍后，端面缓冲层仍取 \(r\)。对这个实际 Wilson 系综，全部连通关联组成的正算子满足精确的倍增公式。它也给出只测有限组方环时逃到其张成空间之外的总平方范数。[Lüscher 的正转移构造](https://doi.org/10.1007/BF01614090) · [固定空间边界场的 Schrödinger 泛函](https://arxiv.org/abs/hep-lat/9207009) · [本项目的热浴实测](open_gram_measurements.md)

## 切片、归一化与倍增

在规范不变切片 Hilbert 空间内，记单步对称转移为 \(T\)，端面边界态为 \(\delta_y\)（对规范轨道平均）。\(h=T^r\delta_y/\|T^r\delta_y\|\) 是处处正的连续函数。所有式子在 \(T\) 乘正常数后不变。设
\[
 B=T^n,\quad v=Bh,\quad a_n=\langle h,v\rangle,\quad
 M_n=B-vv^*/a_n,\qquad G_n=M_n/a_n .
\]
由 \(B\) 的 Cauchy–Schwarz 不等式，\(M_n\ge0,\ M_nh=0\)。记乘法探针为 \(F_i\)，实有界，以 \(\mu_{n,i}=\langle hF_i,T^n h\rangle/a_n\) 表示任一内侧切片的期望。两切片的连通矩阵为
\[
 K_{n,ij}=\langle h F_i,G_n(hF_j)\rangle,\qquad
 K_{0,ij}=\operatorname{Cov}_{h^2}(F_i,F_j).
\]
每个 \(n\) 都用本时间盒的均值来中心化。有限空间体积上的 Wilson 核连续、严格正，所以 \(h\) 有正下界。有界规范不变探针乘 \(h\) 在物理空间中稠密。

令 \(P_v=vv^*/\|v\|^2\)。代入 \(B=M_n+vv^*/a_n\) 与 \(B^2h=M_nv+\|v\|^2v/a_n\)，展开并消去交叉项，得到
\[
 \boxed{\quad M_{2n}=M_n(I-P_v)M_n,\qquad
 G_{2n}=j_n^{-1}G_n(I-P_v)G_n,\qquad
 j_n=\frac{a_{2n}}{a_n^2}=\frac{Z_{2r+2n}Z_{2r}}{Z_{2r+n}^2}\ge1 .\quad}
\]
其中 \(Z_s=\langle\delta_y,T^s\delta_y\rangle\)，不等式来自 \(\|h\|=1\)。于是 \(\|G_{2^d n}\|\le\|G_n\|^{2^d}\)。\(G_n\) 的范数取遍一个含 \(h\) 的闭约化对称扇区时，同样成立。恒等边界允许选零动量、立方群标量。空间一形式中心翻转把恒等端面送到具有不同绕线 holonomy 的平坦构型。三个探针都中心中性，但 \(hF_i\) 可含不同电通量。若要单独覆盖中心中性扇区，可改成各端独立平均中心轨道，取 \(h\propto T^rP_{\rm center}\delta_y\)。实测使用固定恒等端面。

有限体积下，记该扇区真空与第一激发的转移本征值为 \(\lambda_0,\lambda_1\)，真空单位向量为 \(h_0\)，\(d=|\langle h,h_0\rangle|>0\)。有
\[
 (\lambda_1/\lambda_0)^n
 \le \|G_n\|=\sup_F K_n(F,F)/K_0(F,F)
 \le d^{-4}(\lambda_1/\lambda_0)^n.
\]
左界由秩一扣除的极小极大原理及 \(a_n\le\lambda_0^n\) 得出。右界对 \(f\perp h\) 写 \(\langle f,M_n f\rangle=\inf_z\langle f-zh,B(f-zh)\rangle\)，选择 \(z\) 消去真空分量。由 \(|\langle h_0,f\rangle|\le\sqrt{1-d^2}\|f\|\) 有 \(\|f-zh\|\le\|f\|/d\)，再用 \(a_n\ge d^2\lambda_0^n\)。对单一 \(F\)，\(a_n^2K_n(F,F)\) 是 \((\wedge^2 T)^n\) 在 \(h\wedge(hF)\) 上的矩阵元，故它含成对本征值的乘积。有限缓冲层也影响这一探针的谱权。

若可以在一组趋细、趋大格上证明母空间 \(\|G_n\|\le q<1,\ na_t\to\ell>0\)，则其有限空间真空在所覆盖的扇区有一致物理下界 \(-\log(q)/\ell\)。选择有限探针后得到的广义本征值是母空间范数的下界。下面的等式量化两者之间的一部分差额。[格点广义本征值法](https://arxiv.org/abs/0902.1265)

## 用相邻三种盒长量出子空间外的平方范数

设 \(g_i=(F_i-\mu_{0,i})h\)，\(\Pi\) 投影到 \(\{h,g_1,\ldots,g_k\}\) 的张成空间。若 \(K_0\) 奇异，先限制到其值域。写 \(\Delta=\mu_{2n}-\mu_n\)。则
\[
 \boxed{\quad
 L_{ij}=\langle (I-\Pi)G_ng_i,(I-\Pi)G_ng_j\rangle
      =j_n(K_{2n}+\Delta\Delta^*)_{ij}-(K_nK_0^{-1}K_n)_{ij} .
 \quad}
\]
从倍增式移项，\(P_v\) 的贡献由 \(\langle g_i,G_nv\rangle/\|v\|=\sqrt{j_n}\Delta_i\) 给出。投影到已知 \(g_i\) 的 Gram 矩阵为 \(K_nK_0^{-1}K_n\)。沿 \(h\) 的分量恒为零。这给出了遗漏方向的总平方范数，无须先猜出遗漏的方环形状。

还有一条独立校验。设单侧边缘测度为 \(\pi_n=hT^nh/a_n\)，以 Haar 为参考。由 \(\pi_0=h^2\) 得到 \(j_n=1+\chi^2(\pi_n\|\pi_0)\)。把密度比正交投影到已知探针，可得
\[
 j_n\ge 1+(\mu_n-\mu_0)^*K_0^{-1}(\mu_n-\mu_0).
\]
若 \(s=\|\Pi G_n\Pi\|\)，\(e^2=\|K_0^{-1/2}LK_0^{-1/2}\|\)，\(c\) 是 \((I-\Pi)G_n(I-\Pi)\) 的范数上界，则
\[
 \|G_n\|\le\frac{s+c+\sqrt{(s-c)^2+4e^2}}{2}.
\]
这是对两个正交分量的二次型作 Cauchy–Schwarz 后得到的 \(2\times2\) 极大本征值。要证明 \(\|G_n\|<q\)，充分条件是 \(s,c<q,\ e^2<(q-s)(q-c)\)。一个完全藏在补空间内的慢态不贡献 \(L\)，所以 \(c\) 必须单独控制。

## 有限 Wilson 空间格上的补空间界

若要实际补入一个已发现的遗漏方向，可依次加入 \(G_n g_F,G_n^2g_F,\ldots\)。其等时内积能由原来的方环和更多盒长直接重建。写 \(B'=T^n/a_n,\ u=B'h\)，于是 \(G_n=B'-uu^*\)。令 \(\alpha_k=a_{kn}/a_n^k,\ d_k=\mu_{kn}(F)-\mu_0(F)\)，并令 \(b_k=\alpha_k d_k,\ c_k=\alpha_k[K_{kn}(F,F)+d_k^2]\)。对实探针 \(g_F=(F-\mu_0)h\) 有形式幂级数等式
\[
 \sum_{k\ge0}z^k\langle g_F,G_n^k g_F\rangle
  =\sum_{k\ge0}c_kz^k
   -z\,\frac{\big(\sum_{k\ge0}b_{k+1}z^k\big)^2}{\sum_{k\ge0}\alpha_{k+1}z^k}.
\]
将 \(I-zG_n=I-zB'+zuu^*\) 的逆作一次秩一更新便得此式，分母常数项为 1。记左侧系数为 \(m_k\)。在 \(\{g_F,G_ng_F,\ldots,G_n^{d-1}g_F\}\) 张成的空间，完整算子的最大 Ritz 值是 Hankel 矩阵对 \((m_{i+j+1}),(m_{i+j})\) 的最大广义本征值（除去零范数方向）。它随 \(d\) 增大，趋于该探针可见的真实谱上边缘。实际的二次矩下界 \(m_2/m_1\) 已足以分辨粗格的归一放大。更高次需要新的盒长与受控归一误差。[定向范数下界](open_norm_check.md)

对 \(SU(2)\) 把时间卷积按平凡表示归一化，写 \(T=MDM\)，\(M=\exp[-\beta\sum_{p\ {\rm space}}(1-P_p)/2]\le1\)。\(D\) 在规范不变电自旋基对角，每条边的因子为 \(r_l=I_{l+1}(\beta)/I_1(\beta)\)，\(l=2j\ge0\)。令 \(P_J\) 保留每边 \(l<J\) 的所有表象与不变量张量，\(A=MDP_JM\)。\(R=T-A\) 为正且
\[
 \|R\|\le\delta_J=\sup_{l\ge J}r_l
 \le\frac{(\beta/2)^J}{(J+1)!}\qquad(J\ge\beta/2).
\]
由 \(I_{l+1}\) 的逐项正级数得此界。对指定 \(n\)，扩大探针空间至含 \(h\) 及 \(\operatorname{Ran}(T^kMP_J)\)，\(0\le k<n\)。任意与它正交的 \(f\) 满足 \(AT^kf=0\)。逐步有 \(T^nf=R^nf\)，故
\[
 c\le\delta_J^n/a_n\le(\delta_J/a_1)^n .
\]
有限体积可把这些连续函数除以 \(h\) 写成有界探针，且可按约化扇区投影。对固定盒，\(a_1\) 也有粗下界。令 \(z(\beta)=2I_1(\beta)/\beta\)，空间边数为 \(N_e\)、空间面数为 \(N_p\)。单步核介于 \(u=e^{-2\beta N_p}(e^{-\beta}/z)^{N_e}\) 与 \(U=(e^\beta/z)^{N_e}\) 之间。至少一次缓冲传播给 \(\max h/\min h\le U/u\)，故 \(1=\int h^2\le(\max h)\int h\le (U/u)(\int h)^2\)，\(a_1\ge u^2/U\)。这给可终止的有限盒尾部截断。子空间大小及此下界对 \(N_e,N_p\) 的依赖仍太大，无法沿物理格距轨迹维持结果。[格点电基的有限截断比较](https://arxiv.org/abs/2103.08661) · [十月提交的规范作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean)

## 空间体积与原连续纯相

固定 \(r\) 的一个代价可以精确看见。取同一正核和同一 \(h_*\ne h_0\) 的 \(N\) 个独立副本。令 \(\alpha=\langle h_*,(T/\lambda_0)^nh_*\rangle<1\)。产品模型的有限空间谱隙与 \(N\) 无关，然而同一秩一交错给 \(\|G_n^{(N)}\|\ge(\lambda_1/\lambda_0)^n/\alpha^N\)。控制全空间时，应同步追踪边界态与真空的接近程度。

另一种归一化使用两端**实际边缘方差**。最大相关系数 \(\rho_{r,n,s}\) 是左、右探针标准化协方差的上确界。缓冲层可不等长。将路径在两段传播的交点条件化，两个零均值条件期望算子复合，因而
\[
 \rho_{r,n+m,s}\le \rho_{r,n,s+m}\rho_{r+n,m,s}.
\]
它在独立空间副本上取最大值。逐个固定有限盒，令 \(r,s\to\infty\)，转移核的一步正性和紧性给缓冲后的密度一致收敛至真空归一化，进而 \(\rho_{r,n,s}\to(\lambda_1/\lambda_0)^n\)（取全规范不变空间）。有限缓冲对不同边缘方差的影响，可以用同一批构型加测等时同侧乘积。[Witsenhausen 的最大相关与张量积](https://doi.org/10.1137/0128010)

十月构造使用周期四维盒，先沿固定物理周期取连续极限，再沿选定的周期列取无限体积极限。此处端面态与有限空间盒的无限时间真空都具有各自的极限次序。接入原有纯相，仍须比较同一稠密场词的局域极限或直接控制周期盒正时间差分的低能部分，随后使用纯相传递。三个方环的测量覆盖零动量标量的一小部分。[原有相选择与场词](phase_words.md) · [十月形式化定理链](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/docs/examples/OctoberChain.lean)

矩阵恒等式、未观测子空间的截断、产品模型的体积效应都可用独立小例复算。[验证程序](open_transfer.py)
