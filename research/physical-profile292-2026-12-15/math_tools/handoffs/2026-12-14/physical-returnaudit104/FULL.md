# 两个中间层之间的全场质量与两侧相对熵

采用 [RETURN](../physical-bend104/RETURN.md) 的 \(m\le i\le j\)，\(n=n_i\in[\ell^{A_0+o(1)},H^{\delta+o(1)}]\)。取 \(A_0\) 足够大，\(\delta>0\) 足够小。记 \(V=n^4/K_{\mathfrak a}\)，固定有限个形状，含指定半移。令 \(\mu_i\) 为真实顶层短盒归一化后按原方体各步参数和局部核推到 \(i\) 的全场律。令
\[
 W_i=r_i^{\mathfrak a},\quad R_i=\int W_i,\quad d\nu_i=W_i\,dU/R_i,\qquad
 \Phi_x(q)=\min(q^2,tq),\quad t=x^{-1/2}M,\quad
 M=\exp((\log\log x)^2),\quad x=x_i\asymp H .
\]
在原群的纸面前提下，一致有
\[
 \frac{R_i}{\mathscr Z}=1+O_\infty,\qquad
 \frac{1}{R_i}\int |z_i-W_i|=O_\infty,\qquad
 D(\mu_i\Vert\nu_i)+D(\nu_i\Vert\mu_i)=O_\infty.                 \tag{A1}
\]
这里 \(z_i\) 是 [FOLD (44)](../physical-bend104/FOLD.md) 只推到 \(i\) 的窄许可子密度，积分不作健康限制。这给 (54)、(56)、(58) 的无截断加强。证明的核心是仅对被掩掉的行支付行列式代价。

## 1　真全场上界与小图

本节至第 3 节把 \(W_i\) 中场无关的标量剥去。记 \(\beta=\beta'_i\asymp H,\ \epsilon=\beta^{-1/2},\ y=2+\log b_i=O(1+\log\ell)\)，\(\lambda=\mathrm{clip.linear}\ge c/y\)。由 [INPUT (P9)](../../2026-12-12/physical-rg83/INPUT.md)、[HOLONOMY §2](../../2026-12-13/physical-renorm91/HOLONOMY.md) 对实际方体提升后除以 \(K_{\mathfrak a}\)，有
\[
 W_i\le e^{o(1)}\exp\!\left(-\beta\lambda\sum_f\Phi_x(q_f)\right),
 \qquad \int W_i\ge \exp(-CV\ell).
\]
第一式的 \(o(1)\) 只计气体、正则及三四次和 loop 的总模。气体在任意场上绝对值至多 \(\exp(n^4e^{-M^{1/5}})\)，正则和至多 \(n^4 x^{-11/10}\)，其余原子的上端 \(H^{-1/2+4\delta+o(1)}\) 由未置零的槽均至多 \(t\) 给出。下端取所有边在单位元半径 \(1/(10x)\) 的小球。记 \(\mathcal G=\{\max q_f\le\epsilon n^5\}\)。若其补集非空，某一面有 \(\beta\lambda\Phi_x(q_f)\gtrsim n^5/y\)，故
\[
 E_{\nu_i}\!\left[1_{\mathcal G^c}\exp\!\left(\tfrac14\beta\lambda
                    \sum_f\Phi_x(q_f)\right)\right]
 \le e^{CV\ell-cn^5/y}=O_\infty .                              \tag{A2}
\]
即使 \(\epsilon n^5>t\)，此式仍然成立。

在 \(\mathcal G\) 使用 [SLICE (L2)–(L7)](../../2026-12-13/physical-renorm91/SLICE.md) 和[小盒稿 (10)–(11)](../physical-curvature104/README.md) 的**几何**换元。先取固定大 \(b\)，图上 \(\|Z\|+C(B)\le \epsilon n^b\)。此处及以下在选 \(\delta\) 前固定全部幂次，令出现的 \(\epsilon^\gamma n^C\) 均趋于零。在这一域可能有旗，因此只用几何、Haar 和未掩膜的行公式作线性化。写
\[
 A=d_B|_{\mathcal D},\qquad F=F_B,\qquad M_B=aI+\sum_r L_r^*L_r,\qquad
 K=A^*M_B A,\qquad a=\mathrm{clip.direct}.
\]
\(r\) 包含面种类、行起点和带符号坐标渠道，平均系数已吸入行。行可保留全部字。由真实路径指数矩，\(aI\preceq M_B\preceq C y^C I,\ a>16\lambda\)，且 \(\|K^{-1}\|\le n^C\)。每个面弦距与 \(|(F+AZ)_f|\) 的误差以及每行颜色与 \(L_r(F+AZ)\) 的误差，均为 \(O(\epsilon^2 n^C)\)。逐字用等距输运的望远镜差，求和只需一次字长矩。因此在任一行子集及任意有界直接项系数下，平方和乘 \(\beta\) 后总误差均为 \(O(\epsilon n^C)=o(1)\)。对掩膜本身无需作 Taylor 展开。

原完整矩阵保持常值 \(\mathfrak k\) 颜色及其正交补，故 \(\langle F,M_B AZ\rangle=0\)。背景价 \(\langle F,M_B F\rangle\asymp C(B)^2\)。Haar Jacobian 在 \(Z=0\) 的整值记为 \(J(B)\)，包含 \(\operatorname{vol}K_g\) 及谐微分，\(K_g\) 表示图中心的稳定子。相对改变量至多 \(O(\epsilon n^C)\)。以 \(F_V\) 记小盒稿 (11) 前的共同因子，由 (L6) 及 (8) 的删模版本有
\[
 J(B)(2\pi\epsilon^2)^{3(DV-k)/2}(\det K)^{-1/2}
                 \asymp F_V\,\epsilon^{-3k}.                    \tag{A3}
\]
这里 \(J(B)\) 已包含 \(j_0^{3V}\)。图上 \(C(B)\le\epsilon n^b\)，可交换近似的对数行列式损失仅 \(O((\epsilon n^b)^{1/8}n^C)\)。使用未加单位分解的有限个图作上端，(A3) 是逐背景估计。

## 2　无旗部分和单面

设 \(F_>=\{f:q_f>t\}\)。当 \(F_>=\varnothing\)，所有 kept 成立，气体为一。在 \(\mathcal G\) 由上节得到逐点上端，相对共同因子为
\[
 C\epsilon^{-3k}e^{-c C(B)^2/\epsilon^2}\,
    dB\,d\Omega\,\mathcal N(0,\epsilon^2K^{-1})(dZ).
\]
单位图 \(|B|\le c\sqrt\epsilon\) 有相同形式的下端。此处不使用可测检验的加性误差作尾界。背景超过 \(\epsilon n^{1/16}\) 的积分损失相对 \(F_V\epsilon^{-D}\) 至多 \(H^C e^{-c n^{1/8}}\)。\(\|Z\|>\epsilon n^b/2\) 用 \(\dim\mathcal D=3(DV-k)\) 与逆矩阵界，取 \(b\) 足够大使其尾更小。在剩余域
\[
 q_f\le C n^{-2}C(B)+|(AZ)_f|+C\epsilon^2 n^C .
\]
第一项用背景边长的 \(V^{-1/4}\) 和指数交换子积分式。记 \(P\) 为 \(M_B^{1/2}A\) 的像的正交投影，则
\[
 A K^{-1}A^*=M_B^{-1/2}P M_B^{-1/2}\preceq a^{-1}I.
\]
所以逐面方差不带体积。对充分大的固定 \(P_1\)，超出 \(H^{-1/2}\ell^{P_1}\) 的并集质量相对 \(F_V\epsilon^{-D}\) 至多
\[
 C H^C(e^{-c n^{1/8}}+e^{-c\ell^{2P_1}/y^C})=O_\infty .
\]
取 \(A_0>\max(8,P_1)\) 并留余量，所保留的单位图高斯质量至少一半，面阈值同时小于 \(t,\epsilon n^5\)。因此 \(\int W_i\ge c F_V\epsilon^{-D}\)。这一段单独即给原 (56)，不需要下面的加强。

## 3　有旗部分仅有有限秩的损失

在 \(\mathcal G\) 内固定非空集合 \(F_>\)，记 \(h=|F_>|\)。若 \(q>t\)，原直接价满足
\[
 \lambda t q\ge \tfrac14\lambda tq+\tfrac14\lambda t^2
                            +\tfrac12 \widetilde a\,q^2,
 \qquad \widetilde a=\lambda t/(\epsilon n^5)\le\lambda .
\]
在其余面保持原直接项 \(a q^2/2\)。按 [RG/PathActions 第 210–225 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L210-L225)，kept 失败要求某个超限面起点距该行锚点至多 \(\mathrm{relaxation}\log(2/t)\)。在原方体对所有带符号渠道删去该范围内的行，包括可能仍 kept 的行。用格上最大坐标距离，半径为 \(\ell^{O(1)}\)，每个超限面及其固定数目的提升、坐标变换合计删掉至多 \(C\ell^{C}\) 行。可先把方体的行拉回短格再按单行计秩，带符号变换只是将面改向、平移并作字输运，无需它是斜格自同构。掩膜只决定删除哪些行，不以一条行槽的路径长度估计被删行数。

现在令 \(M_F\) 表示保留的行平方之和及上述新直接项。每行输出颜色维数固定，故
\[
 0\preceq M_B-M_F,\quad \operatorname{rank}(M_B-M_F)\le C h\ell^C,
 \qquad n^{-C}M_B\preceq M_F\preceq M_B .                        \tag{A4}
\]
最后用 \(t/\epsilon\gtrsim1,\ \lambda\gtrsim1/y\) 及全行上界。\(K_F=A^*M_FA\) 满足同一夹逼。\(K^{-1/2}K_FK^{-1/2}\) 至多 \(C h\ell^C\) 个特征值偏离 1，所以
\[
 \sqrt{\det K/\det K_F}\le \exp(C h\ell^C\log n).
\]
**删行后不能再断言背景交叉项为零。** 先对 \(\langle F+AZ,M_F(F+AZ)\rangle\) 完成平方，丢弃非负最小值，再在全部 \(\mathcal D\) 上积分。这样横向高斯质量只付上式。背景域体积有固定上界，(A3) 相对已证分母只损失 \(H^C\)。故
\[
 \begin{split}
 E_{\nu_i}\left[1_{\mathcal G}1_{\{|F_>|\ge1\}}
  \exp\!\left(\tfrac14\beta\lambda t\sum_{f\in F_>}q_f\right)\right]
 &\le C H^C\sum_{h\ge1}(6V)^h
       \exp(C h\ell^C\log n-c h M^2/y)\\
 &=O_\infty.                                                    \tag{A5}
 \end{split}
\]
在 \(\mathcal G^c\) 用 (A2) 即可。这里 \(M\) 压过 \(\ell\) 的每个固定幂。于是对所有 \(P\ge P_1\) 有 \(\nu_i(\mathcal Y_i(P)^c)=O_\infty\)，并且有旗面的总线性价在尾部可指数加权。该结论针对提升密度。未把通常的全变差误差乘上任意指数权。

## 4　两端夹逼和双向相对熵

恢复所有标量。在 \(m\) 用 (53) 及全场尾得 \(R_m/\mathscr Z=1+O_\infty\)。任取 \(m<i\le j\)，以 \(\nu_i\) 抽入端。由上节和 (P7)，所有细面和出边噪声都至多 \(H^{-1/2}\ell^{P_1}\)，例外质量 \(O_\infty\)。[CELLS (P17)](../../2026-12-12/physical-rg83/CELLS.md) 的确定性条件给出本步全好。故由 (46) 在全部 \(V\) 上积分，
\[
 (1-O_\infty)R_i\le e^{\eta_i}R_{i-1}.
\]
反向用真实顶层，FOLD 末节已丢弃的事件包含了只推至 \(i\) 的许可失败。由 (46) 有 \(z_i\le e^{\sum_{a>i}\eta_a}W_i\)，\(\int z_i\ge(1-O_\infty)\mathscr Z\)。因此对 \(O(\log H)\) 层相乘并比较正负部，得 (A1) 前两式和 \(\|\mu_i-\nu_i\|_1=O_\infty\)。这一步无需逐层重新移送真实末端截断见证。

最后 \(i\le j<N\)。末次核的噪声正密度及 (P7) 给 \(\mu_i\) 相对概率 Haar 的对数密度绝对值至多 \(CHV\)。方格的 (P8) 或相同噪声估计给 \(\nu_i\) 同一界，归一化至多再付一倍振幅。故
\[
 D(\mu_i\Vert\nu_i)+D(\nu_i\Vert\mu_i)
 =\int \log(d\mu_i/d\nu_i)\,(d\mu_i-d\nu_i)
 \le C H V\|\mu_i-\nu_i\|_1=O_\infty .
\]
同理任意固定幂的对数密度比在两律下的矩均为 \(O_\infty\)。若从 \(i\) 继续到任一较粗层并保留全部中间标签，给两种入端施用相同的完整 Markov 核，路径相对熵恰等于入端相对熵。没有推出给定每个细层健康值的条件概率估计。
