# 受限路径平方与真实电通量的同时谱比较

核对 [原 PATH](../physical-shell105/PATH.md) 的 (P1)–(P8)，并把 [本稿 (2)、(8)、(9)](LIFT.md) 的带缝恒等式转为同一组的电型重数。下标 2 用于 Hilbert–Schmidt 范数，\(\operatorname{spec}\) 表非负紧算子的有序根，计重数并补零。

## 1　可直接使用的结论

用 [LIFT](LIFT.md) 的 \(P,F,\mathcal C,\mathcal Z,P_f,S_f,a_z,\widehat R\)。设 \(P_0=\pi(F)\triangleleft P,\ \Gamma=P/P_0,\ \Gamma_f=\operatorname{im}(P_f\to\Gamma)\)。对 \(\chi\in\widehat{\mathcal Z}\) 定义
\[
 D_{f,\chi}
 =\frac1{|S_f|}\sum_{z\in S_f}\overline{\chi(z)}\,U_{a_z}
                       \Pi_{P_f}\Pi_{P_0},\qquad
 \Pi_J=|J|^{-1}\sum_{b\in J}U_b .
                                                                    \tag{10}
\]
\(U_b\) 在有限群坐标上作左正则作用。由于 (8) 和 \(P_0\) 正规，\(D_{f,\chi}\) 是正交投影，依赖 \(\chi\) 在 \(S_f\) 上的限制。用 \(\mathscr X_\xi\) 表示原空间片对相应群的字符 \(\xi\) 的子空间。下式对每一代表及字符同时成立，\(\mathfrak e\) 的含义同 (3)。
\[
 \boxed{\quad
 \left\|\operatorname{spec}(R_f^2|_{\mathscr X_{\chi|S_f}})
        -\operatorname{spec}(\widehat R^2D_{f,\chi})\right\|_\infty
        \le\mathfrak e .\ }                                        \tag{11}
\]
只要原 (P1) 时，去掉左边的字符限制，右边换成 \(\Pi_{P_f}\) 即可。下文给独立的扰动计数证明。所有长度上的**精确受限**闭迹均在同一有限 \(H,N\) 上使用。唯一的概率预算是 (3) 的 \(L=4,z=1\) 项。

## 2　把全部几何检验按相邻段分配

取 (3) 中以格点为心、半径加倍的版本。在每一层，把每个生成种子按对应站点或正边起点时间落入的半开单位段分配。给定原路径后，全部输出都可用这些独立种子生成。每项缺陷检验和最粗层单面检验的完整读锥宽 \(o(1)\)，后段一个整球亦有同样宽度。故把锚点时间舍入到最近整数，平局固定向下，检验可只用以该整数为界的两段。联合通过的指示记 \(g(w,w')\)，其中记录 \(w\) 包含原路径、两端片 \(x,y\) 和所分配的所有种子。每段中心标记 \(M_f(w)=1_{E_f}\) 在本段内决定。种子版本按 [LIFT §1](LIFT.md) 选取，沿中心切口置换不改种子本身。因此
\[
 g(Z_z w,Z_z w')=g(w,w'),\quad
 1_{\mathcal G_z}=\prod_{j=1}^L g(w_j,w_{j+1}),\qquad
                      w_{L+1}=Z_z w_1.                            \tag{12}
\]
最后一因子在覆盖格读。即使一个检验量使用端点外的若干层，完整锥在该对内，缺失的其余路径不被读取。先对种子按给定原路径积分，恢复真正全塔。此时可以按 (2) 加竖边换元，无须构造例外规变对每一个单独随机种子的双射。

另记一次原弧核为 \(dQ_x(w)=dy\,dQ_{xy}(w)\)，\(dy\) 为原终片概率 Haar，\(dQ_{xy}\) 的质量为 \(Q(x,y)\)。原有限格定义
\[
 h(x)=\sqrt{Q(x,x)}>0,\qquad
 d\mu(w)=h(x)dx\,dQ_x(w)h(y).
\]
由半段核的 Cauchy 及真空归一，
\[
 0\le Q(x,y)\le h(x)h(y),\quad \|h\|_2^2=K_N(1)\le H^C,\quad
                         (Qh)/h\le \|h\|_2^2 .
\]
故 \(\mu\) 有限且在 \(Z_z\) 下不变。这里沿用 [BANDS §1](../physical-segments105/BANDS.md) 的固定时长界。

## 3　两步之后才比较核

统一写 \(s\) 为起点群坐标。对 \(R_f\)，令群只有一个点、\(M=M_f,\Theta=1\)。对 \(\widehat R\)，群取 \(P\)，\(M=1_{E_{\mathbf1}}1_{\rm pass}\)，\(\Theta(w)\) 为最细板运输，失败时随意取一。群底测度取计数。对相应的原片和路径空间定义
\[
 \begin{split}
  (A\phi)(w,s)&=M(w)\phi(y,s\Theta(w))/h(y),\\
  (Bv)(x,s)&=\int M(w)v(w,s)h(y)\,dQ_x(w).
 \end{split}
\]
\(BA=K\) 分别给 \(R_f,\widehat R\)。\(B\) 是用 \(x,s\) 取值的起点版本 \(A\) 的伴随。对群坐标先求平方和去掉右乘置换，余者由 \(Qh/h\) 控制，故 \(\|A\|+\|B\|\le H^C\)。两种情形分别与 \(S_f\) 的中心置换、\(P\) 的左正则置换交织。

令 \(T=AB\)，在其两段交界插入 \(g\) 得
\[
 (T_gv)(w,s)=
 \frac{M(w)}{h(y)}
 \int g(w,w')M(w')h(y')v(w',s\Theta(w))\,dQ_y(w').
\]
有 \(|T_gv|\le T|v|\)，且插入后仍与相应置换交换。单步要求 \(x'=y\)，通常无相对于 \(\mu\) 的函数核。平方后，给定两外段 \(w,w''\)，相对 \(\mu\) 与群计数的实际核是
\[
 \frac{M(w)M(w'')}{h(y)h(x'')}
  \int M(w')^2 g(w,w')g(w',w'')
   1_{\{s''=s\Theta(w)\Theta(w')\}}\ dQ_{y,x''}(w').
                                                                    \tag{13}
\]
未受限时把两个 \(g\) 都换成一。于是逐核
\(0\le T_g^2\le T^2\le Q(y,x'')/[h(y)h(x'')]\le1\)，两者均为 Hilbert–Schmidt。

用 \(J\) 表两段原弧插入 \(1-g\)。逐核 \(0\le J\le Q^2\)，因此
\[
       \|J\|_2^2\le\operatorname{Tr}(JQ^2)\le\mu_4^1(\mathcal G_1^c).
\]
在 (13) 的差上用平方不超过一次，先对 \(s''\) 求和，再放开 \(M\)。两外段乘回 \(\mu\) 后，两个内端点的 \(h\) 消去。只余三段开弧，第一对或第二对失败。因此
\[
    \|T_g^2-T^2\|_2^2
        \le |P|\,\langle h,(JQ+QJ)h\rangle
        \le 2 |P| K_N(1)\sqrt{\mu_4^1(\mathcal G_1^c)}
        \le\mathfrak e .                                          \tag{14}
\]
(14) 也控制任意字符投影后的扰动。没有条件于固定端点估坏事概率。

## 4　精确闭迹与时间分支像

记两种受限路径算子为 \(T_{f,g},\widehat T_g\)。由 (13) 展开 \(2j\) 段环积分，\(j\ge2\)，所有 \(h\) 相消。左边插入 \(U_z\) 后最后一对恰读 (12)。右边插入 \(U_b\) 后群坐标从 \(s\) 走到 \(bs\)。由 [LIFT (2)、(9)](LIFT.md) 得
\[
 \operatorname{Tr}[(T_{f,g}^2)^j U_z]
   =\operatorname{Tr}[(\widehat T_g^2)^j U_{a_z}\Pi_{P_f}],
                              \qquad z\in S_f .                     \tag{15}
\]
投影和群作用均在对应的路径空间。这是有限格等式，不取极限。

可在右边**精确**多插入 \(\Pi_{P_0}\)。为此先验证
\[
                    I_a(2j)=I_{a\pi(w)}(2j),\qquad w\in F .
\]
在平凡空间标准标记上，仅把非例外时间正末缝边右乘 \(w\)。若一个例外分量涉及此缝，选小盒提升，在缝前取点势一、缝后取 \(w^{-1}\)，对例外边作规变。其余分量取常势一。该盒中所有不跨缝的非例外边在 \(G^\circ\)，与 \(w\) 交换。跨缝正边恰好右乘 \(w\)，无需它与 \(w\) 交换。相对标记计数、逆换元和全部几何条件按 [LIFT §§3–5](LIFT.md) 保持。由于 \(P_0\) 正规，\(\sum_a I_a(2j)\#\{s:s^{-1}b s=a\}\) 在 \(b\mapsto bp,\ p\in P_0\) 下相等。该和正是受限 \(\widehat T_g\) 的 \(U_b\) 闭迹，故可平均。

对 (15) 按 \(\chi|_{S_f}\) 作有限 Fourier 平均。令 \(P_\xi\) 为原路径上该字符的正交投影。由于群作用与相应转移交换，所得等式为
\[
       \operatorname{Tr}[(T_{f,g}^2 P_\xi)^j]
             =\operatorname{Tr}[(\widehat T_g^2 D_{f,\chi})^j],
                                      \qquad j\ge2.                 \tag{16}
\]
右边的群投影与 (10) 采用相同公式。只取 \(z=1\) 且不作 \(P_0\) 平均即为原 (P5)。

## 5　非正规扰动的计数证明

若 Hilbert–Schmidt 算子 \(S_1,S_2\) 的二阶起幂迹相同，则对避开零和两谱的闭矩形边界，其内部不含零时，两者的谱投影秩相同。确实，对于 \(S=S_i\)，
\[
                    \operatorname{Tr}(S^2(z-S)^{-1})
\]
在无穷远的展开由这些迹决定。在非零点处，写 \(S\) 为小范数项与有限秩项之和，先用 Neumann 逆，再对有限矩阵求逆，得到亚纯延拓。两迹相同。沿矩形乘 \(z^{-2}\) 积分并除以 \(2\pi\mathrm i\)，因
\[
 z^{-2}S^2(z-S)^{-1}
          =(z-S)^{-1}-z^{-1}I-z^{-2}S ,
\]
先在算子层面积分后得有限秩谱投影，左侧的迹类积分允许与迹交换。后两项不需各自取迹。此论证按代数重数计数，对 (16) 无需假设正规性。

没有检验时 \(T^2=AKB\)，在所取投影像上 \(K\) 自伴，且
\[
 (z-T^2)^{-1}=z^{-1}\{I+AK(z-K^2)^{-1}B\}.
\]
这直接乘开可验。故其非零计数等于 \(K^2\) 的计数，可由 \(AB,BA\) 的广义本征空间，或二阶起的幂迹循环得到。投影互补上置零。边界上的范数至多
\[
        |z|^{-1}\big(1+H^C/\operatorname{dist}(z,\sigma(K^2))\big)
\]
其中谱取在对应的投影像，必要时补零。

给定 \(D>0\)，取 \(a=e^{-(D+1)\sqrt H}\)。两边原正谱合计在 \([a,1]\) 内至多 \(H^C/a\) 根，由 \(\operatorname{Tr}K^2\le |P|K_N(2)\) 得。对每个 \(t\in[2a,1]\)，可取 \(s\in(t,t+a)\) 与全部这些根的距离至少 \(a^3\)，因为禁区总长度 \(\le 2H^Ca^2<a\)。考察矩形
\[
            s<\Re z<3,\qquad |\Im z|<2 .
\]
边界上两种未受限路径平方的逆范数皆 \(\le H^C a^{-4}\)。由 (14) 对两侧分别作直线扰动，始终可逆，谱投影秩保持。用 (16) 后得两个原正谱在 \(s\) 以上根数相同。若一列第 \(j\) 根比另一列大 \(3a\) 以上，取 \(t\) 为较大根减 \(a\)，就与此计数矛盾。故有 (11)。这里的切线计数无需任何最小谱距。

## 6　固定 \(uE\) 窗口的共同分组

对每个 \(\mathcal Z\) 轨道只取一个 \(f\)，记
\[
       \mathscr Y_\chi=\bigoplus_{[f]\in\mathcal C/\mathcal Z}
                        \widehat R^2 D_{f,\chi},\qquad
              y_{\chi,j}=\lambda_j(\mathscr Y_\chi).
\]
在直和 \(\bigoplus_{f\in\mathcal C}\mathscr X\) 上，群作用为
\((U_z v)_f=U_z v_{z^{-1}f}\)。固定一个轨道后，\(\chi\) 子空间的向量由一份 \(v_f\in\mathscr X_{\chi|S_f}\) 确定，其他分量为
\(v_{zf}=\chi(z)^{-1}U_z v_f\)。乘轨道大小的负二分之一次幂即可等距。因此该轨道的 \(\bigoplus R_f^k\) 在 \(\chi\) 中仅有这一个限制块。

取 [同标估计](RATE.md) 的偶数 \(k_*\asymp\sqrt H\)。由 (11) 在 \([0,1]\) 取 \(k_*/2\) 次幂，误差至多多乘 \(k_*/2\)。[SPLIT (31)](../physical-segments105/SPLIT.md) 的块行与群作用交织，两块积在每个 \(\chi\) 中的非零谱相同。每个误差项投影后范数至多 \(\sqrt{\eta_{2k_*}}\)。因此
\[
    \sup_{\chi,j}
    |\lambda_j(Q|_{\mathscr X_\chi})^{k_*}-y_{\chi,j}^{\,k_*/2}|
                 \le 2\sqrt{\eta_{2k_*}}+\mathfrak e
                 \le e^{-c\sqrt H}.                              \tag{17}
\]
若 \(2bk_*\le c\sqrt H/2\)，且两边对应的能量
\(-\log\lambda_j\) 与 \(-\tfrac12\log y_{\chi,j}\) 有一个 \(\le2b\)，其热权至少 \(e^{-2bk_*}\)。另一个热权最终至少为该下端一半。取对数再除以 \(k_*\)，两种能量之差 \(\le e^{-c'\sqrt H}\)。这里 \(b\) 须是充分小的正常数，不能由 (17) 推出任意指定的 \(b\)。

将 \(\widehat R^2\) 限在 \(P_0\) 不变量上，按左 \(\Gamma\) 作用分为 \(\bigoplus_\alpha 1_{V_\alpha}\otimes B_\alpha\)。每个 \(B_\alpha\) 正根给出**同一组**各电型副本，精确数目为
\[
 \boxed{\quad
 c_{\chi,\alpha}=
 \sum_{[f]\in\mathcal C/\mathcal Z}
 \dim\{v\in V_\alpha^{\Gamma_f}:
      \alpha(\overline{a_z})v=\chi(z)v\quad(z\in S_f)\}.
 \quad}                                                           \tag{18}
\]
变更 \(a_z\) 的代表不改作用。换同一 \(P\) 轨道的代表只作共轭，换 \(\mathcal Z\) 轨道的代表不改稳定子及所需陪集。由有限字符正交，
\[
 \sum_\chi c_{\chi,\alpha}
          =\sum_{f\in\mathcal C}\dim V_\alpha^{\Gamma_f}=c_\alpha,
       \qquad c_{\chi,\mathbf1}=\nu_\chi .
\]
前式也可在 (10) 对所有 \(\chi\) 求和，得到每个代表的 \(|\mathcal Z|/|S_f|\) 倍数。后式为 [原 ELECTRIC (Z1)](../physical-shell105/ELECTRIC.md) 在 \(\mathcal C\) 的值。

**直接的有限计数式。** 令
\(\mathcal A=\{f\in F^3:[f_i,f_j]=1\}/P_0\)，保留 \(\Gamma\times\mathcal Z\) 的作用
\((\bar a,z)[f]=[z(a\cdot f)]\)。则
\[
 c_{\chi,\alpha}=\frac{1}{|\Gamma||\mathcal Z|}
   \sum_{\bar a\in\Gamma,\ z\in\mathcal Z}
      \overline{\chi_\alpha(\bar a)}\,\chi(z)\,
          |\operatorname{Fix}_{\mathcal A}(\bar a,z)| .            \tag{18a}
\]
这里 \(\chi_\alpha\) 是 \(V_\alpha\) 的字符。确实，全群轨道恰对应 \(\mathcal C/\mathcal Z\)。固定 \([f]\) 的所有群元为 \(z\in S_f,\ \bar a\in\overline{a_z}\Gamma_f\)，因为模 \(P_0\) 的相等可把 \(a\) 左乘一个 \(P_0\) 元变成实际相等。故 \(V_\alpha\otimes\overline\chi\) 在该稳定子的不变量恰是 (18) 的向量。对每个轨道按稳定子平均取迹，再用轨道大小把代表换成轨道内所有点的平均，得 (18a)。公式同时取复共轭也给同一整数，不能仅在其中一个字符上改方向。

由 (17) 在有限格可同时按 (18) 分组。取 \(N\to\infty\) 时，固定 \(H\) 后窗 \(2b\) 内涉及的编号至多 \(H^C e^{2b}\)，由 \(K_N(1)\) 上端。允许窗 \(b\) 的边缘组补齐距它 \(e^{-c'\sqrt H}\) 以内的项。先覆盖接触稍大窗的组，再按有限种分组取常值子列，故物理谱有同一结论。电型的物理极限用 [SPLIT §3](../physical-segments105/SPLIT.md) 和 [真实电缝](../../2026-12-13/physical-real89/HOLONOMY.md) 的有限 Fourier 反演。辅助路径核本身不需要有物理极限。矩阵单位窗内辨认每种 \(\alpha\) 的组数见 [WINDOW](WINDOW.md)。
