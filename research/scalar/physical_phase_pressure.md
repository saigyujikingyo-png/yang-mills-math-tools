# 从两个远离的场词检验指定纯相在正质量处的谱

在十月构造的任一纯相中，两个相距趋于无穷的欧氏场词所生向量，其能动量测度弱收敛到两词各自测度的卷积。这给质量隙一个固定正质量处的检验。若该相完整的非真空质量下界为 \(\Delta\)，两个独立非真空簇的总四动量支撑恰为 \(\{p\in\overline V_+:p^2\ge 4\Delta^2\}\)。任意给定的 \(M>0\) 还能定义一个无符号量 \(J(M)\)，其为零当且仅当 \(\Delta\ge M/2\)。它用分离场的两对读数构成，容许任意薄的低质量谱与孤立原子。本文给出原场在高质量处的一个严格正下界。正质量处的零值仍需实际红外动力学输入。

## 横向分离给出同一相的卷积

固定一次体积提取的字符空间 \(X\)，其满支撑概率记为 \(\alpha\)。在字符 \(i\) 的正能量空间令 \(E_i(dp)\) 为能动量联合谱，\(\mu_{i,F}(A)=\|E_i(A)[F]_i\|^2\)。\(p^2=(p^0)^2-|\mathbf p|^2\)。取正时间半空间内的两个有限分离点词 \(F,G\)，允许有限线性组合，定义 \(\Psi_R=F\,\tau_{R e_1}G\)，平移沿第一空间轴。对一切充分大 \(R\)，这是原正时间空间的一个词。若需要，两词可预先选在两个固定时间不相交的小盒中，每个盒内的词各自逐相稠密。对 \(t\ge0\)，\(\mathbf x\in\mathbb R^3\)，记 \(L_{i,F}(t,\mathbf x)=\int e^{-t p^0+i\mathbf x\cdot\mathbf p}\,d\mu_{i,F}(p)\)。则
\[
  \mu_{i,\Psi_R}\ \Rightarrow\ \mu_{i,F}*\mu_{i,G},\qquad
  \mu_{\mathrm{mix},\Psi_R}\ \Rightarrow\
       \int_X(\mu_{i,F}*\mu_{i,G})\,d\alpha(i).                         \tag{1}
\]

证明直接使用分离点。在 \(L_{i,\Psi_R}\) 的真实反射 Gram 中，第一簇是 \(A=\Theta F\,\tau_{(t,\mathbf x)}F\)，第二簇是整体平移 \(R e_1\) 的 \(B=\Theta G\,\tau_{(t,\mathbf x)}G\)。每簇内部各点互异。沿 \(x_1\) 作 OS 切割，把每簇平移到各自参考半空间的内部，左边取横向反射伴随，得到两个固定向量 \(a_i,b_i\)。原四块配对为 \(\langle a_i,e^{-(R-d)H_{1,i}}b_i\rangle\)，其中 \(d\) 只由两个簇在此方向的宽度及参考位置决定。逐相的符号坐标置换协变把 \(H_{1,i}\) 与通常的时间生成元幺正等同。每个相的零能投影是一维真空，所以当 \(R\to\infty\)，该配对趋向 \(T_i(A)T_i(B)=L_{i,F}L_{i,G}\)。同一横向表达式受 \(\|a_i\|\|b_i\|\) 控制。两个范数是固定分离的反射 Gram，在紧字符空间上有共同上界，可以对相取积分。两簇分别允许不同的 \((t_1,\mathbf x_1),(t_2,\mathbf x_2)\) 时，同一证明给出极限 \(\int L_{i,F}(t_1,\mathbf x_1)L_{i,G}(t_2,\mathbf x_2)\,d\alpha(i)\)。支撑在同一横向时刻的不同点也在原 OS 词的定义域中。[正时间点词与反射 Gram](local_word_density.md) · [每个字符的相表](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L130-L145) · [坐标置换与共轭](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Table.lean#L78-L87) · [全部字符的单真空](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Vacuum.lean#L121-L153)

在闭前锥上，所有 \(t>0,\mathbf x\) 的指数核均属 \(C_0(\overline V_+)\)。它们的乘积、复共轭仍在同一族中，族分离点且处处不同时为零，故线性张成一致稠密。由上段的配对收敛得到测度的含紧支撑连续测试收敛。再取 \(t=0,\mathbf x=0\) 得到总质量也收敛，故 (1) 是有限正测度的弱收敛。

记 \(\Sigma_i=\operatorname{supp}E_i\)。给定 \(p,q\in\Sigma_i\) 及包围两点的任意开邻域，可在两个固定盒中各选一个词，使各自在相应邻域内有正谱权。其卷积在两邻域和中有正权。式 (1) 的左边始终支撑在闭集 \(\Sigma_i\)，故 \(p+q\in\Sigma_i\)。此结论是局域场真空谱加性的欧氏证明。Lorentz 协变再给出精确的几何推论。若谱含质量 \(m>0\) 的一个点，则含整个正能质量壳。取相反三动量的两个壳点，和可取 \((M,\mathbf0)\) 的每个 \(M\ge2m\)。若含非零光锥点，两个相反方向零质量壳点则给每个 \(M>0\)。再取闭包、运用 boosts，可知 \(\Sigma_i\) 包含所有不变质量至少 \(2\Delta_i\) 的前锥点，其中 \(\Delta_i=\inf_{p\in\Sigma_i\setminus\{0\}}\sqrt{p^2}\) 同时是 Hamiltonian 的正能谱边。反过来，任意两个非真空谱点的总不变质量至少为 \(2\Delta_i\)。故所有非真空两簇卷积的联合支撑正好从 \(2\Delta_i\) 延伸到无穷。若 \(\Delta_i=0\)，该相的整个前锥都在谱中。两簇的极限是测度弱极限，上述论证给出原谱的闭支撑，不涉及散射态是否存在或绝对连续。[Ruelle 研讨班的能动量谱加性论证，第 VII 部分](https://repo-archives.ihes.fr/FONDS_IHES/J_Seminaires_Conferences/2J_Seminaires/2J_RUEL_I/2J_RUEL_I_2_1/2J_RUEL_I_2_1_web.pdf) · [Yngvason，附录 A.9 的局域性检验](https://www.numdam.org/article/AIHPA_1986__45_2_117_0.pdf#page=27)

## 在一个固定正质量处给下界

从一个固定正时间小盒选取可数稠密的词目录 \(F_j\)，选 \(h,b>0\)。用原场的时间平移实现 \(Y_j=e^{-bH}(1-e^{-hH})[F_j]\)，它在任何相自动消去真空。取 \(w_j=2^{-j}/(1+\sup_{i\in X}\|[F_j]_i\|^2)>0\)（\(j\ge1\)），定义
\[
 \nu_i=\sum_j w_j\mu_{i,Y_j},\qquad
 \sigma_i=(p\mapsto p^2)_*\nu_i .
\]
此有限正测度使任何有非零谱投影的非真空能动量开集得到正权。原因是 \(e^{-bE}(1-e^{-hE})\) 在 \(E>0\) 处严格正，而所有 \(F_j\) 一起稠密。它也给一致尾界 \(\nu_i\{p^0>K\}\le e^{-2bK}\)。对 \(M>0\)、质量平方 \(s,u\ge0\) 定义连续函数
\[
 k_M(s,u)=
 \begin{cases}
 \sqrt{(1-(\sqrt s+\sqrt u)^2/M^2)(1-(\sqrt s-\sqrt u)^2/M^2)},
       &\sqrt s+\sqrt u<M,\\
 0,&\sqrt s+\sqrt u\ge M .
 \end{cases}
 \qquad J_i(M)=\iint k_M(s,u)\,d\sigma_i(s)d\sigma_i(u).                 \tag{2}
\]
在静止系，若 \(d\pi_s(p)=\mathbf1_{p^0>0}\delta(p^2-s)d^4p\)，则 \(d(\pi_s*\pi_u)/d^4P\) 在 \((M,\mathbf0)\) 等于 \(\pi k_M(s,u)/2\)（在边界取连续版本）。径向积分固定 \(p_* = Mk_M/2\)，其 Jacobian 给 \(\pi p_*/M\)。因此 (2) 是已知谱的两个质量壳的运动学加权，既不含粒子相互作用矩阵元，也不要求原谱有单粒子极点。[两体相空间归一，第 49.4.2 节](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)

在阈值以下的正域内，\(k_M^2=1-2(s+u)/M^2+(s-u)^2/M^4\) 随每个自变量单调下降。由此
\[
 J_i(M)\ge \sqrt{1-4r^2/M^2}\,[\sigma_i([0,r^2])]^2
       \quad(0\le r<M/2),\qquad
 J_i(M)=0\ \Longleftrightarrow\ \Delta_i\ge M/2.                       \tag{3}
\]
若 \(\Delta_i<M/2\)，取 \(\Delta_i<r<M/2\) 即得严格正下界。即使零质量壳本身没有原子，此论证同样成立。固定 \(M\) 的一个小正上界还给对应低质量权的平方根界，常数为 \((1-4r^2/M^2)^{-1/4}\)。

原始读数可仅用有限的物理时间带。给定任意非空开区间 \(I\Subset(0,\infty)\) 和非空开球 \(U\subset\mathbb R^3\)，取 \(t\in I,\mathbf x\in U\) 的指数核，其张成已在 \(C_0(\overline V_+)\) 一致稠密。若有限复测度将它们全部消去，其 Fourier–Laplace 变换在 \(t>0\) 和实 \(\mathbf x\) 联合实解析，因为 \(|\mathbf p|\le p^0\) 给出局部复管内的支配界。在非空开集为零就处处为零，再由上一节的稠密性即得该测度为零。Riesz 对偶完成证明。两个因子上的这种核的有限乘积和同样逼近 \(C_0(\overline V_+^2)\)。

具体取连续能量截断在 \(E\le K\) 等于一，\(E\ge K+1\) 等于零，把 (2) 的核乘两份该截断，其余贡献至多 \(2e^{-2bK}\)。对有限词列表，以精度 \(\epsilon\) 将截断核一致逼近为上述短时乘积和。每一项就是两簇内独立位移的四块读数取空间远移极限。按原次序，先固定词数、\(R,K,\epsilon\) 和这一组位移，每一项先取固定周期的格距极限，再沿指定体积子序列取极限，然后令 \(R\to\infty\)。最后让逼近误差、能量截断及词列表的尾误差消失。这直接给原混合表的 \(\int J_i(M)d\alpha(i)\)。对每个 \(i\)，同一有界逼近也说明 \(J_i(M)\) 随 \(i\) 连续。非负性及满支撑使混合量为零当且仅当每个 \(J_i(M)\) 均为零。单独指定的相也可用已有字符定位重建这个连续量。一个严格正的混合上界控制 \(\int\sigma_i([0,r^2])^2d\alpha(i)\)，单一相的数值上界另受相定位精度影响。短时逼近所用系数可能很大，有限精度读数需另算条件数。[原 Wilson 分离点与体积量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L24-L39) · [固定小盒的逐相稠密](local_word_density.md) · [指定相的定位](phase_conditioning.md)

字符拓扑也限制了可能的相图。由连续性和 (3)，\(\{i:\Delta_i<m\}=\{i:J_i(2m)>0\}\) 开，故 \(\Delta_i\) 上半连续，\(\{\Delta_i=0\}\) 是 \(G_\delta\) 集。若每个非空开字符邻域都含有隙任意小的相，则这些开集对每个 \(m>0\) 稠密。紧 Hausdorff 字符空间是 Baire 空间，因而无隙相本身构成稠密 \(G_\delta\)。反过来，若每个相各自有正隙，则至少有一个非空开字符邻域享有共同正下界。后一条只定位到某个开集，指定字符的归属仍需确定。

## 真实应力迹在高质量处给出的严格正值

固定 \(h>0\)，取同一实际厄米迹标签的点时间差。对任一相记 \(D_i(r)=W_i(r)-2W_i(r+h)+W_i(r+2h)\)，其中间距都为正。共同短距离首项给 \(D_i(2r)/D_i(r)\to 2^{-8}\)，对 \(i\) 一致。因此在所有充分小的固定物理 \(r>0\) 有比值至少 \(2^{-9}\)。把距反射面 \(r/2\) 的此时间差向量以 \(D_i(r)\) 归一为谱概率，记其质量平方推前为 \(\sigma_{i,\Theta,r}\)。该概率的 \(\mathbb E e^{-rE}\ge2^{-9}\)。对 \(L=10\log(2)/r\)，用 \(E>L\) 时 \(e^{-rE}\le2^{-10}\) 得
\[
 \Pr_i(E\le L)\ge 1/1023,\qquad
 J_{i,\Theta,r}(4L)\ge\frac{\sqrt3}{2\cdot1023^2}.
\]
第二式用 \(p^2\le E^2\) 及 (3) 的不等式部分，只需这一个真实探针。比值也给 \(\Delta_i\le9\log(2)/r\)，故一旦固定这样的 \(r\)，全部纯相的完整谱同时覆盖不变质量至少 \(18\log(2)/r\) 的四动量。构造给出的共同紫外半径尚无这里可代入的数值。该下界量化了相空间在高质量位置一定有权重，低质量端的 \(J_i(M)=0\) 仍待证明。[真实迹的共同首项、质量谱与归一化](physical_field_buffer.md)

对固定两簇，(1) 中每一个变换值的收敛还能对相一致。令 \(a_i\) 是横向切割得到的任一固定向量，则
\[
 V_{n,i}=\langle a_i,e^{-nH_{1,i}}a_i\rangle-
                    |\langle\Omega_i,a_i\rangle|^2
\]
是 \(i\) 的非负连续函数，并随整数 \(n\) 单调下降到零。Dini 定理给 \(\sup_i V_{n,i}\to0\)。对另一向量 \(b_i\) 同样使用此界及 Cauchy–Schwarz，即得四块的逐项一致收敛。此处只筛掉真空，不需要对所有词或动量滤子的共同数值速率。

在真实迹的低质量端也有一个积分界。上面归一过的 \(\sigma=\sigma_{i,\Theta,r}\) 相对于中心化迹的 Källén–Lehmann 测度，壳因子为
\[
 D_i(r)^{-1}\int \frac{d^3p}{(2\pi)^3\,2E_{\mathbf p,s}}\,
        e^{-rE_{\mathbf p,s}}(1-e^{-hE_{\mathbf p,s}})^2,\quad
 E_{\mathbf p,s}=\sqrt{|\mathbf p|^2+s}.
\]
它在 \(s\ge0\) 有界且为正，因被 \(e^{-r|\mathbf p|}/(2|\mathbf p|)\) 支配。应力张量守恒与正性已给出 \(\sigma(\{0\})=0\) 及 \(\int_{(0,1]}s^{-2}d\sigma<\infty\)。从而 \(\sigma([0,s])=o(s^2)\)，且 \(J_{i,\Theta,r}(M)=o(M^8)\)。对任意 \(M_0>0\) 还有更强的积分控制
\[
 \int_0^{M_0} J_{i,\Theta,r}(M)\,\frac{dM}{M^9}
    \le \frac1{5040}
       \left(\int_{(0,M_0^2]} s^{-2}\,d\sigma(s)\right)^2 .               \tag{4}
\]
写 \(m=\sqrt s,\ n=\sqrt u\)。有 \(k_M(s,u)\le\sqrt{(1-4mn/M^2)_+}\)，且若任一质量大于等于 \(M_0\)，原核便在积分区间恒零。将右边单核积到无穷，用 \(x=4mn/M^2\) 换元得 \(B(4,3/2)/(512\,s^2u^2)=1/(5040s^2u^2)\)，Tonelli 即证。全区间上单一正质量原子取等号，故通用常数最优。已知的守恒改进张量对照 \(d\rho_{\rm tr}(s)\asymp s\,ds/\log^2(e/s)\) 在阈值给出 \(J(M)\asymp M^8/\log^4(e/M)\)，可分别用 (3) 的 \(r=M/4\) 及 \(J(M)\le\sigma([0,M^2])^2\) 验证。这个例子仅用于检验守恒与二点输入的允许范围。完整局域词目录的一般结论是 \(\lim_{M\downarrow0}J_i(M)=\sigma_i(\{0\})^2\)，由有界收敛得到。这个极限精确检测原子的存在，阈值 (3) 还检测趋近零的连续谱。[光锥迹投影与第二逆矩](ward_audit.md)

## 十一月的取限和热压力对照

十一月的存在性出口先固定同一格场与逐周期的点值，再对每个递增物理体积序列选择子列。其逐点比较量化分离构型的固定紧集，所有半径的 Maxwell 项在紫外端取极限。十一月工作组对逐阶匹配给出固定阶数、固定导数、固定分离形状紧集的量词，控制半径和常数可依赖这三项。将半径增大跨越任意多物理块，或取阶数与距离同步增长，需要另外的统一界。十月逐相热界对固定实时间局域词给 \(C_F t^{-2}\)，并据此证明每个字符的真空唯一。(1) 只使用这里的强极限。时间核性控制局部有界算子单位球在能量抑制下的有效维数，是另一种可独立检验的输入。[十一月固定提交的完整量词](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Existence.lean#L18-L46) · [同一层次的逐相、OPE 及紫外组装](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/Comparators/Existence/Solution.lean#L32-L74) · [2026 年 11 月 25 日工作组评估](https://github.com/yang-mills-group/submissions/blob/main/docs/assessments/november-4-assessment.pdf) · [十月原逐相热衰减](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Vacuum.lean#L48-L80)

四维自由无质量实标量的偶可观测量给出一个严格压力对照。取 \(\phi\mapsto-\phi\) 的不变子网及真空循环的偶粒子 Fock 空间。原自由场满足 Buchholz–Wichmann 核性，把核算子的定义域限制在不变局域代数、值域投影到偶空间仍为核。偶空间有唯一真空及局域应力张量。每个 \(n\ge2\) 粒子组的总动量落在零质量壳仅当全部三动量同向，这在壳乘积测度下为零。因此该真空表示完全没有非真空零质量壳本征态。两粒子谱支撑却是全部闭前锥。取空间边长 \(L_s\) 的 Dirichlet 盒避开零模，\(\omega_{\mathbf n}=\pi|\mathbf n|/L_s,\ \mathbf n\in\mathbb N_{>0}^3\)。在逆温 \(\beta_T>0\) 有
\[
 Z_{\rm even}=\tfrac12\left[\prod_{\mathbf n}(1-e^{-\beta_T\omega_{\mathbf n}})^{-1}
                   +\prod_{\mathbf n}(1+e^{-\beta_T\omega_{\mathbf n}})^{-1}\right],
 \qquad \tfrac12 Z_{\rm full}\le Z_{\rm even}\le Z_{\rm full}.
\]
普通三维动量 Riemann 和因此给 \(\lim_{L_s\to\infty}\log Z_{\rm even}/(\beta_T L_s^3)=\pi^2/(90\beta_T^4)\)。其局部相空间核性、有限热压、唯一真空和零质量壳投影消失共同成立，实际隙仍为零。原 Wilson 是否具有比这些性质更强的低温抑制，需在其自身测度证明。[Buchholz–Jacobi 的无质量场核性证明](https://epub.sub.uni-hamburg.de/epub/volltexte/2024/180066/pdf/8704378.pdf) · [独立复算程序](physical_phase_pressure.py)

运行程序可核对径向积分与质量核、无质量四点的横向因子化、(4) 的最优常数及 Dirichlet 盒压。以 \(\beta_T/L_s=1\) 为例，偶子网的真空概率为 \(0.999971573412\)，仍有趋零的物理激发能量。程序取每轴前 16 个模，利用 \(|\mathbf n|\ge(n_1+n_2+n_3)/\sqrt3\) 的几何级数将所报真空概率的截断误差界在 \(5.55\times10^{-15}\) 以下，浮点舍入另计。(4) 的左/右比在单质量例为 1，在三个质量的例中为 0.905040537955。
