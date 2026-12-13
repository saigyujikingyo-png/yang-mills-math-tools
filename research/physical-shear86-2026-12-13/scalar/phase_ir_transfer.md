# 一个移动的立方标量通道如何保留指定纯相的全部质量阈值

设 \(\Delta_i\) 是十月构造所选纯相 \(i\) 中真空以上的能量下界。任取有限宽的物理动量区间 \(\kappa_-<|\mathbf p|<\kappa_+\)，其中 \(0\le\kappa_-<\kappa_+\)。在该区间内，只取三维立方群全部空间旋转和反射下不变的态，得到的能量谱边恰为 \(\sqrt{\kappa_-^2+\Delta_i^2}\)。\(\kappa_-=0\) 时可用任意小的开动量球恢复全隙；\(\kappa_->0\) 时，只需把该通道的能量下界提高到 \(\kappa_-\) 以上。所需的标量由带动量的原始局部词按立方群求和构成。局部词可含任何原构造的物理标签。固定裸面算符的两点函数只测试它自己的谱支撑。

## 三维动量的零集与立方群的精确重数

记 \(E_i(dp)\) 为物理能动量联合谱投影，\(U_i(\Lambda)\) 为正定向 Lorentz 变换。在真空正交补上，**三维空间动量对 Lebesgue 测度绝对连续**。取三维零集 \(S\)，记 \(Q=E_i\{p\ne0,\mathbf p\in S\}\)。每个非零前锥点 \(p\) 满足 \(p^0>0\)，且 \(\Lambda\mapsto\operatorname{spatial}(\Lambda p)\) 在每点都是秩 3 的淹没。在 \(\Lambda p\) 处沿三个 boost 方向求导，所得空间向量为 \((\Lambda p)^0 e_j\)。局部坐标的 Fubini 定理说明，光滑紧支撑的群 Haar 权在此映射下推前绝对连续。因此对任意向量 \(\psi\) 及非负、单位元邻域内为正的光滑紧支撑群权 \(h\)，
\[
 \int h(\Lambda)\|Q U_i(\Lambda)\psi\|^2\,d\Lambda=0 .
\]
此处用谱协变将积分写为对 \(\langle\psi,E_i(dp)\psi\rangle\) 的非负双积分。强连续性使单位元处也为零，故 \(Q=0\)。此证明同时覆盖正质量壳、光锥和奇异的不变质量分布。它只给三维投影的绝对连续性。由此任选三个固定非零物理长度 \(r_j\)，可将每个原始词 \(F\) 换成同一时间带的
\[
 Y=\prod_{j=1}^3(\tau_{r_j e_j}-1)F .
\]
乘子的零集为可数个仿射动量平面及真空。在真空正交补，乘子和其伴随均有零核，故值域稠密。应用于任一可数局部稠密词族仍覆盖完整的非真空谱。单一方向的一个非零空间差也足以滤掉所有零能。[逐相的协变、谱锥与真空唯一性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L49-L81) · [无质量空间动量的绝对连续性及先前文献](https://doi.org/10.1007/s11005-024-01859-z) · [固定时空盒的稠密词](local_word_density.md)

取包括反射在内的 48 元立方群 \(K\)，其作用记为 \(U_g\)。取基本室 \(D=\{0<p_1<p_2<p_3\}\)。各 \(gD\) 互不相交，未覆盖的面均为上段的零集。设 \(A\) 是任意关于 \(|\mathbf p|\) 的 Borel 区间，\(\mathcal K=E_i\{\mathbf p\in D,\ |\mathbf p|\in A\}H_i\)。区域投影自动去掉真空。映射
\[
  Vv=|K|^{-1/2}\sum_{g\in K}U_gv
\]
把 \(\mathcal K\) 等距映到半径区间内的非真空立方不变子空间。各项正交。若 \(w\) 在群下不变，则 \(w=V(\sqrt{|K|}\,E_i(D)w)\)，故此映射满。整个非真空区间空间是 \(\bigoplus_{g\in K}U_g\mathcal K\)。这些映射均保持 \(H_i\) 及 \(|\mathbf P_i|\) 的谱，所以能量与动量模长的联合表示正好等价于 48 份立方标量表示的直和。相表的带符号坐标变换在时间方向不动时为线性空间群作用。[相表的空间反射与标签变换](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Table.lean#L78-L87) · [每个相都满足该层次](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L130-L145)

对开半径区间，正能量谱条件给出下界 \(\sqrt{\kappa_-^2+\Delta_i^2}\)。反向上，取趋于 \(\Delta_i\) 的谱质量；每个正质量谱点的 Lorentz 轨道经过该动量开室中每个空间动量上方，非零零质量点的轨道同样覆盖每个非零空间动量。故该下界是确切的下确界。若测得在整个这族立方标量中 \(E\ge q>\kappa_-\)，则
\[
                   \Delta_i\ge\sqrt{q^2-\kappa_-^2}.                     \tag{1}
\]
也可只用基本室内任意一个非零光滑动量窗 \(b\)，取 \(\kappa_-=\inf_{b(\mathbf p)\ne0}|\mathbf p|\)。在 \(b(\mathbf P)[F]_i\) 的局部稠密族上应用 \(V\)，谱边仍按 (1) 的等式计算。此处的 \(A_1^+\) 允许轨道角动量，含全部这样投影的词。在无限体积，单个 \(\mathbf p=0\) 纤维于真空正交补的谱投影为零。单一静止格点算符的自旋、内禀宇称或其他内部量子数亦会限制它自己的通道。[有限格动量星与小群的实际构造](https://arxiv.org/abs/1303.6816)

在连续空间旋转下，允许两种宇称的总角动量 \(J=0\) 子空间也有同样的径向能量下确界。十月物理空间带的是普通正定向庞加莱群的单值表示，局部词给可分 Hilbert 空间。对正类时质量按 Wigner 表示作直积分，静止小群是 \(SO(3)\)，每个纤维再按整数自旋 \(j\) 分解。在无旋标准 boost 的坐标下，空间旋转同时旋转 \(\hat{\mathbf p}\) 并以自旋 \(j\) 作用于内部指标。壳上的角向空间 \(L^2(S^2)\) 包含阶数 \(j\) 的球谐，自旋 \(j\) 与此轨道 \(j\) 的张量积含平凡表示。其径向包络可支撑于任一非空开动量半径区间，因而所有有实际正类时谱投影的质量区间都能在总角动量零的空间看见。若 \(\Delta_i=0\)，谱加性保证任意小的正类时质量开区间也有谱，免去对单个无质量 helicity 表示的要求。由此得相同下确界。原连续词可用紧群平均实现这个投影，固定距离的有限求和先在连续相中以范数逼近；任一有限求和的坐标与物理标签可提升成原 Wilson 的分离插入。若进一步要求正宇称，轨道项给 \((-1)^j\)，还须乘内禀宇称。自由有质量伪标量的单粒子总 \(J=0\) 为负宇称，正宇称总 \(J=0\) 的阈值为 \(2m\)，完整理论阈值为 \(m\)。[公开的单值群作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicTheory.lean#L208-L242) · [Wigner，庞加莱群的幺正表示](https://www.math.utoronto.ca/mgualt/courses/25-QM/docs/Wigner-1939.pdf) · [局域真空谱加性](physical_phase_pressure.md)

## 有限 Wilson 热圆上的精确动量投影

空间周期的物理长度为 \(P=La\)，离散动量取第一布里渊区，间隔 \(2\pi/P\)。对任何时间带词定义实际平移的有限 Fourier 乘子
\[
 B_bF=L^{-3}\sum_{\mathbf n\in\mathbb Z_L^3}\sum_{\mathbf k}
            b(\mathbf k)e^{-ia\mathbf n\cdot\mathbf k}\tau_{a\mathbf n}F .
\]
当 \(b\) 的非零支撑在 \(D\) 的某个物理有界子集内，充分细格距保证各旋转像在离散环面上互不相交。对 \(v=B_bF\) 作上述 \(K\) 求和，时间反射 Gram 的每个异臂项由空间平移不变性严格为零，对角项全相等。这一恒等式对给定热圆、真正的多时词和任何容纳其反射支架的时距都成立。在同一个有限圆上，动量是插入前后两热能级的动量差，能量差可能为零。例如自由标量的局部平方含 \(a^\dagger_{\mathbf k}a_{-\mathbf k}\)，其动量转移是 \(2\mathbf k\)，两侧能量完全相同。(1) 使用原两次极限后的真空谱。

光滑紧支撑 \(b\) 的格点位置核是 \(a^3\sum_{\ell\in\mathbb Z^3}\check b(a\mathbf n+P\ell)\)。其 \(\ell^1\) 范数对所有大盒和细格一致有界，位置尾由 Schwartz 衰减控制。故有限个空间平移可以近似它，并按原次序先取每个固定周期的格距极限，再取体积子序列。若使用基本室的硬掩码，可将其数据直接由离散动量求和。固定 \(t\) 的反射 Gram \(C_Y(t,x)\) 在有限格对空间平移正定，在站点反射情形可取偶数细格步并保留固定正缓冲。记其正 Fourier 测度为 \(\eta_{a,P,t}\)，总质量为 \(C_Y(t,0)\)。原分离标签的二阶空间差分在充分细格及大盒一致有界，故
\[
 \int\sum_{\ell=1}^3\frac{4}{a^2}\sin^2(a k_\ell/2)\,d\eta_{a,P,t}
                  =-\sum_{\ell=1}^3\Delta^a_\ell C_Y(t,0)\le C_{Y,t}.
\]
在第一布里渊区它给一致二阶物理动量矩。固定 \(P\) 时动量网格 \(2\pi\mathbb Z^3/P\) 固定，有限个 Fourier 系数可逐个取格距极限，余项由上述尾界控制。其后 \(P\to\infty\) 时有限测度紧，特征函数在每个固定位移收敛到原相关，从而得到连续空间动量边缘。对上面的空间差或正时间差词，真空已消失，平面和径向球面均是零测集。所以基本室硬掩码及有限半径区间的 Fourier 权也收敛。对每个 \(g\) 将 \(F\) 换成 \(U_gY\)，再把 48 个 \(VB_{\mathbf1_D}U_gY\) 的热 Gram 相加，极限恰为原 \(Y\) 在该半径区间内的完整热 Gram。单一正时间词的非真空谱可用同一组立方标量重建。直接测得混合相的数据后，指定字符仍按原相定位或用正谱满支撑传递。[固定范围的真实格点差分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L12-L52) · [真实 Wilson 的有序提取](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Existence.lean#L18-L46) · [指定相读数](phase_conditioning.md)

在一个固定非零动量窗内，也可将这些条件压成一行。令 \(v_{j,b}=V b(\mathbf P_i)[F_j]_i\)，取正权 \(c_j\) 使 \(\sum c_j\sup_i\|[F_j]_i\|^2\le1\)。对任意 \(J(t)\to\infty\)，有
\[
 -\lim_{t\to\infty}t^{-1}\log\!\left[
  \sum_{j\le J(t)}c_j\langle v_{j,b},e^{-tH_i}v_{j,b}\rangle\right]
                  =\sqrt{\kappa_-^2+\Delta_i^2}.
\]
上界用统一总质量，另一个方向对任意高于右端的 \(u\)，保留一个在 \(E<u\) 有固定正权的词即可。此法允许模型有在所有固定时距上都很难看出的薄谱。

## 一张空间反射面的有限四点下界

把一组时间带词 \(Y_j\) 的完整微观支架放在空间正半圆，离两张 \(x_1\) 站点反射墙有余量。允许将全组向同侧平移 \(R\)，记所得词为 \(Y_{j,R}\)。取正系数 \(a_j\) 并定义**一个**双局域格点插入
\[
 B_R=\sum_{j=1}^J a_j(\Theta_1Y_{j,R})Y_{j,R},\qquad
 A_{jk}=(\Theta_tY_{j,R})\tau_tY_{k,R},
\]
其中 \(\Theta_1,\Theta_t\) 分别表示空间及时间的反射共轭，\(\tau_t\) 为两边额外的物理时间分离。两种反射对易，时间平移与空间反射对易。有限 Wilson 周期满足
\[
 \begin{split}
 C_{B_R}(t)
 &=\sum_{jk}a_ja_k\,\mathbb E[(\Theta_1 A_{jk})A_{jk}]\\
 &=\sum_{jk}a_ja_k\,\mathbb E|\mathbb E[A_{jk}\mid{\cal S}]|^2
 \ \ge\ \sum_{jk}a_ja_k\,|\mathbb E A_{jk}|^2
 \ \ge\ a_j^2|C_{Y_j}(t)|^2.                                          \tag{2}
 \end{split}
\]
这里 \({\cal S}\) 是两空间墙上的全部切向链接。给定这些链接，Wilson 最近邻方格作用使两半独立且互为反射。因而条件平方、Jensen 及最后保留一个对角项的步骤都是原格的精确式。若在时间平移之外另加平行于墙的任意空间平移，同一推导逐点成立。在单个纯相，第一、第三、第四项仍满足同样的不等式，由横向 OS 内积对真空向量作 Cauchy–Schwarz 即可。[原格反射与条件分割](physical_field_buffer.md) · [真实多时词的反射规则](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L15-L19) · [Osterwalder–Seiler 的格点正性](https://doi.org/10.1016/0003-4916(78)90039-8)

(2) 测量的是未中心化相关，\(b_R=\langle B_R\rangle=\sum a_j\langle(\Theta_1Y_{j,R})Y_{j,R}\rangle\ge0\)。在每个相中取空间差或时间差使 \(\langle Y_j\rangle_i=0\)，则固定 \(J\) 时 \(b_{R,i}\to0\)，因为横向热半群强收敛到该相真空。对指定相、任何 \(t\) 以及所有合适的 \(R\)，
\[
             a_j^2 C_{Y_j,i}(t)^2
                   \le C^{\rm conn}_{B_R,i}(t)+ b_{R,i}^2.             \tag{3}
\]
右端两项都能独立读取。若对 \(t_n\to\infty\)、\(J_n\to\infty\) 的每一行挑选 \(R_n\)，使这两项之和至多 \(e^{-2m t_n+o(t_n)}\)，则所有固定 \(Y_j\) 的能量谱边至少为 \(m\)，从而 \(\Delta_i\ge m\)。可让目录增长得任意慢，保留每个固定 \(a_j>0\)。不必预设横向聚类的收敛率，(3) 对每个实际 \(R_n\) 都是下界。若在原周期热盒直接检验增长行，须保证该行真实有限数据向指定相传递的误差满足所需指数精度，或先在每一行完成原格距、体积及相定位的极限。混合表层面使用 (2) 的总未中心化量也能给混合的 \(C_{Y_j}(t)\) 作界，继而用连续性和满支撑传递。仅研究 \(B_R\) 的一个固定 \(R\) 而忽略其非零均值，会留下一个与 \(t\) 无关的误差。

也可只测墙的两个切向动量在一小窗中的 \(B_R\)。取非负光滑 \(b\) 紧支撑在一个切向动量小球，令 \(w=b*\widetilde b/(b*\widetilde b)(0)\)，\(\widetilde b(k)=b(-k)\)。则 \(0\le w\le1\)，其位置核 \(K=\check w\ge0\) 且积分为一。对某个 \(\delta>0\) 有 \(w\ge c_\delta>0\) 于 \(|k|\le\delta\)。用 \(K\) 加权 (2) 平行于墙的逐点下界，可保留一个 \(j\)，得到
\[
 \int K(x) C_{B_R,i}(t,x)\,d^2x\ \ge\
 a_j^2\iint e^{-t(E+E')}w(\mathbf p_\parallel-\mathbf p'_\parallel)
               \,d\mu_{i,Y_j}(p)d\mu_{i,Y_j}(p')
 \ \ge\ \frac{a_j^2 c_\delta}{N_2}e^{-2tu}\mu_{i,Y_j}((0,u])^2.
\]
最后将 \([-u,u]^2\) 分成直径小于 \(\delta\) 的 \(N_2\le(1+\lceil2\sqrt2 u/\delta\rceil)^2\) 个方格，在两动量落入同一个格时求和。正性核可在每个有限环面取成有限 Fourier 多项式的模平方，原有限格 Jensen 步骤一并保留。左端的真空项仍为 \(b_{R,i}^2\)。这个带有限横向间距的检验只限制了两个切向动量分量。

## 近零总动量的中性立方双簇

对需要内部共轭偶性或总三动量接近零的读数，可令每个 \(v_j=[Y_j]_i\) 与其逐配置复共轭构成两簇。该共轭在 OS 空间是反幺正等距，保持能量，反转三动量。取稳定子平凡的空间方向 \(e=(1,2,3)/\sqrt{14}\)。先形成 \(\sum_{j\le J}a_jY_j\,\tau_{Re}\overline{Y_j}\)，再用 \(|K|^{-1/2}\sum_{g\in K}U_g\) 求立方标量，记为 \(S_{J,R}\)。当 \(R\to\infty\)，对于能量和动量模长的任一有界连续测试，其谱读数等于张量态
\[
                z_J=\sum_{j\le J}a_j v_j\otimes\overline{v_j}
\]
在总能量 \(H_1+H_2\)、总三动量模 \(|\mathbf P_1-\mathbf P_2|\) 的读数。右因子的动量符号按共轭前的坐标书写。

同一方向的两簇按空间聚类得到张量积读数，对不同 \(j,k\) 用极化即可。两个不同立方方向的交叉项有三个簇，近端含两个词，两个远端各含一个零均值的词。两个方向在某个坐标的分量不同，且分量均非零。沿该坐标有一个远端严格位于另外两簇之外，间距为 \(cR-O(1)\)，\(c>0\)。横向 OS 切割后，该远端的固定向量随热半群强趋零。其余部分的范数由原分离点的全局有界性控制，在 \(R\) 上一致。因此异向配对消失。对混合表可在相积分内用 Cauchy–Schwarz，三簇范数的平方积分由未选表同一分离界控制。先对 Fourier–Laplace 读数和总质量证明，再取有限测度弱极限即可。[两簇卷积与原相次序](physical_phase_pressure.md) · [全局分离点界的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Table.lean#L95-L101) · [逐相层次包含全局界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L141-L149)

取径向连续权 \(0\le w\le1\)，在 \(|\mathbf p|\le\delta\) 等于 1，支撑可置于任何稍大的球中。将 \([-u,u]^3\) 分成直径至多 \(\delta\) 的 \(N\le (1+\lceil2\sqrt3u/\delta\rceil)^3\) 个盒，令 \(Q_l=E_i\{0<E\le u,\mathbf p\in\mathrm{盒}_l\}\)。在两张量因子同时落在同一盒时，总三动量模至多 \(\delta\)。又有
\[
 \|(Q_l\otimes\overline{Q_l})z_J\|^2
      =\sum_{j,k\le J} a_j a_k |\langle Q_l v_j,Q_l v_k\rangle|^2 .
\]
写 \(D_{J,i}(t)=\lim_{R\to\infty}\langle S_{J,R},e^{-tH_i}w(\mathbf P_i)S_{J,R}\rangle\)。令 \(a_j=2^{-j}/(1+\sup_i\|v_{j,i}\|^2)\)，则 \(\|z_J\|\le1\)，且每个 \(j\le J\) 都有
\[
 \frac{a_j^2}{N}\,[\mu_{i,Y_j}((0,u])]^2 e^{-2ut}
              \le D_{J,i}(t)\le e^{-2\Delta_i t}.                       \tag{4}
\]
下界使用不相交的 \(Q_l\) 求和及平方和下界。因此任给 \(J(t)\to\infty\)，\(-t^{-1}\log D_{J(t),i}(t)\to2\Delta_i\)。从一个双局域标量的低动量窗得到 \(2\Delta_i\) 时，须先在各个固定 \(t,J\) 取上述横向极限，或直接控制逼近误差。该结论容许每个微观词有不同自旋。若指定相有保持真空、与实结构交换的内部电荷共轭对称，可先把 \(Y_j\) 分成其两个宇称，再使每一对由同宇称的词及其共轭构成，所得双簇电荷共轭偶。对基本表示的 \(SU(2)\)，链接复共轭是一个固定的内共轭，规范不变词本来就满足此条件。

上述积分和谱估计只给充分门槛；在杨–米尔斯真实选定相中证明 (1) 的严格超额或 (3) 的统一衰减，仍是动力学问题。[确定性代数与有限群复算](phase_ir_transfer.py)

程序对 \(6\times6\) 二维周期 \(SU(2)\) Wilson 格、\(\beta=20\) 逐角色复算 (2)。未标记面的系数 \(k_d=2I_d(\beta)/\beta\)，标记面取 \(P=\operatorname{ReTr}U/2\) 或 \(P^2\) 对应 \(k'_d,k''_d\)，两词各自扣除有限格均值。不同面用同一扇区乘积，扇区权正比 \(k_d^{36}\)。取 \(a_1=0.7,a_2=0.3\) 时真实四面读数为 \(4.67079999135\times10^{-11}\)，Jensen 下界为 \(2.25123945141\times10^{-12}\)，\(b_R=1.50041347947\times10^{-6}\)。保留 \(d\le28\)，由 \(I_{d+1}/I_d\le \beta/[2(d+1)]\) 和每个中心化标记面系数至多 \(2k_1\)，归一到 \(k_1^{36}\) 后四标记分子尾小于 \(10^{-261}\)，显示数值的误差主要来自浮点运算。此算例检验有限格不等式，不估计四维质量。程序还核验伪标量立方表示中 96 个一般动量的原 Gram 和 48 个立方标量的 Gram 总和均为 58.5437202961。
