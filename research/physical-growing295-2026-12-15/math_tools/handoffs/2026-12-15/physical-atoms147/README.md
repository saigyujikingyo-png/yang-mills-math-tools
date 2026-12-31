# 第 147 轮　两壁的密度比、双副本交换与任意增长尺度的近号组

2026-12-16。设 \(X\) 为普通热秩，\(L=\log X\)，\(F_k\) 为一枚窄带号与第 \(k\) 只收缩盒全部原边的互信息。主要的判别可以只看两个局部盒的三维壁。下面给出两组不同假设下的结论。

**普通 S1 高秩尾，不附加压强上端或小首根。**

* **直接读出重数。** §12–13 的 \(r\) 是两壁联合密度除以边缘密度乘积。把 \(\log r\) 截到 \([-L,L]\)，其均值 \(\mathcal J_k\) 满足 \(F_{k+j}-O(1)\le\mathcal J_k\le F_k+o(1)\)，\(j=\lceil(1/4+\epsilon)\log_2 X\rceil\)。在 \(k\asymp X^\alpha,\ 0<\alpha<1\) 的多数尺度上，单次分数距 \(\log(X/s_G)\) 的平均绝对误差趋零，\(s_G\) 是所见组的原号数。AT48–50 给大组占比、总组数与可准确舍入的小重数。
* **真实交换费用。** §14 在当前层只用一对固定宽度的壁。若 \(F_K\ge(f-o(1))L\)，\(K\asymp X^\alpha\)，两份独立普通场真正交换第二壁、保留第一壁时，平均对数权损失至少 \((6f-2f^2-o(1))L\)。AT57 还按两枚实际组号逐项计费。\(f=1\) 时损失须以趋一概率达到 \((4-o(1))L\)。若能找一个方案使损失以趋一概率至多 \((2+o(1))L\)，则 \(F_K=o(L)\)。
* **典型记录的秩。** §§1–3、§9 的条件期望往返给另一种双向估计。AT35–40 对删去小概率记录后的慢方向数积分，给出等价的低维逼近条件。单片上的同一上端强化 [V21](../physical-visible144/README.md)。

**另加 [PO §1、§5.8 第一步](../physical-poles146/README.md) 的普通小首根段，仍允许撤去 PO2。**

* **任意增长的近号组。** 取 \(1\ll n\le h,\ \sqrt n\,p=O(1),\ \sqrt n\,q^3=O(\log n)\)。在边长 \(\le h^{-\gamma}\) 的原盒上，\(\gamma>0\) 固定，AT59 给至少 \(cn\) 个 [B11](../physical-bands140/README.md) 号，条件律的 TV 直径至多 \(C[\log^2(2+n)/n+h^{-2\gamma+\delta}]\)，\(0<\delta<2\gamma\)。AT31、AT62 在真实 Gauss 空间给一个维数 \(\gtrsim n\) 的中心中性全零动量窄窗子空间。无需 \(n\) 快过 \(\log h\) 的任一固定幂。
* **编号和法向。** AT30 对预先选定的窄带号 \(U\) 给长度 \(c n\) 的名单仍须漏掉 \(\gtrsim n/h\) 的概率。AT41 另构造一枚满足 CU1 且逐号保持近邻结论的号。AT63 使 \(o(n)\) 个相邻层的四法向共用一份条件律作比较，有限测试族与全 TV 的条件分开陈述。

§11 核对撤去 P8 的步骤及物理边界。§17 给出独立复算。本文尚未在原 Wilson 历史上取得所需的交换费用上端，未无条件推出 \(F_k=o(L)\)、\(\Theta_*/X\to0\) 或质量隙。

## 1　原格、相同物理读数和一个局部量

取 [#107 (3)–(6)](../../2026-12-14/physical-mark107/README.md)、[普通 S1 全尾](../physical-spectra116/RECORDS.md)、[CP2–6](../physical-compression129/README.md)、[CU1](../physical-cuts130/README.md) 和 [V1](../physical-visible144/README.md) 的四维基本表示 \(SU(2)\) 各向同性单面 Wilson 历史。保留原相接口、完整 Gauss 空间、真整步平移、正转移、共同四体积减法、实谱和整数重数。先定每个有限物理前缀的层、周期、位置、分母、误差和整步，再在同一裸格历史加细、扩外盒，最后取物理层列。所有条件期望、分箱、选行和向量均可在有限格选，不要求标签先在连续极限存在。严格有余量的几何取相容近步。下文用自然对数。TV 为一范的一半。

第 \(m\) 层以 \(u_m=2^m u_0\) 为单位，普通圆四边 16，原律 \(P_0\)，热秩 \(X=X_m\to\infty,\ h=X+O(1),\ L=\log X\)。\(U\) 是一枚预选时间窄带号，先验 \(\pi\)，字母数 \(X+O(1)\)，\(Y_k\) 是边长 \(32\cdot2^{-k}\) 的同心立方，取全部原边，\(F_k=I(U:Y_k)\)。记 \(H_0=C(1+L)^C\) 供 CU1 的多对数误差使用。令
\[
 c_0=10,\qquad c_0\le k=o(X/L^2),\qquad m'=m-k+c_0 .
\]
在较小层 \(m'\) 仍用**原来实际大小和格边集合**的盒，在该层单位内宽 \(1/32\)。第二只盒沿时间平移 \(4u_{m'}\)。取这两只盒的普通联合表 \(Q\)，边缘 \(\mu,\nu\)，记录分别写 \(Y,Y'\)。在大层 \(m\) 比较时第二只盒改为沿时间平移 \(4u_m\)。[CU2、L16](../physical-cuts130/README.md) 给
\[
 \left\|Q-\sum_i\pi_i\rho_i\otimes\rho_i\right\|_{\rm TV}
     \le C(H_0+k)/X,\qquad \rho_i=\mathcal L_0(Y_k\mid U=i).
                                                               \tag{AT1}
\]
坐标平移回同一位置。用 \(m'\) 的要点在于该层的盒装得下相对该层为固定宽度的一份平均。

对任一此类联合表，定义
\[
 C:L^2(\nu)\longrightarrow L^2(\mu),\quad Cg=E[g(Y')\mid Y],
 \quad K=CC^*,\quad t_0=\lceil X\rceil,\quad d=\lceil2X\rceil.
\]
若 \(P=\sum_\ell a_\ell |z_\ell\rangle\langle z_\ell|\) 为正迹类，\(z_\ell\) 正交归一，置
\[
 \begin{split}
 s_P(y)&=\sum_\ell a_\ell |K^{t_0}z_\ell(y)|^2,\\
 \Phi(Q)&=\sup_{\ 0\preceq P\preceq I,\ {\rm Tr}P\le d}
               \int\log(1+s_P)\,d\mu,\qquad \Phi_k=\Phi(Q).
 \end{split}                                                     \tag{AT2}
\]
定义不依赖展开，因为在任意可测集上的积分由 \(K^{t_0} P K^{t_0}\) 乘该集指示函数后的迹给出。在有限表的**归一指示基**内，\(C_{ij}=Q_{ij}/\sqrt{\mu_i\nu_j}\)，\(s_P(i)=(K^{t_0} P K^{t_0})_{ii}/\mu_i\)，空行列去掉。\(P\) 可与 \(K\) 不交换。迹预算限制累计读到的方向数，按概率加权的对数另限制罕见记录的贡献。

## 2　两张有限表上的熵不等式

### 2.1　过大的回返密度迫使互信息

对 AT1 的任何有限粗化，用左表记录 \(i\) 上的向量
\(v_i=P^{1/2}K^{t_0}e_i/\sqrt{\mu_i}\)，\(e_i\) 是归一指示基。则
\[
 \|v_i\|^2=s_P(i),\qquad E_Q vv^*=P^{1/2}K^{2t_0}P^{1/2}\preceq I,\qquad
 E_Q\|v-u\|^2={\rm Tr}P K^{2t_0}(I-K)\le d/(2t_0+1),
\]
其中 \(u(Y')=E_Q[v(Y)\mid Y']\)。最后一步逐根用 \(x^{2t_0}(1-x)\le(2t_0+1)^{-1}\)。\(u\) 单位化记 \(\widehat u\)，零向量仍取零。令
\[
 B(Y,Y')=1+\min(X,|\langle v,\widehat u\rangle|^2).
\]
有 \(E_{\mu\otimes\nu}B\le2\)。投影余项的平方不超过 \(\|v-u\|^2\)，截去大于 \(X\) 的平方时对数损失至多 \(\|v\|^2/X\)。所以
\[
 E_\mu\log(1+s_P)\le E_Q\log B+d/(2t_0+1)+d/X .
\]
用两张独立的随机通道，把 AT1 右边混合表的两个边缘分别最大耦合到 \(\mu,\nu\)。所得 \(\widetilde Q\) 与 \(Q\) 的 TV 至多 AT1 上端的三倍，且仍经 \(U\) 条件独立，故 \(I_{\widetilde Q}(Y:Y')\le F_k\)。标量对数和不等式给
\[
 E_Q\log B\le E_{\widetilde Q}\log B+o(1)
 \le I_{\widetilde Q}(Y:Y')+\log E_{\mu\otimes\nu}B+o(1)
 \le F_k+\log2+o(1).                                             \tag{AT3}
\]
这一步只需 \((H_0+k)\log(1+X)/X=o(1)\)，没有乘记录的字母数，也不用最小非空格的概率下端。

### 2.2　近乎可预测的向量带来回返

反向需要如下有限维估计。设 \(v(Y)\) 落在维数至多 \(d\) 的单位球内，
\[
 \mathcal E=E_Q\|v-E_Q(v\mid Y')\|^2\le C_0/X,\qquad
 \mathcal H(A)=-{\rm Tr} A\log A .
\]
则有
\[
             \mathcal H(E_\mu vv^*)\le\Phi(Q)+O(1+C_0).
                                                               \tag{AT4}
\]
常数不随任一边的表长增加。

先说明所需的对角不等式。对正半定矩阵 \(A,B\)，若 \({\rm ran} A\subset{\rm ran} B\)，在任何正交基有
\[
 {\rm Tr}A(\log A-\log B)\ge
       \sum_i A_{ii}\log(A_{ii}/B_{ii}).                          \tag{AT5}
\]
零权略去。两者正定时，在矩阵的 Hilbert–Schmidt 空间考虑正算子 \(\mathcal T M=BMA^{-1}\) 和等距嵌入 \(We_i=E_{ii}A^{1/2}/\sqrt{A_{ii}}\)。直接相乘得 \(W^*\mathcal TW=\operatorname{diag}(B_{ii}/A_{ii})\)。对 \(t>0\)，将逆二次型的变分式 \(\sup_y(2\Re\langle y,x\rangle-\langle y,My\rangle)\) 限制到嵌入的子空间，得压缩后的逆小于等于逆的压缩。积分
\(-\log x=\int_0^\infty((x+t)^{-1}-(1+t)^{-1})dt\)，再代入 \((\sqrt{A_{ii}})_i\)。其像为 \(A^{1/2}\)，左乘和右乘可交换，得到 AT5。两矩阵同加 \(\eta I\) 后送 \(\eta\downarrow0\) 即含零根情形。

写 \(V\) 的第 \(i\) 行为 \(\sqrt{\mu_i}v_i^*\)，\(R=VV^*,\ R'=KRK,\ S=K^{2t_0}\)。则 \({\rm Tr}R\le1,\ {\rm Tr}R(I-K)=\mathcal E\)。\(R'\) 是向量 \(Kv\) 的对应矩阵。它的对角 \(r_i\le\mu_i\)，因为 \(K\) 是 Markov 算子。\(V^*V\) 到 \(V^*K^2V\) 的差为正，迹至多 \(2\mathcal E\)。两者的降序特征值逐个相差非负，总差至多 \(2\mathcal E\)。补一个不足一的余原子，有限字母熵连续性给
\(\mathcal H(R)=\mathcal H(R')+o(1)\)。另外 \(R'\) 落在 \(K\) 的正谱内，逐根 \(x^2(-\log x)\le 1-x\) 给
\[
       {\rm Tr}R'(-\log S)\le 2t_0\mathcal E.
\]

按 \(e^{-j-1}<S\le e^{-j}\) 分谱投影 \(E_j\)，\(j=0,1,\ldots\)。令 \(P_j\) 投影到 \(K^{-t_0}E_j{\rm ran}R'\)，只在该谱段取逆。取
\[
 P=\sum_{j\ge0}\frac{P_j}{(j+1)(j+2)},\qquad B=K^{t_0}PK^{t_0}.
\]
每段秩至多 \(d\)，系数和为一，故有 AT2 的预算。\(B\) 在该段的像正是 \(E_j{\rm ran}R'\)，其中非零根至少 \(e^{-j-1}/((j+1)(j+2))\)，由 \(K^{t_0}\) 在该段最小奇异值即得。所以 \({\rm ran}R'\subset{\rm ran} B\)，且
\[
 {\rm Tr}R'(-\log B)\le C\,{\rm Tr}R'(I-\log S)\le C(1+C_0).
\]
对 \(R',B\) 用 AT5。因 \(B_{ii}=\mu_i s_P(i)\)，并且 \(r_i\log(\mu_i/r_i)\le\mu_i/e\)，
\[
 \mathcal H(R')\le C(1+C_0)+\sum_i r_i\log(B_{ii}/r_i)
           \le C(1+C_0)+1/e+\Phi(Q).
\]
这证出 AT4。只用单个维数上端，没有把不同谱段的秩加成额外对数。

另一个直接用途是有限观测 \(D\) 的平方根行 \(v_i=(\sqrt{\Pr(D=z\mid U=i)})_z\)，
\[
         \mathcal H\Big(\sum_i\pi_i v_i v_i^*\Big)\ge I(U:D).
                                                               \tag{AT6}
\]
在 AT5 中取每一行的纯投影及其平均，再按 \(\pi_i\) 求和。行的张成维数至多字母数。任意两个这样的行，平方距离至多两倍 TV。下文也对不同 Gram 矩阵用熵连续性。若矩阵一范差为 \(\eta=o(1/L)\)，维数 \(O(X)\)，在一方的本征基看另一方对角，熵只增，且对角一范差至多 \(\eta\)。补一余原子按最优耦合的成败位估计，再交换两方，得熵差 \(o(1)\)。

### 2.3　有限表逼近和可计算的上证书

在有限表有精确对偶，\(\lambda_j^\downarrow\) 含重数，不足补零，
\[
 \begin{split}
 \Phi(Q)&=\inf_{a_i>0}
 \left[\sum_i\mu_i(a_i-\log a_i-1)
       +\sum_{j=1}^d\lambda_j^\downarrow
                 (K^{t_0}\operatorname{diag}(a)K^{t_0})\right],\\
 \Phi(Q)&\le \log\left(1+\sum_{j=1}^d\lambda_j^\downarrow(K)^{2t_0}\right).
 \end{split}                                                     \tag{AT7}
\]
第一式先对 \(\log(1+s)\) 取斜率 \(a\) 的上切线，再在线性目标中取最大的 \(d\) 个根。反向在 AT2 的最大点 \(P_*\) 取 \(a_i=1/(1+s_{P_*}(i))\)，沿每条可行线段的一阶条件恰是该线性目标也在 \(P_*\) 最大。第二式用 Jensen。任意可行 \(P\) 和任意正 \(a\) 已可在不知最优点时同时给出上下界。

同一 \(L^2\) 空间上若两个条件期望的算子范数差 \(\le\eta\)，则
\[
               |\Phi(Q)-\Phi(\widetilde C)|\le 4d t_0\eta.           \tag{AT8}
\]
这里右表用同一边缘和 \(\widetilde C\)。两次望远镜给幂算子之差 \(\le2t_0\eta\)，在 AT2 展开中逐项平方相减、积分用 Cauchy，再用 \(\log(1+s)\) 的 Lipschitz 常数一。若 \(\widetilde C\) 取两端有限分箱的压缩，嵌回整空间时非零部分仅在分箱空间内。截 \(P\) 到该空间仍可行，AT2 值恰为有限表值。每个有限原格的分离原边记录有严格正连续密度，故联合与边缘的密度比可按细分箱一致逼近，AT8 适用。AT4 也传到真记录。先用有限分箱在 \(L^2\) 逼近向量及其预测，保留单位球和张成维数，取分箱细度极限。若只取不变函数，可在对应不变可测代数上作同样压缩，紧算子的强逼近压缩在算子范数收敛。这里是在每个有限格上先逼近，没交换两次无限极限。

## 3　局部可见熵的双向估计

对任意固定 \(\epsilon>0\)，置 \(j=\lceil(1/4+\epsilon)\log_2 X\rceil\)。在 §1 的全部尺度，
\[
               \boxed{\, F_{k+j}-C\ \le\ \Phi_k\ \le\ F_k+C\, .}   \tag{AT9}
\]
右边已由 AT1–3、AT8 给出。左边分三步。

**用小盒估计一行。** 任取 \(Y_{k+j}\) 的一个有限报告 \(D\)，使 \(I(U:D)\ge F_{k+j}-o(1)\)。这只需将有限维的后验概率向量细分，用熵的连续性。仍记 \(v_i\) 为 AT6 的行。令 \(g=\lceil(1/4+\epsilon/3)\log_2 X\rceil\)。在 \(Y_{k+g}\) 内能取一个落在 \(\{v_i\}\) 中的估计 \(\widehat v\)，满足
\[
       E_0\|\widehat v-v_U\|^2\le
       C_\epsilon\left(X^{-\eta}+(H_0+k)/X\right),
                    \qquad \eta=\eta(\epsilon)>0.                \tag{AT10}
\]
这里的 \(H_0\) 可加大固定幂。详情是对每对条件行选一项达到 TV 的指示函数，共至多 \(d^2\) 项，作 [CU3–9、CU12](../physical-cuts130/README.md) 的经验均值。只要负幂精度，树可缩短。用固定大偶数 \(p_0\)，再用固定大二幂 \(b_0\)，\(B=2b_0,\ M=b_0^4\)，深度
\[
       D_0=\lfloor (j-g)\log 2/\log B\rfloor-O_{b_0}(1).
\]
可取 \(p_0,b_0\) 使 \(d^{2/p_0}(\sqrt{p_0/M})^{D_0}\le X^{-\eta}\)，因为 \(\log\sqrt{M/p_0}/\log B\to2\)。在 \(m-k-g\) 层以 CU3 的固定小根宽作 CU6，深度中的常数保留叶子余量。若根宽更小仅需再少用固定层。好项由上式控制，坏项的无穷范数一阶矩按层相加至多 \(H_0/X\)。照 CU9 只把整对根盒送回第 \(m\) 层，再按 \(U\) 取条件 Jensen，叶子位置按 CU1 逐项平均。选与经验表最大偏差最小的一行，TV 误差至多真行偏差的两倍，故有 AT10。未用叶子之间的真独立。

**平均以压到 \(1/X\)。** 在 \(Y_k\) 内固定一只宽为其一半的同心立方，沿每轴等距放 \(M_1=\lceil X^{1/4}\rceil\) 个中心。每处放一份 \(\widehat v\)，支撑宽度与 \(Y_k\) 之比 \(2^{-g}=o(1/M_1)\)。取向量平均 \(A\)。由 CU1、AT10 和 Jensen，
\[
 E_0\|A-v_U\|^2\le C_\epsilon(X^{-\eta}+(H_0+k)/X)=o(1/L^2).
\]
两个单位球向量的外积迹范数差至多两倍向量距离。把整个 \(Y_k\) 按 CP5 送到 \(m'\) 层，总 TV \(O((1+k)/X)\)，故由 AT6 和熵连续性，
\[
                \mathcal H(E_Q AA^*)\ge F_{k+j}-o(1).              \tag{AT11}
\]
在 \(m'\) 层，第二只盒作相同平均 \(A'\)，有
\(E_Q\|A-A'\|^2\le C/X\)。为核对这一步，按 [V22](../physical-visible144/README.md) 对任意两中心的最大坐标圆距 \(s\) 分开计算。\(s\ge c/M_1\) 时，先保留两小盒退 \(O(1+\log_+(1/s))\) 层使相对间隔固定，按 CP2–3 以另一轴作中转及 CP6 送回。两盒律与固定参考对的 TV 至多 \(C(1+\log_+(1/s))/X\)，因为小盒宽为 \(o(1/M_1)\)。从任意一点出发，另一组在距 \(r\) 内至多 \(C(1+M_1^4 r^4)\) 个点，故近对比例 \(O(1/X)\)，余对的对数费用平均有界。三项 \(E\|A\|^2,E\langle A,A'\rangle,E\|A'\|^2\) 中的参考内积抵消。只比较两点律，故不论报告行数或平方根向量坐标数有多大，这一步的常数不变。

**代入回返。** \(E_Q[A\mid Y']\) 至少与 \(A'\) 一样能预测 \(A\)，而 \(\dim\operatorname{span}\{v_i\}\le d\)。对 \(A\) 用 AT4 和 AT11 即得 AT9。

### 3.1　只用两只壁的有限算法

\(W,W'\) 分别取两盒各面的全部切向格边，包含棱角上的相应格边。单面作用中，触及盒内非壁边的每个面全在该盒中。给定两壁，两个内部各自按本壁条件律抽样，且与外部独立。这是原边乘积 Haar 参考测度上逐面因子分解，不需固定规范。于是 \(C\) 正好是先向第二壁作条件期望、过壁间通道、再嵌入第一盒。因 \(t_0\ge1\)，AT2 压缩到两壁的值不变。

写 \(\beta_{\rm W}\) 为 Wilson 耦合，\(b_{\rm lat}\) 为盒边格步数。可用单位四元数弦距直径至多
\[
     \Delta=\big[(1+|\beta_{\rm W}|) b_{\rm lat}^{\,3} X^3\big]^{-1}
\]
的逐边分箱。每条壁边在至多六个单面项中出现，半迹在左、右乘和取逆下仍有弦距 Lipschitz 常数一。改变两壁在同一格里的值，整作用差至多 \(C|\beta_{\rm W}| b_{\rm lat}^3\Delta\)。固定其余边逐点比较并积分，对两壁联合和单壁边缘的 Haar 密度也成立。因而相对边缘乘积的密度 \(r\) 与其逐格边缘乘积平均 \(\bar r\) 满足
\[
                      |r-\bar r|\le C X^{-3}r .
\]
对任意函数先取绝对值，再用真条件期望的 \(L^2\) 收缩性，算子差 \(\le C X^{-3}\)。AT8 给 \(\Phi_k\) 误差 \(O(X^{-1})\)。每壁传送 \(O(b_{\rm lat}^3\log((1+|\beta_{\rm W}|)b_{\rm lat}X))\) 比特足够。取四元数坐标等宽格即可，空格丢弃。这个上端针对记录的位数，直接生成联合表的计算量仍可很大。AT7 的某个正权表即可单边反查，无须精确求最优点。

### 3.2　何时足以削掉可见支

在 \([X^\alpha,2X^\alpha]\) 的整数上，任意固定 \(0<\alpha<1\)，
\(\sum_k(F_k-F_{k+j})\le j(L+O(1))\)，因为盒嵌套。故除 \(o(1)\) 比例的 \(k\)，有 \(F_k=\Phi_k+O(1)\)。预定的单个 \(k\ge c_0+j\) 也有 \(F_k\le\Phi_{k-j}+C\)，不用选好尺度。并且
\[
 \Phi_k=o(L)\quad\Longleftrightarrow\quad
       \forall\,\delta>0,\quad
       \sup_P\mu\{s_P\ge X^\delta\}\ \longrightarrow\ 0 .          \tag{AT12}
\]
正向用 Markov。反向在例外集 \(D\) 用 \(\int s_P\le d\) 和 Jensen，贡献至多 \(\mu(D)\log(1+d/\mu(D))\)。其余至多 \(\delta L+\log2\)。这允许单独控制典型记录。还可取集合 \(E\)，将 AT7 的 \(a\) 在 \(E\) 上设为 \(1/X\)，其余设为一。若 \(\mu(E)=o(1)\) 且
\[
         \sum_{i\le d}\lambda_i^\downarrow
              (K^{t_0}\mathbf1_{E^c}K^{t_0})=X^{o(1)}
\]
或更小，则直接在 \(E,E^c\) 上分别用 Jensen 得 \(\Phi=o(L)\)。这里 \(\mathbf1_{E^c}\) 表示乘法，后一条件只需留集上的幂和上端。亦可将留集的正权改成该上端加一的倒数，直接取 AT7 的对偶值。

对 [V21](../physical-visible144/README.md) 的 \(k\asymp X^\alpha,\ 0<\alpha<1/2\)，在所列层和法向的**不变单片空间**上将 \(K\) 改为片间往返，\(t_0=\lceil\theta X\rceil\)，\(\theta>0\) 固定。仍取 \(d=\lceil2X\rceil\)。相应 \(\Phi_{\rm sl}\) 满足
\[
 F_k\le\min_{j',a}\Phi_{{\rm sl},j',a}+O(1+\theta)
 \le\log(1+\min_{j',a}\Theta_{j',a}(2t_0))+O(1+\theta).             \tag{AT13}
\]
证明直接把 [V23–24](../physical-visible144/README.md) 的单片向量放进 AT4。其 Gram 熵至少 \(F_k-o(1)\)，条件均方误差 \(\le C/X\)。谱段估计只多 \(O(\theta)\)。对径片条件期望与不变代数相容，单片向量在该代数内。故 [RS1](../physical-residue143/README.md)、[四室的分割费用](../physical-split145/README.md) 中所有以 \(F_k\) 作上端的地方，可直接用 \(\Phi_{k-j}+C\) 或 AT13 的第一项。单片的反向 AT3 未得出，因为它可能含有任一可收缩小盒都看不见的全局读数。

例如，\(X\) 个等概率点，某固定的 \(r\) 个点各成一类，余点混成一类。两记录在给定类后独立均匀。\(K\) 是按类投影，AT2 最优可取该投影本身，故
\[
 \Theta=r+1,\qquad
 \Phi=\frac rX\log(1+X)+(1-r/X)\log(1+1/(1-r/X)).
\]
取 \(r=\lfloor X/\log X\rfloor\) 时 \(\log\Theta/L\to1\)，而 \(\Phi=O(1)\)。这只检验统计量的区别，不把此表认作 Wilson 历史。

## 4　小首根段上，所有增长速度的近号组

本节起**另加** [PO §1、§5.8 第一步](../physical-poles146/README.md) 的小首根及普通输入，含 [Z1](../physical-zero116/README.md) 和非退化 \(C(t)>0\)。不假设 PO2。记
\[
 p=\mathcal P_m(\infty,\infty,\infty,1),\qquad
 q=\mathcal P_m(\infty,\infty,1,1),\qquad
 n\to\infty,\quad n\le h,\quad
 \sqrt n\,p=O(1),\quad \sqrt n\,q^3=O(\log n).                     \tag{AT14}
\]
\(n\) 在这里是实数规模，层仍记 \(m\)。总热迹的基准始终为 \(h\)。可直接取
\(n=N_m=\min\{h,p^{-2},q^{-6}\log^2(\mathrm e+1/q)\}\)，零压强项取无穷。允许 \(n/h\to0\)。

在普通 \(16^4\) 圆上选任一法向，如 [V2](../physical-visible144/README.md) 将全周临时归一，取 [B11](../physical-bands140/README.md) 的四分之一周双片号 \(A\)。固定位置的一只整原边盒 \(\mathcal Y\) 边长 \(\le h^{-\gamma}\)，\(\gamma>0\) 固定。记
\[
          \pi_i^B=P_0(A=i)\asymp 1/h,\qquad
          \sigma_i=\mathcal L_0(\mathcal Y\mid A=i).
\]
对任意固定 \(0<\delta<2\gamma\)，有常数 \(C,c>0\) 和一批真实编号 \(I\) 使
\[
 \boxed{\quad
    \#I\ge c n,\qquad
    \max_{i,i'\in I}{\rm TV}(\sigma_i,\sigma_{i'})
       \le C\left[\frac{\log^3(2+n)}n+h^{-2\gamma+\delta}\right].
 \quad}                                                         \tag{AT15}
\]
故可取 \(O(n^{-\zeta})\) 对任意 \(0<\zeta<\min(1,2\gamma)\)。当 \(\gamma>1/2\) 可取 \(O(\log^3(2+n)/n)\)。这一步使用指定 \(A\)，没有将它与 \(U\) 逐个互换。以下 §4–6 证明此式。

### 4.1　从二阶差取一份局部概率律

固定 \(t=2\)，[W1–10](../physical-visible145/README.md) 的步长均取 \(1/8\)，\(d_i=1/16\)，镜反布局固定在宽 \(<1/2\) 的立方 \(\mathcal B\) 中。\(D_f(R)\) 按 PO5、PO10 定义，\(f\) 只读 \(\mathcal B\) 内边。记 \(B_*\) 为不超过 \(n^{1/6}\) 的最大二幂，固定充分负的整数 \(J\)，置
\[
  R=2^{J-1}B_*,\qquad
  \mathscr D(f)=D_f(2R)
   =\frac{U_f(4R)-9U_f(2R)+8U_f(R)}{(441/8)(2R)^6},
 \qquad
  \Omega=\frac{|\mathscr D|}{\|\mathscr D\|_1}.
\]
\(U_f(R)\) 是未归一的 \(R^3\times t\) 普通局部积分，\(|\mathscr D|\) 是局部有符号测度的全变差。以下在任一反例子列上取共同 \(G_{\rm tr}\) 后论证。常数只需在该子列有效。由 PO5、PO10–12 及 §5.8 第一步，\(c_t\le\mathscr D(1)\le\|\mathscr D\|_1\le C_t\)，并有
\[
     B'\subset\mathcal B\ \text{上的事件},\qquad
         P_0(B')=o(n/h)\quad\Longrightarrow\quad
                          \Omega(B')=o(1).                       \tag{AT16}
\]
这里 \(B'\) 可随格、层更换。核对时令 \(|f|\le\mathbf1_{B'}\)，用 PO19j 的 \(a=(u-2d)/4,\ d=1,\ u=8^{-l}R\)，\(l\ge1\) 先固定。因 \(|K_f|\le K_{\mathbf1_{B'}}\) 逐点，夹两段 \(W_a\) 后的 HS 平方仍受 \(H_{\mathbf1_{B'}}(u,R,R;t)\) 控制。与 \(\sum_i e^{-u\lambda_i}d_2(R\lambda_i)^2\le C R^6\) 作 Cauchy，PO7、PO10–11 给
\[
 |\mathscr D(f)|\le
 C\left[\frac{hP_0(B')}{R^6}+2^{-6l}+O_l(R^{-7/2})\right]^{1/2}
             +O(R^{-7/2}).
\]
外常数不依 \(l\)。先取 \(|f|\le\mathbf1_{B'}\) 的上确界，再送层、最后送 \(l\to\infty\)，这给 AT16。用补事件本身的带号曲率不足以直接给全变差，这里用了按该事件的正核支配。

**W 的推论。** 不可能在 W 的同一小布局内作一批满足 W2 的报告，使在 \(\Omega\) 下所有 \(4^4\) 票以 \(1-o(1)\) 的概率同报一字母，且每个共同字母的 \(\Omega\) 质量均为 \(o(1)\)。事实上慢取 \(r_m\to\infty\)，任意删 \(r_m\) 个字母总质量仍为 \(o(1)\)。应用 W10 共删至多 \(r_m\) 个，令剩余的共同报号事件之并为 \(E\)。则
\(\mathscr D(\mathbf1_E)=\mathscr D(1)+o(1)\)。
另一方面 [PO §5.2](../physical-poles146/README.md) 的固定网格比较只用 W2、W4–10，给任意固定大二幂 \(R_0\) 上
\(\limsup_m|D_{\mathbf1_E}(2R_0)|\le C R_0^{-7/2}\)。
先取 \(R_0\) 充分大，再用 PO12 取 \(J\) 充分负，得
\(\limsup_m|\mathscr D(\mathbf1_E)|<C(t)/4\)，同一 \(J\) 有 \(\liminf_m\mathscr D(1)>C(t)/2\)。这就矛盾。选择 \(J\) 时 PO12 对全部 \(|f|\le1\) 一致，固定起点的常数来自 PO7，故可在选取依 \(\Omega\) 的报告之前完成。只用 W10 在每个固定形状的结论。

### 4.2　将局部估计送入 W 布局

给边长 \(c n^{-\beta}\) 内的任意一个实单位球向量读数 \(v\)，\(\beta>0\) 固定。设对两处沿时间相隔 4 的同向读数，每一固定 \(a>0\) 都有
\[
              P_0\{\|v-v'\|>a\}=o(n/h).                           \tag{AT17}
\]
CP2–3 经另一轴分隔的切向移动及第三处中转，将此结论送到任意两处平移，增加 \(O_a(1/h)\)。只比较局部支撑，位置上端一致。

在 W 允许的小固定根内使用 [PO19e](../physical-poles146/README.md) 的四维树。该处的 \(2\log h\) 停止线换为 \(2\log n\)，分支上限再截到 \(\log n\) 以内。其余量词如下。深度 \(d\) 用 \(M_d=b_d^4,\ B_d=2b_d\)，\(b_d\) 极慢增加，保证交换成本 \(\le C2^d(1+d)^2/h\)。终深 \(D\) 为首次 \(\sum_{d<D}\sqrt{M_d}\ge2\log n\)。因 \(\log B_d/\sqrt{M_d}\) 在长前段后可任意小、末步 \(\log B_d=O(\log\log n)\)，有 \(\sum_{d<D}\log B_d=o(\log n)\)，叶可放 \(v\)。两棵相隔 4 的真树在每层对子作独立公平交换。由 PO19e，对固定 \(a\) 的差超限概率递推乘子至多 \(C M_d e^{-c a^2 M_d}\)，并加上述交换费。除依 \(a\) 的固定前段外乘子至多 \(e^{-\sqrt{M_d}}\le1/4\)。叶项现在是
\[
                 O_a(n^{-2})\,o(n/h)=o(1/h).
\]
其余费用为 \(O_a(1/h)\)。这里保留 AT17 的因子，\(n^{-2}\) 本身不必是 \(O(1/h)\)。

所得根平均到任意平移版本距离大于固定 \(a\) 的概率均为 \(O_a(1/h)\)。按 PO19e 后的反射正性，以 \(w\mapsto w\mathbf1_{\{\|w\|>a/2\}}\) 作用于原读数和镜反版根平均的差，镜反同样只付 \(O_a(1/h)\)。CP5 送到各固定形状。各处根平均若某一字母坐标大于 \(3/4\) 就报该字母，否则弃权。下文叶向量均非负且一范不超过一，故 W2 成立。固定布局内任取一处同向参考叶 \(v_0\)，每个未镜反根平均与 \(v_0\) 距离大于固定 \(a\) 的 \(P_0\) 概率为 \(o(n/h)\)。事实上叶差 \(\le a/2\) 的部分平均至多 \(a/2\)，其余叶的期望占比按 AT17 控制。镜反只再付 \(O_a(1/h)\)。由 AT16，每处根平均与该参考叶在 \(\Omega\) 下相距 \(o_{\Pr}(1)\)。因此 AT17 连同以下两项已不可能同时成立，
\[
 \Omega\{v_0\text{ 是某一字母的单位向量}\}=1-o(1),\qquad
                    \max_b\Omega\{v_0=e_b\}=o(1).                 \tag{AT18}
\]
这一步容许在 \(P_0\) 下有大量弃权，\(\Omega\) 只用来选一次共同分组。

## 5　对候选号集合计费，内外两段树各付一次

### 5.1　双片号的移位和不带号的比较

\(A\) 的任意时间平移错率由 B11 给 \(O(1/h)\)。沿切向平移一份时，先与起点相差半周的另一份比较，两份读数各长四分之一周，两空隙均固定。CP2–3 允许只沿切向移动第一份，原错率仍为 \(O(1/h)\)。再以未动的另一份中转。因此
\[
                    \sup_x P_0(A\circ\tau_x\ne A)\le C/h .        \tag{AT19}
\]
在固定数目沿时间宏观隔开的微小盒外各套一条固定窄带，按 [B12、B17](../physical-bands140/README.md) 及 [V2](../physical-visible144/README.md)，可将整批原边的**无号**联合律换成 \(\sum_i\pi_i^B\) 加权的条件乘积，TV \(O(1/h)\)。各因子的真条件律可用同一枚 \(A\) 在各自标准位置的读法。B12 和 AT19 给每一联合表换号代价 \(O(1/h)\)，再对固定数目的条件乘积逐份替换。若需一枚显式号，可在一条带内保留其 B12 号作坐标，因乘积表中该坐标等于相应混合指标，复用 AT19、B12 即可。没有把整份 \(A\) 跟随跨层变形。

固定二幂 \(b\) 充分大，\(B=2b,\ M=b^4\)。根宽取适当小的固定常数乘 \(n^{-\beta}\) 的二进近值，\(\beta>0\) 待取。每层在四个方向按 [CU3](../physical-cuts130/README.md) 各等距放 \(b\) 个子中心，子宽除以 \(B\)。设 \(Z\) 为均值树中一个节点的原读数向量，\(\Delta\) 为按 \(\pi_i^B\) 先取 \(i\)，再给 \(A=i\) 时两份独立 \(Z\) 之差。从根数起的深度为 \(l\)。按 CU3 的几何将两只相隔 4 的真节点退层再逐档拉开 \(2M\) 个子盒，最后才用前段的宏观比较。由 [CU4–5](../physical-cuts130/README.md) 得
\[
 {\rm TV}\left(\mathcal L(\Delta_l),
        \mathcal L\big(M^{-1}\textstyle\sum_{j=1}^M D_j\big)\right)
 \le C_b(1+\log n+l)/h .                                         \tag{AT20}
\]
给 \(i\) 后 \(D_j\) 独立对称，无条件各自与 \(\Delta_{l+1}\) 同律。只有给定号的辅助实验有这个独立性，TV 比较**不含号**。盒再小至 \(h^{-\gamma}\) 时只经过 \(O(\log h)\) 层，所有普通秩仍 \(\asymp h\)。固定时间中心、只取三个切向方向的一排也成立，此时 \(M=b^3\)，可把四维布局各层的时间排固定后整体平移。

### 5.2　两个估计

取任一非空候选集 \(\mathcal I\)，\(D=\#\mathcal I\)。考虑 \((\sigma_i)_{i\in\mathcal I}\) 的至多 \(D^2\) 个两两 TV 事件，把各指示函数的均值记 \(Z\)，相应的真条件均值向量记 \(m_i\)。取离 \(Z\) 最近的 \(\ell^\infty\) 行，在平局时按预定顺序，记所得概率律为 \(\widehat\sigma_{\mathcal I}\)。若 \(D=1\) 直接取该行。\(i\in\mathcal I\) 时
\[
             {\rm TV}(\widehat\sigma_{\mathcal I},\sigma_i)
                     \le 2\|Z-m_i\|_\infty.                     \tag{AT21}
\]
下文所有候选集可在**同一只**根盒内分别计算，不要求它们的误报事件独立。记 \(E_i\) 表真场给 \(A=i\) 后的期望。

令 \(r\ge2\) 为固定整数，\(p_0\ge r\) 为固定大偶数。用按坐标数归一的 \(\ell^{p_0}\) 范数 \(\|\cdot\|_{p_0}\)，转回最大范数的因子至多 \(D^{2/p_0}\)。对任何确定向量有
\[
 E_\varepsilon\big\|M^{-1}\textstyle\sum_j\varepsilon_j x_j
                      \big\|_{p_0}^{\,r}
        \le (p_0/M)^{r/2}\ M^{-1}\textstyle\sum_j\|x_j\|_{p_0}^r .
\]
按坐标展开偶次幂，计配对数后用 Jensen 和 \(\ell^{p_0/2}\) 三角不等式即得。Hilbert 值也可把 \(r\) 取偶数，按 [PO19b](../physical-poles146/README.md) 取 \(p_0=r\)，无坐标因子。

有两种递推方式，记 \(\lambda=\sqrt{p_0/M}\)。

1. 将 AT20 的 TV 误差全付入 \(r\) 阶矩，得
\[
 E\|\Delta_l\|_{p_0}^r
       \le\lambda^r E\|\Delta_{l+1}\|_{p_0}^r+
                            C_{b,r}(1+\log n+l)/h .             \tag{AT22}
\]
2. 在任意最上面的 \(J_1\) 层，把误差单独付入一阶矩，得分解 \(\Delta_0=V+W\)，
\[
 \begin{split}
 E\|V\|_{p_0}^r&\le\lambda^{rJ_1}E\|\Delta_{J_1}\|_{p_0}^r,\\
 E\|W\|_\infty&\le C_b J_1(1+\log n+J_1)/h .
 \end{split}                                                     \tag{AT23}
\]
这是 CU6 的同一分解。每次给定子差，按无条件分解的对称条件核补出子项，不改其无条件矩。给号后各对仍独立且同时变号对称，故好项按上面的签名估计相乘。最大耦合失败的差在最大范数至多四，全部放进坏项。Hilbert 值且原读数在单位球内时也可把第二行范数换成 Hilbert 范数。

在根部，按给定 \(A\) 的真实独立差定义 \(\Delta_0\)，给 \(A,Z\) 取条件期望。偏差 \(Z-m_A\) 除上述两项的条件均值外，还差 \(E[Z\mid A]-m_A\)，后者的平均最大范数为 \(O(1/h)\)。这是先对每个叶子按 AT19 比较它与真号的联合表再作平均，不乘叶数。按 AT22 直接计矩时，因原读数有界，此项 \(r\) 阶矩同样是 \(O_r(1/h)\)。尤其在最后给 \(A,Z\) 条件化以前，AT23 不必在每个节点保留与真实号的耦合。

### 5.3　小 \(n\) 时的局部总误差

取 \(0<\beta<\gamma\)，取 \(r\) 使 \(2r(\gamma-\beta)>1\)。\(p_0\) 足够大后再取 \(b\) 充分大。整树深度取
\[
         J=\lfloor(\gamma\log h-\beta\log n)/\log B\rfloor-O_b(1).
\]
留余量使叶装下 \(\mathcal Y\)。因 \(-\log\lambda/\log B\to2\)，AT22 给 \(E\|\Delta_0\|_{p_0}^r\le C(1+\log n)/h\)。由 AT21 和先验下端、Hölder 得
\[
 \sum_{i\in\mathcal I}E_i{\rm TV}(\widehat\sigma_{\mathcal I},\sigma_i)
       \le C D^{1-1/r+2/p_0}(1+\log n)^{1/r}.                     \tag{AT24}
\]
固定一个足够大的 \(K_0\)，例如 \(K_0=128r\)。有 \(\epsilon_0>0\)，在 \(n\le h^{\epsilon_0},D\le n^{K_0}\) 时，还能取
\[
 \sum_{i\in\mathcal I}E_i{\rm TV}(\widehat\sigma_{\mathcal I},\sigma_i)
                        \le C(1+\log(2+nD))^2 .                  \tag{AT25}
\]
为此将顶端 \(J_1=\lceil C_1\log(2D)\rceil\) 层留下，常数 \(C_1\) 使
\(D^{1-1/r+2/p_0}\lambda^{J_1}\le1\)。选 \(\epsilon_0\) 足够小，保证去掉顶端以后仍有 \(\lambda^{r(J-J_1)}\le C/h\)，这是由严格指数余量和 \(J_1=O(1+K_0\epsilon_0\log h)\) 保证的。内层先用 AT22，得 \(E\|\Delta_{J_1}\|_{p_0}^r\le C(1+\log n+J_1)/h\)。顶端用 AT23，恢复真实 \(A\) 后才限到 \(A\in\mathcal I\)，其概率至多 \(C D/h\)。好项乘 \(h\) 后按 Hölder 至多
\[
 C D^{1-1/r+2/p_0}\lambda^{J_1}(1+\log n+J_1)^{1/r}.
\]
坏项及条件均值偏差乘 \(h\) 后至多 \(C(1+J_1)(1+\log n+J_1)\)。这证明 AT25。其右边不再随候选集之外的总号数增长。

## 6　两种规模下压出一个大组

若 AT15 不成立，可选反例列和极慢的 \(a_h\to\infty\)，令
\[
 \ell=\log(2+n),\qquad
 d_*=a_h(\ell^3/n+h^{-2\gamma+\delta})\to0,
 \qquad
 B_{\max}=\max_i\#\{i':{\rm TV}(\sigma_i,\sigma_{i'})\le4d_*\}
                                    =o(n).                       \tag{AT26}
\]
这是对结论中两个常数同时取反，依次取 \(C\to\infty,c\downarrow0\) 并使层足够晚。下文的常数不随 \(a_h\) 增长。取 \(\beta>0\) 充分小，\(r,p_0,b\) 依次充分大，使 §5.3 的严格条件成立，且
\[
 r\delta/2>2,\quad 2/p_0<1/(8r),\qquad
        h^{2/p_0}\lambda^{J}\le C h^{-2\gamma+\delta/2}.
\]
末式因 \(\beta\) 可任意小、\(-\log\lambda/\log B\to2\) 可得。此后选 \(K_0,\epsilon_0\) 如 §5.3。

在任一 \(D\) 行上，按 [PO19a 第二步](../physical-poles146/README.md) 随机排列全部中心，取公共均匀半径 \([d_*,2d_*]\)，每行归入第一覆盖它的中心，所有中心始终参与。每组最多 \(B_{\max}\) 个号。有两个用法。

* 两行 \(x,y\) 分开的概率 \(\le C\log(2D){\rm TV}(x,y)/d_*\)。
* 任意固定行 \(x\) 的 \(s\) 邻域不全在其组内的概率 \(\le C\log(2D)s/d_*\)，\(s<d_*\)。

后一式按到 \(x\) 的距离排序。半径为 \(R_1\) 时，距 \(x\) 至多 \(R_1+s\) 的第一中心若距 \(x\) 至多 \(R_1-s\)，邻域全归入它。第 \(j\) 个中心成为破坏者，须有半径落入长度 \(2s\) 的区间，且排列中该中心在前 \(j-1\) 个之前。求和即得。相同的行距离为零，绝不被分开。第一式也由第二式及平凡上端得出。

### 6.1　\(n\ge h^{\epsilon_0}\) 时先估一行，按曲率律避开边界

用全部行的估计 \(\widehat\sigma\)。AT23 取 \(J_1=J\)，再用 AT21，对固定 \(c>0\) 及
\(s=d_*/(\sqrt{a_h}\,\ell)\)，有
\[
 \begin{split}
 P_0\{{\rm TV}(\widehat\sigma,\sigma_A)>c s\}
   &\le C_c\big[(h^{-2\gamma+\delta/2}/s)^r+
                                  (1+\log h)^2/(h s)\big]\\
   &=o(n/h).
 \end{split}                                                     \tag{AT27}
\]
第一项用 \(s\ge\sqrt{a_h} h^{-2\gamma+\delta}/\ell\)，第二项用 \(\log h\le\ell/\epsilon_0,\ s\ge\sqrt{a_h}\ell^2/n\)。任意平移估计同样成立，因 AT19 只多 \(O(1/h)\)。

对 §4.2 的参考位置，按 \(\Omega\) 计 \(\widehat\sigma\) 的边界邻域概率。平均于上面的随机分组至多 \(C\log(2h)s/d_*=o(1)\)，固定一张达到该上端的分组表。设 \(g(x)\) 为所属组，定义
\[
          w(x)=e_{g(x)}
          \min\{1,{\rm dist}(x,g^{-1}(g(x))^c)/s\},
                  \qquad v=w(\widehat\sigma).
\]
补集为空时取满值。该向量对 TV 为 \(2/s\)-Lipschitz，同组用距离函数，异组时任一分量均不超过两行距离除以 \(s\)。AT27 将两处同向 \(v\) 各与 \(w(\sigma_A)\) 比较，给 AT17。选分组时已保证 AT18 的第一项。固定一个字母 \(b\)，若参考估计归入该组且 AT27 未失败，真号的行必在该中心的 \(3d_*\) 邻域，故
\(P_0(v_0=e_b)\le C B_{\max}/h+o(n/h)=o(n/h)\) 一致成立。AT16 对最大者给 AT18 的第二项。与 §4.2 矛盾。此处把边界质量放在 \(\Omega\) 上估计，避免要求所有 \(h\) 个号的平均误报率都为 \(o(n/h)\)。

### 6.2　\(n\le h^{\epsilon_0}\) 时逐次减少候选号

这里 \(\log h\) 可能压过 \(n\) 的任何固定幂。构造一个**固定份数**的条件独立实验，在其中分类。最后一次才用真实整盒律比较。

在任意候选集 \(\mathcal I\) 内按上面随机分组，给出同一只读数盒上的分类 \(f_{\mathcal I}=g(\widehat\sigma_{\mathcal I})\)。用两行分离概率，固定一张分组表使条件错率 \(e_i=P_0(f_{\mathcal I}\ne g(\sigma_i)\mid A=i)\) 满足
\[
 \begin{aligned}
 \sum_{i\in\mathcal I} e_i
  &\le C\log(2D)d_*^{-1}
          \sum_{i\in\mathcal I} E_i{\rm TV}(\widehat\sigma_{\mathcal I},\sigma_i)\\
  &\le
   \begin{cases}
     D^{1-c_1},&D>n^{K_0},\qquad c_1=1/(2r),\\
     C n/a_h,&1\le D\le n^{K_0}.
   \end{cases}                                                   \tag{AT28}
 \end{aligned}
\]
第一行分支用 AT24、\(d_*^{-1}\le n,\ n<D^{1/K_0},\ 2/p_0<1/(8r)\)。固定常数和对数在晚层由严格余量吸收。第二分支用 AT25 与 \(d_*\ge a_h\ell^3/n\)。

从全部 \(h+O(1)\) 个号开始。每次 \(D>n^{K_0}\) 时作以下确定操作。

1. 令 \(a=c_1/8,\ \tau=D^{-a}\)。把 \(e_i>\tau\) 的号叫作坏号，至多 \(D^{1-c_1}/\tau\) 个。
2. 标记所有在某个坏号下被报出的概率严格大于 \(\tau\) 的字母。每个坏号至多标记 \(1/\tau\) 个。
3. 下一批候选由全部坏号和名义字母被标记的全部真号组成。其余好号的名义输出定为本轮次及该未标记字母。总有
\[
 D_{\rm next}\le (1+B_{\max}/\tau)D^{1-c_1}/\tau
                       \le D^{1-c_1/2}.                          \tag{AT29}
\]
最后一步用 \(B_{\max}\le n\le D^{1/K_0}\)。若下一批为空则结束。有 \(1\le D\le n^{K_0}\) 时取 AT28 的末段分组，把全部剩余号的名义输出定为末轮次及相应字母。每个带轮次的名义字母至多合并 \(B_{\max}\) 个号。

从 \(A\) 的真先验先取号 \(i\)，给定它后抽 \(s_0\) 份独立的整只读数盒，\(s_0\) 为充分大的固定奇数。每一轮都在**同一批**记录上运行相应 \(f_{\mathcal I}\)。第一次有未标记字母严格过半时就报该轮次及字母。若一直没有则按第一份记录的末轮结果报告，空末轮可取预定缺省值。对在本轮即应停止的好号，漏过或误报须过半份做错。对还应继续的真号，任一未标记字母的概率都 \(\le\tau\)，因为它是坏号或其名义字母被标记。以 \(s_1=(s_0+1)/2\) 写，任一单轮出错概率至多
\[
        2^{s_0}\tau^{s_1-1},
\]
这里对继续号用了 \(\sum_{b\ {\rm 未标记}}P_i(f_{\mathcal I}=b)^{s_1}
 \le\tau^{s_1-1}\)。选择 \(a(s_1-1)>3\)。每轮对仍在该轮的真号求和至多 \(C D^{-2}\)。候选集大小严格下降，故全体非末轮的总和 \(o(1)\)，末轮的总和为 \(O(n/a_h)=o(n)\)。对任一真号沿其应有路径取并，不按通过前轮的事件再作条件独立。按先验加权的总误报概率遂为 \(o(n/h)\)，任何输出字母的概率最多 \(C B_{\max}/h+o(n/h)=o(n/h)\)。

将此实验放回原格。先预留一只 \(c n^{-\beta}\) 宽的小盒容纳 \(s_0\) 份读数盒，再将 §5 的固定根宽常数减小到能放入对应子盒。用 [PO19o 的几何](../physical-poles146/README.md)，在相隔 4 的两只小盒各安放同型 \(s_0\) 份。按 CU3 拉开后，**仅一次**对全部 \(2s_0\) 份用 B17、B12 及 AT19，联合 TV 代价 \(O_{s_0,\beta}((1+\log n)/h)=o(n/h)\)。每一份中计算过多少次分类，都不增加这个 TV 费用。因此实际两处最终字母不同的概率为 \(o(n/h)\)，而任一字母的边缘概率为 \(o(n/h)\)。取其坐标单位向量作 §4.2 的 \(v\)，AT16 给 AT18，AT17 已满足，再次矛盾。

这证明 AT15。小 \(n\) 段的关键是保留坏号可能高概率混入的所有组，保证后续真号在先前各轮的每个未标记输出上概率都小。单独把坏号带入下一轮而让其混入的好组直接停止，不会有这个性质。

## 7　回到原窄带号，线性长度的名单仍要漏号

沿用 AT14、AT15 的 \(\mathcal Y\)，取其 \(I\) 的一个大小 \(\asymp n\) 的子集，仍记 \(I\)。记
\(E=\{A\in I\},\ q_I=P_0(E)\asymp n/h,\ \sigma=\sigma_{i_0}\) 对某 \(i_0\in I\)，组内直径为 \(d_m=o(1)\)。对预选 [CU1、L15](../physical-long120/README.md) 的同向窄带号 \(U\)，不论其支撑与 \(\mathcal Y\) 是否相交，任意可测名单 \(\mathcal D(\mathcal Y)\) 若 \(|\mathcal D|\le b\le n\)，有
\[
 \boxed{\begin{split}
 P_0\{E,\ U\in\mathcal D(\mathcal Y)\}
       &\le b\max_i\pi_i+o(n/h),\\
 \inf_{|\mathcal D|\le c n}P_0\{U\notin\mathcal D(\mathcal Y)\}
       &\gtrsim n/h,\qquad
 P_0\!\left\{P_0(U=i\mid\mathcal Y)|_{i=U}\le C/n\right\}
                                      \gtrsim n/h .
 \end{split}}                                                     \tag{AT30}
\]
第一式中的余项对上述名单一致。第二行取 \(c\) 足够小，再将后验大于 \(1/(cn)\) 的号列入名单即可。随机名单可先固定辅助随机数。

当 \(n\ge h^{\epsilon_0}\) 时，将 \(\mathcal Y\) 沿时间移到与 \(U\) 的窄带有固定余量的位置。整体平移 \(A,U\) 的错率由 AT19 和 CU1 至多 \(C H_0/h=o(n/h)\)。在含 \(U\) 的带内另取一枚固定间距的 B12 号，与 \(A\) 比只付 \(O(1/h)\)。按 §5.1 的 B17 显式带号版本，联合表可以换成给 \(A\) 后 \(U\) 与观测盒独立的表，费用 \(O(1/h)\)。条件盒行按 AT19 换回 \(\sigma_i\)。在 \(E\) 上统一换成 \(\sigma\) 多付 \(q_I d_m\)。余下的成功概率至多
\[
       \sum_i P_0(E,\ U=i)\int\mathbf1_{\{i\in\mathcal D(y)\}}d\sigma(y)
             \le b\max_i\pi_i.
\]

当 \(n\le h^{\epsilon_0}\) 时可先进一步减小 \(\epsilon_0>0\)。设 \(b\ge1\)。取单位球向量
\(f(y)=b^{-1/2}(\mathbf1_{\{i\in\mathcal D(y)\}})_i\)，在三根切向轴上取平均 \(\bar f\)，所有叶保持 \(\mathcal Y\) 的时间位置。按 AT22–25 的 Hilbert 版本，取 \(M=b_1^3,\ B=2b_1\)，先取固定偶数 \(r_1\) 使 \((3/2)r_1(\gamma-\beta)>1\)，再取充分大 \(b_1\)。顶层深度 \(J_1=\lceil C_1\log(2+n)\rceil\)，使 \(n^{1-1/r_1}(\sqrt{r_1/M})^{J_1}\le1\)。内层留足严格指数余量，按 AT23 恢复 \(A\) 后限到 \(E\)，有
\[
              E_0\mathbf1_E\|\bar f-\sigma_A(f)\|
                                \le C(1+\log n)^2/h .
\]
这是 AT25 好项、坏项的同一估计，取 \(P_0(E)\le Cn/h\)，没有字典因子。\(U\) 对这些平移严格不变，\(A\) 的每一次平移仅付 AT19。由此
\[
 \begin{aligned}
 P_0(E,\ U\in\mathcal D(\mathcal Y))
     &=\sqrt b\,E_0[\mathbf1_E\bar f_{U}]+O(1/h)\\
     &\le\sqrt b\,E_0[\mathbf1_E\sigma(f_U)]
        +C\sqrt b(1+\log n)^2/h+q_I d_m+O(1/h).
 \end{aligned}
\]
最后一次换行对指定坐标的指示函数直接用 TV，无 \(\sqrt b\) 损失。因 \(\sqrt n(1+\log n)^2=o(n)\)，仍得 AT30。这一段只需 \(U\) 对三根切向轴严格不变和先验上端。两段结合覆盖所有 AT14。没有断言原 \(U\) 逐号继承了 B11 的 AT15。

对 B11 本身，AT15 还对 [PO19o](../physical-poles146/README.md) 的同号独立实验给出增长份数的版本。若 \(s_m d_m=o(1)\)，则给 \(i\in I\) 的 \(s_m\) 份条件乘积与 \(\sigma^{\otimes s_m}\) 的 TV 至多 \(s_m d_m\)。故任意 \(c n\) 长度名单的漏号率仍 \(\gtrsim n/h\)。当 \(\gamma>1/2\) 可取任意 \(s_m=o(n/\log^3(2+n))\)。这里没有把增长份数的辅助样本替换成原格上相邻盒的条件独立样本。AT30 的盒宽用 \(h^{-\gamma}\)，而 PO19l′ 的单猜下端还能用较大的 \(n^{-\gamma}\)，两者适用范围有别。

## 8　真实全零动量子空间，撤去 \(n\) 的多对数下限

按 [PO §6](../physical-poles146/README.md) 记 \(W_s\) 为共同减法的原转移，\(E_{\rm tr}\) 为空间格平移平均，\(\Pi\) 为三位平坦中心平均，\(\lambda\) 为原指数，\(A_+=\max(0,\lambda_1)\)。取 \(T=16,\ s=T/4\)，在 \(0,s\) 读 B11 的 \(A\)，紧接其后宽 \(0\le b_0\le h^{-\gamma}\) 的带中放 \(\mathcal Y\)。按先输入后输出记插入核 \(G_f\)，\(|G_f|\le W_{b_0}\) 逐点，\(b_0=0\) 时取乘法。置
\[
 P= E_{\rm tr}\mathbf1_{\{\lambda\ge-1\}},\qquad
 P_R=\mathbf1_{\{\lambda\ge-R\}},\quad
 r\asymp c_0'(1+\log n)^{-1/3},\qquad
 \theta=r(A_++n^{-1/2})+n^{-3/8}.
\]
\(c_0'\) 充分大，\(r\) 取相容真格步。存在**同一**子空间及 AT15 的同一行律 \(\sigma\)，使
\[
 \boxed{\begin{gathered}
 \mathcal V\subset
    \Pi E_{\rm tr}\mathbf1_{\{|\lambda|\le C/\sqrt n\}}\mathcal H,\qquad
                   \dim\mathcal V\gtrsim n,\\
 \sup_{|f(\mathcal Y)|\le1}
     \|(P_R G_f-\sigma(f)I)\mathbf1_{\mathcal V}\|_{\rm op}
       \le C\,[e^{rR}(\sqrt\theta+d_m)+b_0],\qquad R\ge1 .
 \end{gathered}}                                                  \tag{AT31}
\]
\(P_R\) 包含全部 Gauss 动量。取 \(R=(2r)^{-1}\log(1/(\sqrt\theta+d_m))\)，右侧趋零，且 \(R\gtrsim(\log n)^{1/3}\log\log n\)。若 \(A_+=O(n^{-1/2})\)，可取 \(R\asymp(\log n)^{4/3}\)。在小首根段，输入向量的真实归零能量支持在 \([0,A_++C/\sqrt n]\)。没有给首根本身补上 \(O(1/\sqrt n)\) 的假设。

只需把 [PO20](../physical-poles146/README.md)、[CU37](../physical-cuts130/README.md) 中的全体多对数费用去掉。下列两步用 B11 的同一个号，避免以小概率换号。

**列的总误差。** [B2、B3、B11](../physical-bands140/README.md) 在临时校准下给 \(H_i=W_s\circ\mathbf1_{\{A=i\}}\) 及其大于 \(1/2\) 的谱投影 \(P_i\)，坏秩总数 \(O(1)\)，\(\sum_i\|H_i-P_i\|_{\rm HS}^2=O(1)\)。好号 \(P_i=z_i\otimes z_i\) 可取 \(z_i\ge0\)。因 \(P_i\preceq4H_i^2\)，
\[
 \sum_{i\ne j}{\rm Tr} P_iP_j
    \le16\sum_{i\ne j}\|H_i H_j\|_{\rm HS}^2\le C,
 \qquad
 \sum_i{\rm Tr}(I-P)P_i\le C .
\]
第一式用不同号的逐点乘积为零和 B2 的乘积估计。第二式用 B2 的漏出界，B1 的固定窗改成 \(P\) 只差 \(O(1)\) 维，且 \(\sum_iH_i^2\preceq C I\)。原转移与临时校准的单位时间对数因子相差 \(O(1/h)\)，恢复原 \(H_i\) 的平方误差之和 \(O(1/h)\)。这里 \(P_i\) 始终指临时校准下已选的投影。依 CU34 的极分解，在投到 \(P\) 后补成实正交列 \(v_i\)，少取至多 \(O(1)\) 个号，有
\[
 \sum_i(\|H_i-v_i\otimes v_i\|_{\rm HS}^2+\|(v_i)_-\|^2)\le C,
                         \qquad \sum_i\|\lambda v_i\|^2\le C.      \tag{AT32}
\]
末式用普通固定窗平方和。若有多余列先删到不超过 \({\rm rank}\,P\)。Gram 矩阵到单位矩阵的 HS 平方有界，投影只使奇异值平方总和减少有界量，故补列费用也有界。

**插入的总误差。** 取 \(d_0=T/2-s-b_0-2r>0\)，用相隔 \(T/2\) 的两壁 \(M\) 把整个 \(A,\mathcal Y\) 留在一半，两侧分别留 \(d_0,2r\)。另一半含两壁，取为 [B16](../physical-bands140/README.md) 的一条完整带。含 \(A\) 的带从 \(0\) 延到 \(s+b_0+r\)，即在插入后再留 \(r\)。两空弧至少 \(r\)，B11 的两端点给此带分出的非空段也至少 \(r\)。B16 给**条件联合律与条件乘积**的平均平方 Hellinger 距离 \(\le C e^{C/r^3}/h\)。保留 \(A\)，将两带分别缩到 \(\mathcal Y\) 与 \(M\)，再按 \(A,M\) 展开同一个距离。对任意逐号独立选择的 \(|f_i|\le1\)，由 \({\rm TV}\le d_{\rm H}\) 和 [CU38](../physical-cuts130/README.md) 的第一步，
\[
 \begin{split}
 \sum_i\|W_{2r}(G_{f_i}-\sigma_i(f_i)W_{b_0})H_i W_{d_0}\|_{\rm HS}^2
 &\le Z_T E_{A,M}|E(f_A\mid A,M)-E(f_A\mid A)|^2\\
 &\le C e^{C/r^3}.
 \end{split}
\]
按 AT32 以 \(v_i\otimes v_i\) 换 \(H_iW_{d_0}\)，增加的总平方费用 \(O(1)\)。短时上端只在 \(r^{-3}\le C(1+\log h)\) 范围使用，正合 B1、CU36。把此处的 \(2r\) 改记为 \(r\)，调整上述常数。遂有
\[
         \sum_i\sup_{|f|\le1}
             \| W_r(G_f-\sigma_i(f)W_{b_0})v_i\|^2
                    \le C e^{C/r^3}\le n^{1/4}.                  \tag{AT33}
\]
最后的 \(r\) 取足够大的常数倍，先于 \(\mathcal V\) 和 \(f\) 选择。

**整块估计。** 现在将 AT15 的 \(I\) 缩到大小 \(\asymp n\)，丢至多 \(O(1)\) 个 AT32 没有的号。下文列出 [PO21–26b](../physical-poles146/README.md) 中须保留的量级。

1. 在同一两片坐标上取 \(J_i=W_r\circ\mathbf1_{\{A=i\}}\)，\(z_i'=|v_i|\)。按 AT32、CU36，\(\sum_{i\in I}\|J_i-z_i'\otimes z_i'\|_{\rm HS}^2\le C n^{1/4}\)。仅用 Cauchy 得
\(\sum_{i\in I}\langle z_i',J_i z_i'\rangle\ge\# I-C n^{5/8}\)。
令 \(g=(\sum_{i\in I}(z_i')^2)^{1/2}\)。在 \(\{z_i'>g/\sqrt2\}\) 上截断并归一化，所得非负单位列 \(u_i\) 支撑互不相交。按 PO22，因 \(\sum_{i\in I}J_i\le W_r\) 逐点，截去的平方和及 \(\sum\|u_i-v_i\|^2\) 均 \(\le C n\theta\)，零列去掉 \(O(n\theta)\) 个。
2. 固定小 \(\eta>0\)。按 AT32–33 和上项再删 \(O(\eta n)\) 列，使每列相应三个平方量分别 \(\le C_\eta/n,C_\eta n^{-3/4},C_\eta\theta\)。对 \(0<l\le4r\)，在 \(e^{lA_+}I-W_l\succeq0\) 的二次型用三角不等式，得 \(\langle u_i,W_lu_i\rangle\ge e^{lA_+}-C_\eta\theta\)。非对角的矩阵元非负，系数取绝对值后，整个非对角矩阵的算子范数至多 \(C_\eta\theta\)。令 \(T_f=W_r(G_f-\sigma(f)W_{b_0})\)。每列 \(\|T_f u_i\|\le C_\eta(\sqrt\theta+d_m)\)，交叉项的模受 \(4\langle u_i,W_{2r+2b_0}u_j\rangle\) 控制，因 \(b_0\le r\)，整块范数仍是 \(C_\eta(\sqrt\theta+d_m)\)。
3. 丢 \(O(\eta n)\) 个系数奇异方向，回到 \(v_i\) 的代价 \(O_\eta(\sqrt\theta)\)。在 \(P_R\) 去掉 \(W_r\) 付 \(e^{rR}\)。原 \(P\) 内 \(|\lambda|>C_\eta/\sqrt n\) 最多 \(\eta n\) 维，故可在系数空间消掉中心平均后落在该段的像。按 [CU45–46](../physical-cuts130/README.md) 将三道平坦中心截口放在小盒外，\(P_R G_f P\) 与中心平均相容。在余下列上 \(\sum_i\|\Pi v_i\|^2\ge\#I_{\rm rem}/8-O(\sqrt n)\)，恒等项给 \(1/8\)，另七项用 AT32 的负部平方和及 Cauchy。已删系数方向每维最多再损失一。选择 \(\eta\) 充分小，去掉小于 \(\sqrt\eta\) 的奇异值，仍有 \(\gtrsim n\) 维并有有界原像。最后 \(W_{b_0}\) 在 \(P\) 上换成恒等只付 \(O(b_0)\)。这证明 AT31。

这里的 \(\sigma\) 和输入子空间在选局部插入函数以前确定。每个法向皆可单独取，不作不同法向间的本征向量识别。

## 9　只看典型记录上的秩，可以双向判别可见熵

本节回到 §§1–3，**撤去 AT14 和小首根假设**。给 §3.1 两壁的有限分箱表，\(K\) 为其往返矩阵，\(\mu\) 为第一壁的分箱概率。取
\[
 M=\sqrt L,\qquad \varepsilon_R=1/L,\qquad
 \mathcal L=\mathbf1_{\{K\ge1-M/X\}}L^2(\mu).
\]
这里 \(M\) 只作谱窗倍率。给 \(0\le\tau\le1\)，从第一壁删去概率至多 \(\tau\) 的格子集合 \(E\)。在剩余格子上限制上述子空间，取奇异值平方严格大于 \(\varepsilon_R\) 的个数，再对删法取最小，
\[
 \begin{split}
 R(\tau)&=\min_{\mu(E)\le\tau}
     \min\!\left(d,\ \#\{\sigma_j(\mathbf1_{E^c}|_{\mathcal L})^2>\varepsilon_R\}\right),\\
 \mathfrak R_k&=\int_0^1\log(1+R(\tau))\,d\tau .
 \end{split}                                                     \tag{AT34}
\]
Gram 矩阵直接是 \(\mathcal L\) 正交归一列在剩余格子上的内积，权仍按原 \(\mu\)，不重归一。用谱投影的任意正交基都相同。积分为有限阶梯和。确切最小值可逐子集枚举。仅需上端时，每个门槛任给一组可行删除即可，按 \(\tau\) 单调补齐。对 AT9 的 \(j\)，
\[
 \boxed{\qquad
        F_{k+j}-O(\sqrt L)\ \le\ \mathfrak R_k
                     \le\ F_k+O(\sqrt L).
 \qquad}                                                         \tag{AT35}
\]

**从回返上控秩。** 记 \(\Lambda_d\) 为最大 \(d\) 根的和。取 AT7 的最优 \(P_*\)，令 \(s=s_{P_*}\)。在最优斜率处有
\[
 \Lambda_d(K^{t_0}\operatorname{diag}((1+s)^{-1})K^{t_0})
           =\sum_i\mu_i\frac{s_i}{1+s_i}\le1.                     \tag{AT36}
\]
取 \(q(\tau)\) 为 \(s\) 的降序分位数，即最小的 \(q\ge0\) 使 \(\mu(s>q)\le\tau\)。删去 \(E=\{s>q(\tau)\}\)。由 AT36，\(\Lambda_d(K^{t_0}\mathbf1_{E^c}K^{t_0})\le 1+q(\tau)\)。若限制算子有 \(r_1\) 个奇异值平方大于 \(\varepsilon_R\)，在所对应的 \(\mathcal L\) 中的右奇异子空间先施 \(K^{-t_0}\)，得到 \(r_1\) 维空间，其上上述二次型比率至少 \(\varepsilon_R(1-M/X)^{2t_0}\ge \varepsilon_R\exp(-8M)\)。所以
\[
           \log(1+R(\tau))\le
              \log(1+q(\tau))+8M+\log(1/\varepsilon_R)+\log2.
\]
分位数积分给 \(\Phi\)。AT8、AT9 即得 AT35 右侧。由此还可把 AT12 化成一个只看幂和的条件，
\[
 \Phi_k=o(L)\ \Longleftrightarrow
 \exists\,E,\quad
 \mu(E)=o(1),\quad
 \log\!\left[1+\Lambda_d(K^{t_0}\mathbf1_{E^c}K^{t_0})\right]=o(L).
                                                               \tag{AT37}
\]
正向取 \(\log(1+s)>\sqrt{L(1+\Phi)}\) 的例外集，AT36 适用。反向在 \(E,E^c\) 分别作 Jensen，如 §3.2。AT36 也说明为何对偶中的正权可主动降低稀有格子的影响。

**从秩上控熵。** 仍取 AT11 的平均 \(A\)。将分箱往返矩阵嵌回整盒的 \(L^2\) 空间，正交补上为零。§3.1 的算子差 \(O(X^{-3})\) 保证
\[
    \sum_\ell\langle A_\ell,(I-K)A_\ell\rangle\le C/X,\qquad
    \sum_\ell\|(I-P_{\mathcal L})A_\ell\|^2\le C/M,
\]
\(\ell\) 表一个至多 \(d\) 维基中的向量坐标。将 \(A_\ell\) 视为从坐标空间到整盒 \(L^2\) 空间的矩阵列，降序奇异值平方为 \(w_i\)。在 AT34 的最优删法上，把 \(P_{\mathcal L}A_\ell\) 限制到剩余格子，再投到保留的左奇异方向。忽略的限制奇异值平方至多 \(\varepsilon_R\)。在 \(E\) 上用 \(\|A\|\le1\)，在补集对两项误差用平方三角不等式，故
\[
           \sum_{i>R(\tau)}w_i\le\tau+2\varepsilon_R+2C/M .                  \tag{AT38}
\]
若原计数超过 \(d\) 而截断，则左端已为零。其余情形用任意秩 \(r_1\) 正交投影最多保住前 \(r_1\) 个奇异值平方之和。没有将整盒向量本身当成壁函数。

令 \(w=\sum_iw_i\le1\)，\(a=2\varepsilon_R+2C/M\)。对 \(w>0\) 用参考概率 \((i\sum_{j=1}^d1/j)^{-1}\) 与 \(w_i/w\) 作标量对数和比较，
\[
 \mathcal H(E AA^*)\le\sum_i w_i\log i+\log(1+\log d)+1/\mathrm e,
\]
按 \(i\) 从大到小放长度 \(w_i\) 的区间，再补零值至一。AT38 表示横坐标超过 \(\tau+a\) 后的指标都 \(\le R(\tau)\) 或已无权。因此 \(\sum_iw_i\log i\le a\log d+\mathfrak R_k\)。结合 AT11 得 AT35 左侧。

**可直接反查的形式。** 预定 \(k\ge c_0+j\) 时，只要在第 \(k-j\) 个检验上对每个固定 \(\tau>0\) 有 \(\log(1+R(\tau))=o(L)\)，就有 \(F_k=o(L)\)。若 \(F_k=o(L)\)，第 \(k\) 个检验必有该条件。对 §3.2 的多数尺度，两者等价。特别若 \(F_{k+j}\ge(\alpha_0-o(1))L\)，则任意固定 \(0<\tau<\alpha_0\) 满足
\[
            R(\tau)\ge X^{(\alpha_0-\tau)/(1-\tau)-o(1)} .         \tag{AT39}
\]
这是将 AT35 的积分在 \(\tau\) 分开，前段用 \(\log(1+d)\)，后段用单调性。故可以在**任意**预先选出的删法上作反查。对 AT13 的单片向量也可照 AT38 给出 AT39 的单侧必要条件，将 \(F_{k+j}\) 改为 \(F_k\)。单片无须分箱时直接用紧算子的有限低谱段，对删法取下确界。

更一般地，若对所有实 \(f\) 有同一例外集 \(E\) 和同一个函数子空间 \(V\) 满足
\[
 \begin{gathered}
  \mu(E)=o(1),\quad \log(1+\dim V)=o(L),\\
 \inf_{z\in V}\|\mathbf1_{E^c} f-z\|_2^2
       \le \epsilon_m\|f\|_2^2+
           b_m\langle f,(I-K)f\rangle,\qquad
                      \epsilon_m=o(1),\quad b_m=o(X),
 \end{gathered}                                                   \tag{AT40}
\]
就推出 \(F_{k+j}=o(L)\)。在 AT38 证明中直接投影各 \(A_\ell\)，尾部至多 \(\mu(E)+\epsilon_m+C b_m/X\)，然后照上文估熵。AT40 仅要求在分箱空间上成立时，先将 \(A_\ell\) 正交投到该空间，补空间上的总平方范数至多 \(C/X\)。反之 \(F_k=o(L)\) 时，沿 AT34 慢取 \(\tau\downarrow0\)，\(V\) 取保留的左奇异空间，分解为 \(\mathcal L\) 及其补即得 AT40，\(\epsilon_m=2\varepsilon_R,\ b_m=2X/M\)。这给出了可以直接尝试证明的局部 Poincaré 不等式，允许一个低维部分和一小份例外记录。尚未从单面 Wilson 原作用取得它的所需量级。

## 10　可以预先选一枚满足 CU1 的窄带号，逐号保住近号组

AT30 对已经指定的 \(U\) 成立。若允许先选一枚满足 [L15–16](../physical-long120/README.md)、[CU1](../physical-cuts130/README.md) 的窄带号再作局部检验，则还能得到 AT15 本身。以下选择只依赖普通圆和 \(n\)，早于选择 \(\mathcal Y,\gamma,\delta\) 及局部分组。固定任一充分窄的正间距 \(d_0\)，例如层单位的 \(1/2\)，在 \(0,d_0\) 两片用原 B11 的对称函数读 \(A_{d_0}\)。有一枚只读这两片的确定号 \(U^\star\)，号数 \(m_B=h+O(1)\)，满足
\[
 \begin{gathered}
 P_0(U^\star\ne A)\le C(1+\log n)/h,\quad
 \sup_v P_0(U^\star\circ\tau_v\ne U^\star)\le C(1+\log n)/h,\\
 \max_i|m_B P_0(U^\star=i)-1|\le1/\log(2+n),\qquad
 \sum_i(m_B P_0(U^\star=i)-1)^2=O(1).                             \tag{AT41}
 \end{gathered}
\]
\(U^\star\) 对端点交换、两片各自的规范变换和各自的切向平移严格不变。给任何固定的宏观分离带，L16 型的乘积混合误差是 \(O((1+\log n)/h)\)。

**两端各自不变。** B12 在固定间距给 \(P_0(A_{d_0}\ne A)=O(1/h)\)。在另半周放起点为 8 的 B11 参考号。只动时间 \(0\) 或 \(d_0\) 的一片时，把另一片和参考号装入补带，两侧有固定正空弧。CP2–3 使单片独立切向平移后的参考错率仍为 \(O(1/h)\)。各片的独立规范变换可延到全场作一次变量代换，参考号不动。经参考号中转，对任意固定的这类变换，变换前后 \(A_{d_0}\) 的错率为 \(O(1/h)\)。对两端各自的紧规范群和有限切向平移群作轨道平均，每个轨道取概率最大字母，同分取最小号。原函数两端交换对称，两端平均用同一群，所得 \(A^\flat\) 也交换对称。若原读数与轨道众数不同，则均匀群元使它改变的概率至少 \(1/2\)。积分即得 \(P_0(A^\flat\ne A)=O(1/h)\)。

**只修正较大的先验偏差。** 置 \(x_i=m_B P_0(A^\flat=i)-1\)。由 B11 及 \(A^\flat\) 的总变动，\(\sum x_i=0,\ \sum x_i^2\le C\)。把 \(x_i\) 裁入 \([-\epsilon,\epsilon]\)，\(\epsilon=1/\log(2+n)\)。总一范改动至多 \(\sum_i x_i^2/\epsilon\)。若总和不再为零，等比缩小剩余量较大的那一侧，恢复总和，至多再付相同一范，平方和不增。在原格上按这张修正先验从超额字母割出质量交给不足字母。按 [B11](../physical-bands140/README.md) 的无原子坐标，可用两端空间面半迹总和的阈值切分。它连续、实解析、非常数，有限格正密度下无原子，且保持上述全部对称。总错率 \(O(1/(h\epsilon))\)。这给 AT41。任意固定组分离带的 B17 混合先替换到 \(A\)，再按 AT41 换到 \(U^\star\)，得到所称误差。带太窄不能容纳两个端点时，可按 L16 让标签端点在空弧内，或先加宽辅助带再只保留原记录。只做固定几何，若需调整辅助间距可另用 B12。

由两份同场联合表及先验下端，
\[
  \sum_i{\rm TV}(\mathcal L_0(\mathcal Y\mid U^\star=i),\sigma_i)
                                    \le C(1+\log n).
\]
取 AT15 的 \(I\)，删除其中至多一半，所有余行变动至多 \(C'(1+\log n)/n\)，被 AT15 右端吸收。因此同一枚 \(U^\star\) 具有 AT15 的逐号结论。若另外给定原来的 \(U\)，则
\[
            H(U\mid U^\star)+H(U^\star\mid U)\le C H_0 L/h .
\]
分别在两条远带内读取两种标签，在给定其中一号的乘积混合下，另一个号的两份独立抽样异号率为 \(O(H_0/h)\)，因同场两份本来就有这一上端。以条件众数预测的失败率至多独立异号率。两方向各用一次成败位熵界即可。所以用 \(U^\star\) 计算的每个 \(F_k\) 到原值的差至多 \(C H_0L/h\)。

**为什么仍分开陈述。** 取 \(h\ge n(n+1)\) 个等权点，以 \(A=i\) 为真号。其中 \(n\) 个点的 \(Y\) 全是同一个符号，其余点的 \(Y\) 各不同。每个共同符号点配给一组 \(n\) 个专有符号点，各组互不相交。每组独立均匀选一个专有点，将该点与共同点的编号互换，令 \(U\) 读换后的号。则两先验仍然均匀，\(P(A\ne U)=2n/h\)。给 \(U\) 为共同点的编号时，行是本组专有符号的均匀律。给 \(U\) 为专有点编号时，行以 \(1-1/n\) 报它自己的符号，以 \(1/n\) 报公共符号。因此任意两枚不同 \(U\) 行的 TV 至少 \(1-1/n\)。取 \(n\ll\log h\) 时，单凭全表 \(O(\log h/h)\) 的换号率不能保住原来的近号组。这一反例仅限于概率表，未用于否定真实 Wilson 号的性质。

## 11　对第 146 轮撤去 P8 的核对与物理边界

**核对所依赖的部分。** 在 [P9–19](../physical-pressure115/README.md)、[复核 §4](../physical-paudit115/README.md) 和 [PO §5.8](../physical-poles146/README.md) 逐档比较，未发现撤去 P8 后还须假定 \(\sqrt h\,p\) 或 \(\sqrt h\,q^3/\log h\) 有界。以下是核对中会影响 AT16 的几处。

* 对 \(Q=qB_*=O(1)\) 的子列，选足够小的固定 \(c_*\)，使 \(R\le c_* n^{1/6}\) 时 \(pR^3+qR\le1\)。此段用 P10–11 和固定形状的 \(U(R_0)-h=O_{R_0}(1)\)。不能从 \(U=O(h)\) 直接读 \(U-h=O(n)\)。
* 对 \(Q\to\infty\) 的子列，\(Q=O((\log n)^{1/3})\)，\(\sqrt n/B_*^3\in[1,8)\)。P14 的误差按 \(n^{3/8+1/16+o(1)}\) 与最小六次幂 \(\gtrsim n/Q^6\) 比较趋零。P15、P18 中只对二阶差归一，三点系数和为零，原基准 \(h\) 消掉。P16–17 只用当前的两项压强条件及 \(b=o(1)\)，端点仍按 P11 和 \(C(t')=O((t')^{-6})\) 比较。PO12 还要先控制正部，再用**普通**带符号望远镜从中扣掉负部。此段未使用 PO13 的极限概率测度归一。
* PO19j 的 HS 平方指数为 \(4a=u-2d\)，另一因子中的 \(e^{-u\lambda}d_2(R\lambda)^2\) 才会留下 \(e^{-d\lambda}\)。对 \(z\le0\) 与 \(z\ge0\) 分别用 \(d_2(z/8),d_2(8z)\) 支配，常数对 \(u/R\in[0,1]\) 一致。较长一侧换轴后只达 \(8R\) 量级。先固定 \(J\)，再依次取固定 \(l\)、层限和 \(l\to\infty\)。把这里的平方改用总迹 \(h\) 会损失 \(h/n\)。
* PO19l′ 的相对门槛仍需分别对两份最大项不足 \(1/r\) 和中段处理。中段至多 \(4r\) 个相对候选，各自漂移至多 \(2r\|A-A'\|\)，乘 Hölder 后得到 \(n^{1+3\xi-1/(2q_1)}/h=o(n/h)\)。那里只用切向严格不变，不能加一次原号的 \(H_0/h\) 时间换号费。AT30 保留这一区别。

**真实反查。**

* 对紧致 \(U(1)\)，先固定物理盒再细化，平坦角、绕数和磁通量必须保留。单面壁因子分解仍是有限格上的局部事实。三位离散中心的 \(1/8\) 和基本表示 \(SU(2)\) 的热秩、上游条件不能移植。三色自由 Maxwell 也应保留电磁通量。热时长为 \(\rho x\)，纵向非零动量的横极化模 \(E=2\pi/x\)。方盒 \(x=Y\to\infty\)、第三边 \(Z\) 固定时 \(YE=2\pi\)，先固定 \(Y,Z\) 再取 \(x\to\infty\) 则 \(YE\to0\)，两者仍有 \(xE=2\pi\)。只令纵模变软不等于在四轴同比放大的普通 S1 列上有 AT14。不能用前一种形状的秩反查排除后一种纵模。
* 四维共形 Banks–Zaks 候选和热边界 \(\mathcal N=4\) 如有固定形状的有限正热表、热秩有界，则不满足 \(X\to\infty\)。费米热边界的时间与空间换轴还需追踪自旋结构。无从对这些理论由 AT35、AT31 推出正隙。
* 固定 \(Z_c=1/T_c\) 的三维 Ising 类解禁闭临界在 \(u_m\) 单位下 \(Z_c/u_m\to0\)。W9 用固定正紧形状，AT16 的短边是 \(t=2\)，不能改成趋零的 \(Z_c/u_m\)。AT40 也未对这一临界厚度取得常数。

AT15、AT31 使得任意增长的 \(N_m\) 都须有一个真实的大组和窄窗子空间。AT35、AT39 则给普通高秩尾上的局部读数维数反查。仍容许一部分质量集中在局部不可分的组内，另一部分支撑许多可见方向。本页没有从 Wilson 作用证明 AT40，也没有排除所有零能堆积列或给出指定相的质量隙。

## 12　两壁密度比直接读出可见熵，以及局部组的实际占比

这里仍然**只用 §§1–3 的普通高秩条件**。需要估计熵或组大小时，还有一个无需矩阵幂与最优化的量。令
\[
  r_Q=\frac{dQ}{d(\mu\otimes\nu)},\qquad
  T_L(z)=\min\{L,\max(-L,\log z)\},\qquad
  \mathcal J_k=E_Q T_L(r_Q),\qquad T_L(0)=-L .
\]
按 §3.1，\(r_Q\) 只依赖两壁。有限分箱后它是联合频率除以两边缘频率之积，AT9 的同一分箱对数误差 \(O(X^{-3})\)。仍用 AT9 的 \(j\)，有
\[
       \boxed{\qquad F_{k+j}-O(1)\le\mathcal J_k\le F_k+o(1).\qquad}
                                                                    \tag{AT42}
\]
在 [PO §5.1](../physical-poles146/README.md) 或 CU17–18 的好尺度上，下文还将两端的常数改为 \(o(1)\)，并给每个见到的局部组的概率尺度。

**上端。** 在 AT3 的边缘已校正表 \(\widetilde Q\) 上取测试 \(B=\exp T_L(r_Q)\)，有 \(E_{\mu\otimes\nu}B\le1+X^{-1}\)。标量对数和不等式以及 \(2L\,{\rm TV}(\widetilde Q,Q)=o(1)\) 给上端。直接拿未截断的联合互信息比较会遇到极小分箱的对数。

**下端。** 可绕过 AT4 的分谱证明。取 AT11 的单位球向量 \(v=A\)，令 \(u=E_Q(v\mid Y')\)，\(\Sigma=E_Q vv^*\)。在向量的至多 \(d\) 维张成空间内取
\[
     z=(\Sigma+X^{-1}I)^{-1/2}v,\qquad
     z'=(\Sigma+X^{-1}I)^{-1/2}u .
\]
则 \(Ezz^*\preceq I\)，\(E\|z-z'\|^2\le X E\|v-u\|^2=O(1)\)，且 \(\|z\|^2\le X\) 逐点。以 \(\lambda_i\) 表 \(\Sigma\) 的正根，取其本征基。将 \(|v_i|^2\) 作权，余权放在一，用对数凹性得
\[
 \begin{aligned}
 E\log(1+\|z\|^2)
 &\ge\sum_i\lambda_i\log(1+1/(\lambda_i+X^{-1}))\\
 &\ge \mathcal H(\Sigma)-\sum_i\lambda_i\log(1+1/(X\lambda_i))
 \ge\mathcal H(\Sigma)-d/X .
 \end{aligned}
\]
令 \(B=1+|\langle z,\widehat z'\rangle|^2\)，零向量的单位化仍取零。则 \(1\le B\le 1+X,\ E_{\mu\otimes\nu}B\le2\)。正交余项的平方 \(\le\|z-z'\|^2\)，故 \(E\log(1+\|z\|^2)\le E_Q\log B+O(1)\)。在 \(r_Q>X\) 上，\(\log B-T_L(r_Q)\le\log(1+1/X)\)。余下用
\(r_Q\log_+(B/r_Q)\le B/\mathrm e\) 得 \(E_Q\log B\le\mathcal J_k+2/\mathrm e+o(1)\)。AT11 即给 AT42。下端的辅助向量可在整盒定义，最终 \(r_Q\) 本身只读壁。

### 12.1　多数尺度的单次读数

在任一尺度，假设已有确定 \(G=g(U)\) 和本盒的 \(\chi(Y_k)\)，令 \(\sigma_b=\mathcal L_0(Y_k\mid G=b)\)、\(p_b=P_0(G=b)\)，并有
\[
 \eta=P_0(\chi\ne G)+
        \sum_i\pi_i{\rm TV}(\rho_i,\sigma_{g(i)})=o(1/L).
\]
这是 [CU17–18](../physical-cuts130/README.md) 的好尺度条件。在 \(k\asymp X^\alpha,\ 0<\alpha<1\) 的区间上，按其中的熵差求和与 Markov，除 \(o(1)\) 比例都可这样取。记 \(s_b=\#g^{-1}(b)\)，只对正质量组计数。则可把 \(Q\) 的两只记录与一枚按 \(p_b\) 抽的 \(G\) 耦合，使
\[
 \boxed{\begin{aligned}
 E\left|T_L(r_Q(Y,Y'))-\log(X/s_G)\right|&=o(1),\\
 P\{\chi(Y)=\chi(Y')=G\}&=1-o(1),\qquad
                  \mathcal J_k=F_k+o(1).
 \end{aligned}}                                                    \tag{AT43}
\]
\(\chi\) 可读整盒，左式的密度比只读两壁。\(G\) 在这里指这个耦合中的组号，没有从大圆到小圆识别某个原格构形。

证明取辅助表 \(T=\sum_b p_b\sigma_b\otimes\sigma_b\)，由 AT1 有 \({\rm TV}(Q,T)\le C[(H_0+k)/X+\eta]=o(1/L)\)。给定混合指标 \(b\) 时独立取两份记录。令 \(t_i(y)=P_T(G=i\mid Y=y)\)。由最优猜法或先比较两次独立后验猜测，有
\(E_T(1-t_G(Y))\le2\eta\)。相对其自身边缘乘积的密度
\(r_T(y,y')=\sum_i t_i(y)t_i(y')/p_i\)。
因此
\[
 \begin{split}
 E_T|p_G r_T-1|
 &\le 4\eta+
     \sum_{b\ne i}\frac{p_b^2}{p_i}
                         \left(\int t_i\,d\sigma_b\right)^2
 \le 6\eta .
 \end{split}
\]
最后用 \(p_b\int t_i d\sigma_b\le p_i\)，再以两次后验猜测不一致率估计。若 \(|p_G r_T-1|\le1/2\)，则相应对数差至多两倍此误差，否则用截断后的 \(2L\)。由 CU1 的一致先验 \(p_b=(1+o(1))s_b/X\)，并且 \(1\le s_b\le X+O(1)\)，得到 \(E_T|T_L(r_T)-\log(X/s_G)|=o(1)\)。

将 \(T\) 与 \(Q\) 作最大耦合。在失配部分只付 \(O(L){\rm TV}(Q,T)\)。在共同部分，对联合密度与两个边缘密度分别用
\[
           \min(x,y)|\log x-\log y|\le |x-y|,\qquad x,y>0 .
\]
共同部分的边缘受相应两边缘的较小者支配，故累计对数变化至多 \(6\,{\rm TV}(Q,T)\)。这证第一行，第二行的读数部分由原错率及耦合给出。最后 \(H(G\mid Y_k)=o(1)\)，且 \(I(U:Y_k\mid G)=o(1)\)，后一式来自将给 \(U\) 的盒行换为其组行后按有限输入字母作条件熵连续性。故 \(F_k=H(G)+o(1)=\mathcal J_k+o(1)\)。

特别，给任意固定 \(\epsilon>0\) 和任意阈值 \(a\in[0,1]\)，两壁事件 \(T_L(r_Q)\ge aL\) 的概率夹在
\[
        P(s_G\le X^{1-a-\epsilon})-o(1)
        \quad\text{和}\quad P(s_G\le X^{1-a+\epsilon})+o(1)
\]
之间。这里按真正的先验质量抽组，等价于按几乎均匀的原号抽组，不能按组名均匀计数。近单重、正比例组以及多层次大小混合均可用同一个量检查。

### 12.2　双副本 Wilson 原积分

写 \(S\) 为**对数权**，正权 \(e^S\) 乘原格乘积 Haar，\(Z,Z_w,Z_v,Z_{w,v}\) 表无约束、分别固定第一壁 \(w\)、第二壁 \(v\)、同时固定两壁时对余边的积分。此处直接取裸作用，任一共同的常数减法均会抵消。严格正密度给
\[
               r_Q(w,v)= Z_{w,v}\,Z/(Z_w Z_v).
\]
在两份互相独立的普通原格构形 \(\omega,\widetilde\omega\) 中，第一份给定两壁为 \(w,v\)，第二份不加条件。选一批固定边含第二壁全部格边、与第一壁不交。可只取第二壁，也可取整个第二盒连同一层缓冲区。令 \(\tau\) 把这批边在两份构形中逐条交换，\(\Delta S\) 为交换后两份对数权之和减去原和。有精确恒等式
\[
     \boxed{\qquad
     E\!\left[e^{\Delta S}\mid W(\omega)=w,\ W'(\omega)=v\right]
                    =\frac{Z_w Z_v}{Z_{w,v}Z}=\frac1{r_Q(w,v)} .
     \qquad}                                                       \tag{AT44}
\]
交换把两项约束变成第一副本固定第一壁、第二副本固定第二壁，未固定格边的乘积 Haar 不变。只有同时涉及交换边和未交换边的面贡献 \(\Delta S\)。可先固定有限原格证明，恒等式对任意严格正边权成立。没有把 \(\log E e^{\Delta S}\) 改成 \(E\Delta S\)。

记 AT44 左端为 \(D(w,v)\)。因为 \(E_Q(1/r_Q)=1\)，负对数尾有 \(E_Q(-\log r_Q)_+\le1/\mathrm e\)。故
\[
   \mathcal J_k=o(L)
    \quad\Longleftrightarrow\quad
    \forall\,\epsilon>0,\qquad Q\{D(W,W')\le X^{-\epsilon}\}\to0 .
                                                                    \tag{AT45}
\]
结合 AT42，若在第 \(k-j\) 份检验建立右式，就迫使 \(F_k=o(L)\)。反向 \(F_k=o(L)\) 已迫使第 \(k\) 份检验的右式。在 AT43 的尺度上无需平移索引。可用任何可控的条件下界，例如 \(e^{-a}P(\Delta S\ge-a\mid W,W')\)，或在多种固定交换域上分别估计各自下界。若让交换域依条件而变，需对每个给定 \(w,v\) 固定选择，不能看过剩余原边再选。裸边界上的直接最坏代价随格步数和裸耦合增长，尚不足以给 AT45。AT44 的有限积分可用于反查，单次交换事件或低方差数值算法都未由该等式自动得到。

### 12.3　放回同一大圆，整段尺度共用一次交换

AT42–45 还可在**当前第 \(m\) 层**直接检查，第二只盒的中心固定在相隔 \(4u_m\) 处。更一般地，可用任一第 \(m-l\) 层，\(0\le l\le k-c_0\)，第二中心仍按所在周期四分之一取。确实两份整盒联合表的 TV 按 CU2 至多 \(C(1+k)/X\)，AT43 证明中共同部分的对数比较对任意两张表适用。因此截断分数在最大耦合下的平均绝对差为 \(O((1+L)(1+k)/X)=o(1)\)。这一步只传递密度比分数，没有传递大次幂算子。

在第 \(m\) 层将 \(c_0\le k\le K=o(X/L^2)\) 的两只同心嵌套盒固定下来。取**同一个**交换域，含第二只最大盒的全部边、与第一只最大盒不交。令 \(\mathcal F_k\) 为两盒内部及壁的全部原边记录。写 \(r_k\) 为此层第 \(k\) 对记录的联合密度比，\(D_k=1/r_k\)。交换也可以直接对两只整盒作 AT44，所以在同一普通双副本上
\[
    D_k=E[e^{\Delta S}\mid\mathcal F_k],\qquad
    E[D_{k-1}\mid\mathcal F_k]=D_k .
\]
各 \(D_k\) 本身只用两壁，条件化的 \(\mathcal F_k\) 则必须含内边，以便真正嵌套。按从 \(K\) 到 \(c_0\) 的方向，这是非负鞅。对任意 \(0<b<a\)，
\[
 \boxed{\qquad
 P_0\{\,\min_{c_0\le k\le K} r_k\ge X^b\,\}
    \ge(1-X^{b-a})P_0\{r_K\ge X^a\} .
 \qquad}                                                         \tag{AT46}
\]
事实上从 \(\{D_K\le X^{-a}\}\) 出发，首次 \(D_k>X^{-b}\) 时停下，否则走到最后。对每一步的零条件均值增量乘以尚未停止且起点满足条件的指示函数，求和得到超线概率最多为 \(X^{b-a}P_0(D_K\le X^{-a})\)。这里没有按尺度数乘一次误差。每个事件只依赖第一副本。

因此只要对任何固定 \(b>0\) 均有
\[
                    P_0\{\min_{c_0\le k\le K}r_k\ge X^b\}\to0,
\]
就迫使 \(F_{K+j}=o(L)\)。若 \(F_K=o(L)\)，该条件也必要。若 \(F_{K+j}\ge(\alpha_0-o(1))L\)，则对 \(0<b<a<\alpha_0\) 上述整段事件的概率至少
\((\alpha_0-a)/(1-a)-o(1)\)，直接将 AT42 的截断均值在 \(aL\) 分两段即可。换言之，一份非零比例的可见熵要求同一对实际记录在**每个**较大盒上都给出多项式级密度比。作反查时每个样本可自行找一个密度比较小的尺度，所找尺度无需是停止时刻。若只知每一尺度各有一批样本通过测试，却不知这些样本的并集有多大，仍不能作此推论。

## 13　重合概率给出的上端、整数重数和组大小分布

本节仍不加 AT14。先只用两只盒的联合表，记
\[
 S_k=1-{\rm TV}(Q,\mu\otimes\nu)
     =E_Q\min(1,1/r_Q).
\]
无论 \(k\) 是否已是确定分组的好尺度，都有
\[
 \boxed{\qquad
                 F_{k+j}\le(1-\sqrt{S_k})L+O(1).
 \qquad}                                                         \tag{AT47}
\]
可用 §1 的小圆，也可用 §12.3 的大圆。对 AT44 的任一固定交换域，
\[
 S_k\ge E_{P\otimes P}\min(1,e^{\Delta S})
       =1-\operatorname{TV}(P\otimes P,\tau_*(P\otimes P)),
\]
\(P\) 是所在圆的普通律。第一步是给定两壁后对凹函数用 Jensen，第二步用 Haar 保持的对合换元。故即使没有压强上端，证明某个交换方案有正的重合下端也足以削去接近全可读的支。这里不把上式右端与 \(S_k\) 混为一谈。

**直接证明。** 在第 \(m\) 层，取 AT10 的**单份**估计向量 \(v=\widehat v\)，不用网格平均。它的各坐标非负，范数为一。\(\Sigma=E_0 vv^*\) 有迹一、秩至多 \(d\)。由 AT6、AT10 和 Gram 熵连续性，
\[
 \mathcal H(\Sigma)\ge F_{k+j}-o(1),\qquad
 E_0\|v-v'\|^2\le C(X^{-\eta}+(H_0+k)/X)=o(1/L^2),
\]
其中 \(v'\) 是第二盒的平移版，CU1 保证与同一枚 \(v_U\) 作比较。对 \(|\langle v,v'\rangle|^2\in[0,1]\) 从联合表换到边缘独立表，损失至多 \(1-S_k\)，而联合表上的损失 \(1-|\langle v,v'\rangle|^2\le\|v-v'\|^2\)。于是
\(\operatorname{Tr}\Sigma^2\ge S_k-o(1/L^2)\)。
改用小圆的 \(S_k\) 时，联合与两个边缘分别只改 \(O((1+k)/X)=o(1/L^2)\)。

给任意概率向量 \((w_i)_{i=1}^d\)、\(q_0\ge2\)，令 \(R=(\sum_i w_i^{q_0})^{1/q_0}\)。有
\[
 \begin{split}
 \sum_i w_i\log(1+d w_i)
   &\ge \sum_i w_i(w_i/R)^{q_0-1}\log(1+dR)=R\log(1+dR),\\
 H(w)&\le(1-R)\log d+1+1/\mathrm e .
 \end{split}
\]
第一步用 \(w_i/R\le1\) 和对数凹性，第二步用 \(\sum_{w_i>0}w_i\log(1+1/(d w_i))\le1\)。取 \(\Sigma\) 的特征值及 \(q_0=2\) 即得 AT47。

同理可用 \(q_0\) 只平移盒，\(q_0\ge2\) 固定整数。在大圆令 \(S_{k,q_0}\) 为其联合律与各自边缘乘积的重合质量。测试函数取环积 \(\prod_{i=1}^{q_0}\langle v_i,v_{i+1}\rangle\)，末项接首项。各因子在 \([0,1]\)，在独立表的积分为 \({\rm Tr}\Sigma^{q_0}\)，在联合表上损失至多 \(C_{q_0}(X^{-\eta}+(H_0+k)/X)\)。当 \(k\asymp X^\alpha,\ 0<\alpha<1\) 时，对任意这样的固定 \(q_0\) 有
\(F_{k+j}\le(1-S_{k,q_0}^{1/q_0})L+O_{q_0}(1)\)。
没有假定相邻小盒给号独立。若各盒足够分离，照 §3.1 可只看各壁。即使单圈的总体重合质量不大，仍可单独检验 AT40、AT45。

### 13.1　从两壁读分组重数

记 \(D=1/r_Q\)，\(V=\min(1,D)\)，\(B=\min(1,r_Q/X)\)。在 AT43 的耦合下，对任一固定 \(t>0\)，有
\[
 \boxed{\begin{aligned}
  E_Q V^t &=\sum_b p_b^{\,1+t}+o(1),\\
  E_Q B   &=\#\{b:p_b>0\}/X+o(1).
 \end{aligned}}                                                    \tag{AT48}
\]
这是对截断分数用 \(z\mapsto\min(1,\exp(-tz))\)、\(z\mapsto\min(1,\exp(z-L))\)。两个函数都有固定 Lipschitz 常数，尾部截断的误差至多 \(X^{-t}\) 及 \(X^{-2}\)。再用 \(p_b=(1+o(1))s_b/X\)。\(t=1\) 给 \(S_k=\sum p_b^2+o(1)\)。右侧第二行是实际正质量组数除以 \(X\)，无需先估计每个组的先验。

若沿一列把 \(p_{m,b}\) 降序排好，逐项收敛到 \(p_b\)，\(p_\circ=\sum p_b\)，则
\[
       \mathcal L_Q(V)\ \Longrightarrow
           (1-p_\circ)\delta_0+\sum_{b:p_b>0}p_b\,\delta_{p_b}.
                                                                    \tag{AT49}
\]
事实上 \(V\) 与 \(p_{m,G}\) 的平均距离趋零，先取前 \(B_0\) 项，余项的取值都至多 \(1/(B_0+1)\)。所以正原子的总质量、各原子的相对大小以及每个正值重复多少次都可恢复。特别，极限在 \(x>0\) 的原子质量除以 \(x\) 是正整数。最大组极限为
\(\lim_{t\to\infty}(\lim_m E_Q V^t)^{1/(1+t)}\)，无正原子时读为零。这与 [PO16](../physical-poles146/README.md) 所用的按质量降序提取相容，不要求某个有限格上的编号沿列保持不变。

还可复原增长的小重数。取 \(k\asymp X^\alpha,\ 0<\alpha<1\)，令 \(\xi=\min(\alpha,1-\alpha)\)。在 CU18 给出的除 \(o(1)\) 比例以外的尺度，AT43 中的平均绝对误差可取
\(X^{-\xi+o(1)}\)。确实对平均量多放一个 \(1+L\) 因子即可取 \(\eta\le X^{-\xi+o(1)}\)。而 CU1 给
\(\sum_i|\pi_i-1/X|\le C\sqrt{H_0/X}\)，由一致先验，
\(\sum_b p_b|\log(p_b X/s_b)|\le C\sqrt{H_0/X}\)。AT43 的其他费用至多 \(C(1+L)[(H_0+k)/X+\eta]\)。令
\[
  T=\lfloor X^{\xi-\delta}\rfloor,\quad 0<\delta<\xi,\qquad
  \widehat s=\operatorname{round}\!\big(X e^{-T_L(r_Q)}\big).
\]
将大于 \(T\) 的重数都写作 \(T+1\)。只要对数误差小于 \(1/[4(T+1)]\)，舍入后两者一定相等，包括刚好跨越截点的情形。故
\[
         P\{\min(\widehat s,T+1)\ne \min(s_G,T+1)\}
                                      \le X^{-\delta+o(1)}.        \tag{AT50}
\]
从而该范围的全部重数直方图可同时按原号占比恢复，若要改为组数除以 \(X\)，给大小为 \(s\) 的项再除以 \(s\) 即可，另有 CU1 的先验误差。AT48–50 估的是原号合并后的组大小，未把它自动视为每个局部传递核的真谱秩。后者需要 [V16–18](../physical-visible144/README.md) 的额外结论。

## 14　反方向的相对熵，以及真实副本交换必须付出的对数权

本节只用 §§1–3，仍然**无需两项压强输入**。固定 §1 的层 \(m'\) 和那一对壁。写 \(P\) 为所在圆的真普通律，\(Q_W\) 是这对壁的联合律，\(M_W\) 是两份边缘的独立乘积。定义
\[
   f_*=\min(1,F_{k+j}/L),\qquad g_*=2f_*-f_*^2,\qquad
   \mathcal K_k=D_{\rm KL}(M_W\Vert Q_W).
\]
有
\[
 \boxed{\begin{aligned}
        \mathcal K_k&\ge g_* L-C
            \ge F_{k+j}-C',\\
 M_W\{\,r_Q\le e^t/X\,\}&\ge g_*-C/L-C e^{-t}
                          \qquad (t\ge0).
 \end{aligned}}                                                    \tag{AT51}
\]
第一行以**来自两份独立构形的壁**作期望。只要这项反向相对熵为 \(o(L)\)，就有 \(F_{k+j}=o(L)\)。连相对熵上端也可省去，只需对某个 \(t=t_m\to\infty\) 有 \(M_W\{r_Q\le e^t/X\}\to0\)。例如 \(t=\log L\) 足够。该条件只看独立两壁上极低的联合密度，和 AT45 在同场两壁上看极高的联合密度是两个不同的反查。§3.1 的有限壁表可用于此处，因为每格上的 \(\log r_Q\) 变动 \(O(X^{-3})\)。

**证明。** 用 AT11 的平均 \(a=A(Y)\)，\(b=A(Y')\) 为同一函数的平移。记 \(\Sigma=E_Q aa^*\)。有
\[
 \mathcal H(\Sigma)\ge F_{k+j}-o(1),\quad
 1-{\rm Tr}\Sigma=o(1/L^2),\qquad E_Q\|a-b\|^2\le C/X.
\]
第二项来自平均向量的精确方差恒等式。每个被平均的估计向量均为单位向量，一减平均的平方范数，就是各向量到平均的平方距离的均值。到 \(v_U\) 的平方距离均值只会更大。用 AT10、CU1，再把整盒送到 \(m'\) 层，只付 \(O((1+k)/X)\)。AT47 的标量熵上端对总和至多一的非负根仍成立，故
\[
                  {\rm Tr}\Sigma^2\le (1-f_*)^2+O(1/L).
\]
取测试 \(T(a,b)=\min(1,\|a-b\|^2)\)。逐点有
\[
    T(a,b)\ge 1-|\langle a,b\rangle|^2-
                      (1-\|a\|^2)-(1-\|b\|^2)
\]
这由 \(1-z^2\le2(1-z)\) 直接得到。在两盒独立表中，内积平方的均值正是 \({\rm Tr}\Sigma^2\)。按 §3.1 分别给两壁，内部的条件乘积在真表与独立表相同。故以内部平均取 \(T_W=E[T\mid W,W']\) 可得**同一个**壁测试，
\[
           0\le T_W\le1,\quad E_{Q_W}T_W\le C/X,\qquad
                      E_{M_W}T_W\ge g_*-O(1/L).                  \tag{AT52}
\]
在 \(r_Q>e^t/X\) 上，\(dM_W/dQ_W<Xe^{-t}\)，测试积分至多 \(C e^{-t}\)。这证 AT51 的第二行。以 \(1+X T_W\) 作相对熵的正测试，\(\log(1+X T_W)\ge T_W\log(1+X)\)，而在 \(Q_W\) 下正测试的期望至多 \(1+C\)，即得第一行。所有估计对固定 \(k=c_0\) 也成立。此时 \(m'=m\)，所以在**当前层一对预定宽 \(1/32\) 的壁**上，用 \(F_l\) 代入 \(f_*\) 对任意 \(l\ge c_0+j\) 都有效，只用 \(F_l\le F_{c_0+j}\)。无需在当前层把宽 \(2^{-l}\) 盒的 \(O(l/X)\) 传递费误算成 \(O(1/X)\)。

### 14.1　只在两份真实 Wilson 构形上算作用变化

设 \(\mathsf P=P\otimes P\)，\(\mathsf R\ll\mathsf P\) 是任一新律，其第一副本的两壁边缘恰为 \(M_W\)。记 \(\ell=\log(d\mathsf R/d\mathsf P)\)。与 AT51 相同的 \(T_W\) 给
\[
  D_{\rm KL}(\mathsf R\Vert\mathsf P)\ge g_*L-C,\qquad
             \mathsf R\{\ell\ge L-t\}\ge g_*-C/L-Ce^{-t}.           \tag{AT53}
\]
若两壁仅在 TV \(\zeta\) 内接近 \(M_W\)，两项右端可分别减 \(\zeta\log(1+X)\) 和 \(\zeta\)。第一项的最佳代价恰好是 \(\mathcal K_k\)。的确按两壁收缩给下端，取 \(d\mathsf R/d\mathsf P=1/r_Q(W,W')\) 即达到。这个提取只说明最优值，未给出低代价的原格构造。

特别取 AT44 的真实交换 \(\tau\)，\(\mathsf R=\tau_*\mathsf P\)。两壁的独立性来自两份独立的原场。交换保持 Haar，且
\(\ell(\tau(\omega,\widetilde\omega))=-\Delta S(\omega,\widetilde\omega)\)。
因此直接在独立原构形上有
\[
 \boxed{\qquad
 E_{\mathsf P}[-\Delta S]\ge(2f_*-f_*^2)L-C,\qquad
 \mathsf P\{-\Delta S\ge L-t\}\ge
                    2f_*-f_*^2-C/L-Ce^{-t}.
 \qquad}                                                         \tag{AT54}
\]
这里 \(S\) 是对数权，\(-\Delta S\) 是通常取负号定义的物理作用的增量。AT54 要求的是整个尾概率，不能由少数极大代价样本单独支撑。任一可逆光滑的两副本变换若也使两壁独立且边缘正确，按 Haar 体积的绝对 Jacobian 为 \(J_\tau\)，同式将 \(-\Delta S\) 改为 \(-\Delta S-\log J_\tau\)。公式中必须保留对应的测度变化。

故若能在任意这种真实交换中证明，有某个固定 \(\epsilon>0\) 使对数权损失以趋一概率小于 \((1-\epsilon)\log X\)，则 \(F_{k+j}=o(\log X)\)。只需一个方案，既不要求每次交换都成功，也不要求损失的均值有界。另一方面，直接逐边交换的未消除边界费用可能极大。这里没有建立这个概率上端，也没有由 AT54 推出 \(\Theta_*/X\to0\)。§11 的物理限序区别同样适用于 §§12–14。

### 14.2　真正交换两壁时，四对壁给更强的费用

现在固定第 \(m\) 层、两只宽 \(1/32\) 的盒，中心相距 4。记两份独立场的壁为 \((W_1,V_1),(W_2,V_2)\)，\(r_{ij}=r_Q(W_i,V_j)\)。要求 \(\tau\) **原样保留两份 \(W_i\) 并原样交换两份 \(V_i\)**。其余边可以同时改变，先取保持 Haar 的可逆变换，带 Jacobian 时照 AT54 修正。在原双副本的样本上，记损失为 \(C_\tau=-\Delta S\)。

用全部四壁作 KL 收缩，得到
\[
  \boxed{\quad
 E_{\mathsf P}C_\tau\ \ge
     2\,[I_{Q_W}(W:V)+\mathcal K_{c_0}]
      \ \ge\ 2(3f_*-f_*^2)L-O(1).
 \quad}                                                          \tag{AT55}
\]
此处 \(f_*=\min(1,F_K/L)\)，可用任意 \(K\ge c_0+j\)。第一步因为相对四个独立边缘，原四壁密度为 \(r_{11}r_{22}\)，交换后为 \(r_{12}r_{21}\)。在交换后的记录上对数似然差等于原记录的
\[
                    B_{\rm wall}=\log\frac{r_{11}r_{22}}{r_{12}r_{21}}.
\]
其期望的两项来自原配对，另两项来自独立配对。后一不等式用 AT51 及 AT42，\(I_{Q_W}\ge\mathcal J_{c_0}-O(1/X)\)，因为低于 \(X^{-1}\) 的密度在截断时最多增加 \(1/(\mathrm e X)\) 的期望。还有对任意 \(t\ge0\) 的概率比较
\[
                 \mathsf P\{C_\tau<B_{\rm wall}-t\}\le e^{-t}.             \tag{AT56}
\]
事实上在 \(\mathsf R\) 下，将 \(d\mathsf P/d\mathsf R\) 给四壁取条件均值，恰得四壁边缘的逆似然比。乘以四壁的正似然比后条件均值是一，用 Markov 即可。

现在 \(K\asymp X^\alpha\)，固定 \(0<\alpha<1\)。取 \(K-\lfloor K/(1+L)\rfloor\le l\le K\) 的 CU18 好尺度，\(G=g(U)\)，\(p_b=P_0(G=b)\)，\(\chi(Y_l)\) 的报错率为 \(q_0=o(1/L)\)，\(H(G)\ge F_K-o(1)\)。两份原场分别有 \(G_1,G_2\)。对所有 \(t\ge0\)，有
\[
 \boxed{\quad
 \mathsf P\big\{G_1\ne G_2,
       C_\tau< 2L-\log(p_{G_1}p_{G_2})-5t\big\}
      \le C\big(q_0+H_0/X+e^{-t}\big).
 \quad}                                                          \tag{AT57}
\]
可在右端的门槛中以 \(4L-\log(s_{G_1}s_{G_2})+o(1)\) 代替 \(2L-\log(p_{G_1}p_{G_2})\)。这里的 \(G_i\) 在**未交换的**原场上读。证明只需下列三项。

1. 在两大盒内照 §3 的四维等距网格，对 \(\chi(Y_l)\) 的坐标单位向量作平均 \(A,A'\)。小盒宽远小于格点间距。[V22](../physical-visible144/README.md) 的两点计算给 \(E\|A-A'\|^2\le C/X\)，而 \(E\|A-e_G\|^2+E\|A'-e_G\|^2\le C(q_0+H_0/X)\)。分别取给本壁的条件均值 \(a(W),a'(V)\)。按两壁给定后的独立性，前一个平方差正好分解成两份条件方差和 \(E\|a-a'\|^2\)，三项均 \(\le C/X\)。故各壁向量到 \(e_G\) 的平方均值仍 \(\le C(q_0+H_0/X)\)。
2. 在原配对上，两壁各按最大坐标取字母，均以 \(O(q_0+H_0/X)\) 的错率报真实 \(G\)。删去任何一壁字母边缘超过 \(2p_b\) 的组，所删真实总质量 \(O(q_0+H_0/X)\)。在两壁都报 \(b\) 的留存格子内，联合密度比若低于 \(e^{-t}/p_b\)，该部分的真概率至多 \(4e^{-t}p_b\)。所以 \(r_{ii}\ge e^{-t}/p_{G_i}\) 除 \(O(q_0+H_0/X+e^{-t})\) 的概率。
3. 在交叉配对上，若 \(G_i\ne G_j\)，除 \(O(q_0+H_0/X)\) 的概率，\(\|a(W_i)-a'(V_j)\|>1/2\)。此距离事件在原配对下的概率由第一项至多 \(C/X\)。所以在独立表下它与 \(r_{ij}>e^t/X\) 同时发生的概率至多 \(C e^{-t}\)。两种交叉配对各用一次即够，不要求它们互相独立。

代入 AT56 即得 AT57。第二、三项还能直接给
\(I_{Q_W}(W:V)\ge H(G)-o(1)\) 与 \(\mathcal K_{c_0}\ge (1-\sum_b p_b^2)L-O(1)\)，前者用同一字母的两份低错解码，后者对距离事件用 AT51 的熵测试。因而 AT55 的右端还可换成
\(2H(G)+2(1-\sum_b p_b^2)L-O(1)\)。

若 \(F_K\ge(\alpha_0-o(1))L\) 且 \(0<a<\alpha_0\)，由 \(H(G)\ge F_K-o(1)\) 和 \(-\log p_G\le L+o(1)\)，
\(\Pr(p_G\le X^{-a})\ge(\alpha_0-a)/(1-a)-o(1)\)。独立两份同时满足且异组的概率至少为这一概率下端的平方再减 \(X^{-a}\)。于是
\[
 \boxed{\qquad
 \mathsf P\{C_\tau\ge (2+2a)L-5\sqrt L\}
     \ \ge\ \left(\frac{\alpha_0-a}{1-a}\right)^2-o(1).
 \qquad}                                                         \tag{AT58}
\]
所以 \(F_K=L-o(L)\) 时对每个固定 \(\epsilon>0\)，须有
\(\mathsf P\{C_\tau\ge(4-\epsilon)L\}\to1\)。
反之，若能找出一项上述真正交换，对每个 \(\epsilon>0\) 均有
\(\mathsf P\{C_\tau>(2+\epsilon)L\}\to0\)，则 \(F_K=o(L)\)。这比只要求第一副本出现独立两壁时的 AT54 给出了更宽的可检验区间。只要求其中一副本的边缘正确，不能用 AT55–58。

## 15　再少一个对数，并在同一母盒内同时保留各个幂次

本节回到 AT14 的条件，\(n\) 可任意慢地发散。前面的 §6 证明只用有限分组。换用一个额外的实向量读法，可以把 AT15 加强为
\[
 \boxed{\quad
     \# I\ge c n,\qquad
     \max_{i,i'\in I}{\rm TV}(\sigma_i,\sigma_{i'})
          \le C_{\gamma,\delta}
            \left[\frac{\log^2(2+n)}n+h^{-2\gamma+\delta}\right].
 \quad}                                                         \tag{AT59}
\]
AT41 的窄带号也成立。特别在 \(\gamma>1/2\) 时，§7 末段的辅助独立读数可取 \(s_m=o(n/\log^2(2+n))\)。

### 15.1　从单位向量到有限报告

以下是一条直接接到 AT17–18 的判据。设根宽、几何同 §4.2。叶上有限取值的单位向量 \(v\) 满足对某固定整数 \(r\ge1\) 和固定 \(b_*>0\)，
\[
 E_0\|v-v'\|^{2r}=o(n/h),\qquad
     \sup_z P_0\{\|v-z\|\le b_*\}=o(n/h),                          \tag{AT60}
\]
第一式用原来时间相隔 4 的真实两处读数。则矛盾。为证，在向量张成空间独立抽 \(J\) 个标准实高斯线性函数 \(\ell_i\)。令 \(b(v)\) 为其符号串，令
\[
      w(v)=e_{b(v)}\min(1,J^2\min_i|\ell_i(v)|).
\]
对任意两向量，若同串则取最小值的 Lipschitz 估计，若异串则用某一异号坐标的差同时控制两个幅度。因此
\[
   E_{\ell}\|w(v)-w(v')\|^{2r}
       \le C_r J^{5r}\|v-v'\|^{2r}.
\]
可先用 \(2J^4\sum_i|\ell_i(v-v')|^2\) 控制平方，再对 \(r\) 次幂用 Jensen 和一维高斯矩。对每一单位向量，幅度不足一的概率至多 \(C/J\)。两向量距离超过 \(b_*\) 时，一次高斯投影异号概率至少某个 \(c_{b_*}>0\)，因为在两者张成的二维平面上异号扇区的角度占比为夹角除以 \(\pi\)。共线情形直接成立。

在参考位置上按 AT16，任一 \(b_*\) 球的 \(\Omega\) 质量一致为 \(o(1)\)。取两份独立的该向量的 \(\Omega\) 律，符号串相同的平均概率至多 \(o(1)+(1-c_{b_*})^J\)。这就是符号串各项质量的平方和的高斯平均。先让 \(J\) 趋于无穷充分慢，使第一项 \(2r\) 阶矩乘 \(J^{5r}\) 后仍为 \(o(n/h)\)。将改造后的矩乘 \(h/n\)、幅度不足一的 \(\Omega\) 质量、符号串质量平方和三者相加，期望趋零，故可固定一组投影同时达到。于是 \(w(v)\) 满足 AT17–18，矛盾。高斯投影只用来作一次存在性选择。送入 W 的是同一个有限确定读法。

### 15.2　将 TV 变成向量距离

对任一候选行集，用其混合为支配底 \(\lambda\)，记 \(u_i\) 为
\[
    \{(y,z): 0\le z\le d\sigma_i/d\lambda(y)\}
\]
的指示函数，空间为 \(L^2(\lambda\otimes dz)\)。其范数一，内积恰是 \(1-{\rm TV}(\sigma_i,\sigma_j)\)。对 \(0<d_*<1\) 取
\(v_i=u_i^{\otimes\lceil1/d_*\rceil}\)。只需这些向量的有限 Gram 表。于是
\[
 \|v_i-v_j\|^2\le 4\min(1,{\rm TV}(\sigma_i,\sigma_j)/d_*),\qquad
 {\rm TV}(\sigma_i,\sigma_j)\ge4d_*
       \ \Longrightarrow\ \|v_i-v_j\|^2\ge2(1-e^{-4}).            \tag{AT61}
\]
固定 \(b_*=1/8\)。若 AT59 失败，照 AT26 取
\(d_*=a_h[\ell^2/n+h^{-2\gamma+\delta}]\to0,\ a_h\to\infty\)，而 \(4d_*\) 球内最大号数 \(B_{\max}=o(n)\)，仍写 \(\ell=\log(2+n)\)。

当 \(n\ge h^{\epsilon_0}\)，直接把 §6.1 的 \(\widehat\sigma\) 变为对应 \(v\)。AT23、AT21 使选行 TV 受 \(G+B\) 控制，\(E G^r\le C h^{(-2\gamma+\delta/2)r},\ E B\le C(1+\log h)^2/h\)，其中 \(G,B\) 是此处的非负误差。AT61 给
\[
 E_0\|v-v_A\|^{2r}\le C_r\left[
          h^{(-2\gamma+\delta/2)r}/d_*^r+
                         (1+\log h)^2/(h d_*)\right]=o(n/h).
\]
第二项只用一次坏项，因为向量距离有界。按 AT19 得 AT60 第一项。任一 \(2b_*\) 向量球中，真号至多 \(B_{\max}\) 个，由 AT61 的分隔即得。故估计向量落在任一 \(b_*\) 球的概率至多 \(C B_{\max}/h+o(n/h)\)。AT60 矛盾。这一步省掉了全体行做有边界分组所需的对数。

当 \(n\le h^{\epsilon_0}\)，保留 §6.2 的**非末轮**分组、标记和筛号。AT28 第一分支只需 \(d_*^{-1}\le n\)，不受影响。每个非末轮停止的带轮次字母仍取其坐标单位向量。到了末轮，不再做随机分组，直接将第一份记录的 AT25 估计行按 AT61 变成向量。末轮空间与之前字母正交。每个真号的目标是其应停的坐标向量或末轮自己的 \(v_i\)。在条件独立实验中，非末轮的错率按号相加为 \(o(1)\)，末轮的平方误差按号相加至多 \(C\ell^2/d_*=o(n)\)。仍是先对每个真号取并，不给通过早先各轮的事件作条件化。故加权的平方误差为 \(o(n/h)\)。每个 \(2b_*\) 球至多包含 \(B_{\max}\) 个真号的目标。用 §6.2 最后一段的同一次整盒 TV 比较，把两份读数的平方差和单份小球概率搬到真场。两项合计付 \(O((1+\log n)/h)=o(n/h)\)。再次与 AT60 矛盾，证明 AT59。

### 15.3　同一个近号组和同一子空间

令 \(A_n=\log(\mathrm e+\log(2+n))\)，仍取 \(\ell=\log(2+n)\)。可选 \(\gamma_m\downarrow0\) 充分慢，\(w_m=h^{-\gamma_m}\le e^{-\sqrt{\log h}}\)。在一只预定位置、边长 \(w_m\) 的母盒中，能取**同一列** B11 号集 \(I_m\)，使
\[
 \begin{gathered}
 \#I_m\ge c n,\qquad
 \max_{i,j\in I_m}{\rm TV}(\sigma_i^{w_m},\sigma_j^{w_m})
        \le C A_n(\ell^2/n+w_m)=o((1+\log n)^{-B})
                         \quad\text{对每个固定 }B>0,\\
 \max_{i,j\in I_m}{\rm TV}(\sigma_i^{h^{-\gamma}},\sigma_j^{h^{-\gamma}})
       \le C_{\gamma,\delta}\left[A_n\ell^2/n+h^{-2\gamma+\delta}\right]
                  \quad(0<\delta<2\gamma).
 \end{gathered}                                                   \tag{AT62}
\]
上标是同角子盒的边长。取共同角点可使插入总从同一时间 \(s\) 开始。第一行的 \(c>0\) 与第二行的幂次无关。

这里需要防止先对每个固定 \(\gamma\) 得到一个随之趋零的比例。具体地，在 §15.2 取慢增的整数档 \(j\)，先对每个**固定** \(j\) 取 \(\gamma=\delta=1/j\)，门槛为 \(d_*=A_n(\ell^2/n+h^{-1/j})\)。只要 \(B_{\max}\le n\)，非末轮递减 AT29 即成立。于固定 \(j\)，上述两段各在送入高斯投影前给出
\[
 E_0\|v-v'\|^{2r_j}=o(n/h),\qquad
 \sup_z P_0\{\|v-z\|\le b_*\}\le C B_{\max}/h+o(n/h).
\]
小 \(n\) 段可取 \(r_j=1\)，大 \(n\) 段按该档选。第二式的首项常数只用先验上端和球内**号数**，独立于档。固定用 \(j\) 个高斯投影，按前式和 Markov，\(P_0(\|w(v)-w(v')\|>1/j)\) 的高斯平均为 \(o_j(n/h)\)，不要求 \(r_j\) 有共同上端。令档上升得足够慢，使该概率至多 \(n/(jh)\)，小球式余项至多 \(n/(jh)\)，并使读数能放入 §4.2 事先选好的同一棵外树的叶子。因为固定 \(j\) 的读数宽是固定常数乘 \(n^{-\beta_j}\)，而外树的深度费用为 \(o(\log n)\)，这一点总能做到。各档均可令 \(\log h\ge j^2\)。若这一条移动列上 \(B_{\max}/n\) 有趋零的子列，AT16 仍给小球的 \(\Omega\) 质量一致趋零。符号串碰撞和幅度不足的概率依 §15.1 同时趋零。固定投影后得到 AT17–18，外树的 W2 常数只依固定超限门槛，与档无关。这排除该子列，故有统一 \(c>0\)。把半径换成直径只加常数，得 AT62 第一行。

为得第二行，将第一行的号集先裁到 \(\asymp n\) 个。若 \(w_m\le1/n\)，直接取边缘即可。否则，在母盒里用宽为小固定常数乘 \(\min(w_m,n^{-\beta})\) 的根，估计固定的 \(h^{-\gamma}\) 子盒行，候选集只用刚才这些号。根宽的对数代价仍至多 \(C(1+\log n)\)，且宽至少 \(c h^{-\beta}\)，因为 \(\gamma_m\to0\)。§5 的叶深与内段指数余量仍足够。于是可取同一估计 \(\widehat\sigma\) 满足
\[
  \sum_{i\in I_m}E_i{\rm TV}(\widehat\sigma,\sigma_i^{h^{-\gamma}})
             \le C_{\gamma,\delta}\,[\ell^2+n h^{-2\gamma+\delta}].
\]
小 \(n\) 段用 AT25。大 \(n\) 段在 AT23 只对 \(A\in I_m\) 用 Hölder，给
\(C h(n/h)^{1-1/r} h^{-2\gamma+\delta/2}
       + C(1+\log h)^2\)，取 \(1/r<\delta/2\) 即够。

对任意固定小 \(\eta>0\) 去掉 \(\eta\#I_m\) 个号，可使每个余号的误差至多相应平均的 \(1/\eta\) 倍。任意两个余号的母盒条件律有 \(1-o(1)\) 的重合质量。在公共子律上估计器相同，对它到两行的距离用三角不等式再积分，给出所需直径。枚举全部有理 \((\gamma,\delta)\)，删号比例取总和小于 \(1/2\) 的正数列，按固定前缀缓增所处理的项数。余号仍有统一正比例，任意实幂次由稍大的有理宽度及严格指数余量传入。AT41 的号也可由母盒上一次删号继承 AT62。

最后在母盒上用 AT31，取 \(d_m\) 为 AT62 第一行右端。因为 \(w_m\to0,\ w_m\le r\)，其证明逐项有效。所得**同一**真实子空间覆盖全部同角子盒的插入。确实宽 \(v\le w_m\) 的子盒读数在母带上的核为 \(W_{w_m-v}G_f^{v}\)。在输出 \(P_R\) 上去掉这段只多付 \(e^{w_m R}\)，在中性窄窗的标量主项上把新增时段改为恒等只付 \(O(w_m/\sqrt n)\)。在 AT33 中先用母带全体读数的上确界，AT31 的行律比较只用所读子盒的直径，故 \(v=h^{-\gamma}\) 时可用 AT62 第二行。此结论逐法向建立，没有证明四个法向的母盒概率律相同。

## 16　同一物理盒、四个法向和全部相邻层的共同读数

取 AT14 的层 \(m\)，非负整数 \(D_-,D_+\)，\(D=D_-+D_+=o(n)\)。在第 \(m\) 层单位下给一只边长 \(\le 2^{-D_-}h^{-\gamma}\) 的盒 \(\mathcal Y\)，\(\gamma>0\) 固定。第 \(j\) 层走遍
\(m-D_-\le j\le m+D_+\)。每层用**同一批实际格边**，在本层 \(16^4\) 圆上取四枚 B11 号 \(A_{j,a}\)，\(S_j=(A_{j,a})_{a=0}^3\)。各号的末片可紧靠对应法向盒起始面。记
\[
 \sigma_{j,a,i}=\mathcal L_j(\mathcal Y\mid A_{j,a}=i),\qquad
 \sigma_{j,s}=\mathcal L_j(\mathcal Y\mid S_j=s).
\]
各层只在自己的真场上读四元组。取任意有限测试族 \(\mathcal F\)，大小 \(M\le h^B\)，\(B\) 任意固定，\(|f|\le1\)。测试可依原格及各层的全部条件行预选。令
\[
 \Delta(\mu,\nu)=\max_{f\in\mathcal F}|\mu(f)-\nu(f)|,\qquad
 d_{\mathcal F}=h^{-2\gamma+\delta}
                 +\frac{D+(\log(2+nM))^2}{n},\qquad 0<\delta<2\gamma .
\]
存在一份真实的第 \(m\) 层第一法向条件行 \(\sigma\)，使每层各有一批**实际同场**四元组 \(S_j\)，总概率 \(\gtrsim n/h\)，其中
\[
 \boxed{\qquad
   \Delta(\sigma_{j,S_j},\sigma)+
       \max_a\Delta(\sigma_{j,a,A_{j,a}},\sigma)
                  \le C_{\gamma,\delta,B}\,d_{\mathcal F}.
 \qquad}                                                         \tag{AT63}
\]
可先选 \(\sigma\)，再给测试族。特别有以下两项。

* 任意增长的 \(n\)，只要 \(\log(2+M)=o(\sqrt n)\) 且 \(M\le h^B\)，右侧趋零，含 \(M\le n^B\) 的情形。
* 当 \(n/(\log h)^2\to\infty\)，把每个实际四元组行及单轴行与 \(\sigma\) 的 TV 见证事件全放入字典，至多 \(O((1+D)h^4)\) 项。于是可将 AT63 中各 \(\Delta\) 同时改为 TV，右侧为
  \(C_{\gamma,\delta}(h^{-2\gamma+\delta}+(D+(\log h)^2)/n)\)。
  对 [PO26c](../physical-poles146/README.md) 的全原边版本，这也将盒宽条件降到任意固定 \(\gamma>0\)。

### 16.1　先在最早层作一次分解

以最早层 \(m-D_-\) 为单位，盒宽至多 \(h^{-\gamma}\)。根宽仍取适当小的固定常数乘 \(n^{-\beta}\)，\(0<\beta<\gamma\) 充分小。沿四向作 §5 的同一棵经验树，叶为 \(\mathcal F\) 的向量，均值 \(Z\) 取遍各叶。支撑、位置和函数在各层均固定。令 \(\varphi_{j,a}(f)=\sigma_{j,a,A_{j,a}}(f)\)。对任一事件或任意权 \(0\le w\le1,\ E_j w\le C n/h\)，有
\[
     E_j w\,\|Z-\varphi_{j,a}\|_\infty
               \le C_{\gamma,\delta,B}\frac nh\,d_{\mathcal F}.
                                                                    \tag{AT64}
\]
权可依全部真场，若另有耦合则先取关于该场的条件期望。只用四个方向各自的两份比较，\(Z\) 本身相同。

核对对数次幂。对最早层每个法向，先给 §5 的无号理想差 \(\Delta_0^{(a)}\) 作 AT23 分解。由四维树
\(-\log\lambda/\log(2b)\to2\)，其中 \(\lambda=\sqrt{p_0/b^4}\)。字典转最大范数的因子为 \(M^{1/p_0}\)。

* \(n\ge h^{\epsilon_0}\) 时取 \(J_1=J\)，预选 \(\beta\) 小、\(r,p_0,b\) 充分大，使
  \(M^{1/p_0}\lambda^J\le C h^{-2\gamma+\delta/2}\)，\(1/r<\delta/2\)。好项对权 \(w\) 用 Hölder，至多
  \(C(n/h)^{1-1/r} h^{-2\gamma+\delta/2}\le C(n/h) h^{-2\gamma+\delta}\)。
  坏项为 \(O((1+\log h)^2/h)=O_{\epsilon_0}(\ell^2/h)\)。
* \(n\le h^{\epsilon_0}\) 时取固定 \(0<\delta_1\) 使 \(B\delta_1<\gamma/8\)，且
\[
      J_1=\left\lceil
          \frac{\ell+\delta_1\log(2+M)}{\log(2b)}
                       \right\rceil .
\]
  先取 \(r\) 充分大，使 \(r(\gamma-\beta-\gamma/3)>1\)，再取 \(p_0\) 充分大、\(b\) 充分大，使 \(-\log\lambda/\log(2b)>1\)、\(1/p_0<\delta_1\)。取 \(\epsilon_0\) 足够小，顶层用掉的对数长度 \(<(\gamma/3)\log h\)。故
  \(\lambda^{r(J-J_1)}\le C/h\)，而 \(M^{1/p_0}\lambda^{J_1} n^{1-1/r}\le C\)。按 AT22 再 AT23，如 §5.3，限权后好项至多 \(C(1+\log n+J_1)^{1/r}/h\)，坏项至多 \(C(1+\log n+J_1)^2/h\)。合计 \(O((\log(2+nM))^2/h)\)。

**跨层费用只加一次。** 在目标层 \(j\) 的同一法向上，给当地号取两份条件独立根盒，再去掉号。两份的中心相隔当地四分之一周。按 §5.1 两端各一次 B17，中间对整对根盒用 CU2，这个理想差到最早层的 \(\Delta_0^{(a)}\) 的 TV 至多 \(C(1+D)/h\)。作最大耦合，把差值的剩余项全放进 AT23 的坏项，最大范数至多四。已经分解好的好项的无条件矩原样保留。到这里才按目标层的号和第一份根均值取条件期望。目标层叶子的条件均值偏差按 AT19 只付 \(O(1/h)\)。这就证明 AT64，\(D\) 不乘树深，所有层常数一致，因为 \(D=o(n)\) 且 \(n\le h\)。

同理写 \(\varphi_{j,S}(f)=\sigma_{j,S_j}(f)\)。逐叶用 AT19 的四份号，得
\[
               E_j\|E_j[Z\mid S_j]-\varphi_{j,S}\|_\infty
                                              \le C/h.
\]
对 \(\varphi_{j,S}-\varphi_{j,a}\)，将权先换为 \(E_j[w\mid S_j]\)，再对 \(Z-\varphi_{j,a}\) 用条件 Jensen 和 AT64。于是以 \(\varphi_{j,S}\) 代替 AT64 中的 \(\varphi_{j,a}\) 也成立。

### 16.2　有限层族共用同一份概率律

在第 \(m\) 层的第一法向用 AT59，选 \(\#I\asymp n\)，取其一行为 \(\sigma\)。对每个目标层 \(j\) 分别把两层整只根盒的原律按 CP5 最大耦合，再按各自真条件律补齐全场。第 \(m\) 层的 \(E=\{A_{m,0}\in I\}\) 有概率 \(\asymp n/h\)，两根盒失配概率为 \(O((1+D)/h)\)。在这个耦合里给 AT64 用共同权 \(w=\mathbf1_E\)，第 \(m\) 层先把 \(Z\) 与 \(\sigma\) 比较，目标层比四个法向及同场四元组。根盒相同时 \(Z\) 逐项相同。故在 \(E\) 上各差的期望之和至多 \(C(n/h)d_{\mathcal F}\)。一次 Markov 后保留至少一半 \(E\) 的概率，投影回该层真四元组，即得 AT63。各目标层分别取真事件，共同的是 \(\sigma\) 和实际读数盒，无须全体层在同一场上同时成功。

每份投影的号数 \(\gtrsim n\)，由 AT31 的算子证明，在每层每轴有同一维数下端、同一 \(\sigma\) 的子空间，测试取 \(\mathcal F\) 中任一项。只在 AT33 后换成共同标量时用 \(d_{\mathcal F}\)。各层可用 \(A_+\) 的公共有界上端选 \(\theta\)，故 \(d_{\mathcal F}\to0\) 时有统一 \(R_m\to\infty\)。全 TV 版本允许在子空间选定后再任取全部局部测试。若 \(n\) 任意慢且事先不限制测试族，AT62 保留一个法向的全 TV 结论，AT63 并未在这种范围内强制四个法向的整份原律相同。

## 17　有限表反查和独立复算

**四壁系数的边界。** 取 \(X\) 为整数，\(fX\) 个组各有质量 \(1/X\)，余下一个组质量 \(1-f\)，零质量组略。令 \(p\) 为这张表。两份记录本身就是组名，联合律为
\[
          Q=(1-X^{-1})\operatorname{diag}(p)+X^{-1}p\otimes p .
\]
每对组的联合质量严格为正。对角密度比为 \((1-X^{-1})/p_i+1/X\)，非对角为 \(1/X\)。直接求和给
\[
 D_{\rm KL}(Q\Vert p\otimes p)=f\log X+O(1),\qquad
 D_{\rm KL}(p\otimes p\Vert Q)=(2f-f^2)\log X+O(1).
\]
若只交换第二份记录，AT55 第一个不等式恰取等号。两份副本各自匹配到一个质量 \(1/X\) 的指定小组且彼此组名不同的总概率为 \(f^2+O(1/X)\)，在这个事件上损失为 \(2\log(X^2-X+1)=4\log X+o(1)\)。这些表只检验前导系数与尾概率，不具备普通 Wilson 历史的全部几何和热谱输入。

**运行。** 在本目录用标准库执行 [check.py](check.py) 即可。首条命令只需该脚本，第二条在完整来源目录额外检查本文相对链接、公式编号和数学分隔符。

~~~sh
python3 -I -B check.py
python3 -I -B check.py --links
~~~

* 有限表检查 AT3–8 的似然、谱段、对角熵与对偶，枚举两壁表的 256 个可删子集，另查迹预算严格起作用时的上下界。矩阵部分自行作小型实对称特征分解，并查正交性和重构误差。
* 逐边检查四维周期格的 1,248 处内部格边与单面关联，包含跨周期原点的盒。单位四元数计算单面半迹的变动和逐壁分箱界。另取两份确定的 \(SU(2)\) 格边值，直接交换一整盒边，确认两份作用之和的差只来自 432 个同时触及内外边的面。这里是逐构形检查，单次差可以为负，AT55 的非负下端针对 Wilson 概率平均。
* 在一个严格正的有限积分上精确枚举 4,096 对副本，核对 AT44 的条件积分、AT46 的逐级条件期望、AT55 前后方向的 KL 及 AT56 的条件指数矩。对带噪声的有限行表检验 AT43、AT48–50，再按上面的正表族复算 AT55–58 的系数。有限积分的枚举用有理数，取对数后的比较用浮点。
* 对递归分类的同一批记录精确枚举 20,709 种有序结果，核对保留坏号可能混入的类别、末轮依赖和累计误报界。还检查先验修正、错换号反例、AT61 的内积表、150 项符号投影的逐点距离和 AT64 的限权 Jensen。PO19j 另用非正定插入核和 64 个正负谱点与时间倍率的组合复查指数方向。
* 这些有限检查不代替尺度一致的证明，也不估计真实连续极限中的 \(F_k\)、压强、原热根或物理质量。
