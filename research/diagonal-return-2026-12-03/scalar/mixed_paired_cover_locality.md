# 用一份短 Wilson 热圆的条件方差控制时间双覆盖的局域压力

在任意裸耦合，短周期和双覆盖上可以使用完全相同的有限盒 Wilson 条件积分。实施后，两盒面能之差的绝对值受**单一短盒**的条件均值标准差控制，系数由短圆自身的热纯度给出。在四维 \(SU(2)\) 原轨迹上，一个定量充分条件是下文 (7) 的无量纲数小于 **0.305**。满足它会给出物理质量下界 \(2.45/\ell\)。这里给出真实四维作用中的全耦合不等式和可逐层复算的正上界，证明了一个小裸耦合区间内的壳衰减。沿原渐近自由轨迹证明 (7) 仍为动力学缺口。[先前的压力差与覆盖相容问题](mixed_paired_seed_pressure.md) · [数值复算](mixed_paired_cover_locality.py)

## 半段的两个概率律

空间取 \((2m)^3\)，时间取 \(m=2h\) 或 \(2m\)。两盒均用相同的无扭曲四维 Wilson 权，短圆和长圆的 Gibbs 概率分别记为 \(\mu_m,\mu_{2m}\)。令 \(T\) 是固定空间的正、自伴 Wilson 转移，\(K_j(x,y)\) 是它的 \(j\) 步核，\(Z_j=\operatorname{Tr}T^j\)。在空间配置的 Haar 表示中，时间链接已作 Gauss 积分，两端各承担半份空间面作用。\(K_j\) 对每对端点严格正，在规范不变量以外的零特征值可保留。每步乘同一正常数对后面的比值均无影响。此处 \(v\) 表示作用 \(v\sum_p(1-\operatorname{ReTr}U_p/2)\) 的系数。[Lüscher 的正 Wilson 转移构造](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [十月提交的作用与 Haar 约定](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L29)

保留同一个长 \(h\) 步的时间段，包括两端的空间链接、内部空间链接及段内全部时间链接。给定两端 \(x,y\) 时，其中间条件律在两种几何完全相同。直接积分其余弧段，两端联合密度相对于乘积 Haar 分别为 \(K_h(x,y)^2/Z_m\) 与 \(K_h(x,y)K_{3h}(x,y)/Z_{2m}\)。因而**整个路径段**的二阶密度比积分等于
\[
 1+\chi^2(\mu_{2m,[h]}\Vert\mu_{m,[h]})
   =\frac{Z_m}{Z_{2m}^2}\int K_{3h}(x,y)^2\,dx\,dy
   =\frac{Z_m Z_{3m}}{Z_{2m}^2}
   \le \exp(s_m/2),\qquad s_m=2\log Z_m-\log Z_{2m}.                 \tag{1}
\]
最后一步取 \(w_i=\lambda_i^m/Z_m,\ p=\sum_i w_i^2=e^{-s_m}\)，用 \(\sum_i w_i^3\le p^{3/2}\)。精确因子为 \(\sum w_i^3/p^2\)。仅给 \(p\) 时，上确界为 \(1/\sqrt p\)，可用一个趋于 \(\sqrt p\) 的权重加上均摊的其余权重来逼近。式 (1) 规定了密度比的方向。一般长 \(h\) 的公共段，若两圆长 \(2h,h+k\)，相应的精确因子是 \(Z_{2h}Z_{2k}/Z_{h+k}^2\)。截取段内任意较小的链接集，\(\chi^2\) 只会下降。

## 同一覆盖中的 Wilson 条件积分

在公共段的中央取 \(B_R=[-R,R]^4\)，局域坐标取自 \(\mathbb Z^4\)。可取 \(1\le R\le\lfloor m/4\rfloor-3\)。空间和时间均有足够余量，使下述所有混合面完整嵌入。令 \(I_R\) 为两端均在 \(B_R\) 的链接，以 \(F=(1/6)\sum_{\mu<\nu}\operatorname{ReTr}U_{0,\mu\nu}/2\) 为中心面读数。把所有接触 \(I_R\) 的面都计入作用，记这组面为 \(\mathcal P_R\)；它们涉及的外边为 \(\eta\)。定义
\[
 H_{R,v}(\eta)=
 \frac{\int F(U)\exp[v\sum_{p\in\mathcal P_R}P_p(U,\eta)]\,dU_{I_R}}
      {\int \exp[v\sum_{p\in\mathcal P_R}P_p(U,\eta)]\,dU_{I_R}},
 \qquad P_p=\operatorname{ReTr}U_p/2.                                  \tag{2}
\]
这是两个周期中同一函数，规范变换由内部变量换元吸收。对任一圆，它正是给定全部外部的条件均值。每个取向从同一根点出发，再由平移不变性得到 \(\mu_j F=\overline P_j\)，其中 \(\overline P_j\) 是相应盒的所有基本面平均。长短圆的单个取向可以有不同期望。设 \(\sigma_{m,R,v}^2=\operatorname{Var}_{\mu_m}H_{R,v}\)。由 (1) 与中心化 Cauchy–Schwarz，
\[
 |\overline P_m-\overline P_{2m}|
 \ \le\ \sqrt{Z_mZ_{3m}/Z_{2m}^2-1}\,\sigma_{m,R,v}
 \ \le\ c(s_m)\sigma_{m,R,v},\qquad c(s)=\sqrt{e^{s/2}-1}.             \tag{3}
\]
给定同一外部，把 \(F-H_{R,v}\) 投入任一盒的积分，其贡献逐项为零。这包括所有正交于外部条件函数的局域涨落。实际外部的概率始终保留在 (3) 中。半段内同时平移若干份 (2) 再取加权平均也适用，只须各权和为一，方差用短圆里该平均的实际方差。此处从几何自身构造共同条件核，不用给两个 RG 历史的每个真空系数标定共同标签。[源码中的单盒 Wilson 积分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87) · [原来按历史定义的共享数据与配分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L201-L251)

**有限次局域更新也给真上界。** 对每条内边 \(e\)，令 \(\Pi_e\) 为保留其余边时的正 Wilson 热浴。写 \(q\in S^3\) 与同向的六个 staples \(s_i\)，密度为 \(\exp(v q\cdot\sum_i s_i)/z(v|\sum_i s_i|)\)，其中 \(z(z_0)=2I_1(z_0)/z_0\)，\(z(0)=1\)。令 \(L_R=|I_R|^{-1}\sum_{e\in I_R}\Pi_e\)。任意次迭代只读这同一个盒与一圈外边，在两圆均保期望且规范协变。各 \(\Pi_e\) 是条件正交投影，所以 \(0\le L_R\le I\)，谱定理给出
\[
 \begin{split}
 W_{R,k}&=\operatorname{Var}_{\mu_m}(L_R^kF)
  = \langle F-\mu_mF,L_R^{2k}(F-\mu_mF)\rangle_{\mu_m}
   \ \downarrow\ \sigma_{m,R,v}^2,\\
 \sigma_{m,R,v}^2-\sigma_{m,R',v}^2
  &=\mathbf E_{\mu_m}(H_{R,v}-H_{R',v})^2,\qquad R'\ge R .             \tag{4}
 \end{split}
\]
共同不动子空间是所有外部函数。事实上 \(L_R f=f\) 意味着 \(\sum_e\|(I-\Pi_e)f\|^2=0\)，逐个坐标不变。条件律与有限乘积 Haar 等价，逐坐标积分可去掉全部内边。第二式由条件期望的塔律给出。因此用任意选定的有限 \(k\) 把 (3) 中的 \(\sigma\) 换成 \(\sqrt{W_{R,k}}\)，依然成立。复测可以从一份真实短圆 Gibbs 起点，固定外部，独立延续两条各 \(k\) 步的随机取边热浴链，取最终 \(F\) 的交乘。其期望是 \(\mathbf E(L_R^k F)^2\)，此处平方作用于条件均值。再用两个独立的完整起点估计 \((\mu_m F)^2\)，即得 (4)。有限样本需单独量化误差。对每个正温有限盒，(4) 给出的任一有限深度期望均有确定方向，所需上界不依赖内链的混合时间估计。

## 原裸耦合逐格细化的可检验门槛

两个周期分别有 \(48m^4,96m^4\) 张面。准确归一使 \(s'_m(v)=96m^4(\overline P_m-\overline P_{2m})\)。令
\[
 A(s)=4\arccos(e^{-s/4})=4\arctan\sqrt{e^{s/2}-1}.
\]
在 \(s>0\)，\(A'(s)=1/c(s)\)。由 (3) 可沿任意 \(0\le v\le w\) 积分，
\[
 |A(s_m(w))-A(s_m(v))|
    \le 96m^4\int_v^w \sigma_{m,R,t}\,dt .                             \tag{5}
\]
遇到 \(s=0\) 可先用导数 \(1/\sqrt{c(s)^2+\epsilon}\)，再令 \(\epsilon\downarrow0\)。指数依赖热纯度的因子已在这个换元中吸收。可以逐耦合选可测的 \(R,k\)，并用 (4) 的上界。

给定真实裸轨迹 \(\beta(P,a)\) 与物理长度 \(\ell>0\)，取 \(n_0=2\lceil(1+\log(\ell/a))/2\rceil,\ n_e=2\lfloor\ell/(2a)\rfloor\)，令 \(B=\beta(P,a)/\log(n_e/n_0)\)，在偶数 \(n=n_0,n_0+2,\ldots,n_e\) 取 \(v_n=B\log(n/n_0)\)。这样每一代 \(m=n+2\) 都有真实整数半段。\(an_e\to\ell\)，而 \(B\) 对原周期一致地趋于公开条件给出的正斜率。写
\[
 U(r)=\log\frac{(1+r)^2}{1+r^2},\quad
 k(r)=\frac{(1+r)((1+r^2)\log(1+r)-r^2\log r)}{r(1-r)},\quad
 \kappa(r)=rU'(r)[-\log r-3k(r)] .                                     \tag{6}
\]
在 \(0<r<1,\ d(r)=-\log r-3k(r)>0\) 时，上一项矩形比较从 \(s_n(v_n)\le U(r)\) 得 \(s_m(v_n)\le U(r)-2\kappa(r)/n+O_r(n^{-2})\)。这里用同裸耦合轴交换在边长倍率 \(1+2/n\) 的导数。\(U(r)>0\) 固定，所以右端换用 \(A\) 后释放 \(2\kappa(r)/(nc(U(r)))+O_r(n^{-2})\)。再用 (5) 及 \(\Delta v=B\log(1+2/n)\)。因此以下为充分条件，
\[
 \limsup_{P\to\infty}\limsup_{a\to0}\ 
 \sup_{\substack{n_0\le n<n_e\\n\ {\rm even}}}
 96\,B\,(n+2)^4
 \frac{\int_{v_n}^{v_{n+2}}\sigma_{n+2,R,t}\,dt}{v_{n+2}-v_n}
 \ <\ \frac{\kappa(r)}{c(U(r))}.                                        \tag{7}
\]
严格余量及 \(n_0\to\infty\) 同时处理余项。从 \(s_{n_0}(0)=0\) 归纳到 \(v_{n_e}=\beta(P,a)\)，所得种子再按同耦合空间扩展，给出指定相的物理下界 \(d(r)/\ell\)。\(r=1/84\) 的右端约为 \(0.259467787\)，\(d(r)>1.21418\)。取 \(r=1/256\) 的右端约为 \(0.305650167\)，有理幂级数证明它大于 \(0.305\)，同时 \(d(r)>2.45\)。若能在大裸耦合上独立证明 \(\sigma_{m,R,v}\le C/[(1+v)m^4]\)，则 (7) 的高耦合端会自动通过；中等裸耦合及方差的一致性还须控制。上述推导没有采用经验有限温临界线。[逐轴实比例冷却与质量传递证明](mixed_paired_fractional_scale.md) · [原构造的裸斜率量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L10-L20) · [原公开分离点的极限次序](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L48-L81)

**从耦合节点认证整段。** 固定 \(m,R\)，短圆面数 \(M=48m^4\)，内部积分 (2) 所涉及的面数 \(M_R=|\mathcal P_R|\le6|I_R|\)。任意耦合节点 \(v\)、点 \(w\) 和整数 \(k\ge0\)，令 \(d=|v-w|\)，则有
\[
 \sigma_{m,R,w}\ \le\
 e^{Md}\sqrt{W_{R,k}(v)}+\min(M_R,6k)d .                                \tag{8}
\]
全圆对数未归一权之差绝对值至多 \(Md\)，故归一密度比至多 \(e^{2Md}\)。对固定函数 \(G\) 以 \(\operatorname{Var}(G)=\inf_a\mathbf E|G-a|^2\) 换测度。另有 \(|\partial_v H_{R,v}|\le M_R\)，由 \(F\) 和面和在条件律下的协方差得到。也可对 \(L_{R,v}^k F\) 求导。单次热浴的协方差使 \(\|\partial_v L_{R,v} G\|_\infty\le6\|G\|_\infty\)，对 \(k\) 次乘积分别求导，共付 \(6k\)。两条界分别以 (4) 配合标准差的三角不等式即给 (8)。因此每个有限盒的证书可以只在有限耦合网格中检验，直接取最近节点的显式余量。\(R\asymp m\) 时，即使用保守的 \(M_R\) 和网格 \(d=\eta m^{-8}\)，所添 \(m^4 M_R d=O(\eta)\)；\(\eta\) 可以预先任意缩小。节点期望本身仍需积分认证或统计区间。[Wilson 边热浴的原始算法](https://doi.org/10.1016/0370-2693(85)91632-6) · [Lüscher 与 Weisz 的子格条件积分](https://arxiv.org/abs/hep-lat/0108014)

## 可严格核验的区间与对照

**只用原短圆普通连通两点的更直接检验。** 将 (2) 的四维内盒替换为整个公共半段，条件于它的两端空间切片 \(X_0,X_h\)，记 \(H=\mathbf E[F\mid X_0,X_h]\)。\(F\) 取任一该段可测的实插入，要求它在两个圆的期望都是相应的六向面均值。给定两切片后的桥在两圆仍是同一积分。短圆内相反半段条件独立，且在反射 \(\theta:t\mapsto-t\bmod m\) 下有相同条件律。故
\[
 \operatorname{Var}_{\mu_m}H
  =\operatorname{Cov}_{\mu_m}(F,\theta F)\ge0,\qquad
 |\overline P_m-\overline P_{2m}|
 \le c(s_m)\sqrt{\operatorname{Cov}_{\mu_m}(F,\theta F)} .              \tag{11}
\]
正性在两个整端点配置上条件化后产生，并适用于局域裸插入及其空间平移平均。可以在 (5)、(7) 直接以 (11) 的标准差代替 \(\sigma\)。当另一外壳也完整嵌入半段且 \(F\) 同时位于其中时，端点信息包含在该壳的外部，故 (11) 的方差小于等于相同 \(F\) 在 (2) 的方差。原理论若只能控制分离场词，这里给出了明确的裸场两点目标。对一个根点取三张空间面平均，以及三个时间取向在该切片前后两侧的平均，将两部分等权合成 \(F_t\)。它对通过 \(t\) 的时间反射为偶。若 \(h\) 为偶，取 \(F=F_{h/2}\)；若 \(h\) 为奇，可取 \(F_{\lfloor h/2\rfloor}\) 与 \(F_{\lceil h/2\rceil}\) 的平均。两者都有 \(\theta F=\tau_h F\)，且 \(m\) 足够大时两份支撑物理分离。也可在两层中央空间面之间只使用中间的电面，仍有相同短、长圆均值。故 (7) 的平方所需就是一份**普通短矩形上、相距半圆的六向裸面连通二点**乘 \(m^8\) 的定量控制。公开构造对选定重整化场和分离点给收敛，此处尚需将同一规范化的裸面、指定矩形和随耦合移动的尺度上的一致幅度联系起来。[十月原始插入和极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L39-L81) · [裸面与单位混合的源码检查](cubic_pressure_response.md)

还可直接给出一个任意耦合的正项差式。半段总面半迹和 \(S_A\) 在端点只计一半的空间面权，另一半段为反射副本 \(S_B\)，二者之和为全格面和 \(D\)。取 \(F=2S_A/M,\ M=48m^4\)。写 \(F_B=2S_B/M\)。全格样本面均值是 \((F+F_B)/2\)，因此
\[
 \operatorname{Var}_{\mu_m}\bar P_{\rm sample}
 =\operatorname{Var}_{\mu_m}\mathbf E[F\mid X_0,X_h]
   +\tfrac12\mathbf E_{\mu_m}\operatorname{Var}(F\mid X_0,X_h).
\]
左端等于 \(\overline P_m'(v)/M\)，完全归入普通短圆的能量易感率。故 (5) 的右端亦可取 \(2\sqrt{M(w-v)[\overline P_m(w)-\overline P_m(v)]}\)。这条粗界在体积分上给平方根尺度；要通过 (7)，中央局域读数 (11) 可以避开总半段读数包含的两端表面能。

**四维 \(SU(2)\) 的小裸耦合。** 量两条边的距离时，以是否同属一个基本面为邻接。对每条中心边，六张面各含三个其他边。每改动其中一次邻边，同一单边热浴的对数未归一权之差的振幅至多 \(4v\)，故总变差距离至多 \(\tanh v\)。这个核界来自相对密度最大最小之比至多 \(e^{4v}\) 后两点极值 \((e^{2v}-1)/(e^{2v}+1)\)。若 \(q=18\tanh v<1\)，逐条比较路径并求几何级数，得
\[
 \operatorname{osc}_{\eta} H_{R,v}\le\frac{8q^D}{1-q},\qquad
 \sigma_{m,R,v}\le\frac{4q^D}{1-q}.                                    \tag{9}
\]
这里 \(D\) 是中心六张面的任一链接到外边的最短邻接距离，可保守取 \(D=R-2\)（\(R\ge3\)）。每张面有四条链接，每条的读数振幅至多 2，取六向平均后给因子 8。每段比较路径至少有 \(D\) 条边，按行和估计各长度的路径总重 \(\le q^j\)。例如 \(m=128,\ R=29,\ 0\le v\le .01\) 时，(9) 严格给 \(96m^4\sigma_{m,R,v}<10^{-9}\)，用 \(q<.18\) 即可有理验证。取 \(R=\lfloor m/4\rfloor-3\)，此区间对任意有限斜率 \(B\) 最终通过 (7)。[Rebeschini 与 van Handel 的 Gibbs 比较定理](https://arxiv.org/abs/1308.4117)

**周期 Maxwell 的四维立方壳。** 取三份独立的非紧高斯曲率，协方差均为 \(P_\Lambda/v\)。这里 \(P_\Lambda\) 是周期四维边到面旋度像的正交投影，调和通量为零。若以边势表示，可将空间 \(\mathbb R^E/\ker d\) 分成内部变动 \(d\mathbb R^{I_R}=\mathcal H_R\) 与其正交补；给定外部的等价类，就是给定曲率模 \(\mathcal H_R\)。任意只差内边的势具有同一个外部，反过来曲率相差内边旋度时可以取外部相同的代表。等价类处理去掉完全平坦的规范及谐和势。令 \(P_R\) 为 \(\mathcal H_R\) 投影，\(q_{ij}=\langle e_i,(P_\Lambda-P_R)e_j\rangle\)，其中 \(e_i\) 是中心的六个正坐标面。在二次面亏量 \(F_{\rm G}=(1/12)\sum_{i=1}^6\sum_{c=1}^3(dA^c)_{i}^2\) 的条件均值中，
\[
 \sigma_{\rm G}^2=\frac{\operatorname{tr}q^2}{24v^2},\qquad
 \operatorname{tr}q=6\bigl(\tfrac12-P_R(e_1,e_1)\bigr)-\frac3{|\Lambda|}.
                                                                            \tag{10}
\]
第一式由独立高斯四阶矩给出。第二式利用每个非零周期动量的旋度秩恰为 3，零动量的秩为 0；对格点平移取迹，再用内盒的坐标置换对称性。不同时间、空间向的 \(P_\Lambda(e_i,e_i)\) 可以不同。由于 \(\mathcal H_R\) 等距嵌入环面，\(q\) 半正定，故 \(\sqrt{\operatorname{tr}q^2}\le\operatorname{tr}q\)。全格 \(P_\infty(e,e)=1/2\)；截断全格边势 \(\Delta^{-1}d^*e\) 到 \(B_R\)，尾曲率平方与截断梯度均为 \(O(R^{-4})\)，所以 (10) 给 \(\sigma_{\rm G}\le C/(vR^4)\)。反向用 \(A_2(x)=x_1\) 在 \(B_{R+2}\) 内的常曲率延拓并在 \(B_{2R+4}\) 外截断，得到垂直于 \(\mathcal H_R\)、面值 1 且平方范数 \(O(R^4)\) 的周期旋度。只要该支撑可嵌入，例如 \(m\ge8R+16\)，就有 \(q_{11}\ge cR^{-4}\)，从而同阶下界亦成立。固定内盒大小的 Wilson 平外边界 Laplace 极限定理在其他笔记中已有，(10) 此处只针对所定义的周期高斯曲率。推广到弱裸耦合周期 \(SU(2)\) 时，还须控制非线性、平坦模与极限的次序。[四维 Maxwell 的局部投影尾证明](shell_variance.md) · [Chatterjee 的弱耦合自由能原文](https://arxiv.org/abs/1602.01222)

**确定性 Wilson 梯度流的构形振幅。** 短盒的 \(t,x\) 面有 \(m\cdot 2m\) 个格。令 \(H=\operatorname{diag}(e^{i\theta},e^{-i\theta})\)，\(\theta=\pi/m^2\)。取 \(U_x(t,x)=H^t\)，\(U_t=I\) 但在末层 \(t=m-1\) 取 \(U_t=H^{-mx}\)。其他链接皆为 \(I\)。\(H^{2m^2}=I\) 处理了两个周期的角点。全部 \(tx\) 面等于 \(H\)，其余面等于 \(I\)。每条边收到两侧取向相反的相同面力，Cartan 及垂直方向的一阶力都为零，故该配置与全平配置都是 Wilson 梯度流的精确不动点。任何流时，两者的中心标量差皆为 \((1-\cos\theta)/6\)，乘 \(96m^4\) 后趋于 \(8\pi^2\)。固定整数倍通量后常数再乘该整数的平方。裸流的最坏构形振幅无法给 (7)；实际概率中的外部权与条件积分的方差是独立需要的输入。单作梯度流一般也会改变原 Gibbs 期望。[Wilson 流方程](https://arxiv.org/abs/1006.4518)

**独立有限群检查。** 时间取 \(m,2m\)，空间取 \(2\times1\times1\) 的 \(\mathbb Z_2\) Wilson 作用。程序对 64 个空间链接状态和每步 4 个时间链接状态作全和，每种取向都计一次，包括单点周期上的回绕链接。空间端面各计一半磁能。令 \(J(x,y)\) 是一步转移乘其段内六向平均面条件均值，端面取相同半权。给定相距 \(2j+1\) 的两切片，则中央插入的条件均值严格等于 \((T^jJT^j)_{xy}/(T^{2j+1})_{xy}\)。表中不同深度仅用短圆取方差。程序另外以正配分求导复核完整平均面的差和符号。

| \(m\) | \(e^{2v}\) | 精确 \(\chi^2\) 的数值 | \(e^{s_m/2}-1\) | 面均值差绝对值 | 按 \(j=0,1,\ldots\) 的条件标准差 | 最深层 (3) 第一项 |
|---:|---:|---:|---:|---:|:---|---:|
| 8 | 2 | .00928775 | .00935378 | .00236598 | .244716, .0492602 | .00474735 |
| 12 | 3 | .0774333 | .0828545 | .00763834 | .186457, .0687791, .0370531 | .0103107 |

运行下面命令即可复算。有限群表、低维内盒的稀疏投影以及 Cartan 构形核对用双精度，阈值下端和 (9) 的数值采用有理不等式。没有调用蒙特卡洛。公开构造给出同斜率的裸轨迹与分离插入的极限，而 (7) 要求确定这份随盒宽增长的真实条件方差。逐层零均值的紫外部分已在 (2) 里作了严格积分；目前未从公开源码推出剩余外部所占的方差。[公开提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) · [原 \(SU(2)\) 热力学的面能积分测量](https://arxiv.org/abs/1505.01106)

    OPENBLAS_NUM_THREADS=1 python3 scalar/mixed_paired_cover_locality.py
