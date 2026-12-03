# 原立方平移亏量的有限体积审计

2026-12-03。记 \(N=P/a,\ h=s/a,\ Q=P/s=N/h\)，均按[原日程](../../../../scalar/mixed_paired_schedule.md)取整数。\(T\) 为原空间 \(N^3\) 上的完整物理转移，\(U\) 为第一空间轴一步平移。记
\[
 R_j(u)=\operatorname{Tr}(T^jU^u)/Z_j,\qquad \delta_j=1-R_j(h).
\]
所有辅助圆均使用当前 \((a,P)\) 的同一裸端点。本文的上极限均先固定 \(P\) 细化，再沿指定提取扩盒。

**核查结论。** 已核对的分离矩、局域 Ward 归一和周期重标没有给出 \(\delta_N=O(Q^{-\alpha})\) 的正幂。第 4 节给出局域四轴对称的反例，连 \(X\to1\) 也可与 \(\delta_N\to1\) 共存。这个反例检验推理前提，不满足纯 Wilson 作用。正向上可以把[长圆轴移](../thermal-return/SHIFT.md)换成物理时长 \(\sqrt{s(P-s)}\) 的**中间圆**。此时连续扭曲周期恰好存在正交基。有限格的旋转误差须保留。

## 1. 中间圆给原三圆判据的增益

令 \(t<N\) 为[原三圆](../thermal-return/CHORD.md)的短圆格数，\(at\sim C\log Q\)，取任意偶数 \(t\le k\le N\)。置
\[
 X_k=Z_k Z_{2N-k}/Z_N^2,\qquad
 D_k=1-Z_{(N+k)/2}^2/(Z_k Z_N).
\]
由 \(\log Z_j\) 凸，\(X_k\le X_t=X,\ D_k\le D_t=D\)。后者可直接对 \(2\log Z_{(N+k)/2}-\log Z_k-\log Z_N\) 求导或作割线比较。令 \(\gamma_j(i)=\lambda_i^j/Z_j\)。对任何字符集合外的事件 \(E\)，有
\[
 \gamma_N(E)\le
 \min\{\sqrt{X_k\,\gamma_k(E)},\ \gamma_k(E)+\sqrt{D_k}\}.                \tag{1}
\]
第一项用 \(\sum_i\gamma_N(i)^2/\gamma_k(i)=X_k\)，第二项用两热律的全变差与亲和度。对 \(f=1-\cos(h\theta_i)\in[0,2]\) 还直接给
\[
 \delta_N\le\sqrt{2X_k\delta_k},\qquad
 \sqrt{\delta_N}\le\sqrt{\delta_k}+2\sqrt{1-\sqrt{1-D_k}} .
\]
第二式在 \(\sqrt{f\gamma_j}\) 上用三角不等式。若只为推出局域隙，应直接用 (1)，以免把亏量的幂次减半。

三轴对称给 \(\gamma_k(|c|_\infty>Qu)\le 3\delta_k/(8u^2)\)，其中 \(c\) 为原粗动量标签。由 (1) 得以下两个**有限格直接可用**的替代条件，均推出 \(\Delta\ge\eta/C\)。

| 上游公式 | 充分条件，\(\eta>0\) |
|---|---|
| [GRAM 式 (2)](../thermal-return/GRAM.md) | \(X(Q^{-2}+X_k\delta_k)^{3/2}\le Q^{-\eta+o(1)}\) |
| [AFFINITY 式 (18)](../thermal-return/AFFINITY.md) | \(D=o(1),\ D(Q^{-2}+\delta_k)^{3/2}\le Q^{-\eta+o(1)}\) |

分别取 \(u=\log Q\) 乘括号内的平方根。被删质量依次为 \(O(1/\log Q)\)、\(O(1/\log^2 Q)+\sqrt D\)，保留数至多 \((1+2Qu)^3\)。若 \(D_k=o(1)\)，第一行也可去掉括号里的 \(X_k\)。这一替换只改变选取热端字符的方法，四词、场的分离界和极限仍用原立方。

### 恰能转成普通矩形的物理时长

在一时间一空间平面，周期向量为 \(v=(\tau,s),\ w=(0,P)\)。取
\[
 \tau=\sqrt{s(P-s)},\quad A=\sqrt{sP},\quad B=\sqrt{P(P-s)},\quad
 r=\frac{\tau}{A}=\frac{B}{P}=\sqrt{1-1/Q}.
\]
则 \(v\cdot(w-v)=0,\ |v|=A,\ |w-v|=B\)。这是 [Giusti–Meyer 式 (4.10)–(4.12)](https://arxiv.org/pdf/1211.6669#page=10) 的整数量 \(P s/(\tau^2+s^2)=1\)。原立方 \(\tau=P\) 时该量为 \(Q/(Q^2+1)\)，不为整数。立方在一个方向作非零小移位时，长度恰为 \(P\) 的最短周期向量也从八个减到六个，不能靠换基加旋转恢复原立方。

若同一固定物理盒的去体积项配分有旋转协变的连续极限，且包含这两种几何，则移位盒等价于 \(A\times B\times P^2\)。写 \(F(u,v)=\log Z(u,v,P,P)\)。由 \(F(\tau,P)-r F(A,P)\) 与 \(F(A,B)-r F(A,P)\) 相减，得到
\[
 -\log R_\tau(s)=(1-r)
 \big[H_{1/r}^{(0)}(\tau;P,P,P)-H_{1/r}^{(1)}(B;A,P,P)\big],              \tag{2}
\]
其中 \(H_\alpha(\rho)=(1-\alpha)^{-1}\log\operatorname{Tr}\rho^\alpha\) 是对应方向的归一热谱 Rényi 熵。也可用右边两个配分差定义它们。\(1-r=1/[Q(1+r)]\)。这里允许两个方向的熵都很大，所需的是它们的有符号差。

**在真实有限格上保留误差。** 取 \(k,\ell,b\) 分别为 \(\tau/a,A/a,B/a\) 的近整数，\(k\) 取偶，细化后 \(k<\ell,\ b<N,\ k\ge t\)。记 \(F_{i,j}=\log Z(i,j,N,N)\)，\(F_{\mathrm{sh}}=\log Z_k(h)\)，\(r_0=k/\ell,\ r_1=b/N\)。精确有
\[
\begin{split}
 H_0&=(F_{k,N}-r_0 F_{\ell,N})/(1-r_0),\\
 H_1&=(F_{\ell,b}-r_1 F_{\ell,N})/(1-r_1),\\
 E_{\rm rot}&=(r_0/r_1)F_{\ell,b}-F_{\rm sh},\\
 -\log R_k(h)&=(1-r_0)H_0-(r_0/r_1)(1-r_1)H_1+E_{\rm rot}.             \tag{3}
\end{split}
\]
三个差各自精确消去每格点的公共标量。特别要保留 \(r_0/r_1=kN/(\ell b)\)，直接对不同总格数取对数差会引入裸体积误差。换基 \(w\mapsto w-v\) 对整数周期是恒等，任意角度的旋转没有这项保障。

例如若固定 \(P\) 后 \(E_{\rm rot}^+\to0\)，而 (3) 前两项合计的迭代上端为 \(O(Q^{-1+\sigma+o(1)})\)，\(\sigma<1\)，则 \(\delta_k\le Q^{-1+\sigma+o(1)}\)。其中 \(o(1)\) 指数可以吸收固定因子。若两熵各有固定 \(P\) 的有限极限，只需其差为 \(O(Q^{\sigma+o(1)})\)。取 \(\sigma=0,\ D=o(1)\) 时，(1) 和第二行就给 \(\Delta\ge 3/(2C)\)。这条路线不要求 \(D\) 有正幂。尚未从原构造取得上述旋转误差或熵差上端，(1) 本身不依赖旋转假设。

## 2. 另一条有限格式只需要一项积分后的 Ward 余差

以下独立于第 1 节。取 \(s=2ma\)，例如原日程可用固定物理 \(s=2\)。令 \(e^{i\theta_i}\) 为 \(U\) 本征值，记 \(R(j)=R_N(j)\)。取占 \(w<N/2\) 步的动量候选带核 \(B_0\)，已包含空间和、归一、方向符号及将欧氏奇分量转为 Hermitian 量的因子。令
\[
 b_i=\operatorname{Re}(B_0)_{ii}/\lambda_i^w,\quad
 J_j=E_{\gamma_N} b_i\sin(j\theta_i),\quad
 V=Z_N^{-1}\operatorname{Tr}(T^{N/2-w}B_0T^{N/2-w}B_0^*) .
\]
只取正本征值。\(E b_i^2\le V\)，因为右边保留了非对角平方项。\(J_j\) 可用 \(B_0\) 和 \((U^j-U^{-j})/(2i)\) 的带插入迹取实部。分母一律为普通 \(Z_N\)。定义有符号余差
\[
 \mathcal E=2a\sum_{j=1,3,\ldots,2m-1}
 \left\{\frac{R(j-1)-R(j+1)}{2a}-J_j\right\}.
\]
则有严格有限格界
\[
 \boxed{\qquad \delta_N\le \tfrac12 s^2 V+2\mathcal E_+ .\qquad}          \tag{4}
\]
证明用 \(\sum_{j\ {\rm odd}<2m}\sin(j\theta)=\sin^2(m\theta)/\sin\theta\)，绝对值至多 \(m|\sin(m\theta)|\)，奇点连续取值。于是
\[
 |\delta_N-\mathcal E|\le s\sqrt{V\delta_N/2}.
\]
用算术几何均值即得 (4)。若有混合符号误差只需其和的上端，逐点一致误差并非必要。精确的差分插入是 \(T^w(U-U^*)/(2ia)\)，它在同一基的归一值为 \(\sin\theta_i/a\)。代回 (4) 只是对原动量的重述。要用局域应力就必须另证 \(\mathcal E_+\) 的控制。只在各个固定非零移距有极限，还会漏掉靠近零移距的边界层。

**与同一三圆曲率的量纲核对。** 设 \(E_i=-a^{-1}\log(\lambda_i/\lambda_0)\)，\(z=a(N-t)\)。取 \(e_*=(2z)^{-1}\log(E_{\gamma_N}e^{zE}/E_{\gamma_N}e^{-zE})\)，则
\[
 E_{\gamma_N}\cosh(z(E-e_*))=\sqrt X,\qquad
 \operatorname{Var}_{\gamma_N} E\le z^{-2}\operatorname{arcosh}^2\sqrt X.       \tag{5}
\]
用 \(\cosh\sqrt{x}\) 在正轴的凸性。两项等重的两能级取等。若 \(X\) 至多多项式，能量方差已是 \(Q^{-2+o(1)}\)。因而一个具体的新增充分条件是 \(\mathcal E_+\to0\) 于每个固定 \(P\)，且
\[
 V\le Q^{\theta+o(1)}(\operatorname{Var}_{\gamma_N}E+P^{-2}),\qquad \theta<2 .
\]
这会给 \(\alpha=2-\theta\)。单用正迹没有从能量方差到总动量方差的这个比较。若候选荷是 \(a^3\) 乘逐空间点的已匹配应力和，按分离矩取绝对值只能得到 \(O(P^6)\) 的二点上端。要到 \(P^{-2}\) 需保留空间和中的抵消。

## 3. 逐项核对原文中的量词

* [FixedBounds 第 48–52 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) 和 [genuine 第 62 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L62) 给先定标签、差分列表、固定正分离后，对充分细格距、全部周期的同一原盒场矩界。它们不读接缝配分，也不给固定周期后 \(\mathcal E\) 的极限。
* [有限格插入第 73–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L73-L87)含局部截面、阈值和末端逆映射。[欧氏 StressLaws 第 72–97 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L72-L97)用紧支撑窗口实施局部场的平移壳积分。[EveryPhase.force 第 56–115 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L56-L115)在重构相上给应力守恒及对局域词的交换子。对某代数有相同交换子的两个算子可相差其对易代数中的量。原热迹会看见这种差。重构相的前锥同样不约束原热端的每个能量、动量本征值。
* [Giusti–Meyer 的移位迹式 (4)–(6)](https://arxiv.org/pdf/1011.2727#page=2)是本页 \(R\) 的依据。[有限盒 Ward 式 (5.3)–(5.5)](https://arxiv.org/pdf/1110.3136#page=10)在标量理论中明确保留两种不同的三维面积分，\(L_0\langle\bar T_{0k}T_{0k}\rangle-L_k\langle\widetilde T_{0k}T_{0k}\rangle=\langle T_{00}-T_{kk}\rangle\)。等边盒上，两项按轴交换相等，右端为零。不能去掉第二项再令 \(L_0=L_k\to\infty\)。[一般相对论理论的周期矩阵式 (3.3)–(3.5)](https://arxiv.org/pdf/1211.6669#page=7)还区分了连续转动与整数换基。
* [Giusti–Pepe 式 (29)–(30)](https://arxiv.org/pdf/1503.07042#page=3)在格点用相邻移距的**对数配分差**定标 \(Z_T\)，明示有截止效应。式 (4) 读的是普通分母下的配分差，若从对数差转换还要保留权重。[2026 年三味 QCD 原文 §§2.1、2.2](https://arxiv.org/pdf/2606.28035#page=4)把连续 Ward 式及其格点定标分别列出，[§3.1](https://arxiv.org/pdf/2606.28035#page=9)的生产长宽比约 18 到 70。该工作没有给等边纯 \(SU(2)\) 盒小移距和式 (4) 的统一残差。特定速度能否去除旋转后的移位，仍须检查 (4.12) 的整除条件。

## 4. 四轴对称、局域、正定且保持全部原词的反例

在任意可见系统旁，每个顶点加四个独立 \(\pm1\) 自旋种类。第 \(i\) 种沿 \(i\) 方向的每边权为 \(K_x(\sigma,\sigma')=(1+x\sigma\sigma')/2,\ x=e^{-a^3}\)，其余方向边权为 \(K_y,\ y=a^6\)，取 \(0<a<1/2\)。轴置换同时置换种类，空间平移是真实的顶点平移。沿任意轴，时间边转移为正定两点矩阵的张量积，两边乘严格正的空间半权，故转移正定、核逐项严格正，顶态单重。扭曲边界按同一局域规则取商。

先取 \(y=0\)。共同体积因子消去。原立方按时间方向的每一根线长 \(N\)，时缝平移 \(h\) 后每 \(Q\) 根接成一条长 \(QN\) 的线。其他三个种类的线长和根数不变。因此
\[
 \log R_N(h)=N^3[Q^{-1}\log(1+x^{QN})-\log(1+x^N)],\quad
 \log X=N^3[f(t)+f(2N-t)-2f(N)],\quad f(j)=\log(1+x^j).
\]
有 \(0\le f''\le a^6/4\)，故 \(\log X\le P^5a/4\) 对 \(0<t<N\) 一致。恢复 \(y=a^6\) 后，每站 12 条弱边使任一盒对数配分改变量绝对值至多 \(24V_4a^6\)。所以 \(\log X,\log R\) 的误差分别至多 \(96P^4a^2,48P^4a^2\)。对每个固定 \(P>s\)，
\[
 X\to1,\quad N^{-3}\log R_N(h)\to-(1-1/Q)\log2,\quad \delta_N\to1 .
\]
即使移距仅一个细步，同样有亏量趋一，取上式 \(Q=N\) 即见。对任意原可见系统作张量积，所有原局域字段均取 \(O\otimes1\)，其规范、全部归一相关、固定分离差分和相上 Ward 交换子保持，普通热曲率只乘一个趋一的因子，移位比却趋零。这个例子加强了[已有旁观模型](../thermal-return/TESTS.md)，允许严格局域的四轴对称格作用和真正的扭曲周期。它未声称扩充后的系统仍是纯 Wilson，也没有假定整个扩充热迹已由连续应力荷生成。

**可选修正。** 在[四词式 (4)](../thermal-return/GRAM.md)中，可以把共同本征基的字符 \(c_i\) 换成按状态选定的新标签 \(d_i\)，只要补付
\[
 \mathcal E_{\rm merge}=\frac{1}{Z_N}E_{x,y}
 \sum_{i,l}(\lambda_i\lambda_l)^{N/2-2r}|(A_y^*A_x)_{il}|^2
 \mathbf1_{\{d_i=d_l,\ c_i\ne c_l\}} .
\]
原因是重新分组后的同标签平方和至多比原值多上式，后续 [CHORD](../thermal-return/CHORD.md) 和 [AFFINITY](../thermal-return/AFFINITY.md) 只需各投影与 \(T\) 对易，平移平均在共同基上不改对角元。若在一个不被 \(A_y^*A_x\) 跨越的直和块内统一平移标签，新增费用为零。上述张量例可按旁观本征态分块，减去它的字符，恢复可见热动量。对实际 Wilson 仍须证明存在这样的分组或估计跨块费用。

## 复核

[标准库脚本](seed4-sources.py)以 360 组有限谱检查 (1)、(4)、(5)，用有理数检查 (3) 的舍入因子，逐态枚举 \(N=3,\ldots,8\) 的全部非平凡线移位。另在 \(P=8,s=2\) 上核对 \(y=0\) 的大尺寸公式。\(D=1/a\) 从 9 增至 59049 时，\(N^{-3}\log R\) 从 \(-0.5162333\) 到 \(-0.5198604\)，趋于 \(-3\log 2/4\)。这些是反例和有限恒等式的复核，未作新的 Wilson 生产测量。
