# ETD36-LER｜物理低能源、真实热核压缩与正余项证书

研究开始于 2026-12-08，完成于 2026-12-09 UTC。初始实时头为 `59566bd0a01a4edcf7ea95d2c4be81c0e2a95921`。本包沿 ETD27 的有符号响应目标，经 ETD34–35 已建立的完整物理转移、源准入和相对截断接口继续推进。晚到的 ETD36-KINETIC 与 SMA20 独立保留；公开简称 **ETD36-LER** 用来区分同日并发研究，不重命名其成果。

**本轮的主要推进，是把“源必须温和”改成可检验的真实物理能量条件，并把完整物理传播转成有限核特征加显式全空间余项。** 同时给出正磁余项的锐利 Schur 控制，排除了“恢复中心扇区即可恢复原低能谱”的推断。在一个真正连续 SU(2) 规范回路上，有限核特征证书已用有理区间算术执行，包含所有高表示尾部。

新解析结果均为 **PROVED-DRAFT**。固定小回路的区间证书具有其明确的严格数值范围；它不包含四维 Wilson 空间磁相互作用。本轮没有证明格距一致的四维物理收缩、空间延伸或连续极限质量间隙。

## 入口与研究计数

- [完整包与复现入口](etd36-low-energy-residual-20261208/README.md)
- [20 项障碍—主证明读取—实质返回台账](etd36-low-energy-residual-20261208/EVENT-LEDGER.json)
- [五程序冻结重跑](etd36-low-energy-residual-20261208/REPLAY.json)
- [验证范围与失败记录](etd36-low-energy-residual-20261208/CHECK-RECORD.md)
- [同模型交叉冷读](etd36-low-energy-residual-20261208/REVIEW.md)
- [晚并发接合与去重](etd36-low-energy-residual-20261208/CONCURRENT-INTEGRATION.md)
- [下一项实际动力学输入](etd36-low-energy-residual-20261208/OPEN-INPUTS.md)

本包记录四条关联研究链：GS1–GS5、MR1–MR5、SP1–SP3、TC1–TC7，共 **20 项**。SP 链未把继承适配补成五项；TC 链对新的物理能量和证书障碍继续回攻至七项。检查、主来源刷新、冷审、直接推论及发表均计零。它们是同团队并行研究，不是 20 次外部独立模型调用。

## 一、实际物理能量现在能支付源加权空间失配

先限定清楚对象：原始、未钉扎、无扭曲的有限空间三环面；保留完整 Gauss 物理空间及全部八个电中心扇区。将公共单链接标量归一化后，写实际转移

\[
A=MKM,\qquad 0<K\le I,\qquad
M^2=B=\exp\!\left(\beta\sum_{p\ {m spatial}}W_p\right).
\]

设真实 Perron 根为 \(\lambda _0\)，定义

\[
H=-a^{-1}\log(A/\lambda _0),\quad
\Delta=P_s-\sum_pW_p,\quad
E_{\rm vac}=\beta P_s-\log\lambda _0.
\]

[TC1](etd36-low-energy-residual-20261208/thermal_compression/TC1-PHYSICAL-ENERGY-OCCUPATION.md) 从 \(A\preceq B\) 出发，对紧算子的对数做正则化和二次型极限，得到

\[
\boxed{\beta\langle\psi,\Delta\psi\rangle
\le a\langle\psi,H\psi\rangle+E_{\rm vac}\|\psi\|^2.}
\tag{1}
\]

真实中性试探态与 Haar 小球积分还给出显式价格

\[
E_{\rm vac}\le2P_s+E_s/2+2E_s\log(3\pi^3)+3E_s\log\beta,
\qquad E_s=P_s=3V_s.
\]

因此任意真实低能谱窗口的全部线性组合，乃至任意有限平均物理能量态，都获得体积平均空间亏损界。对每条空间链接的四个空间 staple，有精确几何关系

\[
\sum_eD_e\le16\Delta.
\]

这里控制的是四个**空间** staple 的总 Gram 失配，不能无说明换成 ETD27 的六个时空 staple，也不能把体积平均改成某个指定局部行的上界。新支付的是实际 Hamiltonian 能量准入；并发 ETD36-KINETIC 支付的则是实际动力学特征像中的表示标签预算，两者保留各自的测度和对象。

## 二、严格低能窗口与平均能量得到不同强度的源集中控制

令 \(P=A/\lambda _0\)，\(t=Na\)，其中 \(N=2m>0\)。实际热核和热迹为

\[
K_t=P^N=e^{-tH},\qquad Z_t=\operatorname{Tr}e^{-tH},\qquad
d\nu_t(x)=K_t(x,x)\,dx/Z_t.
\]

\(\nu_t\) 是原始周期 Wilson 热核对角线测度，不是未知真空密度 \(|\Omega|^2dx\)，也不是独立链接参考律。

### 严格谱窗口

[TC2](etd36-low-energy-residual-20261208/thermal_compression/TC2-THERMAL-DIAGONAL-ENVELOPE.md) 证明，对 \(\psi\in1_{[0,E_*]}(H)\mathcal H_{\rm phys}\)，

\[
\boxed{|\psi(x)|^2dx
\le e^{tE_*}Z_t\|\psi\|^2d\nu_t(x).}
\tag{2}
\]

因此完整源 Gram 的稀有事件损失和整个低能空间的维数都由
\(K_*=e^{tE_*}Z_t\) 支付。此结论不要求源有固定多项式次数；但真实热迹 \(Z_t\) 的格距一致上界仍然是独立输入。

### 只有平均能量上界

少量高能分量会破坏式 (2) 的逐点形式。[TC6](etd36-low-energy-residual-20261208/thermal_compression/TC6-MEAN-PHYSICAL-ENERGY-ENTROPY.md) 对完整物理 Hilbert 空间上的热密度算子使用量子相对熵单调性，再通过有限配置分割的实际 Gauss 测量，证明

\[
\boxed{D\big(|\psi|^2dx\Vert\nu_t\big)
\le t\langle\psi,H\psi\rangle+\log Z_t.}
\tag{3}
\]

若 \(\|\psi\|=1\)、平均能量不超过 \(\bar E\)，且 \(\nu_t(D)=p\)，则

\[
\int_D|\psi|^2dx
\le\min\!\left(1,\frac{t\bar E+\log Z_t+\log2}{\log(1/p)}\right).
\tag{4}
\]

文中给出严格正二态转移的反例：平均能量固定时，一个热概率约 \(e^{-L}\) 的位置仍可有约 \(\bar E/L\) 的源质量。因此平均能量的结论确实较弱，不能把 \(\bar E\) 代入式 (2) 假装获得逐点包络。局部条件熵或局部梯度也不能未经证明替代这里的完整物理能量。

## 三、完整物理传播的有限特征及确定性余项

### 精确特征恒等式

[TC3](etd36-low-energy-residual-20261208/thermal_compression/TC3-ACTUAL-THERMAL-FEATURES.md) 取真实连续核的中点截面

\[
\phi_x=\frac{A^m(\cdot,x)}{\sqrt{A^N(x,x)}},\qquad \|\phi_x\|=1.
\]

在实际 \(\nu_t\) 下，

\[
\boxed{\mathbb E_{\nu_t}|\phi_x\rangle\langle\phi_x|
=\frac{A^N}{\operatorname{Tr}A^N}=\frac{P^N}{Z_t}.}
\tag{5}
\]

特征和有限 Gram 的归一化不需要知道真空波函数或 Perron 根。通过八个中心变换的精确平均，可同时保留全部电扇区和中性激发。这里没有把空间链接独立采样，也没有将四维核积分的计算难度消去。

### 任意节点都能接受确定性检查

对任意配置节点和非负权重 \(w_i\)、\(\sum_iw_i=1\)，定义中心平均特征协方差 \(C_w\) 和八个有限 Gram 块 \(G_\chi\)。记

\[
Z=\operatorname{Tr}A^N,\quad Z_2=\operatorname{Tr}A^{2N},\quad
h_i=A^N(x_i,x_i),\quad j_i=A^{2N}(x_i,x_i).
\]

[TC4](etd36-low-energy-residual-20261208/thermal_compression/TC4-DETERMINISTIC-TWO-TIME-RESIDUAL.md) 给出完整空间上的精确余项：

\[
\boxed{
R=\left\|C_w-\frac{A^N}{Z}\right\|_{\rm HS}^2
=\sum_\chi\operatorname{Tr}G_\chi^2
-2\sum_iw_i\frac{j_i}{Zh_i}+\frac{Z_2}{Z^2}.}
\tag{6}
\]

若真实区间计算认证 \(R\le R_+\)、\(\epsilon=\sqrt{R_+}\)，有限块的中性最大特征值下界为 \(\ell\)，其余全部特征值上界为 \(v\)，则在 \(\ell>\epsilon\) 时

\[
\boxed{q_{\rm phys}(t)\le\frac{v+\epsilon}{\ell-\epsilon}.}
\tag{7}
\]

这个检验覆盖无限表示尾部，包括中性第二特征值；只认证奇中心块不够。节点可以来自自适应优化、有偏建议分布或人工选择，最终证书依靠实际核积分和式 (6)，不依靠“抽样看起来像平衡”。所有核值、迹和 Gram 数值误差必须纳入区间；负的余项上界必须拒绝。

### 概率性发现预算进一步降阶

[TC7](etd36-low-energy-residual-20261208/thermal_compression/TC7-LINEAR-HEAT-TRACE-DISCOVERY.md) 使用真实单位特征的方差界 \(\mathbb E(X-C)^2\preceq C\)。若已认证 \(Z_t\le Z_*\)，则

\[
n\ge\left\lceil3Z_*\eta^{-2}\log(4Z_*/\delta)\right\rceil
\]

个独立完整配置，足以让实际协方差算子误差不超过 \(\eta/Z_t\)，失败概率至多 \(\delta\)。这是线性热迹代价的**概率性算子发现**。式 (6) 的确定性 Hilbert–Schmidt 余项仍可能需要二次热迹代价；本轮没有把两种复杂度等同。

## 四、正磁余项无需再通过两个大磁矩相减恢复

热核特征不是唯一可用的有限证书。[MR1](etd36-low-energy-residual-20261208/magnetic_residual/MR1-RELATIVE-POSITIVE-SCHUR.md) 保留继承的正中间截断 \(0\preceq F\preceq L=A^{2q+1}\)。令 \(E=L-F\)、\(0\preceq E\preceq\tau I\)，在 \(P=\operatorname{ran}F\) 上分块

\[
E=\begin{pmatrix}U&C^*\\C&D\end{pmatrix}.
\]

对 \(x>\tau\) 得到锐利的非对易估计

\[
\boxed{C^*(x-D)^{-1}C
\preceq U(\tau-U)(x-\tau+U)^{-1}.}
\tag{8}
\]

因此完整 Schur 算子由有限矩阵
\(F_0+xU(x-\tau+U)^{-1}\) 控制。真实相对中间截断价格使 \(\tau\) 无需磁作用最大值 \(B_{\max}\)。若有限矩阵减去 \(xI\) 后至多一个正方向，并有实际中性 Rayleigh 下界 \(\ell_0>x\)，即可认证完整非真空物理比率不超过 \(x/\ell_0\)。

[MR2](etd36-low-energy-residual-20261208/magnetic_residual/MR2-POSITIVE-RESIDUAL-GRAM.md) 进一步对遗漏的正 Taylor 级数本身做相对逼近，以“第一条遗漏链接”的精确展开构成正 Gram：

\[
\boxed{\widehat U\preceq U\preceq\widehat U+\delta_{\rm res}\tau I.}
\tag{9}
\]

实际磁积分、特征维数和条件数尚需支付。一般表示标签截断的余项未必点态正；同时替换磁乘子也未必保留 \(F\preceq L\)。与并发界面截断接合时必须保留这些条件。界面秩有限而内部无限秩的算子，不能直接冒充 MR1 的有限矩阵。

## 五、有符号估计现在只需覆盖物理源能够占据的支撑

[SP1](etd36-low-energy-residual-20261208/signed_profile/SP1-ACTUAL-SIGNED-COAREA.md) 在同一真实正边测度中保留两类贡献：支撑集合的逃逸，以及支撑内部无法一致配相的损失。其支撑—相位等周量 \(h\) 满足

\[
\frac{h^2}{2}\le1-\|T_\chi\|\le2h.
\]

不需要先假设一个中性 Poincare 间隙，但必须使用实际已归一化正 lift；任意带符号邻接矩阵不满足这个合同。

[SP2](etd36-low-energy-residual-20261208/signed_profile/SP2-LOCAL-CAP-CAPACITY.md) 对正帽 \(u\) 保留真实行比 \(r=Lu/u\)。将超出阈值的局部势 \(V_x=(1-x/r)_+\) 与**有符号容量**比较，证明

\[
K(V)\le\sup_f\frac{\int V|f|^2d\pi}{\mathcal E_\chi(f)}\le12K(V).
\]

于是 \(12K(V_x)<1\) 可支付高行比区域，无需每一点都满足最坏行比阈值。中性常数能量为零，不能把同一个无约束容量证书直接用于中性补空间。

[SP3](etd36-low-energy-residual-20261208/signed_profile/SP3-SOURCE-ACCESSIBLE-PROFILE.md) 再把式 (2) 的完整低能源包络接入支撑 coarea。若真实参考测度为 \(\theta\)，所有单位源有 \(|f|^2d\pi\le Kd\theta\)，只需估计参考质量至少 \(1/(2K)\) 的支撑，便有

\[
\boxed{\mathcal E_\chi(f)\ge\frac18h_\theta(1/(2K))^2.}
\tag{10}
\]

取 \(\theta=\nu_s\)、\(K=e^{sE_*}Z_s\)，这是实际低能物理源的明确尺度。它保留相位与逃逸，尚未证明实际 Wilson 的 \(h_\theta\) 下界。使用非真空帽时，还必须支付 \(\sqrt r\) 改变测试向量的价格，不能对错误的源直接套热包络。

## 六、增长次数和钉扎的两个边界现在更清楚

### 固定次数结果不能直接升成增长源空间的一致收缩

[GS1–GS5](etd36-low-energy-residual-20261208/growing_sources/README.md) 均保留原始连续十一面元双链接条件律。主要结果为：

1. 对 \(F_L=(u_1v_1)^L\)，只要 \(L\to\infty\)、\(L=o(\beta)\)，匹配符号锁定已趋于完全；负符号质量的指数率为 \(-2\log(7/5)\)。无须次数达到 \(\beta\)。
2. 任意复系数、双次数不超过 \(L\) 的源，在 \(\beta\ge256(L+1)\) 时仍有完整条件 \(L^2\) 储备
   \[
   1-q\ge\kappa_L/8,\qquad
   \kappa_L=(3/64)e^{-1200(L+1)}48^{-4L}.
   \]
   它严格但随次数衰减，不是格距一致物理间隙。
3. 对任意发散次数上限，可构造真实多项式源，使条件 \(q\to1\)，同时条件 KL 不超过 11、\(\beta\) 归一化局部梯度不超过 25。其有限条件预算不是完整物理 Hamiltonian 能量。
4. 若源变成 \(P/Q\)，正分母也必须付价：
   \[
   1-q(P/Q)\ge(\min Q/\max Q)^2[1-q(P)].
   \]
   四次正分母、常数分子已能在固定 \(\beta\) 下制造条件锁定。

控制源可在明确的平坦 toron 外部实现为合法空间、规范不变、中心中性源；该指定外部是 Haar 零测集。没有典型占有率结论，也没有证明这些向量属于有界物理能量窗口。它们说明为什么需要第一、二节的实际物理准入，不能用局部温和性替代。

### 森林规范固定与回路钉扎有不同的谱后果

[MR3](etd36-low-energy-residual-20261208/magnetic_residual/MR3-CYCLE-RANK-PIN-PRICE.md) 证明，钉扎图 \(W\) 的平滑限制代价可从 \(H_\theta^{|W|}\) 降为

\[
\boxed{\|R_WK^{\theta/2}G\|^2\le H_\theta^{b_1(W)}.}
\]

森林部分是精确 Haar 规范坐标；只有独立回路需要这项物理价格。纯森林钉扎与原始完整非零物理谱酉等价。

[MR4](etd36-low-energy-residual-20261208/magnetic_residual/MR4-CENTER-COMPLETE-PIN-FIBERS.md) 精确识别钉扎后中心群的稳定子：它是 \(H_1(W;\mathbb F_2)\to H_1(T^3;\mathbb F_2)\) 像的零化子。若像秩为 \(k\)，补入最小 \(2^k\) 中心纤维并保留全部跨纤维实际核，使用概率权重 \(2^{-k}\)，可以恢复中心作用而不增加额外热范数因子。

但 [MR5](etd36-low-energy-residual-20261208/magnetic_residual/MR5-CENTER-PIN-ARTIFICIAL-SLOW-MODE.md) 给出连续 SU(2) 回路上的实际反例。固定回路长度 \(\ell\) 时，

\[
\gamma_{\rm original}\sim\frac{3\ell}{2\beta},\qquad
\gamma_{\rm pin}\le
2e^{1/2}\left[\frac{3\pi^3\ell^3\beta^{3/2}}8\right]^{\ell-1}
e^{-2\beta/\ell}.
\tag{11}
\]

两边都使用自己的真实 Perron 根，且奇电扇区确实存在。四边回路在 \(\beta=32\) 时，原始间隙约 0.1734，中心完备钉扎间隙约 \(2.20\times10^{-14}\)。这排除无条件双向谱速率匹配；不否定另行支付的单向比较或仓库已有特定合法骨架接口。

## 七、真正连续 Haar 的严格区间证书已执行

[完整证书与程序](etd36-low-energy-residual-20261208/thermal_checks/README.md) 使用四链接 SU(2) 回路，保留完整 Gauss 物理字符空间、两个电中心扇区和无限表示尾部。两个配置节点为 \(\theta=\pi/3,2\pi/3\)，权重各半。固定传播步数 \(N=2\)：

| \(\beta\) | 式 (7) 的认证上界，近似显示 | 独立包围的完整真实范数，近似显示 | 两节点验收 |
|---:|---:|---:|---|
| 1 | 0.000011078822 | 0.000011078814 | 通过 |
| 4 | 0.035456468 | 0.035160636 | 通过 |
| 8 | 0.231895455 | 0.202921984 | 通过 |
| 16 | 0.881127303 | 0.461294467 | 通过 |
| 32 | 3.842615195 | 0.683245945 | 未通过 |

表格仅显示向上取整的短数字；判定使用保存的严格有理区间。\(\beta=32\) 的失败是节点与余项证书失败，不是无质量结论。将同一参数传播改为 \(N=8\) 后，上界约 0.251983，通过；这一比较明确改变了传播时间。

接受判定只用 `Fraction`、整数平方根和向外舍入。253 个 Bessel 区间来自 13,393 个正级数项；所有更高表示用解析尾界支付。残差同时由双周长恒等式和完整字符矩阵元平方和独立包围，七组区间相交。它们不是四维相互作用谱证书，也不是 Gibbs 样本。

## 八、热迹条件没有偷渡质量间隙；下一主攻更具体

[TC5](etd36-low-energy-residual-20261208/thermal_compression/TC5-RADIATIVE-HEAT-BUDGET-CONTROL.md) 构造非紧 Gaussian Maxwell 辐射模式对照，显式去掉空间零模、保留两个横向偏振。真实离散时间能量为

\[
E_a(k)=\frac2a\operatorname{asinh}\sqrt{\sum_i\sin^2(\pi k_i/n)}.
\]

固定正物理时间和固定盒子时，其归一化热迹对细化一致有限；连续极限后最低辐射能量却为 \(2\pi/L\)，随空间扩张趋零。故有限热预算本身不是非阿贝尔质量间隙，空间延伸仍须另证。

新的联合主攻接口为 **P1-PHYSICAL-THERMAL-SIGNED-RESIDUAL**：在实际固定物理时间上，取得可用的原始 Wilson 热预算，并支付下列至少一种完整收缩输入：实际有符号支撑/容量；中点特征的全空间确定性余项与中性/电扇区有限谱；或正中间截断的实际磁余项 Gram。概率性线性热迹发现还需要更锐利的确定性算子余项，才能把其预算优势传到严格验收。

五个冻结程序已在独立临时目录实际重跑，全部退出 0、PASS、stderr 为空，脚本前后哈希不变。同团队冷读修正了参数范围、无限维严格阈值写法和输出下溢；未放宽数学容差。没有外部独立模型/人类同行复核、Lean、完整相互作用四维 Gibbs 抽样或增长格点上的区间谱认证。ETD11 旧尾界未由本轮独立审计；本轮核心热核与正余项证明不靠把该尾界默认为已证来闭合。
