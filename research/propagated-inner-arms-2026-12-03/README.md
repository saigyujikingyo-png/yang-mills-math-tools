# 同源共同传播的独立内臂验收

在各向同性纯 $SU(2)$ Wilson 的 $4^3\times224$ 盒、$\beta=2.299188$，32 条新链各 96 帧给出固定 $J$ 的单项验收

$$
  -5.15899\,10^{-5}\le N_1(J)-W_3/16\le-2.54339\,10^{-5}.
$$

这是从名义 95% 工作区间向外舍入的端点，包含有限时间圆到指定真空的误差。它排除这个盒、这个词组合在 $k=1$ 达到 $1/16$ 的尺规。其他空间词、无界时距、不同相及空间去截止各有独立的动力学问题。[原行固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/36c0938ceb586dd1e8f58e972c4b0c3d5ca21b9c/research/spatial-tail-witness-2026-12-03/scalar/shear_propagated_spatial_row.md) · [验收设计、系数及解析预检的固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/257857ce39fb33781cdbffbca7e98dd58c119891/research/propagated-inner-arms-2026-12-03)

## 源、尺度和分层恒等式

沿用原键心 $O_t=E_x(t)-E_y(t)+(M_t+M_{t+1})/2$，正半边插入 $F_t=O_t-O_{t+1}$，$v$ 是它给定初始片的真空条件期望。空间环 $M=P_{xz}-P_{yz}$，$R$ 是两张同类面沿 $z$ 延长后的六边环差。使用空间平均的半迹，二次配对乘空间体积，三个立方等价方向在帧内平均。使用的 $P$ 是原档的一格正转移，故本次 $W_j=\langle v,P^jv\rangle$，传播步 $h=a$。文末两份百分比另取物理中点块 $h=4a,d=1$。本轮只测一个格距。

冻结 $J=mM+rR$，$m=26151/131072$，$r=-123747/1048576$。以 $B_j=\langle J,P^j v\rangle, A_j=\langle J,P^jJ\rangle$ 记，

$$
 N_1-W_3/16=2(B_2-B_3)-A_1+A_2-W_3/16.
$$

尤其 $A_j=m^2G_{j,MM}+2mrG_{j,MR}+r^2G_{j,RR}$。12 项的有理系数逐项保存在 analysis.json。方差和误差按同帧的带符号总和计算。只有确定性热误差的包络使用系数绝对值。

每隔四个时间格固定整片空间边。Wilson 最近邻作用分解后，给定全部固定面，开条带条件独立。对切面 $c$，距离 $i$ 的左源为 $-F_{c-i-2}$，距离 $j$ 的右源为 $F_{c+j}$。每个支撑都在相应闭条带内。距离三轮换 $(i,j)=(1,2),(2,1)$，距离一也平均两个分法。左右各有自己的条件热浴随机流，仅跨相邻的不同条带乘臂均值。在给定边界的平衡律下，每臂从外场的本条带初态开始，遂有

$$
 E[\overline L\,\overline R\mid\partial]
       =E[L\mid\partial] E[R\mid\partial].
$$

单臂的 12 个保留状态有时间相关性。正当性来自两臂的条件独立和各自的边际平稳性。外层处于平衡时，这项估计没有额外的内臂预热偏差。生产链的有限外层预热仍是统计假设。四个切面偏移量在每一帧全部使用；共用外场引起的相关性通过整链统计计入。此处采用局域分层的原理，降噪倍数在本次 SU(2) 同帧实测。[Lüscher 与 Weisz 原文](https://arxiv.org/abs/hep-lat/0108014)

## 解析对照及与原观测逐项比对

在纯电轴 $\beta_s=0$ 的固定空间格真空，空间边服从乘积 Haar 律。令 $u=I_2(\beta_t)/I_1(\beta_t)$，则 $PM=pM, PR=sR$，$p=u^4,s=u^6$。这里的环都是互异简单环，未配对的 Haar 边使交叉内积为零，两个体积归一平方范数均为 $1/2$。电面差给定初始片的均值为零，故同一源的真空边界值恰为 $v=gM, g=(1-p^2)/2$。冻结的原行精确化为

$$
 \frac{2mgp^2(1-p)-m^2 p(1-p)-r^2s(1-s)-g^2p^3/16}{2}.
$$

在 $u=1/2,4/5$ 分别为 $-0.0009113152943$ 与 $+0.001691525417$，两端的 $W_2,W_3$ 都严格为正。两个有非零混合环成本的可逆双态转移又以全路径枚举与条件乘积逐项复出全部 12 列。最后用原 50 列程序的同一个 SU(2) 场检查四切面平均，12 列最大绝对差 $4.17\,10^{-17}$ 以下。这三种核验均在新链生成前通过，完整有理分数见 preflight.json。

## 独立验收与真空修正

偶数链冷起步、奇数链 Haar 起步，480 个整扫预热，每 6 扫取一帧。两种测法使用同 3072 个外场。以下 ± 为单个整链标准误，只有首行分层估计纳入预定主区间。

| 原量 | 同帧裸均值 ± SE | 分层均值 ± SE | 裸 SE / 分层 SE |
|---|---:|---:|---:|
| $N_1-W_3/16$ | $(-15.753\pm8.892)10^{-5}$ | $(-3.8512\pm0.5799)10^{-5}$ | 15.34 |
| $N_1$ | $(-13.119\pm7.221)10^{-5}$ | $(-3.7808\pm0.5645)10^{-5}$ | 12.79 |
| $W_2$ | $(32.907\pm41.730)10^{-5}$ | $(10.101\pm3.363)10^{-5}$ | 12.41 |
| $W_3$ | $(42.147\pm49.348)10^{-5}$ | $(1.127\pm4.366)10^{-5}$ | 11.30 |

分层主行的冷热起步均值分别为 $-3.97824\,10^{-5}$、$-3.72414\,10^{-5}$。线性配对 $2(B_2-B_3)$ 均值 $+2.05048\,10^{-6}$。成本的对角部分对主行贡献 $-3.52514\,10^{-4}$，混合部分回补 $+3.12656\,10^{-4}$，两者合计 $-3.98582\,10^{-5}$。这说明保留 $MR$ 符号对于负号的量级有决定作用。

在真空 $W_j\ge0$ 来自正转移。在时间圆若 $K_F$ 是两格源插入，则两端迹为 $Z^{-1}\operatorname{Tr}(K_F^*P^j K_F P^{224-j-4})\ge0$。左端的负号来自反射后的时间差。$W_3$ 的实测精度尚不能让分母与零分开；主区间直接逐帧组成未归一差。

预定双侧 Student 总尾 .035，32 个独立整链均值，临界值 2.205025844。沿用同盒旧 .015 的 $S_8<.43$ 事件一次。原柱插入跨度至多 8，热修正是各系数绝对值分别乘 $1024,256,4096$ 的配对、成本、源矩包络，再乘 $.43^{27}+.43^{28}$，共 $2.9196583\,10^{-7}$；浮点工作余量另计 $2.53428\,10^{-11}$。依赖有限预热及 Student 近似，回溯主行和旧谱窗的事件均不加入。[原纯度数据](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/joint515-volume-2026-12-02) · [原柱包络与时间圆](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38367da70b1ad8ff6a751020ef4050e29e74b80e/research/spatial-tail-witness-2026-12-03/math_tools/handoffs/2026-12-03/spatial-tail/README.md)

## 两份空间词上端及分母

设 $S=\mathrm{span}(M,R)$，$G_j=(\langle h_i,P^jh_l\rangle)$，$K=G_0$，$h=4a$。微步条件残差算子 $R_{\mathcal C}$ 为收缩，故 $C^{(h)}\preceq 4G_2$。每个上端数实际界住

$$
 \sup_{x\ne0}\frac{4x^\top G_2x}{x^\top Kx}.
$$

对一个给定目标 $z\ne0$，仅凭这两个词的配对和 Gram 可认证的比例上限满足 $q_{\rm cap}\le\gamma\,\|\Pi_S z\|^2/\|z\|^2$。目标分母是同一 $z$ 的全范数平方。实验中的传播齐次差另用 $W_3=\langle v,P^3v\rangle$。这些上端不限制词空间外的真实响应。

| 各自的回溯计算 | 独立统计口径 | 64 个有理顶点上的最大广义特征值 | 向外认证 |
|---|---|---:|---:|
| $K,G_2$ 的 6 个条目 | $4^3\times224$ 旧 64 链，双侧每尾 $.035/12$，另加同盒 .015 纯度 | 0.0424201386143 | $43/1000$ |
| $K,G_1,G_2,E_0$ 的 12 个条目 | 动态 64 链，静态 $z$ 色 $4^3\times288$ 旧 12 链，各条目每尾 $.035/24$，另加同盒 .015 纯度 | 0.0459258731983 | $23/500$ |

矩形各端先向外取整到 $10^{-12}$，再用有理数在全部顶点检查 $\gamma K-4G_2\succ0$。每组都有单独的名义 95% 工作覆盖，两组共用原时距档和纯度事件。第二组还保留一组可行的有理矩，满足 $\left(\begin{smallmatrix}E_0&G_1\\G_1&G_2\end{smallmatrix}\right)\succeq0$，故单靠该放宽矩形容许两个传播词的残差同时为零。所有均值、整链 SE、临界值、时间圆余量、有理端点及见证保存在 word-caps.json。[六字段原档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/spatial-tail-witness-2026-12-03) · [静态条件预测原档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/spatial-word-gram-2026-12-03)

## 复算

从冻结代码和同一组种子在第二个空目录重建全部 32 条链，逐字节复出 fresh.npz，SHA-256 为 `8ef5f20da2bbaecf299e148a839decef2852eaf4770b8a9b49c25f4f551bea93`。

从解包根目录运行以下命令，需要 Python、NumPy、SciPy，场核对另需 C++17 编译器。前三条均只读归档。Lean 文件检验两个纯电符号、带符号成本恒等式及两份上端的标量比较。独立从种子生成时，在新目录放置相同源码和 design.json，运行 `python3 -B -m scalar.shear_propagated_inner generate --workers 8`；已有结果会受到覆盖保护。

~~~sh
python3 -B -m scalar.shear_propagated_inner controls
python3 -B -m scalar.shear_propagated_inner report
python3 -B -m scalar.shear_word_cap_replay
python3 -B -m scalar.shear_propagated_inner fixture
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/propagated-inner-arms/SignChecks.lean
~~~
