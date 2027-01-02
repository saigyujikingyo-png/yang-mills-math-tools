# CU · 在真实 Wilson 圆柱的熵比较中压低三次项

**PROVED-DRAFT，需独立审查。** 沿用 [CH](CHANNEL.md) 的空间开块、正谱与热迹符号，[W1](RIBBON.md) 的真律薄带矩以及 [圆柱比较](CYLINDER.md) 的保根扭转。这里仅用普通各向同性周期 SU(2)，$\beta\to\infty$。目标是用真律熵产生的负项，抵消三次误差的一部分。以下 $C$ 为可改变的绝对常数。

设 $R=\lfloor\beta^{3/10}\sqrt{\log(e\beta)}\rfloor$，空间各周期至少 $2R$，设
$$
 H=\beta^{3/40}(\log(e\beta))^{-1/8}.
$$
对 $j=2b\ge cH$，任意固定 $c>0$，有
$$
 D_b/V=O_c(H^{-3}),\qquad B=O_c(\beta^{-1}H^{-3}).
$$
若 $j\to\infty,\ j=o(H)$，则 $j^3 D_b/V\to\pi^2/8$。**不覆盖固定物理距离上的总量上界**。此证明与 CH 的逐层大场估计可分别核查。

## CU1 · 保留条件熵

空间块边长 $[R,2R]$，时间周期 $4\le m\le R$，记 $M=mV$。每层树键固定，根时间线除末步外固定为 1。每块末步根时间键为 h，末步各时间键写作 $\exp(\eta_x)h$，$\eta_{\rm root}=0$。各块 h 的合集记作 $\mathbf h$。末步时间面的下一层空间键用 $\operatorname{Ad}_h$ 运输。每个内部面分解为四个指数乘积，其中反向改号，经运输后都在同一实三色空间中。

所有内部余键的主对数乘 $\sqrt\beta$ 记为 x。由 W1、树路径填充与主对数比较，
$$
 \mathbb E\sum_e |x_e|^4\le CMR^2,\qquad
 \mathbb E\|x\|^2\le CMR . \tag{1}
$$
空间余键沿其方向移动有序路径的后缀，时间余键移动根到该点的树路径。都是长度 $O(R)\le\beta^{1/3}$ 的带，末步取相对根值后也是如此。这里和下文所有真律估计均已对 $\mathbf h$ 平均，不要求固定扭转时的矩界。

记 $d=L_{\mathbf h} x$ 为内部面上的线性旋度，$E_{\mathbf h}=\operatorname{im}L_{\mathbf h}$。对一个面，把四条有号、已运输的键依序记为 $x_1,\ldots,x_4$，令 $Q_p(x)=\sum_{i<j}x_i\times x_j$。则内部作用为
$$
 S_{\rm int}=\tfrac12\|d\|^2+\beta^{-1/2}\langle d,Q(x)\rangle+\mathcal E,\qquad
 |\mathcal E|\le C\beta^{-1}\sum_e|x_e|^4 .
$$
这是四元数乘法的三阶 Taylor 式。二次乘积的实部与纯虚的 d 正交，主对数落在半径 $\pi$ 的紧球，故余项在整个积分域有效。

给定 $\mathbf h$，以全实高斯密度正比于 $\exp(-\|L_{\mathbf h}x\|^2/2)$ 为参照，推到 d 就是 $E_{\mathbf h}$ 上的标准高斯 $\gamma_{\mathbf h}$。设
$$
 K=\mathbb E_{\mathbf h}D_{\rm KL}(\mathcal L(d\mid\mathbf h)\Vert\gamma_{\mathbf h}).
$$
主对数 Haar 密度至多 $c_H=(2\pi^2)^{-1}$，跨块损失非负。对全真律作变分恒等式，舍去根相对概率 Haar 的熵和给定根与内场后跨块键的条件熵，得
$$
 \log\mathcal Z_m-\sum_\Lambda\log G_\Lambda(m)
 \le -K-\beta^{-1/2}\mathbb E\langle d,Q(x)\rangle+CMR^2/\beta. \tag{2}
$$
这里 $G_\Lambda(m)$ 为 CH 中无扭转的高斯积分。因横向每个扭转相位 $\alpha$ 的时间行列式为 $2(\cosh(m\omega)-\cos\alpha)$，高斯归一量至多无扭转值。梯度部分仍按时间步抵消。特别地，(2) **没有**把真律的根分布假设为 Haar。以下在条件律上使用高斯输运，再取真实的根平均。

## CU2 · 读取矩阵的奇异值计数

CH 的线性路径给出矩阵 T 使 $x=T d$。它只读同时间层的面，不混合颜色，且与扭转无关。时间变量仅读树上的时间面，而末步树空间键在运输后依然为零。每个标量行的二范数至多 $C\sqrt R$。另有
$$
 \#\{\sigma_i(T)>S\}\le CM/S\quad (S\ge1). \tag{3}
$$
具体地，对空间 i 向余键，将追加的 i 步与其后每一轴的步交换，沿轴 k 的项是 $ik$ 面的前缀和，面坐标在 k 后的轴均为零，输出对这些后续轴重复。时间余键沿树走的 k 向时间面项也如此。每个方向组合是一组互不相交的一维前缀矩阵，输出可能重复 q 份，$q$ 为后续轴的格数乘积。每个一维矩阵长度 $r\le2R$，奇异值降序至多 $Cr/l$，$1\le l\le r$。可将输出分为 $l-1$ 段，各段用段首值替代，得秩至多 $l-1$ 的逼近，分段内余项算子范数至多最大段长，$l=1$ 时用行列和界。重复后单线超过 S 的奇异值数至多 $Cr\sqrt q/S$，块内每层的线数至多 $Cs/(rq)$，s 为块点数。有限个方向相加时分别在阈值 $S/C$ 截断再加秩，得 (3)。限制 T 到 $E_{\mathbf h}$ 上不会增加计数。

在 $E_{\mathbf h}$ 中，记 T 的右奇异值大于 S 的投影为 $P_>$，其余为 $P_\le$，均延拓为面空间上的正交投影。写 $r_*=\operatorname{rank}P_>\le CM/S$，$d_>=P_>d,\ d_\le=P_\le d$。给定 $\mathbf h$ 及 $d_>$，把 $d_\le$ 耦合到其子空间上的标准高斯 g，使
$$
 \mathbb E\|d_\le-g\|^2\le2K,\qquad
 \mathbb E\|d_>\|^2\le C(M/S+K). \tag{4}
$$
第一式用熵链式和 [Riedel，定理 1.2 的标准高斯特例](https://arxiv.org/pdf/1403.2585#page=6)。也可在条件正交坐标中逐坐标用一维单调重排，给定既往坐标再生成下一坐标。标准正态送到目标的增映射 f 满足相对熵等于 $\mathbb E[(f(Z)-Z)^2/2+f'(Z)-1-\log f'(Z)]$，由换元和分部得，先对光滑正密度，近似取极限。条件分位数可测，奇异子空间用投影和坐标序选基即可。第二式对 $\|P_>d\|^2/4$ 用熵变分和标准高斯指数矩。$x_>=Td_>$ 是 x 的左奇异子空间投影，故 $\mathbb E\|x_>\|^2\le CMR$。

## CU3 · 扭转仅改变高斯的局部收缩

令 $\Pi_{\mathbf h}$ 为到 $E_{\mathbf h}$ 的正交投影，$\Pi_1$ 为无扭转版本。以完整一层的空间面和指向下一层的时间面作一组坐标。给定层 t，读本层或相邻层的协方差块，对越过闭合处的一侧运输到同一颜色坐标。每个空间块内有
$$
 \|(\Pi_{\mathbf h})_{t,t+a}^{\rm transported}-(\Pi_1)_{t,t+a}\|_{\rm HS}^2
 \le C s/m^4,\qquad a=0,\pm1. \tag{5}
$$

由 CH4–5 的纵横分解，时间面梯度像由独立时间变量填满，投影与扭转无关。一个空间横向模 $\lambda>0$ 在归一空间旋度方向与同模时间面方向上，扭转颜色相位 $\alpha$ 对应的投影块是
$$
 \frac1m\sum_{\theta=(2\pi k+\alpha)/m,\ 0\le k<m}
 e^{\pm ia\theta}\frac{v(\theta)v(\theta)^*}{\lambda+|e^{i\theta}-1|^2},\qquad
 v(\theta)=(\sqrt\lambda,e^{i\theta}-1)^\top .
$$
相位正负依索引顺序而定。跨闭合处使用扭转运输正是为了使指数步差仍为 $a$，而非 $a\pm m$。未列出的正交方向投影为零。对上式的连续周期被积矩阵 f，直接微分单位向量 $v/|v|$ 给
$$
 \|f''(\theta)\|\le C(1+(\lambda+4\sin^2(\theta/2))^{-1}),\qquad
 \|f''\|_1\le C/\sqrt\lambda .
$$
最后一步用 $\lambda\le12$。傅里叶系数的二次分部界与等距采样只保留 m 的倍数，给扭转与无扭转的差至多 $C/(m^2\sqrt\lambda)$。取平方和，用 CH5 的三维频率计数 $\sum_{\lambda>0}\lambda^{-1}\le Cs$（仅横向模），得 (5)。改变空间正交基不改变这个范数。

考察 $g$ 的一个面坐标与该面内任一已定向、已运输的 $(Tg)_e$ 的协方差三乘三块。无扭转全投影时此矩阵是标量乘单位阵，与颜色叉积的反对称张量收缩为零。以 $P_\le=\Pi_{\mathbf h}-P_>$ 代替后，所有这些局部块相对该标量矩阵的误差平方和至多
$$
 C R(M/m^4+M/S). \tag{6}
$$
这里先按面坐标取 (5) 中相应行的二范数乘以 T 的行范数 $C\sqrt R$，再按所有面求和。一个面只涉及四个键，T 在同一层不混合颜色，闭合处的运输可与 T 的读取交换。减去 $P_>$ 的部分直接用 $\|P_>\|_{\rm HS}^2=r_*$。不逐个键乘上整个 T 的最大奇异值。

## CU4 · 三次项的条件替换

置 $x'=x_>+Tg$。在三次项中先把 d 换成 g，由 (1)、(4) 和面键的有界重数，绝对期望误差至多
$$
 C\sqrt{M/S+K}\sqrt M R .
$$
再在 $Q(x)$ 内将 x 的两个位置依次换成 $x'$。每一次误差都含 $x-x'=T(d_\le-g)$，期望平方范数至多 $2S^2K$。另一因子是有界次重叠的 $|g_p||x_e|$ 或 $|g_p||x'_e|$，其期望平方和至多 $CMR$。对 x 用四阶矩 Cauchy。对 $x'$，给定 $\mathbf h,d_>$ 后 $x_>$ 固定，g 的每坐标方差不超过 1，$Tg$ 的每坐标方差至多 $CR$。因而两次合计误差至多
$$
 C S\sqrt K\sqrt{MR}.
$$
最后在 $\mathbb E[\langle g,Q(x')\rangle\mid\mathbf h,d_>]$ 中，纯一次和纯三次高斯项为零。余项只有一个 $x_>$，其系数正是 CU3 的局部协方差与反对称张量的收缩。由 (6) 与 $x_>$ 的二阶上界，取平均后绝对值至多
$$
 C M R(m^{-2}+S^{-1/2}).
$$
回到 (2)，用负熵吸收含 $\sqrt K$ 的项，得
$$
 \frac{\log\mathcal Z_m-\sum_\Lambda\log G_\Lambda(m)}M
 \le C\left(\frac{R^2+S^2R}{\beta}+
 \frac R{\sqrt\beta}(m^{-2}+S^{-1/2})\right). \tag{7}
$$
全程只把好奇异方向换成标准高斯，未假定带有任意外场的 Wilson 后验满足某种输运常数。

## CU5 · 下界与时长

下界对每块根绕圈限制于半径 $1/\beta$ 的球，比较到根值 1 时固定其余实际时间键不变，仅有限个面受影响。按 CH3 对每条切口键付 $O(\log(e\beta))$，在内部高斯上加边界精度，秩代价 $O(M\log(eR)/R)$。这次不使用 CH3 的 $\rho$。加精度后 x 的每坐标方差至多 $CR$，逐块限制所有余键 $|x_e|\le\sqrt\beta/2$，因 $m\le R$，高斯并合界给每块概率至少一半。此事件中心对称，故三次多项式条件均值严格为零。四次余项条件绝对均值合计至多 $CMR^2/\beta$，Haar 对数损失均值至多 $CMR/\beta$。逐块用 Jensen 得
$$
 \frac{\log\mathcal Z_m-\sum_\Lambda\log G_\Lambda(m)}M
 \ge -C\big(\log(e\beta)/R+R^2/\beta\big).
$$

取 $S=\beta^{1/5}$。由 (7) 及下界，CH5 式 (7) 的两倍周长差可改为
$$
 D_{j/2}=3\sum_\Lambda\sum_{k:\, d(k)\ge2}(d(k)-1)\log\coth(j\omega_k/2)
 +O\left(jV\left[H^{-4}+R/(j^2\sqrt\beta)\right]\right),
 \qquad 4\le j\le R/2 .
$$
其中 $H^2 R/\sqrt\beta=O(\beta^{-1/20}(\log(e\beta))^{1/4})\to0$。故在 $j=o(H)$ 时误差为 $o(V/j^3)$，在 $j\asymp H$ 时误差为 $O(V/H^3)$。用 CH5 的模和极限和正谱单调性即得开篇两条。此处 $j$ 是完整短圆格数，B 仍使用 ETD50 所有读数。四次项、边界项与熵余项都没有给出物理长圆上 $D_b=O(1)$ 的结论。

**复核建议。** 先取不同形状的开块，列树前缀读取矩阵与旋转闭合的线性旋度，逐项验证 $TL_{\mathbf h}=I$，再比较 $\Pi_{\mathbf h}$ 的 0、1 步块和扭转频率公式。最后检查高斯带约束投影后的收缩。CH 的无扭转行列式自检仅覆盖基准部分，不等于此强化的证明认证。

## CU6 · 交给方向压力的统一版本

将面权改成 [W](RIBBON.md) 的方向系数 $u_p\in[1/4,2]$。令
$$
 \delta_\beta=H^{-4}=\beta^{-3/10}\sqrt{\log(e\beta)},\qquad
 j_0\asymp H
$$
为所取短圆尺度，$j_0$ 取偶数。记 $\mathfrak f_m=(mV)^{-1}\log\mathcal Z_m$。则
$$
 \left|\mathfrak f_{j_0}(u)-
 (j_0 V)^{-1}\sum_\Lambda\log G_\Lambda(j_0;u)\right|
 \le C\delta_\beta .\tag{CU8}
$$
这里 G 用 [C3](CYLINDER.md) 的方向权和本稿的 R。证明需注意下列变化。

* 对线性坐标用 $d=\sqrt u\, L_{\mathbf h}x$，读取矩阵右乘对角阵 $1/\sqrt u$，三次项的每个 $Q_p$ 再乘 $\sqrt{u_p}$。不改行范数和奇异值计数的阶，也不产生颜色耦合。条件高斯输运及四次余项依旧适用。
* 时间面梯度像先按权白化，空间键用时间面 W 内积投到横向。由 C3 的分解，每个归一模的两维列仍为 $(\sqrt\lambda,e^{i\theta}-1)$。按空间键模梯度的商空间考虑，Rayleigh 商的分母是 $\inf_v\|A+Gv\|_W^2$，分子是带权空间旋度平方。因此全部非零 $\lambda$ 与各向同性有序本征值逐项在固定倍数内，极小极大原理即证。故 $\sum\lambda^{-1}\le Cs$ 和 CU3 保持。运输仍与各实权交换，零扭转的局部收缩仍是颜色标量。
* 下界使用 C4 的截断，带权高斯的线性坐标方差只差固定倍数。式 (7) 在 $m=j_0$ 的额外项 $R/(j_0^2\sqrt\beta)=o(\delta_\beta)$，故得 (CU8)。

于是在 [R9](RESIDUAL.md) 可将 $\epsilon_\beta$ 换为 $\delta_\beta$。所需原点处的长短圆压力差直接用 CU5 在 $j_0$ 的各向同性结论。对于 $h=L_0/n$，得到指定各向同性点的加性损失上界 $O(n\delta_\beta)$。这只是 R1 夹逼的余项，不能把它当作两个对数费用的差。

[cylinder.py](cylinder.py) 直接从树规范的加权线性旋度作 QR 正交投影，以另一条路径用空间梯度正交补、加权旋度 SVD 和扭转离散频率逐块复原该投影。包括两个方向越过闭合处的相位、各向同性及各向异性。另检验 W2 的条件差分和去掉正性后的失败例子。
