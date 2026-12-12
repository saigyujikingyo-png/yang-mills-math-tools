# 把短圆上端写成一张原方体的乘积检验

本节吸收主控 12 月 12 日第 84 轮工作交流中「同一短圆局部律可同时要求在多段上重现」的构造。解析带上的标量插值沿用该思路及[第 83 轮的一圆不等式](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/ENTROPY.md)。以下独立写出从原方体上的一个正多项式到热迹的证明。新部分是共同二阶或四阶试验、余格安排、按空间分块的精确乘法和粗读数的损失。没有把在研的四维红外结论当成前提。

## 1　几何和结论

本节 $R,t,d$ 均按格步。$T$ 是真实 Wilson 完整转移，也可用连续严格正实核的自伴非负迹类转移。$K_j=(T/\|T\|)^j,\ S(j)=\log\operatorname{Tr}K_j,\ \rho_j=e^{-S(j)}K_j$。写 $E_t=-S'(t)\ge0$，导数取正谱实幂，$H_t=S(t)+tE_t$。设 $q\ge4$ 偶数，$d\ge1$，$t=4qd\le R$，每条等长弧 $4d$ 步，只读内部距两端各 $d$ 的两张整片，间距 $2d=t/(2q)$。

取 $p=2m\ge q$ 为偶数，先假设 $4dp=R$。读 $p$ 条弧，相邻弧顺次正向、反向，整圈取原概率律 $P_R$。反向读时间边时须取逆。第一、第二片可分别改为所读内部段的局部标签 $A,B$，沿弧同向复制。允许按真实条件核生成标签，各段用独立种子，段内一次生成，所需的原场全部在段内。补弧的缩短方法见下节。

取参考概率 $\alpha,\gamma$，整片用连续正密度，有限标签用正概率。记 $Q=\alpha\otimes\gamma$，$P$ 是 $P_R$ 上 $p$ 对标签的**联合律**。定义
$$
 \Lambda_s(P;Q)=\frac1p\log\sup_{\varphi\ge0,\ \|\varphi\|_{L^s(Q)}\le1}
              E_P\prod_{i=1}^p\varphi(A_i,B_i),\qquad s\ge1.             \tag{A}
$$
单一函数用于全部弧。本节选 $s\le q-1$。在另一条同参数的 $t$ 圆上，整片读数记 $X,Y$，并在同一段读同一规则的 $A,B$。记
$$
 \epsilon_t=[I_t(X:Y)-I_t(A:B)]_+ .
$$
只读两张整片时取零。若有经证明的损失上端，可以用其替代，不需要知道短圆最佳试验函数。则
$$
 \boxed{\quad J_R(t)\le S(t),\qquad
 S(t)+\left(1-\frac{1+s}{q}+\frac{s}{p}\right)tE_t
        +\frac{s}{p}\big(S(t)-S(R)\big)
 \ \le\ s\Lambda_s(P;Q)+\epsilon_t .\quad}                            \tag{B}
$$
特别是 $(q,s)=(4,2)$ 只用整圈同一函数的乘积与单段二阶费用，左边至少 $S(t)+tE_t/4$。取 $(8,4)$ 时至少 $S(t)+3tE_t/8$，可以再将二阶留给块间比较。若 $\epsilon_t\le\eta H_t+B_t$ 且 $\eta$ 严格小于相应的 $1/4$ 或 $3/8$，仍可吸收。

**证明。** 先取有界严格正的 $\varphi$。设 $A_z$ 是 $K_{4d}$ 的弧路径上插入 $\varphi(A,B)^z$ 得到的核，含两头半磁权。标签有随机性时先在本弧求此幂的条件平均。$A_0=K_{4d}$。对 $0\le\operatorname{Re} z\le1$ 用
$$
 h(z)=\operatorname{Tr}\left(\rho_t^{1-(1-z)/q-z/p}A_z\right).
$$
公共零空间略去。指数实部至少 $3/4$，谱幂的 Hilbert–Schmidt 尾一致可控，弧核亦有界，故带上可用三线引理。边界用 Schatten 共轭指数，偶次迹展开后对插入取绝对值，得到
$$
 |h(iy)|\le e^{S(t)/q},\qquad
 |h(1+iy)|\le
 \left(e^{S(R)}E_P\prod_i\varphi(A_i,B_i)\right)^{1/p}.
$$
第二条是交替读数的原因。$h(0)=e^{S(t)/q}$，且
$$
 (\log h)'(0)=E_t^{\rm path}\log\varphi
                  -(1/q-1/p)H_t.
$$
可用 $\operatorname{Tr}K_{t/2}<\infty$ 逐谱求导。于是
$$
 E_t^{\rm path}\log\varphi\le
 \frac1p\log E_P\prod_i\varphi+
 \frac{S(R)-S(t)}p+\left(\frac1q-\frac1p\right)tE_t .                  \tag{C}
$$
取 $\varphi=(dP_t^{A,B}/dQ)^{1/s}$，有零值时先加正常数再归一并取极限。短圆期望乘 $s$ 等于 $D(P_t^{A,B}\Vert Q)\ge I_t(A:B)$。在 [83 ENTROPY (2)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/ENTROPY.md) 用 $2q$ 段得 $I_t(X:Y)\ge S(t)+(1-1/q)tE_t$。移项即得 (B)。最后 $S(2R-t)\le S(R)\le S(t)$ 给 $J_R(t)\le S(t)$。这是一条算子和概率不等式，不要求相隔的各弧独立。

## 2　原周期不能整除时

允许 $p=2\lceil R/(8d)\rceil$，$r=4dp-R\ge0$。写 $r=mk+e,\ 0\le e<m$。若 $k+e\le2d$，只改交替两种空接缝中的一种。原每个接缝为 $2d$，第一种 $m$ 处各缩为 $2d-k$，再选其中一处缩至 $2d-k-e$。另一种 $m$ 处不改。所有读数及参考代价不动。此时 (B) 对这个真正的 $R$ 圆仍成立。

令 $B_\varphi$ 为中间 $2d$ 段插入非负 $\varphi$ 的核，$L=B_\varphi K_{2d}B_\varphi^*\succeq0$。上边界取绝对值后原来要估的未归一迹是 $\operatorname{Tr}[(K_{2d}L)^m]$，这里迹作用在整个 $m$ 次幂上。同步缩短第一种接缝后改为
$$
 \operatorname{Tr}\left[(L^{1/2}K_{2d-k}L^{1/2})^m\right].
$$
因 $T/\|T\|$ 是正收缩，夹心算子按半正定序增大，逐本征值比较可知迹不减。不要求矩阵幂保算子序。再只改一处，差为两个半正定算子
$L^{1/2}(K_{2d-k-e}-K_{2d-k})L^{1/2}$ 和 $(L^{1/2}K_{2d-k}L^{1/2})^{m-1}$ 乘积的迹，非负。这恰为 $e^{S(R)}$ 乘原圆乘积期望。长度零处取相同片，$K_0=I$。从一开始只对真 $R$ 圆读数定价。

对 $R$ 换回物理单位，若 $t\sim C\log R$，可取 $t$ 为 $4q$ 的整数倍物理长度，$d=t/(4qa)$ 按格步为整数。每个充分大物理盒固定后，$m$ 固定且趋大盒时无界，$r<8d$，所以 $k<8d/m$，$e<m$。每盒充分细时 $k+e\le2d$，无需假设周期含额外的大因子。若另要用粗核，只在其读锥严格留在段内的情况下使用。这保留了先固定物理盒细化、再扩盒的次序。

## 3　可在空间分块的版本

定义 $\overline\Lambda_s$ 允许各弧独立选择不同非负函数 $\varphi_i$，各自 $L^s(Q)$ 范数至多一。总有 $\Lambda_s\le\overline\Lambda_s$。接缝未缩短且按同一规则交替时相等。事实上对每个弧核用 Schatten $p$ 范数，Hölder 给整圈上端，每个 $p$ 次范数恰由单一函数在原圈交替读取求出。

若空间分成若干组，每组有自己在 $p$ 段上的联合律 $P_j$ 和单对产品参考 $Q_j$，则
$$
 \overline\Lambda_s(\otimes_j P_j;\otimes_j Q_j)
       =\sum_j\overline\Lambda_s(P_j;Q_j).                           \tag{D}
$$
上端对第一组以外的变量条件化。对第一组用定义后，每段的新函数为原函数沿该组取 $s$ 阶平均再开 $s$ 次根。Fubini 保留其余组的范数，依次计算。下端取逐组近最优函数的乘积。此处每个 $P_j$ 内所有时间相关均可保留。

对真实联合律 $P\ll P_*=\otimes P_j$，只在**已经读出的表**上以 Cauchy–Schwarz 付一次偏离代价。取 $(q,s)=(8,4)$ 得
$$
 \boxed{\quad S(t)+\tfrac38 tE_t
 \le \frac{2}{p}\log\left(1+\chi^2(P\Vert P_*)\right)
       +2\sum_j\overline\Lambda_2(P_j;Q_j)+\epsilon_t .\quad}            \tag{E}
$$
原试验函数的平方恰合二阶费用。即使 $P_j$ 就取实际空间边缘，也不能默认第一项小。若能在物理 $t\sim C\log R$ 上把右侧控制为 $R^{\delta+o(1)}$，$\delta<3$，按[第 83 轮 CONE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/CONE.md) 得每支撑相 $\Delta\ge(3-\delta)/C$。目前没有支付四维真实体积族这三笔费用。

## 4　粗表的代价和怎样验收

**一次分箱。** 把 $X,Y$ 的原空间边在树规下分箱，全部箱用乘积 Haar 分解。单弦箱径 $\delta_i$，每根边至多读六面，条件对数振幅至多 $6\beta\delta_i$。把已经给定的其它端片、全部箱和前缀固定，按相同未读原场积分，仍保有这个振幅。对箱内 Haar 条件概率 $Q_i$，任一这样的真实条件律 $P_i$ 满足
$$
 D(P_i\Vert Q_i)
 =\log E_{P_i}\exp[-(\log(dP_i/dQ_i)-E_{P_i}\log(dP_i/dQ_i))]
 \le (6\beta\delta_i)^2/8 ,
$$
由有界变量指数矩界。按链式法则，从 $I(X:Y)$ 先换 $X$ 再换 $Y$。每项条件互信息不超过对应端对箱内 Haar 的平均 KL，故 $\epsilon_t\le \sum_{\rm 两片}(6\beta\delta_i)^2/8$。若先作随机粗化且输出最后一次为已知独立边噪声，先另计真实粗化引起的信息亏损。对粗带再次分箱可把 $6\beta$ 换为该输出核中 $\kappa\beta_{\rm in}$，需保证两带种子不交及未给定当前噪声本身。真实粗化的损失不能用后面的分箱费代替。

**有限表。** 对有穷标签，(A) 等价于对所有非负向量 $f$ 证明一个齐次不等式
$$
 E_P\prod_i f(A_i,B_i)\le e^{pc}\left(\sum_{ab}Q(a,b)f(a,b)^s\right)^{p/s}.
$$
当 $s\nmid p$ 可两侧升到整数次。还有一条不需求出最优函数的比较。令 $H$ 是一圈 $p$ 个有向标签对的经验频率，$\omega_h=P(H=h)$，则
$$
 \max_h \omega_h e^{(p/s)D(h\Vert Q)}
 \le e^{p\Lambda_s}
 \le \sum_h \omega_h e^{(p/s)D(h\Vert Q)} .                            \tag{F}
$$
在每种频率上单独优化即得，最优 $f^s=h/Q$。右式全部使用原圈概率。两端对数除以 $p$ 相差至多 $(|\operatorname{supp} Q|-1)\log(p+1)/p$。该数在空间标签快速增多时不保证小。只做单个试验给 $\Lambda_s$ 的下端。大值有利于淘汰证书，正向需要上端。

## 5　八个有限对照及一个失效例

[复算程序](check.mjs) 取[三维有限群小格](FINITE.md)的 $32$ 状态转移 $T$，$y=3$，$(q,s)=(4,2)$。参考为普通原圈的两张片各自边缘 $\pi$ 的乘积。以下用未除首值的幂 $T^i$，全程长度总和为 $R$，共同标量自动约去。第一种接缝长 $l$，第二种长 $2d$。对一条有向臂，取核
$$
 T^{l/2}\big(T^{2d}\odot f\big)T^d
$$
其中 $\odot$ 为逐项乘法。按顺序正反拼接，Hilbert–Schmidt 范数平方在单段二阶费用下的最大值是以下正算子首值
$$
 \operatorname{diag}\left(\frac{(T^{2d}_{ij})^2}{\pi_i\pi_j}\right) (T^l\otimes T^{2d}) .
$$
上式 $T^{2d}_{ij}$ 表先作矩阵幂再取元。由核的平方求和化到对称夹心，再用相似变换即得。$l$ 为奇数时没有将半整数幂用作概率核。程序对每种 $l$ 在正向量上逐行整数交乘得上端 $z_l$，以 Schatten Hölder 和 $p\ge2$ 得 $e^{p\Lambda_2}\le\prod_{i=1}^m z_{l_i}/Z_R$。

| $R,t$ | 第一组接缝 | $e^{J_R(t)}$ 的上端 | $e^{2\Lambda_2}$ 的试验上端 |
|---|---|---:|---:|
| 32, 16 | 2, 2, 2, 2 | 1.000005403607 | 1.101575401555 |
| 34, 16 | 0, 1, 1, 1, 1 | 1.000005403631 | 1.143643067388 |
| 38, 16 | 0, 2, 2, 2, 2 | 1.000005403636 | 1.126344006413 |
| 40, 16 | 2, 2, 2, 2, 2 | 1.000005403636 | 1.101575401560 |
| 46, 16 | 0, 2, 2, 2, 2, 2 | 1.000005403636 | 1.122177565069 |
| 64, 32 | 4, 4, 4, 4 | 1.000000000015 | 1.003332798142 |
| 68, 32 | 0, 2, 2, 2, 2 | 1.000000000015 | 1.003745983255 |
| 72, 32 | 0, 3, 3, 3, 3 | 1.000000000015 | 1.003697607790 |

含不整除例。$R=32,t=16$ 的真 $J$ 约 $5.40\cdot10^{-6}$，二阶包络只给 $J<0.097$。这个成本确实可能很松。结果是计算方法的核验，未支持用此数代替四维物理估计。

**遗漏整片的反例。** 各段只报常数时 $\Lambda_s=0$。取任意严格正、正定且有两个不同正本征值的转移，$t<R$ 时严格对数凸性给 $J_R(t)>0$。此时 $\epsilon_t$ 不可删。另取对角 $T$，等长布局，只有整圈同一状态非零。直接优化得 $\inf_{\alpha,\gamma}\Lambda_2=S(R/p)-S(R)/p$，因为 $E\prod f=\sum_i\pi_i f(i,i)^p$，极值把 $L^2$ 成本集中在一点，最优边缘正比于 $\pi_i^{1/p}$。故[原式](ORIGINAL.md)的 $n$ 个稀有态各重 $1/n$ 的例子在 $R/p>1$ 时可以有 $\Lambda_2\to0$，而同一原圆的二片 $\chi^2$ 仍趋于无穷。各有限维固定参考正，给转移加足够小的正扰动后由紧性保持差异。用更少的函数也可能丢失信号，两种上端宜并行使用。

[入口](README.md) · [同圆二阶式](ORIGINAL.md) · [扭缝](TWIST.md) · [换带核对](AUDIT83.md)
