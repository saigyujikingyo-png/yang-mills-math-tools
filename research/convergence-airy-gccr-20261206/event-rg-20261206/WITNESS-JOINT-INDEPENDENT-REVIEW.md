# 独立敌对审查：Wilson 双环面锐性 witness 与局部 Gaussian 联合价格

2026-12-06。审查输入：

- `/workspace/scratch/1b8bce5f82c8/event-rg-winding-work/WILSON-DOUBLE-WINDING.md`，重点 §2。
- 项目 `research/convergence-airy-gccr-20261206/event-rg-20261206/RG-JOINT-MOMENT-CERTIFICATE.md`。

结论：**双环面 multivariate witness 的系数与完整推导通过；Gaussian JM1–JM5 及示例通过；JM6 只需补 `d>0` 的除零保护。** Cover 证明建议把一句容易误读的推断改成显式 link-center/cumulant 对称性。没有发现改变锐性系数或 Gaussian 常数的错误。以下为独立推导，不以另一代理的数值结果作证明。

## 1. 对象、归一化与 period-two 链接

在 cellular torus 上把正向链接索引固定为 `(origin,direction)`。当某一周期等于 2 时，原点相邻的两条同方向正链接是不同的 Haar 变量；不能因它们在画图上方向相反便合并为一条链接和它的逆。

令 `S` 为 `x0=x1=0` 的完整 23 环面，`R` 为 `x1=x3=0` 的完整 02 环面。它们只共享正向 x2 primitive circle `C`，其中有 `N2` 条独立链接。设 `A=N2 N3`、`B=N0 N2`、`w_p=chi(U_p)/2`，`chi=chi_(1/2)` 是未除维数的 fundamental character。所有 Haar 测度归一化为 1。

## 2. 单环面的条件积分：4^{-F} 归一化正确

Schur 正交性给出

    integral chi(A U) chi(U^{-1} B) dU = chi(AB)/2.

因此合并两个归一化 face characters 时，

    integral w(AU) w(U^{-1}B) dU = w(AB)/4.

这里每增加一张面产生 `1/4`，不是 `1/2`。沿切开 C 后的 cylinder 的 dual tree 合并，或作带固定 C 的 maximal-tree gauge integration，可把 F 张面化为一张 commutator face，留下一个 Haar handle 变量 K。固定 C 的全部链接也不妨碍该操作：先以只依赖固定边界数据的 gauge 变换把 C 上的树段化为 I，剩余一条链接承载 H_C；其余变量的乘积 Haar 不变，没有 gauge-volume 因子。

最后一张面的积分为

    integral chi(H K H^{-1} K^{-1})/2 dK = chi(H)^2/4.

其证明为 `integral K H^{-1} K^{-1} dK = chi(H^{-1}) I/2`，再取 trace；SU(2) 中 `chi(H^{-1})=chi(H)`。合并 F-1 次与此式组合得到

    integral_(edges(sheet) minus C) product_p w_p = 4^{-F} chi(H_C)^2.

故原稿关于 S、R 两式均正确。它们的 off-C 链接集合条件独立；H_C 作为若干独立 Haar 链接的有序乘积仍为 Haar，不受 N2=2 影响。

## 3. full moment 和 cumulant：没有隐藏的 moment partitions

表示分解 `chi_(1/2)^2=chi_0+chi_1` 与 character 正交性给出

    integral chi^2 = 1,
    integral chi^4 = 2.

所以

    E product_S w = 4^{-A},
    E product_R w = 4^{-B},
    E product_(S union R) w = 2*4^{-(A+B)}.

关键审查是 cumulant 是否还有别的 partition 项。答案是否：

1. 任意矩中的 face subset 在某条链接上出现奇数次，其矩就被该链接 `U_e -> -U_e` 对称性杀掉。
2. 在每个 sheet 上，删除共享 C 所对应的 dual 邻接后，余下 face dual graph 是连通的 cylinder。每条非 C 链接只邻接该 sheet 内两张不同的面。
3. 因而中心闭合迫使所选面在每个 cylinder 上取同一个二元值：该 sheet 全取或全不取。
4. S、R 本身均闭合。因此 `S union R` 内的中心闭合 subsets 精确只有 `empty,S,R,S union R`。

在 cumulant 的 set-partition 公式中，blocks 非空，故除了整个 union 一个 block 外，只剩 partition `{S,R}`，系数为 -1。于是

    kappa(w_p : p in S union R)
       = 2*4^{-(A+B)} - 4^{-A}4^{-B}
       = 4^{-(A+B)}.

这一步没有借助“所有闭合集合的矩一定不零”的反向推断；这里只用 center parity 消去其余集合，再精确算余下三个矩。

## 4. double-time cover：变量合并并未漏掉重连

每个 base face 有独立变量 g_p，两个 cover preimages 都使用同一个 g_p。对 squarefree 单项式 `M=product g_p` 求系数，相当于对每个 base face 恰选一个 cover preimage，再对全部选择求和；不能把两个 preimages 当成独立变量，也不能忽略这项选择之和。

在 cover 中记两条共享环为 C0 和 C1，分别位于时间 0 和 N0。

- S 的非 C 链接闭合强迫其所有面在同一时间层。无论选 C0 还是 C1，它是完整空间环面，边界都是 0。
- R 的非 C 链接闭合强迫其所有面形成两个时间长度 N0 的 cylinder 中的一个。每个 cylinder 的边界都是 `C0+C1`，不为 0。
- S 不提供任何奇边界去抵消 R。故不存在满足全部链接偶奇约束的 squarefree lift assignment。

**推荐的文字补强**：full moment 为零本身一般不能推出 cumulant 为零。这里正确的理由更强：每个 assignment 都有一条总出现次数为奇数的链接。对该链接作中心翻转，联合分布不变，而 cumulant 的多线性使整个 cumulant 反号，因此它为零。等价地，任意 set partition 都至少含一个在某条链接上为奇数的 block，其 moment product 为零。

这个论证也覆盖可能的跨 sheet 重连：在所有非共享链接上，选择已被 cylinder 的连通性完全锁定，剩余 C0/C1 的边界无法补偿。

## 5. 曲率系数与锐性范围

磁 t23 在 S 上奇、在 R 上偶，所以其对 union 的累积量符号是负。squarefree multivariate coefficient 中没有额外 factorial：n! 个 ordered tuples 与 log 级数的 1/n! 恰好相消。

故

    [M] F_N = 2*4^{-(A+B)},
    [M] F_(2N)(pi* g) = 0,
    [M] [2 F_N - F_(2N)(pi* g)] = 4^{1-A-B} > 0.

当 N2=2 时 B=2N0，精确实现阶数 `A+2N0`。最小 `(N0,N1,N2,N3)=(2,2,2,2)` 的值为 `1/16384`。这证明 multivariate 下该阶数不能普遍提高；**没有证明 isotropic diagonal 上该阶的所有单项式和不发生抵消**。

也核对了退化周期 N2=1：同机制给 B=N0、非零阶数 `A+N0`，因此不得删去原定理的 cellular period≥2 条件。Z2 gauge 对同一特定 witness 的 `chi^2=1` 导致该 cumulant 为零；这不排除其他 Abelian 聚合物达到同一总体阶数。

## 6. Gaussian joint-moment certificate 独立审查

### JM1 -> JM2 与 min(1,.)：通过

对 `S` 先使用指数 Markov 给 uncapped product。要逐项截断到 1，令

    T={b in S: c_b-t H_b<0}.

由于 `all S bad` 蕴含 `all T bad`，对 T 使用同一联合矩假设即可得到恰好 `product_S min(1,exp(c_b-tH_b))`。不能只对整个 S 的乘积最后截断；原稿给出的 subset 论证是正确的。它依赖 JM1 对所有有限子集成立，而不依赖独立性。

### Gaussian overlap 常数：通过

令 `G_S=sum L_b*L_b`，`A=C^(1/2)G_SC^(1/2)`。即使 C 与 G_S 不交换，也有

    0<=A<=nu K I,
    Tr A=Tr(CG_S)<=K Tr G_S<=K sum_S d_b.

取 `t=s/(2nu K)` 后，`2t lambda(A)<=s<1`，故 Gaussian 二次矩生成函数有限。

    log E exp(t Y*G_SY) = -1/2 Tr log(I-2tA)
                        <= [-log(1-s)/(2nu)] sum_S d_b.

使用的是凸函数 `-log(1-x)` 在 `[0,s]` 上位于端点弦线下方的方向，原稿方向正确。奇异 C 可直接在其像空间上计算；没有额外 ambient-dimension 因子。条件环境 ξ 下的同一常数估计也可直接平均，允许 conditional Gaussian mixtures。

`s=1/2` 给出的 `2^{d_b/(2nu)} exp[-H_b/(4nu K)]` 正确；重用同一 Gaussian 坐标必须支付 overlap nu，原稿已清楚保留该代价。

### JM6：补一个小范围条件

优化 `s=1-dK/H` 及含 `H/(dK)` 的显示公式应明写 `d>0`、`H>dK`。若 `d=0`，正算子 trace 为零迫使所有 L_b=0；当 H>0 时 bad 事件为空，直接给 r=0。这是除零边界的文字保护，不改变正文在 d=3 示例中的任何值。

### 示例 incidence 与目标：通过

代入 K=1、nu=2、d<=3、H>=160 和 footprint<=6：

    good incidence <= (6/250)e^2,
    bad incidence <=12*2^{3/4}e^{-20}e^{12}
                  =12*2^{3/4}e^{-8}.

原稿使用 `e^2<8`、`2^{3/4}<2`、`e^8>2500` 得上界 0.2016<1/4，正确。`N0N1 alpha/4=8` 与 A=16 给 `8e^{-16}<1/40000` 也正确。其结论仍是明确假设下的有限靶值证书，不是已获得 Wilson RG 数据。

## 7. 独立精确检查与文件

本轮另写并实际运行 `audit_new_lemmas_checks.py`，结果 `AUDIT-NEW-LEMMAS-CHECKS.json`。使用与原作者枚举不同的 affine GF(2) rank 方法检查 squarefree cover lifting：列为每对 preimage 边界的差，右端为全部第零 lift 边界。各例 augmented rank 都严格增加 1，因而无解。

| periods | A | B | base closed subsets | cover rank / augmented rank |
|---|---:|---:|---:|---:|
| (2,2,2,2) | 4 | 4 | 4 | 6 / 7 |
| (3,2,2,3) | 6 | 6 | 4 | 10 / 11 |
| (2,2,3,2) | 6 | 6 | 4 | 10 / 11 |
| (4,2,2,4) | 8 | 8 | 4 | 14 / 15 |
| (2,2,1,2), 退化控制 | 2 | 2 | 4 | 2 / 3 |

同时以 unit-quaternion 24-cell 的精确有理点检验 S3 至四次全部矩、576 对 fundamental character convolution、24 个单面条件 commutator 积分，及 `integral chi^2=1, integral chi^4=2`。24-cell 对这些次数是精确 cubature；没有用随机样本或浮点积分。一般 cylinder reduction 与任意周期的证明是上文解析论证，不由有限检查替代。

本轮未修改 repo，未跑旧 CB-2 测试，未对外发布，也未把有限形式级数结果提升为弱耦合或物理质量间隙结论。
