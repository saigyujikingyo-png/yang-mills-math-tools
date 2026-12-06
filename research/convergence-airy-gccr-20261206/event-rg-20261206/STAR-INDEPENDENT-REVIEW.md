# STAR1–STAR3 独立代数审查

2026-12-06。对象：项目 `research/convergence-airy-gccr-20261206/RG-STAR-PIVOT.md` 的 STAR1–STAR3。结论：**通过，未发现新的符号、系数、局部满射或常数漏洞。** 本次不审 CB-3B 的组合扩展，不把强耦合证书或高 beta 障碍提升为物理质量间隙结论。

## STAR1：Haar 因子化及符号角色通过

四组 parity 选择规则确实给每张面恰一个被积掉的链接。由于原作用是面项之和，固定所有 retained links 后每个 star 只依赖自己的中心链接，因而其 Haar 积分严格因子化。共选择 V 条链接，即全部 4V 链接的四分之一；六面 star 恰好划分 6V 张面。

若中心链接正向出现在 face word 中，`Tr(UV)/2` 是 U 与 `V^{-1}` 的 quaternion 内积；若反向出现，`Tr(U^{-1}V)/2` 是 U 与 V 的内积。两种情况下 staple 向量均在 S3，没有额外因子 2。normalized Haar 即 S3 normalized surface measure，故

    integral exp(beta U dot v) dU = 2 I1(beta|v|)/(beta|v|).

取零点时连续延拓为 1。中心符号可全部放入 s_i；时间与磁 twist 只进入这些符号，不进入 v_i。

R(-s)=R(s) 保证所有奇 Walsh 系数为零。对每个偶 A，二元 face filling F_A 的 central edge 出现偶数次；每张面没有别的 erased edge，因此其边界只含 retained ordinary columns。空 Walsh 系数只依赖 q 与 beta，不依赖任何 ordinary/temporal/magnetic bit。它们可以进入共同 q 背景，而不能分扇区重新归一化。

## STAR2：marked Bessel–Walsh 常数通过

从 `sum j_(1,n)^(-2)=1/8` 得

    sum_n ||B_n||_w <= beta^2 exp(2w) S_G/4 = rho,
    sum_n ||B_n||_(w,i) <= beta^2 exp(2w) g_i/4.

因 XOR 的 i 位若为 1，则至少一个因子的 i 位为 1，marked product estimate 为

    ||B^k||_(w,i) <= k ||B||_(w,i) ||B||_w^(k-1).

该 k 正好抵消 log series 的 1/k。使用 `r_n<=rho<1`，得 STAR2.1 的分母 `4(1-rho)`；不存在遗漏的 2 或额外 1/k。绝对可和性也允许对 Bessel 零点求和后取 Walsh 系数。

每个原面属于唯一 star，`p_r<=2|a_r|` 于是给每面价格

    (5/2) x / (1-(15/4)x),   x=beta^2 exp(2w).

每条原链接触六张不同的 cellular faces，得到 edge-incidence 的因子 6，即 L=15x/(1-(15/4)x)。一项被多个面重复计价只使上界变大。磁 stack 的 root 可逐面收费，含 N0 N1 张面，因此更小的 prefactor `(N0 N1)L/6` 合法。均匀 q envelope 不需要假定 q 独立。

### beta=18/625 的独立有理核验

使用与主脚本无关的小有理运算：对 z=41/20，前 9 项 Taylor 和加上从第 9 次项开始、比率上界 z/10 的几何尾给出 `exp(z)<39/5`。据此

    x=(39/5)(18/625)^2,
    L=9477/95287 < 1/10,
    root=(16/3)L.

仅用 `exp(10)>sum_(k=0)^16 10^k/k!`，已经得到

    b < 2.4751234687552287e-5 < 1/40000.

这是独立且略松的门槛证书；原稿更紧的 2.40819… 数字由主代理重放现有精确脚本核验。本次足以独立确认显示的 beta 点确实过门槛。

## STAR3：局部满射、rank moment 与 Riccati 链通过

### 六个 staple 符号在固定 q,k,m 下确实能独立指定

对中心链接 e=(x,mu)，每个 transverse direction nu 的正、负 staple，分别选择其 tail 侧边

    (x,nu),   (x-nu,nu).

它们属于 retained links。三个 nu 给出的六条边彼此不同；每条恰出现在该 star 的一张面内。因此六个 ordinary center flips 对六张面符号的线性作用是 identity matrix，加上固定 twist offset 后仍满射。

period=2 时 `x-nu != x`，两条正向链接是独立变量，结论不变。若错误合并这两条正向平行链接，满射会被人为破坏。局部 flips 可改变其他 stars，所以这里只得到单 star 的振幅下界；原稿没有错误升级为总作用下界。

### rank/variance 下界与单系数推论

六个单位 R4 向量的 Gram matrix 满足 `tr G=6, rank G<=4`，故 `tr G^2>=9`。独立符号下

    Var |sum s_i v_i|^2 = 2(tr G^2-6) >= 6.

范围–方差界给 X 的 range 至少 2sqrt(6)。对 A(r)=I2/I1 的 Riccati 式，比较函数 r/(r+4) 在首次接触处的导数差恰为 `5r/(r+4)^2>0`；近零时 A-r/(r+4)>0。因此所用下界及 X=0 的连续延拓都正确。

由此

    Omega >= sqrt(6) beta^2/(6beta+4).

31 个非空偶字符给 `Omega<=62 max_A |Rhat(A)|`。局部 sign surjectivity 同时排除了该大系数因隐含 center 约束而成为物理常数的可能。对充分大的 beta，至少一个原始未合并 interaction 的 p>=1/2、filling area>=2，单项便超过任何 alpha>0,kappa>=0 的 absolute incidence gate。

该结论只封闭未合并的单 star 绝对值预算；跨 star 精确抵消、strong pivots、联合多块积分不在此否证范围。flat aligned 的四组 Walsh 系数也与 `|sum_i s_i|` 的有限立方体展开相容。

## 本轮检查记录

实际执行了一个短的独立 exact Python 检查：96 个 parity face 情形均恰一个 selected edge；16 个 selected stars 的 96 个 side-link/sign rows 均是 identity 行；有理 Taylor/geometric gate 与 `1/40000` 比较通过。没有运行广泛数值采样、旧测试或文献搜索。一般格点结论依赖正文的 periodic parity 与独立正链接论证，而非把有限检查当作连续极限证据。
