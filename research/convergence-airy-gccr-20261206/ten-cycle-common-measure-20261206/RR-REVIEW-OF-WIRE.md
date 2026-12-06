# WS1–WS3 独立数学与接受判据审查

日期：2026-12-06。审查者：独立 RR workstream；项目基线
`15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9`。

**结论：有限 Wilson 条件定理与两个延拓反控通过；未发现推翻主体结论的错误。**
下列归一化和 physical-variable 约定必须显式保留。本审查不计作第四轮 ETD，
不表示实际 Wilson 连续极限 screening gate 已完成。

## 1. 实际审查范围

逐段阅读：

- `WS1-SEWN-HAAR-OBSTRUCTION.md`；
- `WS2-ACTUAL-WILSON-MULTIHIT.md`；
- `WS3-COHERENT-BUDGET-AND-NORMALIZATION.md`；
- `verify_wire_screening.py` 的全部接受逻辑；
- `SOURCE-LEDGER.md` 的读取范围说明；
- 对照基线 `ETD07-FIVE-TRIGGERS.md` 的 RW1、RW2、MT1：
  特别是 $W=MT^{N_2-1}M$、$w_0=0$ 筛选、实际背景混合和 odd/even 归一化。

本审查没有重新打开 WS 外部数学来源，故不登记新的 source-proof audit。
核心 SU(2) 条件均值和字符公式均能由 WS 中显示的直接推导核查。

## 2. WS1：通过的结构反例

$W_m$ 是两个 rank-one 正算子与正 constant kernel 之和，故 PSD；
正 constant 项确保逐点严格正。$\phi_m$ 是类函数，双中心翻转交换两个
rank-one 项。Beta 分布或 Catalan Haar 矩均给出
$\int x\phi_m=m/(m+3)$。因此

$$
\frac{\langle x,W_mx\rangle}{\langle1,W_m1\rangle}
=\frac{[m/(m+3)]^2}{1+1/m}\longrightarrow1.
$$

该反例的范围限定正确：它排除仅从正核、PSD、共轭对称和中心交换推出
统一 Haar attenuation；没有声称该 $W_m$ 是真实 Wilson exterior。

## 3. WS2：确实是同一外部律下的有限 Wilson 结果

### 3.1 它控制的是 q，而非 sewn-wire probability

恢复 $W$ 的原始外部链接积分后，分母
$Z_W=\langle1,W1\rangle$ 正好归一化这一个 **marked slab 被移除的**
Wilson 外部正测度。于是

$$
q_\omega=\mathbb E_{\nu_W}[f_\omega(A)f_\omega(B)].
$$

这一步合法，但 $q_\omega$ 不是完整 sewn wire 概率。后者还要乘
$c_\omega$ 并除以 $\sum c_\eta q_\eta$。WS3 已明确拆开两种
归一化，不能在汇总中把 WS2 写成实际 odd/even 比值的直接收缩。

### 3.2 单链接条件密度与选择条件

在四个方向 period 均至少为 2 的原 Wilson 链接变量中，一张基本面不会
两次包含同一个 positive link variable。给定其余全部原始链接与扭转位，
每个 incident plaquette 对选中链接的四元数坐标是线性的；至多六个
staples，每个向量模至多 $\beta$，故 $|h_e|\le6\beta$。

移除 marked kinetic slab 只会删去项。边界磁因子恢复后仍是 Wilson
面权重，不会引入更高的单链接次数。此论证针对**原始链接**；若换成
已经产生多圈相互作用的粗有效 action，就必须重新证明条件密度，不能
直接重复 WS2.1。

所选链接不共享任何外部基本面，确实使它们在固定其余链接后独立。
条件 field $h_e$ 此时只依赖未选变量。多线性源在条件均值处求值，
再抽出所有均值的模，是精确恒等操作。

### 3.3 A/B 副本与重复次数

这里要求 $N_2\ge2$。marked slab 两边的 $A$、$B$ 属于不同
物理切片；相同横向 edge 的 A/B 副本是两个不同物理变量。若某一
wire edge 使用一次，那么 $f(A)f(B)$ 在这两个副本各一次，分别线性。

若一个**同一物理变量**在完整 source 中使用两次，即使一次正向一次
反向，也不能计入 $M_1$。若 A/B 的两个不同副本共享剩余 exterior
plaquette，conflict graph 仍禁止同时选它们。每个链接最多与
$6\cdot3=18$ 个变量冲突，19-color/greedy independent-set 价格正确。

### 3.4 S3 常数与 U1 边界

分部积分给 $h\mathbb E(1-x^2)=3r_4(h)$，加上方差非负即得显示的
二次根上界。证明与常数无误。将 sphere 维数改成 2 会得到相同种类的
U(1) perimeter attenuation；WS2 正确拒绝把它直接称为禁闭/质量间隙机制。

## 4. WS3：两种延拓障碍和合法修复通过

- $F=(3x-x^3)/2$ 的单调性给 $|F|\le1$，且
  $\mathbb E_h(F-x)>0$ 对全部 $h>0$ 成立。由一个明确 bounded odd
  polynomial 就能否定“中心奇性足以继承 fundamental multiplier”。
- normalized character 恒等式
  $F=\tfrac54t_{1/2}-\tfrac14t_{3/2}$ 正确。
- 角色积分中的维数 $d_j$ 没有漏掉：积分
  $\chi_j e^{hx}$ 等于 $2d_j I_{d_j}(h)/h$，除以
  $d_j Z(h)$ 后才得到 $r_j=I_{d_j}/I_1$。
- tensor trace-norm 预算 (WS3.5) 保留所有 exterior 相关性。它给上界，
  不是一个已证小于 1 的 physical screening factor。
- $c_{even}=c_{odd}=N$、$q_{even}=q_{odd}=\varepsilon$ 的正和反控
  确实说明逐项绝对小量与 empty-wire 下界不足以控制 odd/even 比。
- 非负 transport 预算 (WS3.8) 求和后给 $A_-\le\theta A_+$，逻辑正确；
  文件也正确把该预算本身标为未付接口。

## 5. 必须显式保留的两项约定

已向 WS 作者反馈，作者已修改；本审查随后复读修订段，确认以下两项均已直接列出：

1. 定义 $\Omega_0=\{\omega:w_0(\omega)=0\}$，sewn probability 的
   denominator 也对 $\Omega_0$ 求和。否则可能误读为忽略 neutral
   temporal projection 的全集。
2. 若混合静态背景 $\xi$，令 $Z_\xi=\langle1,W_\xi1\rangle$，
   则实际和为
   $$
   A_\pm=\sum_\xi v_\xi Z_\xi
      \sum_{\omega\in\Omega_0,\,(-1)^{w_3}=\pm1}
           c_{\omega,\xi}q_{\omega,\xi}.
   $$
   若规范下 $c$ 不依赖 $\xi$ 可简写，但 $Z_\xi$ 不可丢。
   仅用裸 $v_\xi$ 平均 normalized q 会换掉共同律。

修订正文已显式包含完整 joint sewn law 的 $\pi_\xi Z_\xi$ 权重与
A/B physical-variable 约定。脚本文件名和 LaTeX `\mathrm{even/odd}`
的小型排版修正亦已落地。上述必要显式化没有改变有限定理的结论。

## 6. 独立执行与接受判据

把 verifier 复制到 RR scratch 后独立运行，未改写 WS 的输出目录。
运行结果 `ALL_EXACT_CHECKS_PASS`。审查副本 SHA-256：

`353bcef11d372378e7dce2d318f88c41766d791f8ffeaf00b8f913179ac30f13`。

审查了以下接受环节：

- Haar moments 使用精确 Catalan/$4^k$ 有理数。
- Bessel 正级数尾从第一遗漏项开始，用其后单调下降的 ratio 作 geometric
  majorant；没有 off-by-one 漏项。
- 平方根区间用整数平方根，R4 的下端 enclosure 方向正确；将 Bessel
  ratio 的上端压在它下面确实证出所需上界。
- bounded odd source 的区间与均值比较是 Fraction 接受；显示浮点不参与
  判定。在 $h=3$ 的更新验证还严格给出
  $R_4(3)<5/8<2/3<\mathbb E_3F$。
- 周期为 2 的正方向链接保留为不同变量，三个四维几何的 incident-face
  和冲突图计数均通过。
- 最后一项精确检查 odd/even 比与 odd probability 的区别。

这些执行结果验证有限控制与反例；一般有限 Wilson 条件定理依赖正文
推导，连续极限与物理间隙仍未由脚本证明。
