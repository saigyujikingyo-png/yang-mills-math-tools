# ETD28B｜取向 Gram 数据、真实有符号源与薄带扭转容量

2026-12-08。起点为 ETD27 `09a6e00cb4e0a00bf80f17fb86662e703b468a88`。工作中检测到另一研究线已经发布 ETD28 `81ca4851a5bf88ea1d340314e6699fdade6c9683`，因此保留该提交及其证明原文，将本组命名为 ETD28B 配套审计与扩展。

**结论：** 全横截面薄带积分后，旧的短绕路拓扑检测证明不能直接沿用；真实测度中的统计检测器是否仍存在，尚未判定。新的确定性反例、真实核比较和源空间判据进一步说明：后续需要控制真实条件奇通道的有符号传播，并保留取向、边界 holonomy、源权重及偶通道的慢模。

本组完成 **5 个真实 ETD 回攻循环**，未达到此前约定的 20 个。审计、数值复算、来源刷新及发表不计循环。所有有限公式为 **PROVED-DRAFT**，内部交叉复核与精确有限检验分别记录；物理质量间隙仍为 **OPEN**。

## 数学成果与边界

| 成果 | 已证明的有限结论 | 尚未得到的结论 |
|---|---|---|
| 轨道后验审计 | `F=s product xi=E_mu[s|I]`；最优原测度检测误差 `(1-E_ev|F|)/2`；非因子化源用完整核的特征投影修复 | 真实 Wilson 轨道中的统计检测率、占有率 |
| 全带擦除 | 相反扭转存在同一保留轨道、局部亏损 `O(w^-2)` 的连续补全；与并行 ETD28 R1 重叠，明确保留来源 | 这些补全的实际概率和积分质量比 |
| 积分后交换 | 平坦原副本的 Gram 失配均为零，合法外部 staple 路径交换仍使积分因子强烈衰减；给出相对混合 Gram 上界 | 经规范对齐的真实联合连通图衰减 |
| 取向补全 | SO(4) 边界轨道在秩四时需要四体行列式；相同 Gram 可有相反四路径 Wilson 回路 | 取向信息的真实多带有符号抵消 |
| 真实扭转核 | 相反连续旋转给出真实条件期望夹逼；标量角度绝对值证书的最优成本至少 `2 beta M/w` | 有符号热期望在物理尺度上的均匀界 |
| 完整源空间 | 有限源基的判据是 `-qG <= H <= qG`，必须包含非对角干涉项 | 完整物理允许源的统一界及谱匹配 |

## 新的真实积分核接口

在冻结实际外部后的原始薄带上，写

\[
 S(u)=\sum_e\gamma_eu_v^{\mathsf T}O_eu_w,
 \qquad O_e\in SO(4).
\]

取与积分变量无关的正交复结构 `J_v`，用两种相反 Haar 保持旋转翻转上端边界。若

\[
 M_e=(\cos\Delta\theta-1)O_e+
 \sin\theta_v\sin\theta_w(O_eJ_w-J_vO_e)J_w,
\]

则有真实条件测度下的双边不等式

\[
 \mathbb E_{A,B}\sum_e\gamma_eu_v^{\mathsf T}M_eu_w
 \le\log\frac{K(A,-B)}{K(A,B)}
 \le-\mathbb E_{A,-B}\sum_e\gamma_eu_v^{\mathsf T}M_eu_w.
\]

若逐项取绝对值，其证书代价受精确容量 `Cap=beta M/w` 阻碍；在 `w=O(beta log M)` 下至少为 `Omega(M/log M)`。这**不是**真实对数核比的下界。它指出需要利用上式保留下来的热期望抵消，或寻找超出该标量角度族的比较。

## 与并行 ETD28 的接合

并行作者的条件奇通道谱界为

\[
 \|T_i\|^2\le1-\gamma_i\delta_i/8,\qquad
 |b|\le\mathbb E_{\rm actual}
 \exp[-\tfrac1{16}\sum_i\gamma_i\delta_i].
\]

此处 `gamma_i` 是**实际偶通道**两步核的中心化谱隙，`delta_i` 是**实际奇通道**两步核的平均绝对质量亏损。该辅助谱隙并未被预先假定正且均匀；稀有慢模必须付费。源变化后，实际条件边缘及算子须相应重算。完整审计、源范围和有限重构见配套文件。

主攻缺口保留为 **P1-ACTUAL-ODD-PARITY-FRUSTRATION**，并增加源与取向的配套缺口 **P1-ORIENTED-QUOTIENT-SIGNED-SOURCE**。ETD27 的 `P1-SIGNED-GRAM-MULTIBAND-OCCUPATION` 仍为开放的条件路线；目前不能声称真实统计检测器已迫使其无条件退出。

## 交付入口

- [完整数学包与逐项证明](etd28b-oriented-quotient-20261208/README.md)
- [真实循环台账](etd28b-oriented-quotient-20261208/EVENT-LEDGER.json)
- [实际代码复算、环境及哈希](etd28b-oriented-quotient-20261208/REPLAY.json)
- [并行 ETD28 来源与整合审计](etd28b-oriented-quotient-20261208/CONCURRENT-ETD28-RECONCILIATION.md)
- [原始文献、SciSpace 发现及三实验室范围刷新](etd28b-oriented-quotient-20261208/PUBLIC-SOURCE-GUIDE.md)

没有独立外部模型验证、Lean 内核验证或完整相互作用 Wilson Gibbs 抽样。本组未改变已发布 main 证书内容，也未把任何有限诊断提升为连续极限或物理质量间隙证明。
