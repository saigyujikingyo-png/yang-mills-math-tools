# 公开成果的适用范围

2027-01-02。核对 [openai/math 的发布历史](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/history.md) 和 [验证说明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/README.md)，固定提交 [a2bbc6f](https://github.com/openai/math/commit/a2bbc6fd79ca59f967fa6599169d1e688ca75185)。12 月 31 日的一组更新包含真空坍缩系列和无外力 Navier–Stokes 系列。在具体障碍处查原文，以下列出实际用到的证明步骤。较早稿件另标。这里只给方法出处，不作数学优先权或外部认证声明。

|原文位置|移到本题的步骤|不能直接迁移的部分|
|---|---|---|
|[真空坍缩 V，为什么一次估计会丢方向](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L6266-L6284)、[第二次作用的代回](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L18919-L18940)|[RT5](RETURN.md) 估 $B_z K_z^k f_z$。先经过补读链，再经过时间边界，保留同一读数上的方向。用两条条件独立链计算内积。|原稿依靠特定光线几何。Wilson 的算子、时间及范数不同。RT5 的慢方向仍需单独估计。|
|[真空坍缩 III，第一高斯混沌的抽取](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/build/main.tex#L13188-L13219)|[FX1](CURRENT.md) 在取绝对值前抽出 $G p_w$ 的一阶投影，用真实观测得分把这笔费用精确放到 s。接着只为 $fA_w$ 构造交换方程。|原稿的三次波源和补偿算子不作用于格点后验。FX1 的等号由本题高斯卷积独立证明。|
|[无外力 Navier–Stokes V，频带阈值](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-V-Returning-profiles-and-control-across-viscosities-December-28-2026/build/main.tex#L1346-L1392)|核查能否以逐带小量付全片代价。这里没有满足原文热流小数据假设的速度场。[LW2](LOW.md) 改以实际传递热迹给尾部计重，带宽随截止增长。|没有使用原稿的流体全局解结论或直接移用其带宽。此项不计一次独立回攻。|
|[9 月，后验副本与条件信息](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Posterior-replicas-and-conditional-information-in-Gaussian-regression-September-27-2026/build/sections/02-replicas.tex#L34-L90)|[SH3](SHELL.md) 固定相同读数和同一中心轨道再取两个副本。只在此后按周期割交换分歧分量。|本题的含噪全片观察不满足无噪投影回归的几何条件。|
|[9 月，Haldane 纯度平方](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/bootstrap.tex#L23-L55)|[AF1](AFFINITY.md) 从相邻纯度比转向实际两片概率，再用单一三倍周长重叠量夹住损失。|一般纯度递推不能替 Wilson 证明低能态计数。|

## 形式化工具

读过 [Lean 目录](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/README.md)、[主定理登记](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/formalization.yaml#L2795-L2796)、[StableAttractors 的定理入口](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/MathematicalPhysics/VacuumCollapse/StableAttractors/GlobalResult.lean#L297-L305) 和 [后验副本的入口](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Probability/PosteriorReplicas/Main.lean#L19-L24)。后者汇集若干具体回归问题的结论，前者指向真空坍缩的全局命题。这些条目不能替代 RT、FX 的有限格验证。此环境未运行 Lean 或 Comparator。建议先形式化 AF1 的离散凸序列夹逼及 FX2 的有限概率交换恒等式。前者只要二阶差分非负和冷端极限，后者先用有限状态与成对细致平衡，完整 SU(2) 积分还需要测度版。

## 访问边界

公开仓库的作者说明将许多结果归于未公开的内部模型。[GPT‑Ada 的物理研究说明](https://openai.com/index/gpt-ada-physics/)及 [Voyager 资格说明](https://help.openai.com/en/articles/20001760-requesting-access-to-voyager-for-your-organization)另列受邀计划。本轮只用公开文章、公开证明源码和本项目资料。没有调用内部模型，也没有向外部研究服务上传本仓库的证明。
