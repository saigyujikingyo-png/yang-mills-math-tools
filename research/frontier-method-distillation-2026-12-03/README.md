# Frontier mathematical research method distillation / 前沿科研方法蒸馏

冻结日期：2026-12-03。独立研究分支；不修改质量间隙主证明或原有验收记录。

## 目标与证据边界

从公开的 OpenAI、Anthropic 内部研究模型产出的数学与邻近科学成果提取可迁移的方法、工具组合、失败经验和科研组织机制。不是复制模型参数、神经注意力权重或未公开思维链。公开过程记录、事后回顾、论文和机器核验证书分别保存；不得由其中之一推断完整内部过程。

既有基线：[frontier-math-2026-12-02](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/frontier-math-2026-12-02)。原索引和校验回执不在此重复下载。新增索引用于逐篇、逐家族的分析覆盖账本；每个条目须明确是已索引、初读、方法抽取、局部推导核验还是完整独立复核，不可将索引覆盖写成证明核验覆盖。

## 固定上游

OpenAI/math commit `3344da59991ed94f9ba711217b29c1d760badfa6` (2026-11-25 UTC):
- [CONTENTS.md](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/CONTENTS.md), 730 稿件 / 375 家族
- [overview.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/overview.tex)
- [formalization catalogue](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/formalization.yaml)
- [history](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/history.md) — 记录撤回及修订
- [reasoning summaries](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces)
- [August reasoning walkthroughs](https://cdn.openai.com/pdf/reasoning-walkthroughs.pdf)
- [Navier–Stokes](https://openai.com/index/navier-stokes-solution/), [Yang–Mills and other October results](https://openai.com/index/building-scientific-understanding-with-academic-communities/), [YM assessment and independent verification](https://github.com/yang-mills-group/YM)

Anthropic public process sources:
- [Riemann zeta](https://www.anthropic.com/research/riemann-zeta), [95-page retrospective](https://assets.claude.com/d7f3ecf1d01392d887f8bc974ca187e2a121b1ed.pdf), [116-page annotated working records](https://assets.claude.com/8a0d1add3c637b858a9a181e98c40e9548c3f44f.pdf).
- [FLT formalization](https://www.anthropic.com/research/formalizing-fermats-last-theorem)
- [Fable 5.2 follow-up and collaborative formalization](https://www.anthropic.com/claude-fable-and-mythos-5-2)
- [Black hole research](https://www.anthropic.com/research/claude-black-hole-physics), [Hawking–Page](https://hexagonmath.org/2611.00175v1), [modular bootstrap](https://hexagonmath.org/2611.00174v1)
- [Provable inference](https://www.anthropic.com/research/provable-inference), [Claude-shaped science](https://www.anthropic.com/research/claude-shaped-science).

## 方法卡的必备字段

来源固定版本与精确位置；原问题及量词；实际新结论；数学对象和工具；失败路线和识别信号；改变表示或证明方向的机制；成功条件和不适用范围；可迁移到 Yang–Mills 的具体新命题；反例/检验方法；证据等级及审阅状态。

## 首要目标

当前 Yang–Mills 主线需要真实各向同性 Wilson 族的统一晚态物理损失。优先分析全谱覆盖、非微扰重整化、谱隙、传递矩阵、局部可测观测族、最弱方向、带符号比较、归一误差、解析递推的具体证明。领域标签只决定阅读优先级，不排除其他数学领域。

首批方法分析见 METHOD-CARDS.md；候选数学接口见 YM-TRANSFER.md；全量家族与稿件索引见 openai-families.tsv 和 openai-manuscripts.tsv（如果后续提交成功）。没有声称所有成果已经逐篇独立审阅，也没有证明新 Wilson 质量间隙。

## 2026-12-04 工具融合

[Codex 交接入口](fusion-1204/README.md)：四轴纯度自举、多个切向方向的精确 Jacobian 证书、条件化物理逆成本。保留独立分支及既有方法卡；未声称真实 Wilson 统一种子或晚态响应已得到。

## 01:06 后续融合

[最新交接](fusion-0106/README.md)：公开证据确认 Codex 复算上一轮 Q4/几何工具及改进定价；新增单交错种子、中心通量配对选择器、直接条件桥算子。8,527 项精确检查，物理种子仍待求。

## Ramanujan-style bundle 2026-12-04

[四项新工具及交接](ramanujan-bundle-1204/README.md)：扭曲迹真空支配与有界符号、正缝合单种子协议、同源 pinned Krylov 分母上界、物理管条件创新与热圆根范数传递。69,654 项精确有限检查；真实物理种子与统一晚态界仍开放。

## 02:14 Ramanujan Monte Carlo × 数学能力蒸馏

[研究总入口](ramanujan-mc-0214/README.md)：参考盒缺损 RG 传递、正多项式 Pfaffian 张量、受限谱层校正、条件分块交互阶数；新增 M18–M22 方法胶囊、八个独立任务合同、6,946 个精确有限检查。无实际子智能体启动、Wilson 生产链或 Lean 重放；统一物理种子与晚态界仍未证明。

## 原 Wilson 动力学直接攻击（12-04）

[研究入口](dynamics-perimeter-bernstein-1204/README.md)：全裸耦合下独立边周长传播抑制、低能 raw 字典盲区与相对共同主路径、加权 Bernstein/Bochner 原得分预算、真实低能态逐边导数界。10,209 项精确有限检查，未付真实统一集体强制性/质量隙，保留最新固定格点阳性事件。

## 03:15 集体非微扰动力学强攻

[COL-01–03](collective-dynamics-0315/README.md)：真 Wilson 单臂时间条件比较（有利 e^-2β 指数）、无次数限制的集体 Fisher/协变散度定价、几何均值取消与任意多边的 ℓ² 旋转物理差分。接入 Codex 03:05 三路 Sol 回件；18,071 项精确有限检查，统一集体源覆盖与物理隙仍开放。

## 12-04 整颜色非微扰时间柱（COL-04–07）

[研究入口](column-dynamics-1204/README.md)：真实 Wilson 同色一维链、任意阶目标的时间相关张量化、两片 SU(2) 对数凹多项式价格、相对边界遗忘与同源完整桥颜色扫描。接入 third-shear-gate 和 03:46 same-bridge；2,149 项精确有限检查，24 个非平稳近似核反例。未付统一空间集体恢复及真实物理谱。

## 04:23 长任务：强场柱与低能态集体约束 COL-08–11

[研究入口](strong-field-collective-0423/README.md)：有质量 Gaussian 扫描减速反例；Wilson 强场柱恒定 5/9 价格；全低能带加权空间/时间缺损 O(1/β) 与异常柱密度；整个低能带内的非线性裸环盲区。5,036 有理控制，9 条实际小盒热浴诊断链（首轮超时保留完成链），未获统一低能态集体创新或连续谱隙。已接入 Codex 04:13 端域修补与 04:23 三列表厚桥。

## 12:11 Chat 侧接续研究 COL-15–17

[研究入口](weighted-chord-1211/README.md)：任意外场相邻双片条件价格从 β^-2 改善至最佳渐近幂 β^-1（有理常数83）；原双片中央边际的一维对数凹拒绝采样（49,152 对独立测试读数）；同源正热迹双外弧相对真空抽取及物理粗步比率诊断。31,786 项精确有限检查。无新的四维 Wilson 生产链、严格连续采样证书、统一物理创新或质量隙。Chat 独立归档，Codex 当前未假定运行。

## 13:15 前沿大范围复查 + COL-18–20

[研究入口](frontier-refresh-1315/README.md)：M23–29 公共证明技术蒸馏、原 Wilson 粗路径保乘积纤维更新/软态纤维方差、7/13/19 阶正有理 Haar 求积、带显式状态数预算的全迹晚时衰减。548,123 项有限检查及 105 项独立对称矩检查。未获得真实统一纤维强制性、全迹比率、生产链或完整 Lean。Codex 当前不假定运行。

## 17:50 精确高斯缝非微扰攻坚 COL-21–23

[研究入口](gaussian-seam-1750/README.md)：原物理 A*A/AA* 等谱与单步条件方差，规范水平随机局部化时钟；两级磁辅助场整片独立更新、Blackwell 自适应精度的相对颜色价格；局部协方差 β/4 预算及源加权集体后验均值协方差。5,329 项有限检查；6 条实际 4³×8 诊断链，60 帧、120 读数，裸剪切非晚态。集体积分统一上界、全物理匹配与质量隙未证。

## 非微扰正式攻坚前准备（12-04）

[研究入口](localization-prep-1204/README.md)：M30–36 深读 093/119/140/227 真实公开证明；PRE-01 固定终端局部价由物理 d 支付、额外 β/4 降至 O(log β)；PRE-02 混合协方差负漂移 Riccati、全阶 Hermite 物理能量恒等式；PRE-03 保终端谱的各向异性观测与平方重权停止预算；PRE-04 有隙旁观者反例。21,652 项精确有限检查。原 COL-23 统一集体命题及其较弱充分条件均尚未证；未执行新 Wilson 生产、Lean 或私有模型。

## 12-04 正式非微扰循环 COL-24–26

[研究入口](gauge-orbit-fibre-1204/README.md)：M37–41 真实公开证明深读及方法融合；偶规范星形轨道的秩四 Gram 正似然与 exact collective variance；Ward–Hardy 消除偶规范 vertical tensor 的体积代价；固定两片和的原 S² 纤维更新与自由谱。23,323 有限检查，6 实际短热圆诊断链48配置96读数。未证原统一 K_w、水平张量预算、连续物理质量隙。

## 完整规范几何与回路信息循环 COL-27–29（12-04）

[研究入口](full-gauge-cycles-1204/README.md)：M42–45 定向公开证明蒸馏；原高斯全规范连接逆的 uniform-in-t 局部小球/逆矩（源平方重权有效），shifted Gaussian Hardy 直接支付 inverse-gradient correlation 到有限邻域 Hessian；全规范回路支撑展开与四阶角向起始响应；完整 sum fibre 与 D1 双向价及交换对称性 reserve。8,153 有理有限检查，65,536 固定信号 Gaussian geometry 诊断（非 Wilson 生产）。原统一 K_w、局部和水平集体张量、径向/角向真实统一强制性未证。
