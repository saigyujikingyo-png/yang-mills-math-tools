# 真实共同测度：联合回路、完整粗作用与物理源的十二轮回攻

**2026-12-07 · JOINT-CIRCUIT-SOURCE-TWELVE-RETURNS**

起点为共享研究分支实时提交 `381d76408692ff6cf1a804bfe19ef8db49d34b57`。本包新增 **12 轮**，由 JD1–JD3、EC1–EC3、PS1–PS3、SB1–SB3 四条相互衔接的研究链构成。每轮的障碍、原始文献实际阅读范围、移植操作、回攻产物与下一缺口见 [EVENT-LEDGER.json](EVENT-LEDGER.json)。文献目录刷新、审阅、复跑及发布计 **0 轮**，此前 ETD15 的五轮亦不重新计数。发布前另读取并保留同期 ETD16 十轮及共享检查点 `1064ef31bcd721be5f645cee3dfb1bc98b969216`；其计数和原归属不并入本组。

## 主要增量

| 研究链 | 本轮新增结果 | 准确适用边界 |
|---|---|---|
| JD：真实方向关联 | `E_actual prod_C t_e <= B^(L/2) s^floor(L/4)`；有理充分点从既有 `.343` 推到 `.352`；中心偶背景 `(J,omega)=(.3,.37)` 亦通过 | 原始 Wilson 条件薄板，横周期偶数且至少 4；固定裸耦合，不是物理 RG 入口 |
| EC：完整混合活动量 | 精确 SO4 传输线展开；两个孤立零响应闭环合流后产生 `1/12288` 的混合 log 系数；中性投影也可保留它 | 真正的有限条件 Wilson 子图；不冒充均匀各向同性谱结果 |
| EC：相对标量接口 | 完整有符号 polymer 的 winding-rooted FP 条件推出 `|log(Z1/Z0)-Delta C| <= 2B|Sigma| exp(-kappa L)` | 包含全部混合项、来源与标记标量；物理粗作用的加权范数尚未支付 |
| PS：物理源与时间 | 完整有限 Wilson 流保留信息；时间涂抹的自由场反射矩阵出现精确负有理上界；仅空间涂抹的中性二次能量仍有零谱底 | 明确的有限流/自由场控制；原 Wilson 理论的反射正性没有被否定 |
| SB：标量与源预算 | 无偏工作估计的实际 Wilson 方差反例、两侧有界桥接、真实回路高阶矩及显式源价格 | 全部实际条件分母保留；源与逐层投影的兼容性另需验证 |

完整中文说明与下一门控：[HANDOFF-ZH.md](HANDOFF-ZH.md)。

## 证明入口

- [JD1 真正多方向 Haar 核](angular/JD1-DIRECTIONAL-KERNEL.md)、[JD2 角度损失](angular/JD2-ANGULAR-DEFECT.md)、[JD3 实际相关边际占据度](angular/JD3-ACTUAL-OCCUPATION.md)。
- [EC1 有传输的全阶线展开](coarse/EC1-TRANSPORT-WIRES.md)、[EC2 连接碰撞与中性残余](coarse/EC2-CONNECTED-COLLISIONS.md)、[EC3 完整相对标量界](coarse/EC3-RELATIVE-POLYMER-ADAPTER.md)。
- [PS1 有限流与源推回](physical/PS1-FLOW-INFORMATION.md)、[PS2 时间支撑与反射正性](physical/PS2-TIME-FLOW-RP.md)、[PS3 中性二次能量的零谱底](physical/PS3-NEUTRAL-FLOWED-SPECTRUM.md)。
- [SB1 工作与正确运输](scalar/SB1-WORK-TRANSPORT.md)、[SB2 有界标量桥](scalar/SB2-CONDITIONAL-BRIDGE.md)、[SB3 高阶矩及源兼容性](scalar/SB3-SOURCE-MOMENT-CIRCUITS.md)。

## 核验与同期成果

[ROOT-SCOPED-REVIEW.md](ROOT-SCOPED-REVIEW.md) 记录根审查与修订；`reviews/` 保存另外任务实际出具的冷审。[REPLAY.json](REPLAY.json) 记录四个主脚本与一个独立 EC 审查脚本的最终重跑、退出码及源码/输出哈希；精确有理接受与浮点求积诊断分别标注。[SOURCE-INTAKE.md](SOURCE-INTAKE.md) 区分三家公开能力卡的复用、原始数学证明阅读和未导入的结论。

[CONCURRENT-ETD15-INTEGRATION.md](CONCURRENT-ETD15-INTEGRATION.md) 接上另一头已经发布的五轮成果，不改写其署名、证据等级或计数。四条新链如何共同返回当前门控见 [ACTUAL-LAW-INTEGRATION.md](ACTUAL-LAW-INTEGRATION.md)。

[CONCURRENT-ETD16-INTEGRATION.md](CONCURRENT-ETD16-INTEGRATION.md) 保存三份同期冷审、必须采用的源/解码解释性修订、真实多块共同律以及带 G 权重的张量匹配接口。当前首门控为 **`P1-PHYSICAL-COLLECTIVE-TENSOR`**：实际物理厚板形状与张量统计；原 `P1-ACTUAL-RANDOM-COARSE-CIRCUIT` 仍是相关输入。

证据为限定范围的同团队独立任务审查、证明草稿及精确有限证书。**Fable 暂停，未新增外部审计；未跑 Lean；未进行大格点 Wilson 蒙特卡洛。四维纯 SU(2) 物理连续质量间隙、物理粗粒化入口、P2、P3 均保持 OPEN。**
