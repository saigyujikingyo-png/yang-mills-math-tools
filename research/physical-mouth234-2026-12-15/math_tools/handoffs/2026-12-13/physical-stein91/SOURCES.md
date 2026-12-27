# 来源、假设、可复算范围

本目录为 2026 年 12 月 13 日第 91 轮的独立证明材料。固定十月同一被接受的历史、原群与表示、原裸参数、指定物理时钟和支撑相。所有本页以外的数学推导为本次纸面工作，未重编上游 Lean，也未将项目内部纸面引理视为已形式化的定理。下面的公开定位沿用工作区的固定版本记录，本子任务未另做网络扫描、提交、发布或向其它侧发送消息。

## 固定输入

* [十月原件](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)的 [ConstructionRun](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L11-L31)、[Wilson/Law](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L77) 与 [EveryPhase](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L74)。局部行号核对沿用 [第 83 轮 INPUT](../../2026-12-12/physical-rg83/INPUT.md) 及 [第 89 轮来源](../physical-seed89/SOURCES.md)。群的实李代数按十月的非阿贝尔单条件，无额外连通假设。基本 \(SU(2)\) 特例用四元数实坐标，群内积为归一实迹。
* 原 \(R^4\) 的 \(R\in4\mathbb N\)，正边概率 Haar，格距 \(a=1/d_N\)，\(d_{j+1}=L_jd_j\)，\(L_j\ge3\) 为奇数。裸参数不因辅助时间、空间几何更换。\(b_j=\bar\beta+c_G\log d_j\)，固定层真温度在 \([b_j/2,2b_j]\)。使用同一被接受历史所给的 Poetry 时钟与原核。不任意替换成只满足部分层条件的系统。报告的最后噪声读法见 [第 83 轮 INPUT §2](../../2026-12-12/physical-rg83/INPUT.md)、[独立带桥分析](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/8a84b03cbdc1f67f648201378f8cbafd5e94d1ec/research/bridge-spectrum-analysis-2026-12-13) 和 [第 90 轮 POSTERIOR](../physical-superlinear90/POSTERIOR.md)。
* 热下端与传回相隙仅用 [CONE (7)–(9)](../../2026-12-12/physical-cone83/CONE.md) 及其中的代理、真空相与谱窗假设。公开定位为 [第 83 轮固定提交](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12)。相对真空归一的 \(S_s=\log\operatorname{Tr}K_s\) 满足 \(J_R(s)=S_s+S_{2R-s}-2S_R\le S_s\)。任一指定支撑相若在 \((0,g)\) 有谱，则该提取上 \(0<s\le R/2\) 有 \(S_s\ge c_gR^3 e^{-gs}\)。第一极限先取固定盒细化，第二极限再扩盒。不同 \(g\) 的见证、相和阈值允许不同。
* 真实 Wilson 层插值和面积上端引用 [第 84 轮固定记录](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96feca4698ab0d9e57f5c0ffef6a44db8cfaee83/research/physical-density84-2026-12-12) 及工作区 [BRIDGE (B1)](../../2026-12-12/physical-axis84/BRIDGE.md)、[RECURSION (B5)–(B10)](../../2026-12-12/physical-axis84/RECURSION.md)、[AREA (V1),(V5)](../../2026-12-12/physical-axis84/AREA.md)、[RECTANGLE (Q1),(Q5)–(Q11)](../../2026-12-12/physical-axis84/RECTANGLE.md)、[UV (U2)–(U3)](../../2026-12-12/physical-axis84/UV.md) 和 [DROP (A37)](../../2026-12-12/physical-audit84/DROP.md)。具体需要的局部条件允许同一层已经读过的完整胞、上一层实际粗边和远处原场。一个带比一个钉死的粗片携带更多资料，粗场的 Markov 性未作假设。这些引理若调整，本目录相关结论须相应调整。
* [第 89 轮原几何消去](../physical-elimination89/README.md)、[UNBOUNDED (62)](../physical-seed89/UNBOUNDED.md) 仅在本目录辅助形状的充分条件中使用。主要的 (92)、(105)、(106)、(116) 直接走原相锥，不依赖中心平台或非零动量计数。有限 \(SU(2)\) 的球谐归一与 [HARMONIC §2](../bridge-spectrum-analysis/HARMONIC.md) 对照，所有保留项及尾项在 [SITE](SITE.md) 本地核算。
* 相关资料索引保留 [第 89 轮原文清单](../physical-elimination89/readings.json) 与 [第 90 轮来源及扫描边界](../physical-superlinear90/SOURCES.md)。本目录没有从外部模型叙述、预印本或数值记录中引进任何未核验的物理衰减结论。第 91 轮整批外部变动、登记、发布由主控另行汇总。

## 证据分层

* 正转移恒等式、[BIT](BIT.md) 的分层二值通道、[PREDICT](PREDICT.md) 的有界投影和 [OPENBRIDGE](OPENBRIDGE.md) 的 (108)–(110) 可独立于具体运行阅读。正转移一律指正半定、严格正密度、时间反射对称、有限格热幂有迹。可有 Gauss 零空间。每次用数值 \(h\) 或步长时须先取整步。
* [LOCAL](LOCAL.md) 的原场侧面积界及熵密度极限依赖上述第 84 轮纸面输入。[SLICE](SLICE.md) 等物理上端仍有明确的动力学条件，没有证出其在四维指定原族上的正收益。单格算例只使用有限三环 \(SU(2)\) 电磁作用，在有理裸参数 \(2.299188,2.510363\) 处逐式计算。没有从一个空间格点外推。
* 可选本地档为项目根下的 scalar/mixed_paired_cover_probe_data，文件名 chain0_draw16.f32、chain0_draw48.f32 后按链号增至 7。按此顺序拼接 SHA256 为 9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4。程序核验字节数、有限性、圆整半径与散列。它只给 [OBSTRUCTION §末](OBSTRUCTION.md) 的固定输入条件概率界，不假设链独立、热化或代表无限体积。其余计算不需要这些档。
* 复算入口及反向对照见 [README](README.md)。目录内链接相对本目录。跨轮相对链接按原项目的 math_tools/handoffs 日期结构解释。

