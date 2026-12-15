# 来源、比对范围与审计清单

2026 年 12 月 14 日。所有新增定理只给纸面推导和有限测试。

* 十月依据为 [OpenAI-YM-20261028 的固定源树](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM)。本轮用 GitHub 文件接口逐一比对 15 个源文件的 Git blob 与本机字节，另列 [SHA256](sources.sha256)。特别读 [Running](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L223-L250)、[Winter.paths](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Glide/Vac.lean#L31-L53)、[ticket](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Rate.lean#L94-L102)。未重新完成整个 Lean 工程的编译。适用指定构造与真空相的附加链条见 [第 100 轮 BRIDGE](../physical-roofaudit100/BRIDGE.md) 和 [第 92 轮 ROOF](../../2026-12-13/physical-spectral92/ROOF.md)。
* OpenAI 的 [Sharp mass bounds for the two-dimensional O(4) model](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf)，手稿署期 2026-09-23。本轮比对 PDF 的 Git blob 及摘要，重读 §8 对有符号强制覆盖的比较、§9 的一次参考尺度。这里重启的正初值没有已知的反射正性。因此只在原 Wilson 顶层使用反射，限制参考积分的定义域，并用同一长格的密度比消去未知标量。正文未采用二维模型的质量结论、能标或临界指数。第 215 组另篇经典自旋的形式化范围见 [第 99 轮说明](../physical-bridge99/SOURCES.md)。
* [Chat 侧 PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1) 是本次检索到的最近合并请求，更新于 12 月 9 日。项目 11 组来源的本次条目表与第 100 轮一致。检查了 [OpenAI 12 月 12 日提交](https://github.com/openai/math/commit/0a7d702ba75db81ba09de7600adeefcd637588c1) 的来源记录。未新增可代替物理尺度输入的定理。
* Neon 的建议在此有两种检验。[第 99 轮的伴随读数](../physical-bridge99/README.md) 与三色 Abelian 的差别是逐场性质。本轮 [ABEL](../physical-cold101/ABEL.md) 则在明确斜率上的紧 \(U(1)^3\) 原格热圆上给出反向的尺度费用。二者均不能把压强的临界指数从一个群推给另一个群。

## 独立审查后的改动

* (6) 划分以后仍保留每条旧线的 \(G_i\)。在最终长格上先按冻结坐标逆置换识别它，再在放大积分域时删除。否则配对窗边缘的单线大小未必由已经忘记归属的总坏集控制。
* (8) 的支内对数均分给各点，避开环上固定首点的歧义。
* (31) 先按全支数选外领宽，各母盒另按盒内的红胞数选内网格宽。投影时包含所有触及闭包的障碍。
* (15) 所需的备用槽从真移位轨道上一层的推进取得，参考重启只用空间条件。恢复误差归入 (20) 的系数。固定 \(p\) 时才用极限路径的统一近似。左侧试验不需真裸位移，右侧的物理长度仍包含这笔改算。
* (28) 只在局部展开上使用精确循环迹，必须先保留相对对数误差。全变差很小仍可任意改变重复构型上的密度。按正权上端保留双带的方向，且先取核的几何平均，再取迹。
* [另一种带恢复法 §9](../physical-pilot101/README.md) 需在中间层使用较高的标记阈值，使每个证人都能找到一只坏胞。末端筛选仍用原阈值。[单段倾斜](../physical-rare101/REFLECT.md) 中被镜反的种子需要预先条件积分。对原粗层不直接假定反射正。
