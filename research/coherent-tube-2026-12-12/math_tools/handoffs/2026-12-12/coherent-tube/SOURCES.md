# 外部方法与本次交接的核查

截至 2026 年 12 月 12 日。沿用[原存在性构造的固定版本](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)及[第 52 轮原词和有界代理的对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12)。[问题原文](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)要求每个紧单规范群在四维实空间上的非平凡理论和正质量隙。这里把前者的指定构造作为输入。未由有限原盒实验或形式系统的局部算术核验推断后者。

## 连续移动切口

* [Chen 与 Eldan，Localization Schemes](https://arxiv.org/abs/2203.04163) 以及 [Klartag 的第 2 讲](https://www.weizmann.ac.il/math/klartag/sites/math.klartag/files/uploads/chen_lecture_notes.pdf#page=6) 提供了指数倾斜及其鞅的背景。本轮只需要有限维有界漂移的似然公式。没有假设原 Wilson 律对数凹，也没有引用外部混合常数。
* [Guo、Shamai 与 Verdú](https://arxiv.org/abs/cs/0412108) 讨论高斯观测的互信息导数和均方误差。式 (8) 的目标是与观测输入不同的边界预测。正文直接对该预测的二次变差积分，不从互信息本身取梯度下界。
* [第 55 轮有限改动](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/98679ecbd1bfa48b809fb74234b8441909c61ff2/research/shell-extension-2026-12-12) 对梯度根的作用上端以四维同时选点和原裸耦合为前提。本轮只在远离插值两端的紧区间应用，再用辅助测度处理两端的可能集中。物理尺度低能态在平坦极限上的读数仍需独立估计。
* [固定版的空间壳对照与出处](../pressure-bridge57/SOURCES.md) 区分原始热迹、方差传递、二维和强耦合模型。保留永久钉的假设不能删去。

## 分析侧熵判据

对照 [af18cdde 的独立版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12)。目前核查的用途如下。

1. PROOF (6)–(11) 依次在两端作熵差。两次分别固定另一端，才能把短臂到外移臂的熵费用望远镜相加。在输入给出的预测下端和谱截断误差下，真实观测的平均剩余方差若有共同下端 \(\eta\)，并且同一热迹在 \(t_R\sim C\log R\) 有 \(\log Z(t_R)\le R^{\delta+o(1)}\)，其中 \(\delta<3\)，则得到 \(\Delta_\xi\ge\eta(3-\delta)/C\)。两项前提都未在目标极限得到。
2. PRESSURE (15) 只在给定同一色的共同外部后使用条件独立。令 \(\mathscr E\) 为该外部，则按链式法则 \(I(\Omega;Y\mid\mathscr E)=I(\Omega;Y)-I(\mathscr E;Y)\)。各个内部在给定外部时独立，所以条件互信息总和不超过左端。在给定全部观测后内部可以不独立。该证明不要求观测端点都处于活动盒之外。
3. PRESSURE (19) 需完整的镜像格室。COVERAGE (32)–(35) 用的是同一个正核下的线性和与指数凸性，若没有同一核就不能只从分别匹配两点得出。同样，倾斜律的对称性不能由原未倾斜律直接继承。这两条提供了单独可检验的压力目标。
4. 对 MIXED (25) 的增强，第一角模 \(A=-L_{5,H}+3+Ht\) 上取 \(q_0=(1+t)^{-1}\)，代入 \(L_{5,H}=(1-t^2)\partial_t^2+[-5t+H(1-t^2)]\partial_t\)，得 \(Aq_0/q_0=H+(1+t)^{-1}\)。取 \(q=e^{\alpha t}q_0\) 时，
\[
 {Aq\over q}=H+{1\over1+t}+\alpha(2+3t)
                 -(\alpha H+\alpha^2)(1-t^2).
\]
由于 \(1/(1+t)-1/2\ge(1-t)/4\)，令 \(2\alpha^2+(2H+3)\alpha=1/4\)，可取下端 \(H+1/2+5\alpha\)。对光滑检验函数作正函数配方，权为 \(e^{Ht}(1-t^2)^{3/2}\)，端点通量在 \(-1\) 为 \(O((1+t)^{3/2})\)。该奇性不允许把 \(q\) 当作有限能量试向量。这里复核的是工具侧提出的角模下界，径向比较仍沿 MIXED 的共轭和偶凹性。没有把角模下界当作低能态的空间参与下界。
