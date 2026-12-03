# 复核、原始数据与公开来源

## 第 30–31 轮固定版本

第 30 轮以固定提交 182bdc6f 的 287 项包核对，散列 eb72d1e27d6f0f0e05a39f657ceba905c5c7211afc184dafa272feda2e497cf2。第 31 轮两个 ZIP 分别按 7742681b3f1e0911f64292f98d7c91a03b6b0150130f9fe904b7c1a07c3d6939 和 9753c687e64fdbf16296fa5a492231d4a7135e6244455f024f7e10c162a0dbb1 校验，后者在空目录执行完整上游入口。返回 22,848 项边几何、910 项耦合、3,975 项旧新分拆、2,430 项斜直线和 63 项多项式包围。其主卡另有 18 条 Lean 标量。原始状态、响应、近似端点在各稿分别说明。[第 30 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/182bdc6fcdacda208b65608b40f23ba2487bc767/research/momentum-rank-2026-12-03/math_tools/handoffs/2026-12-03/momentum-rank/README.md) · [第 31 轮主体](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d5c3abb9694ed6080d3b28c8140d97f113e6cb86/research/edge-residual-2026-12-03/math_tools/handoffs/2026-12-03/edge-residual/README.md) · [对偶补件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5156cd9dba734e6ebd8ea4c1db1391cd66033fac/research/edge-dual-2026-12-03/math_tools/handoffs/2026-12-03/edge-dual/README.md)

**EDGE (2)–(5)。** 给定其余场后，四根对边互不共面，单链接球面二矩有两条共同横向方向，给 \(K_e\ge2/(4+6\beta)\)。同色条件独立和面边重数四回到 (4) 的系数。对于 (5) 的共面两边混合导数，须对同一基本面取两次导数，利用混合导数交换和 \(\|\nabla_l\nabla_e B_p\|_{HS}^2=2+B_p^2\ge2\)，对两项分别分部积分，再用单边 (3) 给系数差上端。该混合识别及全体积紧性对本文的四臂下端没有参与。单边对偶只用 (2)–(4)。两档 \(8/[6(4+6\beta)(3+12\beta)]\) 分别为 .0024493706465、.0021116346146。[EDGE](../edge-residual/EDGE.md)

**NET (6) 与对偶 (1)–(2)。** 对真实原波，给定过去与中央片取全得分的条件像，再给定中央片仍保留响应，成本只降。使用 \(R^*C^\dagger R\) 须先有 \(\ker C\subseteq\ker R^*\)。退化时用实际响应及统一上界 \(C\le MI\) 下控，不能交换伪逆和极限。此处只对上游已固定的有限表核对接口，未单独重证全场得分枚举稠密性。对偶逐面等号中每面每边给 \(1/4\)，缺一根边或用单臂自乘会改变标架。新旧表联合收费包含 \(C_{on}\) 及其伴随。[NET](../edge-residual/NET.md) · [本轮实际分拆](SPLIT.md)

## 原档

16 个文件为 chain0 至 chain7 的 draw16、draw48，四元数小端 float32，读取后按原档做单位化。按此顺序的拼接 SHA256 为 9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4。每份在全部 6×12³ 个中心枚举，总计 165888 中心。标准误的重复单位为整链。原时距和单步缓冲均以格距计；未重新制备物理真空。全四臂的导数 Gram 两本征值约 \(1.39979,1.86121\) 乘 \(10^{-5}\)。全四臂两词乘同源一格、两格的四个时间响应点估依次为 \((.2680,-.0854,-.4587,-.5311)10^{-6}\)，各自整链误差和完整成本见报告。对给定全部半迹的严格正交与这里的有限精度可以分别复核。[完整四臂报告](frames.json) · [单臂与交叉成本](split.json)

## 无隙压力测试

取独立二态可逆链的无限乘积，第 \(i\) 坐标时间相关 \(x_i=i/(i+1)\)，时零波 \(v=\sum_{i\ge1}2^{-i}\sigma_i\)。有限 Walsh 特征标构成完备基，其本征值为对应有限集上 \(x_i\) 的积，常数为唯一不变向量，激发转移谱顶为一。给定其余全部时间层，两个相邻自旋使单坐标的平均条件方差恰为 \((1-x_i^2)/(1+x_i^2)\)。这是二态桥的四个端点逐项求和。可另给中央独立辅助信息。对任何固定两个互异时距，残差 Gram 严格正，因为两幂的组合不能消掉全部 \(x_i\)。在 \(P^n v\) 上，谱权按 \(4^{-i}x_i^{2n}\) 倾斜，向一集中，上述方差与原波平方的比趋零。模型给出单真空且无隙的对照，针对把逐固定表的正号任意递推的推论。[精确二态核](control.py)

## 12 月 3 日低频来源筛选

使用项目 48 小时缓存的 11 路 GitHub、INSPIRE、arXiv 及公司数学仓快照。核验仓的固定版本为 319ecd5274241200b27bb5b143a59133fd670ea6。此次检索没有给出各向同性同一物理时间窗在无界表上的可移植正下端。下列输入分别对应可执行的核验。[来源快照](feeds.json) · [核验仓](https://github.com/yang-mills-group/YM/tree/319ecd5274241200b27bb5b143a59133fd670ea6)

- Liu 与 Yang 的直接及间接环方程用几何切割与顶点筛选找消元后留下的方程。他们的对象是有限截断内的 Wilson 环关系。本项目可将两条六环在星上所有旧面微分列出并逐点投影，再核对被消去的交叉，本轮已经实施。论文没有提供带源时间响应的正下端。[作者修订本](https://arxiv.org/abs/2601.04316v2)
- Nambu 以守恒量的交叉梯度构造保持体积的流。本轮在四个三球乘积上用十一张面微分的外积独立推导 \(DV=0,\operatorname{div}V=0\)；额外的 Wilson 时间力、Haar 森林系数及六环条件方差均由原作用支付。[原始论文](https://doi.org/10.1103/PhysRevD.7.2405)
- OpenAI 的 First Proof 公布完整题解尝试和专家复核后的改判，给本轮的可移植步骤是把原命题、实际使用的引理和能使外推失败的模型绑定。Anthropic 公布 FLT 的 Lean 形式化过程，给本轮的可移植步骤是把可机核的代数单独列出。此处实现为有理 Haar 计数、11 项 Lean 算术、无隙自旋乘积及两侧独立时间导数检查。以上迁移只据公开材料。[OpenAI](https://openai.com/index/first-proof-submissions/) · [Anthropic](https://www.anthropic.com/research/formalizing-fermats-last-theorem)

对主控的核查建议是先独立验证 STAR (4) 在同时给定其他时间层与中央全部迹时的正交，以及小耦合上游式 (1) 的体积一致误差。生产原档建议以相同 \(Pv,P^2v\) 真空分母同时估六环响应和旧面误差，需能分辨矩阵最弱方向。
