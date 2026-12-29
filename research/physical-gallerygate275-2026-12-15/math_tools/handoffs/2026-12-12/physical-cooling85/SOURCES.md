# 来源和适用范围

本轮以 12 月 12 日启动的第 85 轮为目录日期，定稿于次日。以下分别记录实际数学依赖和用来审查范围的材料。

## 数学起点

1. [十月 Wilson 构造的固定树](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)提供指定历史和相。选择规则、作用及相容性使用[第 83 轮的引用表](../physical-rg83/INPUT.md)。另见[上游仓库说明](https://github.com/yang-mills-group/YM)。本轮要证明的正隙不属于从上游直接引用的结论。
2. [第 83 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12)和[第 84 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96feca4698ab0d9e57f5c0ffef6a44db8cfaee83/research/physical-density84-2026-12-12)为本轮纸面输入。主要使用[任意长宽比矩形](../physical-density84/RECTANGLE.md)、[形状表](../physical-audit84/PROFILE.md)、[同列实形状端点](../physical-audit84/SCALES.md)和[指定相的正窗](../physical-audit84/WINDOW.md)。任一上游条件缺失时，可独立阅读 [ANGLE](ANGLE.md) 的抽象证明和[普通有限格的外幂](EXTERIOR.md)。
3. 分析侧[多臂后验与条件费用](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/277e64bb8c3032b20993c80502f1aefa162e17dc/research/posterior-purity-2026-12-12)的交替弧和前缀在 [PREFIX §3](PREFIX.md) 作了独立代数核对。来稿报告的 ZIP 散列为 acfe1386c871bc06db0c4404caaf53e665ba4a762647f88905915eb3aad8e101。本轮只核相关正文，没有将该包的冷复算计入本轮测试。

## 相关方法和区别

* [Grover，高维纯度检验及近简并](https://arxiv.org/abs/2611.07400)与[12 月 2 日的总纯度递推](https://rstation.ai/problems/yang_mills/papers/4)是比较对象。这里的新增部分包括把公共体积项消去后对所有排序根作伸缩，控制任意固定个数的近首项时用外幂，最后仍回到指定原方体的正窗。不能把其他模型的数值门槛直接当作原物理盒数据。
* [Giusti 与 Meyer 的平移边界条件](https://arxiv.org/abs/1310.7818)提示保留完整空间平移标签。[Shaghoulian 的高维 Cardy 公式](https://arxiv.org/abs/1508.02728)用到尺度条件。本轮只用多轴同一矩形的离散热迹，没有把共形公式移到 Wilson 极限。
* [Hao Shen 的各向异性格点结果](https://arxiv.org/abs/2611.39042)允许部分作用较强，仍有其他耦合的小量条件。这些条件没有在指定各向同性弱裸耦合轨迹上给出。
* 本轮复查[项目讨论的最近登记条目](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。讨论里的研究建议只作选题来源，后文另列证明。外部材料均未提供本轮所需的真实固定物理尺度纯度下端。

## 最小风险清单

* 各向同性和正性不足以排除 [SHARP](SHARP.md) 的抽象谱。该谱的短尺度和局域性需另验。
* 一次有正下端的普通纯度要和同一次测量的长宽比一起使用。不能让 \(T\) 随原 \(R\) 增长后宣称得到固定的 \(1/T\) 下端。
* 当有多种中心或电通量扇区时，不能仅计最低扇区。共同几何的辅助热谱和指定支撑相之间仍通过原方体正窗连接。
* [公共前缀](PREFIX.md) 的不等式依赖两侧标签生成的条件独立性。把同一未公开的随机数放入两侧会无偿制造共享信息。
