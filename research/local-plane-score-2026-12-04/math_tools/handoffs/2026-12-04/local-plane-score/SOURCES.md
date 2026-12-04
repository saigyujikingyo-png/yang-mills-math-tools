# 本轮来源与核验范围

2026 年 12 月 4 日按两日频率重读项目的 GitHub、INSPIRE、arXiv 及模型机构来源清单。保留命中时间和固定提交，便于复查。本轮没有从这些新近条目找到可免去同源 \(R\) 的各向同性 Wilson 引理。[本轮来源快照](source-scan.json)

- Lüscher–Weisz 在给定局部规范场边界后积分子格，并用单边条件积分降噪。本轮沿用固定真实边界和原作用的步骤。两支各走有限次后，从同一平衡父场交乘，对原条件预测给矩阵上界。原论文实测对象为 SU(3) Polyakov 线。本项目的两个短 SU(2) 读者按各自有符号交叉另行验收。[原文 §§2–4](https://arxiv.org/html/hep-lat/0108014)
- OpenAI 的单位距离反例与 Anthropic 的数学形式化仓分别提供了可公开检查的反例构造和形式化产物。本轮可移植的步骤是先用两个公平符号暴露“同坐标”与“先平均”的差异，再用独立原场验证两种数据布局；Schur 标量和锐端点另以 Lean 和有理数核验。公开材料未提供本轮的原格动力学常数。[OpenAI 研究](https://openai.com/index/model-disproves-discrete-geometry-conjecture/) · [Anthropic 代码及数学稿](https://github.com/anthropics/formal-math)
- 主控 a763a63f 固定包在本轮独立解压后完全离线重跑。192 个既有场指纹、六组相容的可逆对照和 32 条既有独立四格链的分母上端均与原记录相符。本轮对该独立分母的使用限 \(d=1,L=4\)。[主控固定稿及原始计费](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/a763a63fc6332116611451ce44c1b58cae43ec63/research/oriented-wilson-2026-12-04)

第 47 轮另对照 Aleksandrov–Peller 关于自伴算子函数扰动的综述，检查“标量导数有界”与“允许两个不对易算子”的区别。本卡采用多数多项式自己的有限 Chebyshev 和，常数由二项式精确得到。[综述](https://arxiv.org/abs/1602.07994) · [有限和核对](filter47.py)
