# 这轮用于判别和复算的方法来源

- Lüscher 与 Weisz 利用固定边界后子格的独立积分估计长距离规范关联。本轮采用不同三格块的内臂交乘，并用原壁乘相邻内部来估一步。每条链单独分组，平方只用相容的两臂。原文的数值例使用 SU(3)，本包保存自己的 SU(2) 测量。[论文第 3、4 节](https://arxiv.org/pdf/hep-lat/0108014)
- 2024 年多层胶球计算对比短距方差饱和与长距收益，并保留多环变分表。我们据此将弱时间组合所需的交叉精度直接列入工作椭球。仅靠本次两个空间词，最近秩一表仍落在两盒椭球内。[Barca 等，Physical Review D](https://doi.org/10.1103/PhysRevD.110.054515)
- Knyazev、Jujunashvili、Argentati 以压缩投影的 Ritz 值刻画子空间夹角。(1) 还需要原 Wilson 有向层的条件最大相关、完整端点的等变性与同一平移群，(2) 使用同一母波的广义 Gram。有限符号链检验了这几项中只保留平移与正转移时可出现的盲向。[数学原稿](https://arxiv.org/pdf/0705.1023)
- OpenAI 公布的单位距离反例展示了如何给出整族可检验的构造。这里采用可换 $L=4,6$ 的正可逆链，同时保持局域母源、两个原时间多项式和真正的条件空间。Anthropic 的形式化工作公开了把中间命题分别交给证明器验证的做法。本包分别核查标量恒等式、条件投影的有限有理模型和原始 Wilson 样本。两家公司公开成果在这里提供工具组织上的参照，没有提供本问题的 Wilson 动力学下界。[OpenAI 官方成果](https://openai.com/index/model-disproves-discrete-geometry-conjecture/) · [Anthropic 官方方法说明](https://www.anthropic.com/research/formalizing-fermats-last-theorem)
- 本轮复查了 GitHub、INSPIRE、arXiv 数学物理与格点栏的项目源记录，沿用 48 小时更新间隔。缓存文件保留每个来源上次成功检查的时间、回退及候选链接。与本轮双端、同布局误差直接相接的材料列于上文。[源记录](source-scan.json)

原固定包用 69 项解压内容独立复跑，SHA256 为 1f5530537c7f3a70df933560385205fdcd745c10a25351cc99449b472f7daa1e。该包的单步面差工作下端与六格旧绕圈未检出结果均复出。[第49轮主控原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/946190d622748abfec4055559618339f0e83fca9/research/winding-channel-2026-12-04)