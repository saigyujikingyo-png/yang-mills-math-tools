# 普通 Wilson 空间词的三时距谱权上界

同一真空、同一源、固定 \(h\) 时，空间环词与源的逼近误差和这些词的一步传播残差，共同给闭窗 \(e^{-hE}\ge\rho\) 的上端。每一行只用 \(0,h,2h\) 三个时距，含符号交叉项。有理编译器输出源平方、源与各词的配对、三张空间 Gram 的系数。在切片词稠密时，对所有有限试词取下确界恰等于真实闭窗权。方法还可由 \(I-T\) 给开窗下端。[证明、原档与范围](../scalar/wilson_spatial_ritz.md)

生产点 \(4^3\times224,\beta=2.299188\) 的原 16 链×48 帧新增 19 列。固定基本面差能给 \(e^{-aE}\ge0.8\) 的源权工作上端 0.143502，加入所试固定矩形系数后为 0.144462。旧三阶矩上端仍较紧。剔除已知方向的 \(g_1,g_2\) 对两种空间词的四个配对工作区间均含零。资料侧两盒 288 层给初始源整色方差工作下端 0.19519525、0.17289605，三个投影阶仍容许零。该发行的 29 项及全部六个复算入口已独立复核。[资料侧发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/spatial-word-gram-2026-12-03)

各向同性 \(\beta\le73/500\) 时，单格物理臂的完整中片条件方差对所有空间盒、全部中心化切片函数至少是原方差的 0.072177858875。这个估计来自真实单边核。两档生产耦合的同一核在平坦背景上，三绕电面读者的响应斜率分别高于 1.403890479、1.378437694，排除了所试的最坏背景逐坐标收缩。[单边与整片](../scalar/wilson_flat_heatbath.md)

同一原键心剪切也是一族方向依赖 Wilson 面耦合的精确变分。其原应变的接触项在任一正阶实频分差中消失，正核的无界根极限读出源谱端。两盒分别给单点频率变分的第一个正平方比及有限 Fisher 信息区间。[同源应变、有限到无界阶的条件](../scalar/wilson_shear_strain.md)

    python3 -B -m scalar.wilson_flat_heatbath
    python3 -B -m scalar.wilson_shear_strain
    python3 -B -m scalar.wilson_spatial_ritz archive
    python3 -B -m scalar.wilson_spatial_ritz row

有理编译和归档回放均只读；原链重建入口见证明。真正的四维输入是在指定真空和原物理尺度上，对增长的空间试词建立共同的残差上端并控制源匹配。本轮沿用项目 48 小时来源缓存，定向核对 Lüscher 的原 Wilson 正性、Davis–Kahan 的残差谱投影以及正实 Bessel 渐近式。[Lüscher](https://bib-pubdb1.desy.de/record/396349) · [Davis–Kahan](https://doi.org/10.1137/0707001) · [NIST DLMF](https://dlmf.nist.gov/10.40.E1)
