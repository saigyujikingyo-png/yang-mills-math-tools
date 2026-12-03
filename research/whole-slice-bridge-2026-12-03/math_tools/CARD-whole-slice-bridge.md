# 原 Wilson 整张中片的相对方差与三片复算

在无限时间、有限周期空间的普通 \(SU(2)\) Wilson 真空，端点的逐坐标影响经两次时间奇偶更新转为整片条件方差的相对下界。两档时间耦合 2.299188、2.510363，在磁耦合分别至多 \(1/100,1/110\) 时，均有适用于任意空间盒、全部中片函数和全部晚阶的证书。在磁耦合至多 \(1/200\) 时，分别只须半臂 12 和 14 个时间格步；各向同性 \(31/400\) 时一个格步足够。这些长度以给定格距计。各向同性生产耦合和连续物理尺度的共同收缩仍待证。[整片证明](../scalar/shear_whole_bridge.md)

原 \(4^3\times224\) 的 16 条 Wilson 链还给出了两个三片端点乘积和一次差键心剪切的磁面近似。以 93.5% 的联合工作口径，初始源与磁面差的平方重叠大于 0.93096213；两个端点响应均跨零。在小正磁耦合，固定位置键心源的非加性响应有独立的严格下端。初始近似误差的晚阶相对值需另外控制。[三片推导和统计预算](../scalar/shear_three_slice.md)

## 复算

固定空间格距再作时间细化 \(a_t=\tau/N,\ \beta_t=N,\ \beta_s=\sigma/N,\ 0\le\sigma\le1/500\)，同一物理半臂 \(16\tau\) 的全桥方差比统一大于 0.84255135。在固定盒的时间连续真空中也成立，物理质量下端为 \((\log2)/(4\tau)\)。[真空匹配与适用空间](../scalar/shear_whole_bridge.md)

~~~bash
python3 -B -m scalar.shear_whole_bridge
python3 -B -m scalar.shear_three_slice electric
python3 -B -m scalar.shear_three_slice archive
python3 -B -m scalar.shear_blind_edge
~~~

原场重建用 python3 -B -m scalar.shear_three_slice generate --workers 8。需 NumPy、SciPy 和 C++17；会写入 scalar 下的帧归档。所有 768 帧校准到既有 15 列。完整源矩与热纯度可相同而整片条件方差相差多个数量级，反例与无界阶覆盖的量词见[前轮对照](../scalar/shear_blind_edge.md)。本轮复读公开来源缓存和固定时间层分解原文；后者支持真实条件分解。[Lüscher–Weisz](https://arxiv.org/abs/hep-lat/0108014)
