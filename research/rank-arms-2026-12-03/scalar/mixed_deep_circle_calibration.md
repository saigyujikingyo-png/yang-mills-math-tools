# 八步与十步真实 Wilson 时间圈的正配分

空间均为 \(6^3\)，\(\beta=2.510363\)，移位沿空间轴为两格。用两个时间长度、两条接缝路径的 32 条独立温度梯，读取轴移与面对角移的权重。路径从无移位到轴移，再从轴移到面对角；每个时间与分支用两个独立批次，各有两冷两热共四条梯。每条梯采用 25 个窗、4096 个生产轮，每四轮保存一次同窗分数。以下是配分对数比及其 Monte Carlo 工作标准误。

| 时间步数 | \(\log R_{\rm axis}\) | \(\log(R_{\rm face}/R_{\rm axis})\) | 两分支最小相邻重叠 | 两分支最小交换率 |
|---:|---:|---:|---:|---:|
| 8 | \(-0.06518\pm0.07220\) | \(-0.12111\pm0.06139\) | 0.368 | 0.404 |
| 10 | \(0.07642\pm0.06221\) | \(0.03668\pm0.06316\) | 0.366 | 0.397 |

这四个估计使用相邻窗 Bennett 方程，保留了同一轮各窗间的协方差。合档误差取删除整梯和预定同步分块误差中的最大项，工作自由度各为 7。逐分支累计可见标签往返 371、393、395、400 次，每个分支都还有个别标签未完成可见往返。批差双侧 Welch \(p\) 分别为 0.272、0.768、0.110、0.214。十步圆的轴移点估为正，真 \(\log R_{\rm axis}\le0\)；保留原始点估和误差，并在热动量分析中与物理可行域求交。这些校准不足以单独分辨长时间圈的小谱量。[登记与种子](mixed_deep_circle_calibration_data/design.md) · [八步原始诊断和分批值](mixed_deep_circle_calibration_data/n8.json) · [十步原始诊断和分批值](mixed_deep_circle_calibration_data/n10.json)

两个时间长度、两条分支在相同 Wilson 程序上通过接缝的几何、规范和逐链接 staple 检验。将这些配分输入 96 条独立切片链的预定联合检验，八、十步圆上的首箱都未给完整中心带损失一个正下端。[独立的长圆切片实验](mixed_odd_deeper_slice.md) · [Bennett 的配分差方程](https://doi.org/10.1016/0021-9991(76)90078-4) · [移位配分与热动量分布](https://arxiv.org/abs/1011.2727)

~~~bash
g++ -std=c++17 -O3 -march=native scalar/mixed_wilson_measure.cpp -o /tmp/ym-deep-circle-20261129
/tmp/ym-deep-circle-20261129 --check-deep
python3 -B -m scalar.mixed_deep_circle_calibration run --workers 8
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_deep_circle_calibration analyze
~~~
