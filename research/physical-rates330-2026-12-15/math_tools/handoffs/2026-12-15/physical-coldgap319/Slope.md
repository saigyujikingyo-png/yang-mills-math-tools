# 长边伸缩时的热根斜率与热指数波动

在 [#318](../physical-peaklaw318/Turn.md) 和 [移动短边](../physical-peaklaw318/Classification.md) 的条件 Wilson 历史上，记 \(d_i=\partial_Y\mu_i(Y)\)，沿同一平移角色读碰撞簇的全部导数。先固定充分大的 \(m\)，预定每批布局和精度后取晚层。

1. [Rescale (1)–(3)](Rescale.md) 对原峰的任意 \(\Gamma\) 成立。平台的 \(d_i\) 趋零，余律的 \(d_i\) 趋 \(1/m\)。对非零纵整数及离开指数窄中心窗的根，\(\sqrt T(x d_i-A(x))\) 有高斯至指数的两段尾界，短热时 \(x\) 可在一附近连续变化。证明从 #313 E8 同时取两个核，近零子空间之间只移动 \(O(|\Delta Y|/T)\)，投掉这组方向的 Jensen 费用为二阶。小中心窗内的全律使用 [PlateGap387 Z1](../physical-peaklaw318/Central.md)。
2. [Fluctuation (9)–(11)](Fluctuation.md) 在原来带真实整数的空间谱上选择 \(x_n\to1^-\)，\(\sqrt T(1-x_n)\to\infty\)。\(\Xi=(\mu-Ys_n)/\sqrt T\) 有方差 \(\tau b>0\) 的高斯极限，独立于 \(R\)。\(U=\sqrt T(x_n d_i-A_n(x_n))\) 的条件均值是 \((s-1/m)\Xi/(\tau b)\)，其中 \(s\le-1/(3m)\)。故在几乎每个极限 \(R\) 上，\(U\) 的条件支撑向两侧无界。原峰单重首根有固定间隔时直接在 \(x_n=1\) 的去平台律成立。一般选择改变了热权，不能把新首簇当作原 \(\Gamma\)。

两项只刻画真实热指数的长度导数及其波动。尚未给 \(E k^2/T^3\) 正下端，也未建立连续旋转恒等式、排除 A277.4、证明 S1 或指定相质量隙。两处热时间的谱从未逐根相配。

在项目根运行以下命令。

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-coldgap319/slopecheck.py
~~~

仅用 Python 标准库，无写入。分数和整数复算 3,672 组移动投影及 Jensen 不等式，4,428 项含重根的 Hermite 插值，1,296 项热偏置和高斯回归系数，192 项 Newton 恒等式。另查本地文档链接和公式定界符。复算只覆盖有限代数，未验证解析算子、无穷谱、同史限序或 Wilson 物理前提。
