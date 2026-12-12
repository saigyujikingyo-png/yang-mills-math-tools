# 来源和独立核查范围

本目录取 [OpenAI-YM-20261028 的指定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)，保持 [uv53 §2](../uv53/README.md) 的同一 Run。新论证为有限格上的解析推导，未在 Lean 中形式化。没有从指定提交另引新的局部有效作用、尺度间独立性或谱隙假设。

## 十月原接口

* [第 61 轮 SOURCE](../bulk-loop61/SOURCE.md) 给原面价格、Haar、Patch、Block、History 及 backTo 的提交与行段，包含站点最优分支、真实联合标签、实际预测 \(P\) 和惩罚噪声的条件律。[第 62 轮 CALENDAR](../bulk-two62/CALENDAR.md) 给同一 Run 的步数与日历。可用 [第 62 轮 verify.py](../bulk-two62/verify.py) 的 --source-root 参数在本地该提交上复做 26 份源文件 Git blob 核查，行段与验证方法见 [第 62 轮索引](../bulk-two62/README.md)。本目录的脚本只复算本轮增加的有限公式，未重新下载或修改十月源码。
* [FRAME (218)–(223)](../bulk-loop61/FRAME.md)、[REPLICA §1](../bulk-loop61/REPLICA.md) 给出实站点小分支和端点方程。[TRAIN (336)–(339)](../bulk-two62/TRAIN.md)、[SIGNAL (358)–(361)](../bulk-two62/SIGNAL.md) 提供反向依赖、居中偏移和实际速度的算子范数。后者已经覆盖本轮 \(T\le\sqrt\beta\,\ell^{-6}\)。[BROAD (365)](../bulk-two62/BROAD.md) 的信息下端取同一幅轨道和同一个参数范围。
* [第 63 轮 PREDICTION](../bulk-three63/PREDICTION.md) 与 [DENSITY](../bulk-three63/DENSITY.md) 给逐盒选取共同历史的方式、中心化线性高阶差、格号与末步参考测度。本轮 (493)–(495) 替代其中对确定二次预测及三次尾项的估计。上轮 (409) 的波动界在新范围按 (361) 重核，均值部分改用全非线性预测。

## 原场和压力

* 盒内框架由 [LOG (205)](../bulk-loop61/LOG.md) 的小盒与 [GAUGE (168)–(169)](../bulk-box60/GAUGE.md) 的一次分区拼接获得。大盒宽轴树的尾界只用 [PRODUCT (7)–(9)](../strip-tilt59/PRODUCT.md) 中实际的指数矩。[GREEN](GREEN.md) 开头逐项写出了为何可以将前轮固定墙范围扩大到 \(S=\lfloor\sqrt\beta\,\ell^{-17/4}\rfloor\)。
* [DIRICHLET (258)–(264)](../bulk-loop61/DIRICHLET.md) 给横截空间、全部穿墙边、真实 Haar 及规范体积项，三者均用于 (477)–(483)。[COVARIANCE (391)–(397)](../bulk-three63/COVARIANCE.md) 提供固定墙内点 Green 界及一次分部，[MEAN (398)–(405)](../bulk-three63/MEAN.md) 提供三次项的差分结构、双调和内估计和离散 Newton 编码。
* [BLOCK](BLOCK.md) 的候选 Wilson 律仅用 [RECT §2](../variance62/RECT.md) 的轴树构造、[LINEAR (1)–(2)](../strip-tilt59/LINEAR.md) 的共同时间规联合指数矩和前述固定墙公式。所需窄长条不等式直接保留一次未投影迹比，允许 \(1\ll\gamma\le C\log n\)。高于此范围用 [MOMENT (54)](../variance61/MOMENT.md) 及 [SKELETON (32)](../bulk-next58/SKELETON.md) 的任意面集估计，后者的反射证明只用偶周期及全图配分比上端。
* [LIMITS](LIMITS.md) 区分同一周期上两种生成方式的比较与 [第 63 轮 TWO](../bulk-three63/TWO.md) 的两种时间周期比较。在本轮没有取得 [RESPONSE (465)](../bulk-three63/RESPONSE.md) 或验证 [innovations62](../innovations62/README.md) 的方差条件。

## 核查和依赖边界

[check.py](check.py) 调用本目录五份独立有限计算，流程见 [README](README.md)。除 Python 3 与 NumPy 外无需其他执行依赖。相对链接核查需要保留相邻交接目录。测试中的小站点改变了补丁和权重，专门核对真实方程的求导和延拓方式。三隐态次序样本只检验信息链与前缀方向。它们均未作为真实 Run 的采样结果或统一常数的证明。
