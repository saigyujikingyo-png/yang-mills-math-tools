# 第 276 轮输入与复算

2026-12-29，沿 [第 275 轮](../physical-gallerygate275/README.md) 及其[公开固定提交](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/c838ebc963f2b13c916282cff18e1f7b7fd9a493/research/physical-gallerygate275-2026-12-15)。限 [CLR1](README.md) 的同一原史、热尾与活动部分。无生产采样、无冻结底库改动。

本目录用 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`，需 Python 3、NumPy。Lean 步骤依赖已备好的项目工具链和 mathlib 缓存，仅作只读输入。省去 `--lean` 可单跑有限比较。

* [Audit.lean](Audit.lean) 共 33 条 Lean 4.32 声明，逐条核所用公理在标准三项内。含任意有限行的零漂移与指数余项、非负和严格性、双端谱尾及对数外推的代数。未形式化连续闭型、稠密表、热核极限或原 Wilson 模型。
* [check.py](check.py) 共 39216 组窗口、392160 组两镜、17408 个开洞位置、65536 个点表、589824 组带切口的格子布尔检验。6561 组正权中心化行取有理指数底，线性项用均值抵消。343 组候选对称表筛掉负元，检查有限同谱的零漂移刚性。另有 2268 组有限维压缩热迹的双精度比较、43680 个有理外推参数。有限压缩采用矩形重叠表，行和为一，双方的二范闭包可不同。
* 无限维例沿 [LNC13](../physical-lantern271/Capacity.md) 的周期与单点 Dirichlet 型。对 \(t=n^{-2}\)、\(n=4,8,\ldots,16384\) 只检查 \(n\le k<2n\) 的正项。小域首列在周期余弦上的权 \(16/[\pi^2(4k^2-1)^2]\) 乘 CLH4 余项，每档总量为 \(\Theta(n^{-3})\)。从另一端读周期常数列，奇 \(k\) 权 \(8/(\pi^2 k^2)\) 乘 \(1-e^{-tk^2}-tk^2e^{-4k^2}\)，总量为 \(\Theta(n^{-1})\)。由两种余项在相应紧带上界离零即可得到这些阶。脚本在 13 档分别核数值范围。这只检两端奇异的机制，未给两向布局的反例。

扫描十一组登记来源，同日查 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 和 [公开反馈表](../physical-incidence258/INPUT.md)。本轮使用既有原文输入和本文推导，未引入新的外部定理。
