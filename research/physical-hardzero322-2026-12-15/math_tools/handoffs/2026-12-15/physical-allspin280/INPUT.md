# 第 280 轮输入、来源及复算

2026-12-29。本轮直接数学前件来自[第 278 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/de08ae9073a92bdccc79a16a7b17e25a81787594/research/physical-spingate278-2026-12-15)原场几何与[第 159 轮](../physical-defect159/README.md)的 DX6，局部所需的减权命题在 [Local](Local.md) 重新证明。[第 279 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/ffbbf4584d0ae8d80d7130876d800664ecfbef2c/research/physical-turnclock279-2026-12-15)的峰圆筛选用来对照剩余缺口。没有新增物理采样。

## 外部工作

* 二项递推与 [Elkasapy](https://arxiv.org/abs/1610.09725) 的自由群短字构造有关。较早的路线见 [Elkasapy–Thom](https://arxiv.org/abs/1311.0138)。[Compression](Compression.md) 给出本题的全部递推及跨槽下端。
* [Yehuda, Improved Almost laws for SO(3)](https://arxiv.org/pdf/2607.15811) 第 3–5 节直接启发 [T2](Three.md)，用其初字、交替两种代换与第三阶增长率。这里使用实四元数的分量乘积控制，另证任意固定槽的非退化初值、三份资料压为一份时的下端和未完成树的逐次位移。仅有一致近似恒等的上端不能给 T1。
* 同日核对项目登记来源、[OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)和[六支 Wilson 更新](../physical-incidence258/INPUT.md)。没有把外部结果用作原 Wilson 低温上端。

## 检查

本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`，使用 Python、NumPy、项目现有 Lean 4.32 与 mathlib 缓存。不加 `--lean` 做前五份程序。

* [U](check_uniform.py) 查七个中心角、8192 棵树、90127 对祖先、1024 组四元数、192 个协方差锥、1554 项自旋矩、64 个同点量和 6564 组桥。
* [C](check_algebra.py) 查到第十六级自由字，35421 个二项状态、165800 个祖先、2688 步角度和 35200 个对数对照，另含 1280 项系数比与 1844 组桥，含零概率终点。
* [T](check_three.py) 有理四元数查 121 对输入、726 次递推、484 次三项比较、37921 个状态、204364 个祖先。
* [矩阵](check_sos.py) 精确复算 [28 项势与四个矩阵](certificate.txt) 和 [手算备用版](Hand.md)。全部 40 个消元主元大于 526。[搜索](explore.py) 不在验收链上，单独运行可能有平台舍入差。
* [O](check_orbit.py) 核 \(Q_8\) 双重边 4096 项、共同平滑 1536 项、混合角谱 4096 项。前两项的群运算和概率为精确量，平方根及角谱检查用浮点。
* [Lean](Audit.lean) 的 42 条声明只核部分标量、有限和与系数恒等式。逐条检查公理白名单。没有形式化紧群表示、无限递推、全部矩阵证书、沿热路径的核比较、Wilson 联合事件或任何物理极限。
