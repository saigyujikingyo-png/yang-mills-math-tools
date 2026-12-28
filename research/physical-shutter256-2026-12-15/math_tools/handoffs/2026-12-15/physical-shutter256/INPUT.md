# 第 256 轮的复核与来源

2026-12-28。沿[上一轮](../physical-compass255/INPUT.md)的同史原格设定。四份稿件均可在各自目录运行
~~~bash
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~
省去末参数只运行有限检验。使用已有 Lean 4.32.0 与 Mathlib 缓存。三座底库均不写入。没有生产格采样。

## 联合核查

* [SHU 主稿](README.md) 的四个随机替换必须给场后独立，先逐种子使用 HNG14。SHU14 是 [HLO28](../physical-hollow254/README.md) 单段的独立重证。SHU22–30 必须另用 SLW2 同墙重抽，只有给名次和首末私片以后才允许按真桥分步。实际隐排列还须给定乘积。检查包含逐裸格分割、从两端适应揭露及事后挑选不嵌套段的反例。24 条 [Lean 有限引理](Audit.lean)。
* [SLW](../physical-sidelaw256/README.md) 先用同一排列接回普通圆的完整时间片，在给真实横墙和重抽横墙后用横反射，最后才取一侧投影。SLW12 计所有极大排列都固定的位置，并列不能作成功。改变时间与横向补弧时是正长之间的小概率比较，不能取消一条补弧。SLW14c–d 的平均交比可直接用两份真配对，无需另外拟合一张重加权表。31 条 [Lean 有限引理](../physical-sidelaw256/Audit.lean)。
* [ACW](../physical-arcwall256/README.md) 在新周长上付一次试表的乘积矩，筛选用两片完整几何，传的是零质量及压缩秩。ACW7 控制解析芽到有限正长时不能落到零，遇交叉时需沿根芽再组合。普通热迹给各本征值的正幂，不能给任意有号谱方向一份正概率。48 条 [Lean 有限引理](../physical-arcwall256/Audit.lean)。
* [MTX](../physical-matrix256/README.md) 先在两种加倍的实际盒中比较正锥，MTX3 保留两种首值的几何平均。MTX7–8 的互补等号链需两侧约化矩阵，单侧正性不够。近半圈的无差别结论使用两基图分量，未把它替换为所有开半圈等价类。MTX24 只给固定小增宽时的误差。33 条 [Lean 有限引理](../physical-matrix256/Audit.lean)。

共 136 条，逐一检查名字与标准公理范围。脚本与 Lean 检查只覆盖正文列明的有限计算、标量和有限和。正锥极限、物理提取、积分条件化和真实渐近障碍按纸面论证。还缺对应的 Wilson 反向上端。

## 公开源对照

本轮 11:20 UTC 核对 [OpenAI 数学库](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 及 [前一批公开比较](../physical-interlace254/INPUT.md) 中的同源 Wilson 分支头，沿用[逐条对照](../physical-relay228/WATCH.md)及[增补](../physical-prefix229/WATCH.md)。六个分支 feedback、filling、schur、sector、vertex、ward 仍分别为 c148fd90、52e4ef47、bcc729af、3f99bf5d、85c92a6b、0c664f0c。登记源的缓存对照无新增证明输入。范围仅为可见公开对象。

## 第二版更正

首版提交 `67bc5ad15a8e66fbb140ced48b5080513f6ed55d` 的附件摘要为 `35a6907f9916048b9d33a962eae1dc9250bae294b22709f6b1960065d62708b2`。该版 Python 复算通过，单独运行 MTX 的 `--lean` 会因声明数不符而失败。初次打包读取了不同时间点的文件。第二版统一 MTX 正文、源码与脚本，收全 MTX31–42 的奇周期、混合切口与低秩限制。四个入口均以实际压缩包解出的字节逐一复编，合计 136 条有限引理。保留首版原样供追溯。SHU 的几何假设和条件推论不变。
