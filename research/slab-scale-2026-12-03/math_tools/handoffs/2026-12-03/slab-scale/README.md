# 反射奇旋度的空间尺度与合并下界

2026 年 12 月 3 日。独立核读 [odd-curl](../odd-curl/README.md)、[parabolic-slab](../parabolic-slab/README.md)、[shear-aperture](../shear-aperture/README.md) 和 [shear-corners](../shear-corners/README.md)。本包回答固定带能否看到有质量应力、无质量立方体有何不同、怎样把原场的八角点与投影放在一起。**没有得到各向同性 Wilson 指定相的晚阶正号。**

## 研究结果

* [原场、旋度及相覆盖](AUDIT.md)核对了交替和式 (3)–(6)、同一校准、径向恒等式、三个方向和逐相传递的前提。12 份十月源码有独立散列。混合的正开窗先严格为零，才传到同一提取的指定字符。
* [有质量实标量](MASSIVE.md)给出固定带最优平方份额 \(\Theta(j^{-4})\)，宽度 \(bjh\) 给 \(p q\) 极限，与主控独立推导相符。直接求解格点的高斯条件均值，固定三层时 \(j^4\alpha\) 在 j=32、64 为 30.3684、30.3554。连续证明及数值诊断分开。
* [无质量立方体](CUBE.md)中，当 \(\delta=R/t\to0\)，整带最优份额为 \(\Theta(\delta^2/\log(1/\delta))\)，立方体则为 \(c_*\delta^{10}(1+o(1))\)，\(0<c_*<\infty\)。立方体四读数对称行列式取符号，对其本身的平方预测恰保留一半，有限 t 也成立。该结果依赖自由高斯场。
* [原 Wilson 相对行](LOWER.md)把反射矩阵整体改为 \(A+\epsilon K\succeq0\)，同侧空间位移只用一次 K。Schur 下端让非零空间位移所需的最大时间从 n 降到 \((n+r)/2\)，保留最远的零位移 \(H_n\)。
* [八角点与预测](HYBRID.md)通过同一残差平方合用。既可测有限逆，也有紧支的八位移版本。单臂 \(B=\langle Qf,f\rangle\) 的另一条直接行是 \(B-.393414H\)。在主控同一物理条件且沿无界子列该行除 H 后下极限非负，得到 \(h\Delta>1/(4b^2)\)。有理上端为 \(3841931760943/9765625000000<.393414\)。原全 8 链，R=4a、6a 的该行回溯均值及整链一标准误为 \((-0.152\pm1.653)\) 和 \((-0.069\pm1.414)\) 乘 \(10^{-3}\)，用 [hybrid.json](hybrid.json) 中 B、H 同帧相减即可复现。

实格只用同一 β=2.299188 的 \(12^3\times6\) 旧档 8 链 16 份。短圆数据是显式裸旋度，不对它施加连续色散。没有新链，样本 H 跨零，不用它归一，没有确认任何上述工作下端。第 265 阶段旧表的 20.9117425 倍预算未改变。

## 复算

从项目根或解压根执行。Python 3、NumPy、SciPy、mpmath，Lean 4.32.0 可选。复算只写标准输出，不启动新采样。默认离线核对 97 个输入，重放 13 份上游报告和 5 份新报告。`--lean` 另查 44 条原标量与 13 条本轮标量。`--fetch` 把三个原包、[前一发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/odd-seam-2026-12-03)的四个输入与 [12 份十月原源码](october.sha256)从匿名公开地址读到内存。没有重编整个存在性构造或形式化全部分析推导。

~~~sh
D=math_tools/handoffs/2026-12-03/slab-scale
OPENBLAS_NUM_THREADS=1 python3 -B "$D/check.py" --lean
python3 -B "$D/row.py" 4 --r 2 --z 1/8
python3 -B "$D/row.py" 4 --r 2 --z 1/8 --m 2 --halfperiod 3
~~~

| 报告 | 复算内容 |
|---|---|
| [massive](massive.json) | 27 次 Bessel 导数与连续时间格高斯投影，含扩盒 |
| [cube](cube.json) | 无质量帽、立方体行列式常数、36 个斜向单壳 |
| [row](row.json) | 288 条有理 Wilson 行 |
| [relative](relative.json) | 空间圆正反谱、384 个 Gram、原档两种交替行 |
| [hybrid](hybrid.json) | 221 次有理单臂展开、严格增益模型、同帧交叉及成本 |

## 来源和后续检验

本轮沿用[同日方法筛选](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ad30a73ccd43d4bfb52797596b95b7b1e5092a83/research/odd-seam-2026-12-03/math_tools/handoffs/2026-12-03/odd-seam/README.md)。11 个来源的缓存重新读取，输出散列仍为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。以 [DLMF](https://dlmf.nist.gov/10.29) 的递推核对正分离点导数。高斯条件期望只用正交分解和独立性，已在 [MASSIVE 第 2 节](MASSIVE.md)独立证明。未将高斯线性预测或公司模型的公开报告当作原格动力学输入。

优先在同一物理宽度 \(bjh\) 测单臂 B 和 \(Q-s_0 I\) 的紧支响应。完整 D、单臂 B 与新投影要共用一个分母和联合统计事件。若 \(B/H\) 随阶贴近 \(s_0=.2197\)，应留意无质量立方体与低能旁观分量。单个有限时距无论怎样贴近都不足以判定谱端。
