# 研究输入与核查范围

* [固定十月提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的 [MatrixGroup.lean 第 107–120 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 与 [Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)。概率 Haar、正边与几何面价格同 [第 73 轮来源](../small-coulomb73/SOURCES.md)。每时间步各边除原电单边积分。
* [第 71 轮电核](../small-frame71/ELECTRIC.md)、[第 72 轮两次谱约化](../spatial-shape72/REDUCE.md) 与 [第 73 轮真电顶点积分](../small-coulomb73/KERNEL.md) 固定零场切片、真慢簇和余项的使用范围。本轮 [RECTANGLE](RECTANGLE.md) 的 \(s_{jk},s_{0i},\kappa,\beta\) 在 \(i,j,k\) 互异时对应 [主证明 (1)–(5)](../spatial-jet75/RESPONSE.md) 的 \(s_i,1-s_i,h,b\)。中心覆盖不同的构造另见 [TOPOLOGY](../spatial-jet75/TOPOLOGY.md)。同群构造在 [BESSEL](BESSEL.md)。
* [第 72 轮颜色单态谱包围](../small-numeric72/README.md) 的 README 文件 SHA-256 为 28d9498fd8e19bc674b229110e9299004e3338b684ceabae76c98bfc2bf20f46。仅使用那里给出的单位叉积真空上端和第一激发下端。[DIRECTION](DIRECTION.md) 的方向动能证书独立处理单位叉积任意 \(E\ge6\) 的正交投影，包括非单态。
* [SHAPE](SHAPE.md) 与 [BESSEL](BESSEL.md) 中的 Fourier 系数及积分直接推导。未使用预制 Bessel 表或外部计算代码。

## 精确复算

[check.py](check.py) 和 [direction.py](direction.py) 的 SHA-256 依次为
5e8199a9d80d27d2ea1ff86d0bb5df07a9310ffd7e4ca4b87c968882856b3b47、
16a7c766a32804796a83c1d118d7efc51eb5a029867a74eb0a13fcedbd2c25a5。
按 [README](README.md) 复算，浮点显示不参与判断。方向证书遍历的叶数为 366，最大深度 12。脚本只检查有限组参数和证书，任意 \(n\) 及谱极限见正文证明。

对 (B3) 中非负整数 \(j\)，由展开
\(\exp(\tfrac\beta2(e^{it}+e^{-it}))\) 的第 \(j\) 个 Fourier 系数得
\[
 I_j(\beta)=\sum_{k\ge0}\frac{(\beta/2)^{2k+j}}{k!\,(k+j)!}.
\]
在偶整数 \(\beta\) 下把第 \(k\) 项记为 \(a_k\)。下端求到 \(k=\beta\)，上端另加 \(a_\beta q/(1-q)\)，其中
\(q=(\beta/2)^2/((\beta+1)(\beta+1+j))\) 为首个未计项与上一项的比，此后比值只减小。带符号的差和正分母用有理区间外包。对 \((\beta,j)=(256,15),(1024,31)\) 都有 \(p=1\)。在 \(n=2,3,4,5\) 上，\(R_{j,n}\) 包围宽度均小于 \(10^{-20}\)，后组到极限的距离小于前组的三分之一。四个极限依次为 \(3/2,5/2,7/4,-117/4\)。最后的负号来自角色插入有符号，未把该插入解释为概率期望。
