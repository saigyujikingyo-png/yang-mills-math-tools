# 第 81 轮　全部平坦分支的有限时间扭转作用

固定紧连通简单型 \(G\)，给定忠实酉表示的原价格度量。取三个周期 \(4\le L_i\le L=\max_i L_i\)，\(m=\min_i L_i,\ V=\prod_i L_i,\ h=\beta^{-1/2}\)。对一张实际平坦正边表 \(X\)，令
\(\mathcal D(X)=\operatorname{Tr}\omega(\Delta_X)-\operatorname{Tr}\omega(\Delta_1)\)，
\(\omega(s)=2\operatorname{arsinh}(\sqrt s/2)\)。考察
\[
 \mathcal I_T(\zeta)=
     \min_{\substack{X\in H^1([0,T],\mathcal F),\ g\in G^V\\
          X(T)=\zeta\cdot(g\cdot X(0))}}
            \int_0^T\big(\tfrac12|\dot X|_E^2+\mathcal D(X)\big)\,dt .
\]
\(\zeta\) 为三条实际末缝的中心平移。末规变 \(g\) 在极小化中自由。所有分支使用**同一份单位背景扣除**，初点自由，允许三根圈不在原群的共同极大环面。几何部分对任意 \(T>0\) 成立。

## 与本轮真实热迹证明的接口

* [COMPONENT (1474)–(1478)](COMPONENT.md) 将每个分支写成一份共同中心化子极大环面的三重积，除以有限仿射群。给出分支保持条件、末端的有限共同线性标号及实格绕数。[SPEED (1479)–(1485)](SPEED.md) 证明每个规商子路的内在长度等于该仿射商长，给一整条实际格保速提升及末规变。因此上面的 \(\mathcal I_T(\zeta)\) 等于 [ACTION (A1)](../spatial-action81/ACTION.md) 直接在规商上的极小值，时间记号对应 \(T=nh\)。
* [DENSITY (1486)–(1491)](DENSITY.md) 证明任意实际有限能平坦路可保两端及任意给定有限时刻作分片光滑强 \(H^1\) 逼近。即使预先固定 \(g\)，此稠密性仍成立。固定 \(g\) 后另行极小化的反向保速等式可能失败，例子见 SPEED 末段。
* [JET (1492)–(1497)](JET.md) 延拓全部平坦分支的一阶数据。[DISTANCE (1498)–(1503)](DISTANCE.md) 给任一商起点的内在距离在全表上的规不变光滑近似，振幅及全域梯度至多 \(CL\)，Hessian 至多 \(CL^{3/2}/\sigma\)。在距平坦 \(P h^{2/5}\) 的管内取环境终磨 \(s=h^{2/5}\)，梯度范数至多 \(1+P_1h^{2/5}/\sigma\)，平坦商距离误差至多 \(CL\sigma\)。取 \(\sigma=h^{1/4}\) 给 (A6)。共同仿射群和中心缝搬运都保持。
* [POTENTIAL (1504)–(1508)](POTENTIAL.md) 给 \(0\le\mathcal D\le CV/m^4\)，实环面带权斜率至多 \(C\sqrt V/m^3\)，Hessian 下界为 \(-C/m^2\)。[MINIMUM (1509)–(1516)](MINIMUM.md) 给极小路、守恒量、扭转速度与碰撞方程。[ACTUAL (1517)–(1520)](ACTUAL.md) 给所有实际最优路整体 \(C^{1,1}\)。由 [SHORT §5](SHORT.md) 的加强，每边速度至多 \(C/m^2\)、右平凡化加速度至多 \(C/m^3\)，全程至多 \(C(1+TL/m^2)\) 个开段。每段零模等级恒定，实际路只需一份固定站点规变。可接 [MARKOV (W4)](../small-bridge81/MARKOV.md)。

## 定时作用的推论

1. [SHORT (1521)–(1528)](SHORT.md) 证明每个被保持分支都有扭转不动点。对 \(T\le c_G m^2/L\)，每支的定时极小值**精确等于** \(T\) 乘该支扭转不动点上的最小势。超额作用至少是实际动能的一半。对非平凡扭转，立方上的静态区终点与 \(L\) 同阶。这测量的是最优路何时离开常路。
2. [SHAPE (1529)–(1533)](SHAPE.md) 与 [STEP (1534)–(1540)](STEP.md) 在 \(L_i=M r_i,\ T=\tau M\)，形状及 \(\tau\) 属于正紧集时，给全部分支第一格修正。固定形状时，系数是 \(\tau\int W_2\) 在全部并列连续最优路上的最小值。除非允许零成本常中心路，修正严格为正且为 \(M^{-2}\) 阶。形状或时间变化时，(1538) 保留每份近优标号的主项差，(1539) 给参数按 \(M^{-2}\) 扰动的导数补偿。不被保持的分支没有可行平坦路。真实热迹先固定整格令 \(h\downarrow0\) 再令 \(M\to\infty\)，或同时令 \(L=h^{-o(1)}\)，详见 (1540)。
3. [QUADRATURE (1541)–(1545)](QUADRATURE.md) 给商点动能加节点势的均匀定时离散。步长 \(\Delta\) 时最小作用误差至多 \(CVT\Delta^2/m^6\)。按实际最优路采样的原矩阵弦价也有同一量级，允许经过零模尖点。

## 来源与可复算入口

约定与十月源码对应关系见 [SOURCE](../bulk-eight68/SOURCE.md)、[TRANSFER](../small-flat71/TRANSFER.md) 和 [SPECTRAL](../small-flat71/SPECTRAL.md)。沿用 [第 80 轮平坦切片及提升](../small-shape80/README.md) 和 [标量频率傅里叶系数](../spatial-joint80/SHAPE.md)。极大环面、实根反射等紧群基本事实与 [GENERAL](../small-shape79/GENERAL.md) 相同。外层热迹另外使用同轮 [ACTION](../spatial-action81/ACTION.md) 和 [LOWER](../small-bridge81/LOWER.md)，其余几何、离散和定时变分论证独立于该迹估计。本轮未推出固定物理尺度细化的质量隙。

在本目录用 Python 3 和 NumPy 运行

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

可加 --standalone 跳过相邻目录链接。可加 --source-root 及 OpenAI-YM 十月提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的本地根路径，核对 Scale、Wilson/Law、MatrixGroup 的 SHA-256。[check.py](check.py) 的 SHA-256 为 a050af70e512c0f27e433029f7ff0fe3492761fe8cc18b0670b900841b7d9277。脚本检查 72 个连续公式号、定界符及链接。数值部分用 \(SO(6)\) 的非共环面三元组（带一维共同中心化子环面），核 \(4^3\) 实格上的扭转、逐面平坦、规方向正交、联合色相位与 \(960\) 维真实协变 Laplacian 的迹差。另核退化方向的一阶数据、平移延拓、反射外幂平均、半周期离散、分支并列的代数例，以及一组三轴常相位的形状积分和五份实际格频率和。有限数值对照不替代纸面证明。
