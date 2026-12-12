# 第 76 轮　任意长宽比的小盒中心谱

固定紧连通群，李代数非阿贝尔简单，取固定忠实酉表示及其归一 Wilson 度量。原三维空间周期 \(L_i\ge4\)，不限制长宽比。记 \(h=\beta^{-1/2},\ L=\max_i L_i=o(\beta^{1/30})\)，\(\lambda_0\) 是真实电归一物理转移的首值。用 \(Z=Z(G)\) 表中心，\(C=C_{\rm Ad}\)，\(\chi=\prod_i\chi_i\) 为 \(Z^3\) 上非平凡角色。每轴设
\[
 W_i=\frac{\sqrt V}{L_i}\int_0^{2\pi}\sqrt{2\Phi_i(\theta)}\,d\theta,
 \qquad
 \mu_G(\chi_i)=\min_{\chi_i(z)\ne1}
                       \frac{C|a_z|^2}{4\pi^2},
\]
其中 \(\Phi_i\) 由 [SHAPE (1224)](SHAPE.md) 给出，\(a_z\) 在**实际商群**中取满足 \(\exp a_z=z\) 的最短对数，平凡角色的空最小值为正无穷。

在该限序，真实转移最上面的 \(|Z|^3\) 个正谱值恰是每个中心角色各一条。它们在自身角色内简单。非平凡角色的首值满足
\[
      -h\log(1-\lambda_{\chi,1}/\lambda_0)
          =(1+o(1))\frac{\min_i W_i\mu_G(\chi_i)}{\sqrt C}.
\]
这是相对误差，允许右侧的尺度趋零或趋无穷。\(Z\ne1\) 时全谱首隙在同一精度上取 \((\max_i W_i)\max_{\chi_i\ne1}\mu_G(\chi_i)/\sqrt C\)，最大 \(W_i\) 在最短轴上。这里全谱首隙仍以 \(-h\log\) 读。若中心平凡，此法排除了同尺度的额外指数小分裂，未指定实际幂次。

## 证明与核对入口

* [SHAPE (1222)–(1228)](SHAPE.md) 给单轴有效尺度、任意形状的统一角势和严格排序。
* [RELATIVE (1229)–(1238)](RELATIVE.md) 沿 [同轮 AXIS](../spatial-flux76/AXIS.md)、[BARRIER](../spatial-flux76/BARRIER.md) 的真实加权真空，改为逐轴相对费用，核对 [第 71 轮 GAP](../small-flat71/GAP.md) 允许的周期。[CAPS (1239)–(1245)](CAPS.md) 沿 [同轮 BRIDGE](../spatial-flux76/BRIDGE.md) 保留全维共动核，增加磁作用受控的多步端帽和同井核。[COUNT (1246)–(1249)](COUNT.md) 给角色首支、第二支和全谱识别。
* [GEODESIC (1250)–(1253)](GEODESIC.md) 用共轭类之间的最短测地直接构造环面路径提升，证明等号刻画及多轴下端。[CENTRES (1254)–(1258)](CENTRES.md) 逐族列出全部中心商和可用的特征标。根格约定和分类来源见该页。
* [LIMIT (1259)–(1266)](LIMIT.md) 给不依赖横向比的第一格距修正。[EXTREME (1267)–(1273)](EXTREME.md) 给退化到一、二、三个连续频率维数的角积分，短轴另有正的对数形状项。这些是作用常数本身的展开。
* 十月 Wilson 源码归一见 [第 68 轮 SOURCE](../bulk-eight68/SOURCE.md) 和 [第 71 轮 TRANSFER](../small-flat71/TRANSFER.md)。本页不把小盒中心扇区的指数律外推到固定物理盒或局域中性质量隙。

## 独立复算

在本目录运行

    python3 -B roots.py
    OPENBLAS_NUM_THREADS=1 python3 -B check.py

[roots.py](roots.py) 只用标准库，从 Cartan 矩阵反射出 53 份根系并在 145 个中心商上核对根数和角色。[check.py](check.py) 需 NumPy，包含前者全部测试。它检查公式号、本地链接、各相对费用的临界幂、有限矩形扭转的直接求和、连续修正和固定绕数窗口的对数系数。可加 --standalone 跳过邻接目录链接，或加 --source-root 指向十月提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的 OpenAI-YM 根复核三份 SHA-256。有限格数值只用于交叉核对，不取代解析证明。
