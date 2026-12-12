# 第 75 轮　原 Wilson 谱能分辨到哪一阶的面作用

同一固定紧单李代数，三维周期空间，真实 Wilson 规范投影和时间真空。先把两份归一实迹面价的二次型配成相同，用 \(b\) 乘配平的面价。令 \(V=\prod_i L_i,\ h=(bV)^{-1/3}\)，\(4\le L_i\le b^{o(1)}\)，\(b\to\infty\)。比较各自真空之上的格隙。只取任一固定的慢谱簇，不让能级号随 \(b\) 变大。

## 结论

若两个面价首差为 \(2n\) 次齐次项 \(\Phi\)，\(n\ge2\)，令 \(\rho_\Phi=\mathbb E\Delta\Phi(G)/d\) 为标准 Gaussian 收缩量。立方格上，同一慢能级 \(E>E_0\) 的每条有序隙都有
\[
 \delta_+-\delta_-=
 hb^{1-n}\frac{\rho_\Phi(E-E_0)}3
                   [s^{n-1}-2(1-s)^{n-1}]
        +O(\operatorname{poly}(L)h^{3n-1}),\qquad
 s=\frac2{3V}\sum_{p\ne0}\sqrt{\frac{\ell(p)}{4+\ell(p)}}<1/2 .
\]
当 \(\rho_\Phi\ne0\)，首差有固定严格符号。余项常数依赖固定的群、表示、阶数和慢能级，未主张整个谱有同一余项。

* [RESPONSE](math_tools/handoffs/2026-12-12/spatial-jet75/RESPONSE.md) 给主式与长方格上的真实整簇矩阵。任意长宽比下，[RECTANGLE](math_tools/handoffs/2026-12-12/small-coulomb75/RECTANGLE.md) 和 [DIRECTION](math_tools/handoffs/2026-12-12/small-coulomb75/DIRECTION.md) 使 \(\mathfrak{su}(2)\) 的每条固定正激发都严格同号。对一般群，[高激发的逐支检验](math_tools/handoffs/2026-12-12/small-shape75/HIGH.md) 只余群依赖的有限低簇，另可直接用 [近立方形状控制](math_tools/handoffs/2026-12-12/small-shape75/RECT.md)。
* [RANKONE](math_tools/handoffs/2026-12-12/spatial-jet75/RANKONE.md) 从一个固定正慢激发的有序格隙反推 \(\mathfrak{su}(2)\) 上的面价。两倍自旋上限 \(N\) 已给定时，最多拖到 \(2N\) 次才分开。在 \(SU(2)\) 与 \(SO(3)\) 间达到此阶，前者最少需要 \(2^{2N-1}\) 维（奇 \(N\)）或 \(2^{2N-1-\nu_2(2N)}\) 维（偶 \(N\)）。[PARITY](math_tools/handoffs/2026-12-12/spatial-jet75/PARITY.md) 给同一伴随基本面的直接读法。[BESSEL](math_tools/handoffs/2026-12-12/small-coulomb75/BESSEL.md) 给同一 \(SU(2)\) 群上的另一对真实忠实表示和单边对照。
* [TOPOLOGY](math_tools/handoffs/2026-12-12/spatial-jet75/TOPOLOGY.md) 给一般中心商的同时构造。任意指定有限阶均可用有限维忠实表示使各中心商的局域动作匹配到该阶，接着使格隙分开。全热迹在更低阶已可见中心重数。改变给定阶数时会改变表示。
* \(\rho_\Phi=0\) 时，用 [逐阶筛选](math_tools/handoffs/2026-12-12/small-shape75/ORDER.md) 和 [混合收缩](math_tools/handoffs/2026-12-12/small-shape75/WICK.md) 保留更高阶候选。对于调和四次的差，首候选为 \(h^5\) 量级的慢算子，同时含磁交换子和电四次动量。[真实表示例](math_tools/handoffs/2026-12-12/small-shape75/HARMONIC.md) 展示 \(SU(N),N\ge4\) 的非标量响应。给定慢本征空间的压缩仍须独立检验。

## 复算与边界

在解压目录运行

```sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
```

程序复算角色重数、Taylor 和 Wick 系数、最小维数、动量表、椭率无关的有理不等式与颜色收缩。详细证明由各页给出。有限检验没有替代极限证明，亦无新 Monte Carlo 链。[来源与核查](math_tools/handoffs/2026-12-12/spatial-jet75/SOURCES.md) 列出要保留的限制。

这里的 \(h\) 是小盒慢能量的格单位，不是固定物理时间步。以上结论不给出固定正物理体积细化时的隙，也没有给出所有支撑相上统一的长距指数。
