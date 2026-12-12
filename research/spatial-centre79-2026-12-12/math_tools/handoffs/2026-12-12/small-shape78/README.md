# 第 78 轮　分簇后的原电核与破缺频率

固定 \(G=SU(N)\) 任一忠实酉表示及其归一实迹价格，三周期 \(4\le L_i\le L=h^{-o(1)}\)，\(h=\beta^{-1/2}\)。选一轴及两簇 \(N=n+k\)。在跨簇角隙至少 \(c h^{3/1000}\)、同簇角径至多 \(C h^{2/5}\)、全部磁面弦总二范数至多 \(C h^{99/100}\) 的域中，原定向倾斜核受 \(H=S(U(n)\times U(k))\) 真实转移的二次型控制。两端各加的指数乘子为
\[
    \exp\!\left\{\tfrac12
       \left(nk\,\ell'(t_A)^2-\operatorname{Tr}_{\mathfrak m^V}
                                  \omega(\Delta_A)\right)\right\}.
\]
其中 \(t_A\) 是轴圈两簇角均值之差，\(\mathfrak m\) 为破缺颜色，\(\Delta_A\) 是 \(H\) 在该表示的协变 Laplace。双线性型的乘性误差为 \(\exp(P(L)h^{797/1000})\)，另有加性小尾 \(\exp(-c h^{-1/50})\)。这仍保留了 \(H\) 的全部边和电归一。主要交接见 [ENTRY (1341)–(1342)](ENTRY.md)，接回 \(SU(N)\) 真分裂的步骤见 [同轮 FACTOR](../spatial-block78/FACTOR.md)。

## 证明顺序

* [LINE (1299)–(1307)](LINE.md) 由每站轴绕圈标号出发在 Grassmann 流形上最近化，得到精确横截及只含一次逆角隙的距离界。\(k=1\) 的标号是复直线。
* [JACOBIAN (1308)–(1314)](JACOBIAN.md) 明确体元、两端测试函数和唯一一次相对商积分。残余的逐站 \(H\) 作用贯穿积分。
* [STEP (1315)–(1323)](STEP.md) 在相邻横截间作极分解搬运，保留真实非平坦 \(H\) 面微分，逐个核对各个高斯、群和商体积常数。
* [FREQ (1324)–(1330)](FREQ.md) 用三份酉等价的对角块和一次 Schur 补，给任意允许底表上的双向频率迹误差。上界为 \(C R(A)^2/\mu^3\)，没有额外的体积因子。
* [SHIFT (1331)–(1334)](SHIFT.md) 在电弦的环境矩阵空间先用原权的两端梯度做定向配方。[SLOPE (1335)–(1340)](SLOPE.md) 精确计算两簇行列和，使簇内斜率只按平方付费。两页与 [STEP](STEP.md) 的合并次序见 [ENTRY](ENTRY.md)。
* [ACTION (1343)–(1349)](ACTION.md) 独立证明每个横向符号下的有限格轴势对 \(\theta(2\pi-\theta)\) 严格凸。所得全能量切线不等式可与 [同轮 CONVEX](../small-coulomb78/CONVEX.md) 及 [CLOCK](../small-coulomb78/CLOCK.md) 对照。

所有上界均在原格小盒限序使用，未将带电的中心分裂外推到固定物理盒的中性质量隙。

## 来源与复算

十月源码的归一对应见 [第 68 轮 SOURCE](../bulk-eight68/SOURCE.md) 及 [第 71 轮 TRANSFER](../small-flat71/TRANSFER.md)。在本目录运行

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

[check.py](check.py) 只需 NumPy。在三条环边的局部微分测试中用中心差分复核横截体元，在 \(4^3\) 非平坦 \(SU(3)\)、\(SU(4)\) 场上核对破缺旋度和迹的二次误差。另测定向配方、角梯度恒等式、费用有理数幂、单色角积分和尾界。数值只作交叉核对。可加 --standalone 跳过相邻目录链接。加 --source-root 指向十月 OpenAI-YM 提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的源码根，可复核三份 SHA-256。
