# 第 77 轮　小盒端段和轴时间

取 \(h=\beta^{-1/2},\ L=\max_i L_i=h^{-o(1)}\)，原始空间周期均至少 4。主要结论为真实场逐端点核下界。对 \(SU(2)\) 基本表示的中心扇区首值，它和同轮 [KERNEL](../small-bridge77/KERNEL.md) 的中段相接得到
\[
  -h\log(1-\lambda_{\chi,1}/\lambda_0)
       \le\min_{i:\chi_i\ne1}(S_i-\kappa E_0T_i)+h^{7/10-o(1)} .
\]
这里 \(\chi\) 为非平凡空间中心特征，\(\kappa=h^{2/3}V^{-1/3}\)，\(E_0\) 为慢算子真空能。两个方向的合并见同轮 [CLOCK](../spatial-clock77/CLOCK.md)。本目录不对固定物理体积或中性质量隙做外推。

* [GATES (1274)–(1277)](GATES.md) 处理任意紧连通简单李代数及固定忠实酉表示。真实井的质量集按全站规积分进入共动端球，含常边与非常边分解。端段可截于 \(s\le h^{9/20}\) 或 \(s\le h^{1/2}\)。
* [FIXED (1278)–(1283)](FIXED.md) 用一条原点振子链，保留全边变量。依靠整条链在端球条件下的共轭对称，消去磁 Hessian 的一次项。
* [JOIN (1284)–(1286)](JOIN.md) 逐端点接合，给出 \(SU(2)\) 谱作用上界、真空归一的符号和对中段输入的独立复核。
* [ACTION (1287)–(1290)](ACTION.md) 比较轴势和同斜率抛物线势。标量 Maupertuis 作用从右解析，二阶系数为严格正的收敛差积分。这里没有把几何二阶系数认作真实谱二阶系数。
* [TIME (1291)–(1298)](TIME.md) 给轴时间任意长宽比的展开及一致比较，涵盖横向拉长时对数与平方根对数间的过渡。两个周期族给出时间排序反转。

归一来源为 [SOURCE](../bulk-eight68/SOURCE.md) 中固定的十月 OpenAI-YM 源码及 [TRANSFER](../small-flat71/TRANSFER.md)。用本目录的 [check.py](check.py) 可独立复核公式编号、本地链接、振子协方差、四元数共轭平均、原三维谱中的时间、能量导数和格距修正。运行

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

只需 NumPy。可加 --standalone 跳过邻近目录链接。加 --source-root 指向提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的 OpenAI-YM 源码根可核三份 SHA-256。有限数值用于复核，解析证据在各页。
