# 第 79 轮　一般中心轴及紧连通剩余群的低能谱

空间周期 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod_i L_i\)，\(h=\beta^{-1/2}\to0\)，\(\kappa=(h^2/V)^{1/3}\)。各真实转移按每条电边自己的概率 Haar 积分归一。内积总取价格在单位处的 Hessian。\(O_*\) 可乘 \(L,1+|\log h|\) 的固定多项式，\(P(L)\) 只含 \(L\)。这些结果处理弱裸耦合的小格盒，未给出固定物理盒的中性质量隙。

## 一般中心轴

* [GENERAL (1350)–(1357)](GENERAL.md) 选实际群非平凡中心元的最短对数 \(2\pi J\)，用原群元素判别 \(\pm J\) 的有向支。半程时伴随像本身可能相同。
* [TUBE (1358)–(1364)](TUBE.md) 只标记主轴的一条圈。总磁弦二范数至多 \(C h^{99/100}\)，主角离两端至少 \(c h^{1/15}\)，半单方向扰动至多 \(C h^{2/5}\)。横向两圈不设角径限制。在 \(H=Z_G(J)\) 上取得精确正交横截。
* [SLOPE (1365)–(1369)](SLOPE.md) 与 [ENTRY (1370)–(1374)](ENTRY.md) 将未投影及 Gauss 投影的原定向倾斜核送到真 \(H\) 核。对 [同轮 SLOPES (A7)](../small-coulomb79/SLOPES.md) 的权，内域范数至多 \(\Lambda_G\exp(-\kappa E_{\mathfrak g}-Qh^{7/10}/2)\)，\(Q=\dim G-\dim H\)。保留全跨根角表时还可将半单方向扰动放到足够小固定倍的 \(h^{1/15}\)，见 [EXACT](../small-coulomb79/EXACT.md)。

## 剩余群、中心商和热迹

下列结果独立适用于任意固定紧连通 \(H\) 及忠实 Wilson 价格。有限中心商在全部计数中保留。只接一般中心轴主式时，用到本列第 1 项的环面主角谱和第 2 项的真空上端即可。

1. [TORUS (1375)–(1383)](TORUS.md) 允许任意格 \(T=\mathfrak t/\Gamma\) 和非对角度量。平坦平移分解给每个中心电通量的快谱。[CHARGE (1384)–(1392)](CHARGE.md) 在同一电核内减去公共项，算出真通量差的四次修正及第一格隙。
2. [TWIST (1393)–(1398)](TWIST.md) 计算短步的相容提升数，并用整热环逐轴消去扭转。环面投影上的磁通恒为零。[VACUUM (1399)–(1404)](VACUUM.md) 给真实首值双侧比较，特别有
   \[
     -\log(\lambda_H/\Lambda_H)=\kappa E_{[\mathfrak h,\mathfrak h]}+O_*(h^{4/3}) .
   \]
3. [FLUX (1405)–(1411)](FLUX.md) 给非零磁通的 \(c/L\) 严格损失及零磁通真空在简单因子中心井的定位。[SECTOR (1412)–(1418)](SECTOR.md) 对每个合法的中心特征 \((\ell,\chi)\) 识别一条单重首支。若 \(\xi_{x,i}=L_i\ell_i/V,\ h|\xi|\le C\)，则其与全真空的负对数差为
   \[
       \tfrac12h^2|\xi|^2+O_*(h^4|\xi|^2)+O(h^\infty),
   \]
   同一特征内其次谱至少相对损失 \(c_C\kappa\)。当 \(\ell=0\) 时没有在此公式中解析有限中心的指数小分裂。
4. [HEAT (1419)–(1424)](HEAT.md) 给任意中心插入、全部 \(n\kappa\ge s_0>0\) 的归一物理迹。对 \(n\ge h^{-1}\) 无上限，必须保留有限分支群 \(\pi_0Z(H)\) 的真实首支。非零连续电通量部分是对偶格 Gaussian 和，误差以无插入格和作单位。
5. [MIXED (1425)–(1431)](MIXED.md) 算出直积价格到真实耦合价格的第一个真空修正和连续中心电通量的四次系数。中心方向的 Hessian 要在整个李代数上取 Gaussian 均值。例如 \(U(2)\) 基本表示的系数为 \(2\)，只在中心圆上取均值会得到 \(1/2\)。

## 来源和复算

十月 OpenAI-YM 固定提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的概率、格与表示约定见 [SOURCE](../bulk-eight68/SOURCE.md) 及 [TRANSFER](../small-flat71/TRANSFER.md)。群与根格见 [ORBITS](../small-bridge79/ORBITS.md)。内域使用 [第 78 轮原电核推导](../small-shape78/README.md)，真空、谱隙及单步矩分别引用 [GAP](../small-flat71/GAP.md)、[SPECTRUM](../spatial-well71/SPECTRUM.md)、[SERIES](../spatial-shape72/SERIES.md)、[REDUCE](../spatial-shape72/REDUCE.md) 与 [ORDER (1190)](../small-shape75/ORDER.md)。

本目录内运行

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

[check.py](check.py) 依赖 NumPy。加 --standalone 可跳过相邻目录链接，或加 --source-root 及该提交的源码根来核三份上游 SHA-256。脚本 SHA-256 为 bc752ba14f80af24ec33b3e88a16210f727e4d4a3fd3ff3e3fb284e1bf29f593。复算包括 82 个公式号及本地链接、紧辛群方向与根表、\(4\times5\times6\) 余链的模六计数和实协方差、斜格相位、真实混合电价的实虚误差、两边模型的直接谱、空环面和空半单两侧的中心下降以及有限群的扭转迹。后两类有限模型只核对公式和符号，任意秩及渐近余项的论证见对应正文。
