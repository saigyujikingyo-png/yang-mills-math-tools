# \(SU(N)\) 的扭转谱配对和读出时间

固定 \(N\ge2\) 和任一忠实酉表示。取真正的 Wilson 转移，\(\beta=h^{-2}\)，三个整数空间周期 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod L_i\)，\(\kappa=(h^2/V)^{1/3}\)。电归一每边一次，物理空间保留全部站点 Gauss 投影。取非平凡中心特征 \(\chi\)，只在它检测的轴中选最长轴 \(i_*\)。令
\[
     J=\mathrm i\,\operatorname{diag}(1,\ldots,1,1-N)/N,\qquad
     Q=2(N-1),\qquad
     T_*=\frac{\sqrt V\,|J|}{L_{i_*}}
                 \int_0^{2\pi}\frac{dt}{\sqrt{2Q\Phi_{i_*}(t)}} .
\]
\(\Phi_i\) 是 [原格单色势](../small-coulomb76/SHAPE.md)，没有热力学极限替换。\(T_*\) 正是 [第 79 轮 (A8)](../small-coulomb79/SLOPES.md) 的 \(T_{i_*}^*\)。对任一固定 \(0<\tau<1/30\)，当
\[
     nh\ge(1+h^\tau)T_*,\qquad n\le h^{-C}
\]
且 \(C\) 固定时，令 \(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\)，则 [CORE (B36)](CORE.md) 给出
\[
        \frac{Z_\chi(B_h)}{Z_0(B_h)}
            =n\delta_\chi(1+O_M(h^M))\qquad(M>0).
\]
\(Z_\chi\) 是 [TWIST (12)](../spatial-clock77/TWIST.md) 中用末缝权 \(1-\operatorname{Re}\chi\) 的非负路径积分，\(Z_0\) 是平凡扇区迹。这里只证明足够时间。对未指定短时的反向作用下端不作推断。

这项结果不能原样推广到全部单连通紧简单群。[STATIC (B46)](STATIC.md) 给出 \(Sp(2)\) 在固定 \(16\times4\times4\) 空间、只检测长轴时的反例。在 \(nh\to(5/4)T\) 下，扭转比与 \(n\delta_\chi\) 之比的对数乘 \(h\) 后下极限仍至少为 \(S/18>0\)。在 \(\operatorname{Spin}(2r+1)\) 族中，任意统一的小于二的正时间倍数都可被固定秩、固定空间的例子排除。倍数二是否足够不由此反例决定。

## 证明顺序

1. [BALL (B1)–(B8)](BALL.md) 在基本表示上证明最近中心球外的 \(|\operatorname{Tr}g|\le N-2\) 和球内精确四次根矩上端。这里的基本表示仅用来读几何。
2. [SUPPORT (B9)–(B15)](SUPPORT.md) 给每个辅助时间角建立单角四次支撑多项式，累加到全部伴随角，在删除小角后仍保留 \(Q\Phi_i(s)\) 主项。
3. [FOLD (B16)–(B23)](FOLD.md) 在最近中心改变时，为同一行全部端点给一份共同微分上端，用真电核的对称倾斜保持整条截能作用 \(S_i(E+w)\)。其中 \(E=\kappa E_{\mathfrak{su}(N)}\)。
4. [PAIR (B24)–(B27)](PAIR.md) 对每个正值和负值分别按重数配对，得到任意格步的正扭转上端。低于势顶的谱空间整体参与极小极大。
5. [CORE (B28)–(B37)](CORE.md) 以阈值处的首返处理 \(w\le h^{1/2}\)，补回半单中心化子真空，得到 \(S_i(E_{\rm eff}+w)\)，其中 \(E_{\rm eff}=\kappa(E_{\mathfrak{su}(N)}-E_{\mathfrak{su}(N-1)})\)，均用原内积限制。标记和停用核可用 (B35) 的上端，若另有 [CENSOR (P9)](../spatial-centre79/CENSOR.md) 则同样有相对精度。
6. [STATIC (B38)–(B47)](STATIC.md) 独立证明与中心平移共轭的平坦表给出的真实正路径下端，计算长轴系数和反例。

## 来源和复算

* [固定十月提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 中的 [MatrixGroup.lean 第 107–120 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 与 [Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 固定概率 Haar、正边及几何面。转移归一及真空分离见 [TRANSFER](../small-flat71/TRANSFER.md) 和 [SPECTRUM](../spatial-well71/SPECTRUM.md)。
* 原场的面弦正权、低频比较及实际频率见 [CURVATURE](../small-coulomb77/CURVATURE.md)、[LOW](../small-coulomb77/LOW.md)、[OUTER](../small-coulomb79/OUTER.md)。单角势抛物坐标凸性见 [CONVEX](../small-coulomb78/CONVEX.md)，秩一配对见 [CLOCK](../small-coulomb78/CLOCK.md)。
* 共同井的首返、半单内管、中心步与反向正路径见 [RETURN](../small-coulomb79/RETURN.md)、[ENTRY](../small-shape79/ENTRY.md)、[ORBITS](../small-bridge79/ORBITS.md) 和 [SPLIT](../small-bridge78/SPLIT.md)。比较核与扇区计数见 [CENSOR](../spatial-centre79/CENSOR.md)。[第 79 轮来源](../small-coulomb79/README.md) 列有闭室和根系的原始文献。
* [check.py](check.py) 的 SHA-256 为 a02734c567841f242d4b1f70a57fd4ae0e3396e88c112cceaba2f73d1346ae61。脚本只用 Python 标准库，无文件、网络或第三方依赖。

    python3 -IB check.py

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb80/check.py

复算包含 24309 个角表、197376 个单角支撑点、3741 个由球外切换中心的短步、12 张原格势表及 47 张静态反例根表。四次矩、球距离比较、各误差指数及 (B43)、(B46) 的有理界精确复核，三角和与切线抽样使用浮点数。有限抽样不替代证明。所得小格盒能量关系未给出固定物理尺度的连续质量隙。
