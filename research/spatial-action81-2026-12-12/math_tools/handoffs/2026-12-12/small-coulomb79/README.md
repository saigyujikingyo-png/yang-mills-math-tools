# 任意单连通紧简单群的中心步权与首返

取固定忠实酉表示，三空间整数周期 \(4\le L_i\le L=h^{-o(1)}\)，\(h=\beta^{-1/2}\to0\)，\(V=\prod L_i,\ \kappa=(h^2/V)^{1/3}\)。每个被物理特征标检测到的非单位中心元都对应一份标记基本余权 \(J\)。[RETURN (A27)](RETURN.md) 给出
\[
 -h\log(1-\lambda_\chi/\lambda_0)
    \ \ge\
 \min_{i,J:\ \chi_i(\exp(2\pi J))\ne1}
  \left\{S_{i,J}-\kappa(E_{\mathfrak g}-E_{\mathfrak k_J})T_i^*\right\}
                    -O_*(h^{7/10}).
\]
\(S_{i,J},T_i^*\) 按实际格势取，见 [SLOPES (A8)](SLOPES.md)。剩余半单代数 \(\mathfrak k_J\) 的能量在母群限制内积下计算。\(O_*\) 可乘 \(L,1+|\log h|\) 的固定多项式。证明使用 [内域转移 (1374)](../small-shape79/ENTRY.md)。相反方向来自 [直路下端 (S1)](../small-bridge78/SPLIT.md)，按 [ORBITS](../small-bridge79/ORBITS.md) 取相同的最短中心候选，故组合后为等式加 \(O_*(h^{7/10})\)。对中心平凡的群，此特征标表为空。全局形式的比较另见 [有限中心覆盖](../spatial-centre79/COVER.md)。

## 使用各式

1. [CONE (A1)–(A6)](CONE.md) 用内部根的最大圆角 \(D\) 和全根最大圆角 \(\rho\) 定位。只要 \(D\le\rho/4,\ \rho>0\)，所有内部根的实提升均不超过 \(D\)，全部跨根实跨度至多 \(2D\)。这一步处理仿射壁和非正则交会。
2. [SLOPES (A7)–(A15)](SLOPES.md) 给每个目标配一份跨根权。用破缺表示的迹对重根求导，只有在远离指定直线的区域才平滑。
3. [OUTER (A16)–(A24)](OUTER.md) 在所有中心井的共同补空间给两向算子范数界。内域只标记主轴，横向两圈任意。
4. [RETURN (A25)–(A29)](RETURN.md) 用真实首返把局部上端转成谱隙上端，列出 \(D_l\) 的两类作用与三张中心值表。(A29) 对同一权在所有中心给出统一 \(3/2\) 阶增量界。
5. [EXACT (A30)–(A32)](EXACT.md) 保留一整张跨根表比较斜率和频率，给出更宽内域的可选版本。主结论只需第 1–4 项。

## 来源和复算

* [固定十月提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的 [MatrixGroup.lean 第 107–120 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 与 [Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)。概率 Haar、正边与几何面价格同 [第 73 轮来源](../small-coulomb73/SOURCES.md)。每时间步各边除原电单边积分。
* 几何使用 [Meinrenken §5.1](https://arxiv.org/pdf/math/0209194#page=13) 的闭室参数与 [Etingof，Corollary 19.11](https://math.mit.edu/~etingof/lnlg.pdf#page=91) 的根和性质。非单位中心对应最高根系数一的节点，也可对偶应用 [Lemma 31.2](https://math.mit.edu/~etingof/lnlg.pdf#page=137) 和 [Proposition 31.11](https://math.mit.edu/~etingof/lnlg.pdf#page=140)。
* 电核及井的距离见 [TRANSFER](../small-flat71/TRANSFER.md) 与 [ROOTS](../small-flat71/ROOTS.md)。正权行估计和原场低谱比较见 [CURVATURE](../small-coulomb77/CURVATURE.md) 与 [LOW](../small-coulomb77/LOW.md)。单色格势和一维误差见 [第 76 轮 SHAPE](../small-coulomb76/SHAPE.md) 和 [第 78 轮 WEIGHT](../small-coulomb78/WEIGHT.md)。
* [check.py](check.py) 的 SHA-256 为 942f413034ca0898fe96c2705717b24eafbc9e781f1361a8227eaf18fd8af65b。仅依赖 Python 标准库，不读取本地数据，不联网、不写入。

    python3 -IB check.py

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb79/check.py

脚本用整数和有理数复核 32 个根系、68 个标记、72391 份闭室样本。检查包括最高根的两段分解、圆角实提升、非目标交壁、中心移位、\(D_l\) 的相位表和跨根 Gram 二次型。有限复算不替代任意固定秩的证明。以上限序仍在小格盒范围，未给出连续物理质量隙。
