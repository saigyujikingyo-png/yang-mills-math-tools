# 中心井之间的首返和扭转迹的能量分辨率

本目录有两条独立结果。取三个整数空间周期 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod_iL_i,\ h=\beta^{-1/2},\ \kappa=(h^2/V)^{1/3}\)。\(O_*\) 允许乘 \(L,1+|\log h|\) 的固定多项式。

## \(SU(N)\) 的真实首返

固定忠实酉表示。在最长被检测轴 \(i_*\) 上，以 \(E_H\) 为原内积限制到 \(\mathfrak{su}(N-1)\) 的慢真空。由 [SCALE (P10)](SCALE.md)，
\[
   -h\log(1-\lambda_\chi/\lambda_0)
    =S_{i_*}^{(1)}-\kappa(E_0-E_H)T_{i_*}^*+O_*(h^{7/10}).
\]
这是几份原场估计的组合。本目录负责外域、内外拼接和最短目标到真实谱的上界方向。

* [WEIGHT (W1)–(W7)](WEIGHT.md) 对任意一对中心指定两簇，只对跨簇根积分。 [WALL (W8)–(W12)](WALL.md) 在真正可能遇到跨簇奇壁的区域作局部平滑。
* [OUTSIDE (O1)–(O6)](OUTSIDE.md) 处理所有中心井的公共补集。在分离区，如果某个横向主簇角径过大，从尚未使用的低谱位置取得额外频率。
* [PATCH (J1)–(J7)](PATCH.md) 用局部化的平方差把有向核的实部界接到首返逆算子。其内域输入由 [ENTRY (1342)](../small-shape78/ENTRY.md) 与 [FACTOR (F1)–(F3)](../spatial-block78/FACTOR.md) 给出。相反方向来自 [SPLIT (S4)](../small-bridge78/SPLIT.md)。
* [SCALE (P8)–(P10)](SCALE.md) 把解除中心化子真空计费的端点区半径由 \(h^{3/1000}\) 改为 \(h^{1/15}\)，列出内外所有受影响的幂次。精确到 \(h^{7/10}\) 的版本使用此选择。

## \(SU(2)\) 的真实扭转迹

[CONVEX (C8)–(C16)](CONVEX.md) 证明原格单色扭角势是 \(\theta(2\pi-\theta)\) 的严格凸函数。由此得到任意未越过势顶的截能作用 \(S_i(q)\) 和时间 \(T_i(q)\) 之间的关系。

[CLOCK (C17)–(C25)](CLOCK.md) 在 [第 77 轮 PAIR](../spatial-clock77/PAIR.md) 的同群 Hessian 配平约定下，给出两扇区整个正谱的成对差上端。若 \(\mathcal B\) 为未标记或大步标记的原核，\(\ell_0\) 为该核首值，对任意整数 \(n\ge2\) 有
\[
    \frac{Z_\chi(\mathcal B)}{\ell_0^n}
      \le n\exp\left[
        \frac{-\min_{q\ge \kappa E_0}
          \{S_{i_*}(q)+(q-\kappa E_0)nh\}+O_*(h^{7/10})}{h}
               \right] .
\]
该处对任意时长只给上界。在 \(nh\ge(1+h^\tau)T_{i_*}(0)\)、\(0<\tau<1/30\) 固定且 \(n\) 不超过 \(1/h\) 的固定多项式时，未标记核的 \(Z_\chi/Z_0\) 等于 \(n\) 倍真实带电分裂，余项相对小于任何固定幂。两条结果的体积条件都保留，均未断言连续物理尺度上的正质量隙。

## 来源与离线复算

* [固定十月提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的 [MatrixGroup.lean 第 107–120 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 与 [Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)。概率 Haar、正边与几何面价格同 [第 73 轮来源](../small-coulomb73/SOURCES.md)。每时间步各边除原电单边积分。
* 原转移及协变谱取 [TRANSFER](../small-flat71/TRANSFER.md)、[SPECTRAL](../small-flat71/SPECTRAL.md)、[ROOTS](../small-flat71/ROOTS.md)。真空一阶取 [REDUCE (12)](../spatial-shape72/REDUCE.md)。扭角势使用 [AXIS (1)–(3)](../spatial-flux76/AXIS.md)、[SHAPE (P2)–(P3)](../small-coulomb76/SHAPE.md) 及 [ORDER (O5)](../small-coulomb76/ORDER.md)。
* [check.py](check.py) 的 SHA-256 为 f52465e1b6251b55b037d5642edc745fcb2762dd1d49d8d558792318d203f929。仅用标准库，无本地数据依赖、写入或联网。

    python3 -IB check.py

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb78/check.py

脚本核对两套尺度、68068 组整数角闭室、144 个额外低谱位置、256 组倾斜首返、(C14) 的有理下端和 1818 组包含极近势顶的截断模型。另外 3045 个有限格横动量通道使用浮点直接微分作数值交叉检查。有限测试均不替代证明。
