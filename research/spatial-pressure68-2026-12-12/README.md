# 第 68 轮　短圆的热迹、低能态数与真正的真空首值

采用四维各向同性普通 Wilson 作用和概率 Haar，固定紧连通矩阵群及忠实酉表示，保留全部 Gauss 态和中心扇区。所有长度按原格步数。写 \(d=\dim G>0\)，\(V=L_1L_2L_3\)，\(T=T_0/\lambda_0\) 为以同一空间盒真实首值归一的正转移。
\[
                  S(t)=\log\operatorname{Tr}T^t,\qquad
                    S_2(t)=2S(t)-S(2t).
\]

## 三个尺度窗口

1. **一短三长。** 若 \(1\ll t\ll\sqrt\beta\)，\(\min L_i/t\to\infty\)，\(\max L_i/(t\log(2+\beta))\to\infty\)，则 [BULK (P2)](math_tools/handoffs/2026-12-12/spatial-pressure68/BULK.md) 给
\[
              S(t)\sim \frac{d\pi^2 V}{45t^3},\qquad
                 S_2(t)\sim\frac{d\pi^2 V}{24t^3}.
\]
[COUNT (N1)](math_tools/handoffs/2026-12-12/spatial-pressure68/COUNT.md) 给格能量 \(eV/t^4\) 以下的态数对数除以 \(V/t^3\) 趋于 \(4(d\pi^2/45)^{1/4}(e/3)^{3/4}\)，\(e>0\) 固定。所有矩与首值始终在同一空间盒比较。

2. **固定形状。** 取 \(L_i/m\to a_i>0\) 的偶空间，\(1\ll m\ll\sqrt\beta\)，\(K>0\) 固定。\(z=\dim Z(\mathfrak g)\)，\(u\) 为 \(\mathfrak{su}(2)\) 简单理想数，\(H_\beta=(d/2+z)\log\beta+u\log\log\beta\)。[常值积分](math_tools/handoffs/2026-12-12/pressure-ghost68/CONSTANT.md)、[中心图](math_tools/handoffs/2026-12-12/pressure-ghost68/CENTRE.md)、[形状项](math_tools/handoffs/2026-12-12/pressure-ghost68/SHAPE.md)及[真空斜率](math_tools/handoffs/2026-12-12/pressure-ghost68/VACUUM.md)给
\[
 S(Km)=H_\beta+C_G+\frac d2\log\frac{\prod_i a_i}{K^3}
       -2d\sum_{q\in\mathbb Z^3\setminus0}
        \log\!\left(1-e^{-2\pi K\sqrt{\sum_i q_i^2/a_i^2}}\right)+o(1).
\]
[固定形状的谱测度](math_tools/handoffs/2026-12-12/pressure-ghost68/SPECTRUM.md)给任意固定窗，包括阈值端点。基本 \(SU(2)\) 的截距含 \(\log\log\beta\)，省去这个量会算错增长态数。

3. **更长的时间。** 取 \(m\) 为小固定倍的 \(\sqrt\beta\) 向下圆整至二幂。若 \(\min L_i\ge2m,\ \max L_i\ge\sqrt\beta\log(2+\beta)\)，则 [HORIZON (H3)–(H4)](math_tools/handoffs/2026-12-12/spatial-pressure68/HORIZON.md) 在所有 \(t\ge m\) 给 \(S(t)\le S_2(t)\le C_G V\beta^{-3/2}\)。每格热力学压力在保留 \(1/\beta\) 项后有 \(O_G(\beta^{-2})\) 误差。

第一、二项的短圆在指定的对数裸轨迹上对应趋零的物理时间。第三项换成物理体积仍付 \(a_{\rm lat}^{-3}\)。这些估计不能推出连续质量隙，尤其不能排除极小权的慢态。

## 证明与独立检验

* [输出腿分配](math_tools/handoffs/2026-12-12/spatial-pressure68/OUTPUT.md)和 [Wick 二次项](math_tools/handoffs/2026-12-12/spatial-pressure68/WICK.md)用最大频率选择结合[常值变分](math_tools/handoffs/2026-12-12/pressure-ghost68/WARD.md)。[尾项控制](math_tools/handoffs/2026-12-12/spatial-pressure68/REMAINDER.md)和[规范体积](math_tools/handoffs/2026-12-12/pressure-ghost68/GHOST.md)保留矩阵乘法的次序。[试分布](math_tools/handoffs/2026-12-12/spatial-pressure68/TRIAL.md)将高模对数余项从 \(O(N\beta^{-2}\log m)\) 降到 \(O(N\beta^{-2})\)。错误替换的独立检验见 [PLAN](math_tools/handoffs/2026-12-12/spatial-pressure68/PLAN.md) 和 [ORDER](math_tools/handoffs/2026-12-12/pressure-ghost68/ORDER.md)。
* [平坦图](math_tools/handoffs/2026-12-12/spatial-pressure68/ASPECT.md)与[截距](math_tools/handoffs/2026-12-12/spatial-pressure68/INTERCEPT.md)给第一、二项所需的任意固定长宽比估计。只用相近周期的配分差不能识别真空斜率，需单独读真实空间片。
* [热浴与后验](math_tools/handoffs/2026-12-12/bulk-eight68/README.md)独立处理原格上的带电端点、完整片条件力及中心扇区。更新平行列和更新全部四轴的谱窗可能完全不同。相关结论有自己的周期与群假设。
* 来源见 [SOURCES](math_tools/handoffs/2026-12-12/spatial-pressure68/SOURCES.md)。新增定理均为纸面推导，代码检查具体算术、归一与反例。无新生产链。

从项目根复算，需 Python 3 与 NumPy，无联网或写文件操作。离线包根另有总入口。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-pressure68/check.py
~~~
