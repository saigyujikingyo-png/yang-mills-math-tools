第 122 轮　同一稀有片集在增长长圆上的停留
==================================================

**审计说明**　原始试推的 D3 在全原格分辨率下撤回，D4 一般为假。以下前两节保留试推，供对照。已证版本见 [等距原片与两种步长](math_tools/handoffs/2026-12-15/physical-dwell122/DENSE.md)，另见 [三个普通热迹](math_tools/handoffs/2026-12-15/physical-dwell122/THREE.md)。

以下的奇热迹指半移为负的特征空间上的算子迹。

## 1　原试推及其缺口（D1–D2 有效，D3 撤回）

保留 [第 121 轮 S1–S4](math_tools/handoffs/2026-12-15/physical-seam121/README.md) 和 [H24–H38](math_tools/handoffs/2026-12-15/physical-side121/README.md) 的同一提取、普通 S1、固定立方与无严格有限初值分支。单位选到立方边长为一。先固定每一层的物理表，在充分晚、充分细的同一原格取底层算子，再让层数增长。短圆上令
\[
 X=X_n,\quad L=\log X\longrightarrow\infty,\quad D=L^{4/3},
 \qquad h(x)=\sqrt{W_1(x,x)/X}.
\]
\(X_n\) 来自原基准短圆，立方的共同体积减法迹 \(Z(1)=X+O(1)\)。\(W_t=e^{a_0t}K_t\)，\(K_t\) 首根为一。格距 \(\Delta\) 是原单位时间的倒数格数。\(R\) 为短圆上给定起点后，对径片条件律与三个坐标半移之间的 Hellinger 平方和，平方无 \(1/2\)。令
\[
 1\ll q\le\sqrt D,\qquad
 B=\{XR>q^2/D\},\qquad H=1_B,\qquad
 \widehat K_t=(H K_\Delta H)^{t/\Delta}\quad(t/\Delta\in\mathbb N).
 \tag{D1}
\]
下文 \(H\) 表示乘法算子。对普通短圆单片 \(\pi_1\)，
\[
                   \pi_1(B)\le C/q^2 .                            \tag{D2}
\]
这是 H37。**集合用短圆固定一次**。改变时间长度时不重新取集合，所有片都用同一个 \(H\)。

设 \(P\) 是三根半移至少一根取负的投影，或其中一组固定特征号的和。若此空间的最低能量 \(w_*\le C_0\)，原试推希望对任意
\[
                   1\le t\le T,\qquad T q/D\longrightarrow0
\]
都有
\[
 \boxed{\quad
 \frac{\operatorname{Tr}P\widehat K_t}{\operatorname{Tr}P K_t}
          =1-o(1),\qquad
 \frac{\|P(\widehat K_t-K_t)\|_{\rm HS}}{e^{-tw_*}}=o(1).
 \quad}                                                          \tag{D3 原猜测}
\]
任意 \(T=o(D)\) 都可先定 \(T\) 再选 \(q\)，特别 \(T=O(L)\) 可取 \(q=L^{1/6}\)。原猜测也涉及 \(t\ge t_0>0\)，常数依赖 \(t_0\)。依 [#107 (1)](math_tools/handoffs/2026-12-14/physical-mark107/README.md)，全部非平凡特征号合并时有 \(w_*\le C_0\)。没有要求每一根轴各自满足这个下端。D3 若成立，在奇热迹已经指数小时仍给**相对误差**。

## 2　一格正核与截断方向

写 \(K=K_\Delta,\ \mathcal E(f)=\langle f,(I-K)f\rangle\)。原试推曾试用以下方向
\[
                            Kh\le h.                              \tag{D4 错误}
\]
确实 \(h\) 是 \(W_{1/2}\) 每一行的二范数除以 \(\sqrt X\)。逐点非负性只直接给
\(\| (K W_{1/2})(x,\cdot)\|_2/\sqrt X\le (Kh)(x)\)，这个方向本身不足。还要检验 D4 所需的另一侧。

**D4 的两点否证。** 取 \(\phi=(\sqrt{3}/2,1/2)\)，\(K_t=\phi\phi^*+e^{-t}(I-\phi\phi^*)\)。它在所有实正时刻严格正，且 \(h_1/h_2=\sqrt{(3+e^{-1})/(1+3e^{-1})}<\sqrt3\)。从而 \(K_\Delta h\) 的第一坐标严格增大。更一般地 \(Kh\le h\) 与 \(K\phi_0=\phi_0>0\) 会强制处处相等。热对角的平方根并非总等于基态。第 121 轮 S5 的能量证明不使用 D4。

## 3　本轮可以使用的结论

* [DENSE](math_tools/handoffs/2026-12-15/physical-dwell122/DENSE.md) 对热容峰区间给相对误差趋零的等距片截断。间距可趋零，仍须控制总抽取张数。保留全部原格层另有较短时长版本。
* [THREE](math_tools/handoffs/2026-12-15/physical-dwell122/THREE.md) 给分析侧三普通热迹判据的独立核验，及单形状带长宽比损失的充分条件。
* [两方向和同一观测表](math_tools/handoffs/2026-12-15/physical-filter122/README.md) 处理高压强时逐类相对平移。给墙的条件协方差若保持正性，可再控乘积偏差。两个真实正半群的共同观测表揭示仍缺哪种兼容性。
* [双向改长](math_tools/handoffs/2026-12-15/physical-window122/README.md) 在活跃形状可微处提取两套正矩形，排除一批单向可行的错配。
* [联合整数端点](math_tools/handoffs/2026-12-15/physical-quant122/README.md) 在固定旁观长度的低簇问题上，给出稀疏时间、单窗重数和离散动量余项的约束。该文的 \(L\) 是增长的长轴。

程序入口为本目录的 `python3 -B check.py` 和另三目录各自同名的程序。本轮没有生产抽样。全部条件接口仍保留原提取中的相传递要求。
