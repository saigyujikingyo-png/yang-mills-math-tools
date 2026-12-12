# 高阶整数试探波的内积

本页说明 [chaos.py](chaos.py) 如何把九维积分变成分次数的整数运算。试探波的大系数会相互抵消。下列区间只用整数和有理数判定。

## 1　尺度和方向

慢 Hamiltonian 始终取单位叉积
\[
 h=-\Delta_Y/2+Q_c,\qquad Q_c=q(Y)/2,\qquad
 q(Y)=\sum_{i<j}|Y_i\times Y_j|^2=e_2(Y^\top Y),\qquad S=|Y|^2.
\]
积分坐标为 \(Z=2Y\)。仅在本页写 \(A=Z^\top Z,\ s=\operatorname{tr} A,\ q=e_2(A),\ d=\det A\)，
\(T_0=1,\ T_1=A-sI/3,\ T_2=\operatorname{adj} A-qI/3\)。对应标签和次数为
\[
 b=(i,j,k,m),\qquad P_b=s^i q^j d^k T_m,\qquad n_b=2(i+2j+3k+m).       \tag{H1}
\]
标量只用 \(m=0\)，张量只用 \(m=1,2\)。沿用 [第 72 轮 (19)–(24)](../small-numeric72/MOMENTS.md) 和 [trials.py](../small-numeric72/trials.py) 的 Laplacian 表，张量内积用 \(3\operatorname{tr}(F^\top G)\)。这个常数在归一商中消去。以 \(m=1,2\) 组成的等变张量波为向量时，实的自旋二只计一次。给定 Frobenius 单位无迹方向读标量分量后，它与其他等范数方向有相同的未归一范数。对旋转标量的所有配对也如此，这是对不可约表示应用 Schur 引理。[第 73 轮 (V4)–(V5)](../small-numeric73/VIRIAL.md) 给出了对角及非对角的两份实际方向。

## 2　次数正交和降次

用试探向量
\[
 e^{-s/4}\mathcal H P_b,\qquad \mathcal H=e^{-\Delta_Z/2}.
\]
去掉高斯归一常数后，内积是两个多项式 \(\mathcal H P,\mathcal H Q\) 在标准高斯下的期望。对 \(e^{a\cdot Z}, e^{b\cdot Z}\) 应用这条规则得到 \(e^{a\cdot b}\)。比较系数，各分量上的结果是 Fischer 配对
\[
 \langle P,Q\rangle_{\rm F}=P(\partial)Q(0).                          \tag{H2}
\]
所以不同次数正交。若 \(P=f P'\)，则右边等于 \(\langle P',f(\partial)Q\rangle_{\rm F}\)，这里 \(f\) 取 \(s,q,d\)。对 \(\deg f=n\) 的齐次乘子有
\[
 \widehat f=\mathcal H^{-1} f\mathcal H=\sum_{j=0}^{n}\mathcal L_j,\qquad
 \mathcal L_0=f,\qquad
 \mathcal L_j=\frac{[\Delta_Z,\mathcal L_{j-1}]}{2j},\qquad
 \mathcal L_n=f(\partial).
                                                                    \tag{H3}
\]
确实 \(e^{t\Delta_Z/2}Z_a e^{-t\Delta_Z/2}=Z_a+t\partial_a\)，同时代入各坐标后关于 \(t\) 的最高项就是 \(t^n f(\partial)\)，其余项由对易子递推。代码以此降次计算 (H2)。若左边没有标量因子而右边有，交换两边。等次且两边都无标量因子时只需三个平方范数，用 \(\mathcal H T_0=T_0,\ \mathcal H T_1=T_1,\ \mathcal H T_2=T_2+2T_1\) 回到原高斯表。

在单位叉积 \(Y\) 上的物理算子转到这套系数后为
\[
  S=\widehat s/4,\qquad
  32h=64\,Z\cdot\partial_Z+288-16\widehat s+\widehat q .               \tag{H4}
\]
这是把第 72 轮 (20) 的 \(p=2,b=1\) 代入，再用
\(\mathcal H^{-1}(Z\cdot\partial_Z-\Delta_Z)\mathcal H=Z\cdot\partial_Z\)。
脚本中乘子编号 \(0,1,2\) 依次是 \(s,q,d\)，均未除坐标尺度。作用算子时保留全部输出次数，尤其 \(h\) 比主波最高次数多四次。辅助波的构造可截断，残差的检验没有作这种截断。函数 `crosscheck` 把两种自旋的 16 次以内 Gram 阵及一组乘子和 Hamiltonian 作用与第 72 轮单项式法逐项比对。

## 3　输入整数如何还原

[waves.txt](waves.txt) 依次存 ground、tensor、scalar，分别对应真空、首个自旋二簇和次标量 \(0'\)。最高次数为 \(68,80,108\)。各段第一行给波名、次数及搜索时保留的十进位数。接下来按 \((n_b,m,k,j)\) 字典序列出所有 (H1) 标签。每行三个整数分别给 \(w,T,Z_{\rm aux}\)。令
\[
 l_b=\left\lfloor\tfrac12\log_2\langle P_b,P_b\rangle_{\rm F}\right\rfloor,\qquad
 l_*=\max_b l_b.
\]
将每行三个整数都乘 \(2^{l_*-l_b}\)，得到 \(W,T_*,Z_*\)。用 \(n=\langle W,W\rangle_{\rm F}\) 同时归一三列，分母均为 \(\sqrt n\)。所以头行的十进位数不参与检验。下文写 \(Z\) 作辅助波时，已不再使用同名的积分坐标。

[probes.txt](probes.txt) 的各段头行记录波名和列名，标签顺序与上面相同。每个整数 \(v_b\) 表示试探系数
\[
 \left\lfloor\frac{v_b\lfloor\sqrt n\rfloor}{10^{18}2^{l_b}}\right\rfloor
\]
再除 \(\sqrt n\)。[transition.txt](transition.txt) 的三段头行分别为 ground 4、scalar 4、ground 256，全部用标量次数 68 的标签顺序。系数的规则与附加列相同，归一用的 \(n\) 依次取 scalar、ground、ground 的主波范数平方，详见 [SOURCE](SOURCE.md)。

[search.py](search.py)、[propose.py](propose.py) 以稀疏移位方程、整数残差再校正产生候选。是否存在这些方程的有限维稳定逆不进入结论。复算直接把上述候选放回无限维的 \(h\) 及其他算子，用 (H2)–(H4) 计算范数和全部配对。
