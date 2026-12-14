# 将总热迹换成有横向动量的热权

[单侧倍角证明](SHEAR.md)的误差还可扣掉整块零动量。记
\[
 \begin{split}
 K&=\mathscr Z(1/m;1,1,1),\qquad L=\log(mK),\\
 M_{xy}&=W_1(1/m;\ (n_x,n_y)\ne(0,0)),\\
 M&=W_1(1/m;\ \mathbf n\ne0).
 \end{split}
\]
\(W_1\) 始终真空归一，保留真实质量。沿用同一张表和同样的两层取限。

**定理。** 有绝对常数 \(C,m_0\)。若 \(m\ge m_0,\ \log K\le m/1024\)，则
\[
  E_i\le m\log m,\quad n_{i,x}\ne0
       \quad\Longrightarrow\quad
        e^{-128 E_i/m}\le C\,M_{xy}L^2/m^2 .                     \tag{B1}
\]
可轮换坐标。因此 \(K\le m^B\) 对任意固定 \(B\) 且 \(M\le m^\rho,\ 1\le\rho<2\) 时，仍得 \(E_i\le(2-\rho)m\log m/256\Rightarrow\mathbf n_i=0\)。更一般地，
\[
 0<\delta<1,\quad \log K\le m^\delta,\quad
 M\le m^\rho,\quad 0\le\rho<2-2\delta
 \quad\Longrightarrow\quad
 E_i\le\frac{2-2\delta-\rho}{256}m\log m
                         \ \Longrightarrow\ \mathbf n_i=0      \tag{B2}
\]
对依赖于 \(\rho,\delta\) 的充分大 \(m\) 成立。这里允许总热迹超过任意固定幂，但对有动量的部分仍需单独上端。单给 \(K=m^{2+\delta}\) 尚不能应用 (B1) 排除低能非零动量。

## 一、共同权与素因子

可以直接用 [SLICE (D1) 及第四节](SLICE.md)。此处另核实[第 89 轮 (22)](../physical-seed89/LINES.md)在新范围的定量前提。写 \(Q=\lfloor m/64\rfloor,\ U=1/Q\)，故 \(64\le mU\le128\)。普通真空指数 \(B(v)\) 在 \(1\le v\le3\) 上介于零和 \(2\log K\) 之间。由 [ROOTS (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 取 \(\tau=1/m\)，从 1 到 \(v\) 的比率至多 4。所以在 \(t=U/4,U/2\) 时，保留面积减法的普通整迹至多 \(e^{2t\log K}K\)。在 \(t=1/2\) 时至多 \(K^2\)。因为 \(U\log K\le1/8\)，前两项均为 \(O(K)\)。

由[第二谱 (7)](../physical-shift87/SECOND.md) 先在 \(V=1,3\) 再沿斜空间作对数凸内插，得
\[
 D(U,V)+D(U/2,V)\ll K,\qquad D(1,V)\le K^2
                  \quad(1\le V\le3).
\]
这里 \(D\) 用同一面积减法。取 \(1+2\log K\) 控制斜首指数及其变化率，乘 \(U\) 后有绝对上端。因而 [CHIRP (12)–(14)](../physical-shift87/CHIRP.md) 在 \(2\le V\le5/2\) 的振幅总变差仍为 \(O(K)\)，沿 \(x,y,z\) 分别应用，得到
\[
    |n_{i,b}|\le C_0 m K^2 e^{288 E_i/m}.
\]
在 \(E_i\le m\log m\) 上每个非零坐标满足
\[
             \log|n_{i,b}|\le\log C_0+289\log m+2\log K
                     \le C_1 L,\qquad \log|n_{i,b}|\le m/256      \tag{B3}
\]
对绝对充分大的 \(m\) 一致成立。最后的不等式还用到 \(2\log K\le m/512\)。这是对单项的估计，未使用低窗二阶矩。

设 \(J=\{(n_x,n_y)\ne(0,0)\}\)，\(I=\{n_y=0\}\)，\(Q_0=\{n_x=n_y=0\}\)。沿用 [SHEAR](SHEAR.md) 的 \(p,u,A_i,H_i\)。对任意子表 \(S\subset J\) 有
\[
 A(S)+H(S)\ll M_{xy},\qquad
      \sum_{i\in S}(H_i-A_i)_+\ll M_{xy} L/m.                    \tag{B4}
\]
证明同 (A4)，其中 \(2uB(\tau)\) 为有界量，逐项仍有 \(A_i,H_i\le 2e^{-3E_i/m}\)。没有给 \(Q_0\) 上的正部收费。

固定目标 \(n_{*,x}\ne0\) 与 \(E_*\le m\log m\)。如 (A6) 在 \((N/8,N]\) 选素数。所有素数对数之和大于 \(m/64\)，排除整除目标 \(n_{*,x}\) 的素数后仍大于 \(3m/256\)。由 (B3)，在剩余素数中每个低窗非零坐标所排除的比例至多 \(O(L/m)\)，用对数加权抽取亦可。取一枚 \(p\nmid n_{*,x}\) 使
\[
 \sum_{b=x,y}(A+H)(n_b\ne0,\ p\mid n_b)
                       \ll \varepsilon,\qquad
 \varepsilon=M_{xy} L/m .                                       \tag{B5}
\]
高窗至多 \(O(M_{xy}/m^2)\)。两侧所有非零坐标条件都落在 \(J\)。

## 二、先扣掉有相同横向零坐标的全部能级

记 \(c_q\) 和 \(S_l\) 如 (A5)，并写
\[
 \begin{split}
 a_h&=A(c_{2p}(n_y)\cos(2\pi h n_x)),\\
 b_h&=H(c_p(n_y)\cos(4\pi h n_x)).
 \end{split}
\]
在那次有限格换基中 \(a_h=\sum_l S_l c_{2p}(l)\)，且 \(\sum_l S_l\le A(1)\)。对于奇数 \(l\)，\(c_{2p}(l)\le1/(p-1)\)，偶数处 \(c_{2p}(l)\le1\)。故
\[
 a_h-b_h
 \le \frac2{p-1}\sum_{l\ {\rm odd}}S_l
 \le \frac2{p-2}\big[A(1)-a_h\big]
 \le \frac4{p-2} A(J).                                           \tag{B6}
\]
前两步先在共同有限格成立，取限后右端最后一步用普通整数标记。即使 \(A(Q_0)\) 极大，它在方括号中逐项抵消。用 (B4)–(B5) 在原两表上换掉单位字符，得
\[
              F_A(h)\le F_H(2h)+O(\varepsilon)
                    \qquad(h\in\mathbb Q),                       \tag{B7}
\]
其中 \(F_A(h)=A(I;\cos(2\pi h n_x))\)，\(F_H\) 同定义。至此不能直接对 \(I\) 的整张表用 (B4)。

为扣掉 \(Q_0\)，另取原 \(H\) 表的时间缝 \((b,d,0)/p\)，\(d\ne0\bmod p\)。换 \(y\) 作时间后立方空间的 \(y\) 长为 1，时长为 \(u\)，时间缝为 \((bd^{-1},d^{-1},0)/p\)。平均 \(d\) 给**精确恒等式**
\[
 H(c_p(n_y)\cos(2\pi b n_x/p))
                          = A(c_p(n_y+b n_x)).
\]
这里两边都有各自的普通首因子。再对 \(b\bmod p\) 平均得
\[
        H(p\mid n_x;\ c_p(n_y))=A(p\mid n_x;\ c_p(n_y)).         \tag{B8}
\]
事实上 \(p\nmid n_x\) 时，右侧平均遍历 \(c_p\) 的所有输入，其和为零。其余项中 \(Q_0\) 的系数恰为一。剩下的项或有某个非零坐标被 \(p\) 整除，或 \(p\nmid n_y\) 而系数模仅为 \(1/(p-1)\)。所以
\[
                      |A(Q_0)-H(Q_0)|\ll\varepsilon.
\]
从 (B7) 扣掉这一项并在 \(h=0\) 用 (B4)，可得
\[
                 \sum_{i\in I\cap J}|A_i-H_i|\ll\varepsilon .
\]
因此 \(D(h)=F_A(0)-F_A(h)\) 仍满足 \(D(2h)\le D(h)+O(\varepsilon)\)。此处始终只作了 \(Q_0\) 总和的比较，没有比较该子表内各能级的带权绝对差。

## 三、步数和模线

由 (B3)，\(k=\lceil ((C_1+2)L)/\log2\rceil\) 步足以使 \(|n_x|/2^k\le m^{-2}\) 覆盖整个低窗。高窗仍只用 \(J\) 的热尾。故在所有有理角上
\[
 D(h)\ll M_{xy}/m^2+k\varepsilon
             \ll M_{xy} L^2/m \qquad(0\le h\le1).
\]
按 \(h=l/p\) 平均后使用 (B5)。[SHEAR 第四节](SHEAR.md) 的精确模线等式中第二项仅需 \(2M_{xy}/p\)，同一条模线下端不变，得 (B1)。

若 \(M_{xy}=0\)，含 \(n_x\ne0\) 的态自动不存在。否则以上证明不要求先给 \(M_{xy}\) 的正下端。若只用 \(K\) 的幂次上端，取 \(M_{xy}\le K\) 即还原 (A1)。若需要全部坐标同一个结论，可对每个目标选含其非零坐标的任意一对，最后用 \(M_{xy}\le M\)。
