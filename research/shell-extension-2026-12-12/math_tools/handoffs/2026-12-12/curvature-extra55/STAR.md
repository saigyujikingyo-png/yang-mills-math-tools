# 八个有向邻居上的曲率恒等式

使用 [DIFFUSE (2)–(6)](../shell-extension/DIFFUSE.md) 的约定。这里得到一个没有格步平移损失的恒等式。它适用于每个有限作用 \(SU(2)\) 驻点，不使用切口假设。

在顶点 \(x\) 取八个有向方向 \(\mathcal I=\{\pm1,\ldots,\pm4\}\)，\(U_{-i}(x)=\overline{U_i(x-i)}\)。当 \(|i|\ne|j|\) 时令
\[
  P_{ij}(x)=U_i(x)U_j(x+i)\overline{U_i(x+j)}\overline{U_j(x)},\quad
  R_{ij}(x)=1-P_{ij}(x),\qquad R_{i,\pm i}=0 .
\]
这是 \(8\times8\) 四元数 Hermitian 矩阵 \(R\)。行和 \(q=R{\bf1}\) 由单边一阶力为零而为实向量，且
\[
                    q_i=\sum_j(1-\operatorname{Re}P_{ij})
                           =\tfrac12(R^2)_{ii},                     \tag{1}
\]
其中平行方向约定 \(P_{i,\pm i}=1\)。

取 \(\sigma\in\{-1,1\}^4\)，把第 \(a\) 轴的正方向改为 \(\sigma_a a\)。记取此四方向时的开路径曲率为 \(F^\sigma\)，相应模长为 \(u_\sigma\)。定义
\[
  D_\sigma=\sum_{i,j<k}\|D^\sigma_i F^\sigma_{jk}\|_2^2,\qquad
  \overline D=\tfrac1{16}\sum_\sigma D_\sigma .
\]
第一个和指 \(i\) 任意，\(j<k\) 在所选四个方向中各取一次。精确式为
\[
 \boxed{\quad 4\overline D
      =\sum_x \{2\|R(x){\bf1}\|^2-\operatorname{ReTr} R(x)^3\} .\quad} \tag{2}
\]
取实迹只需四元数的实部，故没有复基本表示的维数因子。

## 1　各项如何对齐

[DIFFUSE (4)](../shell-extension/DIFFUSE.md) 在任意方向选择下给
\[
       D_\sigma=\|b^\sigma\|_2^2-
             \sum_{x,\,i,j,k\ {\rm 互异}}
         \langle F_{jk}(x),[D_j,D_i^*]F_{ik}(x)\rangle .             \tag{3}
\]
右侧用所选有符号方向，三指标按有序排列。每条无向边只有一个方向进入 \(b^\sigma\)，故 \(\|b^\sigma\|^2=\frac12\sum_x\sum_i q_i(x)^2\)，后一式 \(i\) 取八个有向邻居。

对一项交换子，用 \(f=F_{ik}\)，则
\[
 \begin{split}
 [D_j,D_i^*]f(x)&=A f(x+j-i)+ f(x) B,\\
 A&=U_j(x)\overline{U_i(x+j-i)}
          -\overline{U_i(x-i)}U_j(x-i),\\
 B&=\overline{U_i(x+k)}U_j(x+k)
          -U_j(x+i+k)\overline{U_i(x+j+k)}.
 \end{split}
\]
在第一项的实内积中，选框架把 \(x+j\) 的三条入射边设为一。此时
\(F_{jk}(x)=R_{-j,k}\)，\(A=R_{-j,-i}\)，\(f(x+j-i)=R_{-i,k}\)，都在 \(x+j\)。故第一项为
\[
       \operatorname{Re}(R_{k,-j}R_{-j,-i}R_{-i,k})(x+j).
\]
在第二项的实内积中，另选框架把 \(x+k\) 的三条入射边设为一。此时 \(F_{jk}(x)=-R_{-k,j}\)，\(f(x)=-R_{-k,i}\)，\(B=R_{ij}\)，得到
\[
       \operatorname{Re}(R_{j,-k}R_{-k,i}R_{ij})(x+k).
\]
这两次选框架都只为计算单个规范不变实数。两式各自对 \(x\) 求和，变量平移不会改变值。每个方向的符号在取平均时任意独立反向，两个三角形的平均均为 \(\operatorname{Re}(R_{ij}R_{jk}R_{ki})\) 对三对轴的八个符号的平均。四元数实积循环不变，且逆排序给共轭。最后对有序三指标求和，两个三角形共给 \(2/8\) 倍的实迹。由 (3) 得 (2)。所有和绝对收敛，因为 \(S<\infty\)，每个面弦距有共同上界，各面只参与固定有限项。

## 2　直接推论

对每个方向选择，三条边标号的绝对值就是同一顶点相应的三个开路径模长。由 [DIFFUSE 第 2 节](../shell-extension/DIFFUSE.md) 的四面体乘积上界得到
\[
 \overline D\le \|b\|_2^2+4\sqrt{2/3}\,
          \frac1{16}\sum_{\sigma,x} u_\sigma(x)^3,\qquad
 \|b\|_2^2\le6\sum_p |1-U_p|^4.                                    \tag{4}
\]
其中 \(b\) 任选坐标正向即可。后一式由每边的六个入射面和 \(s_p=|1-U_p|^2/2\) 得到。式 (4) 保留了 (3) 的三角形主系数，并省去了将模长跨格步搬到同点的误差。若要沿用未平均的其他不等式，应同样在十六种正向上分别应用后再求平均。

还可在 (2) 中使用行和消去部分三次标量。写 \(R=A+B\)，其中 \(A\) 为实对称矩阵、\(B\) 为逐元纯虚的 Hermitian 矩阵，则
\[
 B{\bf1}=0,\qquad
 \operatorname{ReTr} R^3=
  \operatorname{Tr} A^3+3\operatorname{ReTr}(AB^2)
                       +\operatorname{ReTr} B^3 .
\]
这是实迹循环性和 \(A^2B\) 逐项实部为零的结果。它呈现了驻点代数约束，但没有给出从 (2) 单独排除全部非平坦驻点的符号结论。

[独立复算](check.py)在周期四维小格上给非交换单位四元数配置，逐项检验两个三角形及平均恒等式。配置无须驻点时，将 (2) 内 \(\|R{\bf1}\|^2\) 保留为四元数行和平方，式子依然成立。此时 \(d^*F\) 尚有切向部分，一条边的完整 \(d^*F\) 模长恰为相应行和的模长。
