# 只用普通热能的两条长时判据

与 [STRIP](STRIP.md) 的记号相同。在同一张相容第二层实表，取
\[
   J(X)=\int_0^X M,\qquad d_j=\int_{2j-1}^{2j+2}M .
\]
以下任一项足以给出指定全部支撑相的共同正隙。
\[
\begin{array}{ll}
{\rm (i)}&
   \displaystyle\liminf_{X\to\infty}J(X)/(\log X)^{2/5}=0 ,
    \\[4pt]
{\rm (ii)}&\displaystyle
   J(2n)\le(c_0-1/4+o(1))\log n,\qquad
      \sum_{j=1}^{n-1}d_j^{5/2}=o(\log n)
                       \quad\text{沿一列 }n\to\infty .
\end{array}                                                       \tag{74}
\]
\(c_0\) 可用 [STATIC](STATIC.md) 的 \(0.78245\)，也可独立使用
[JOINT](JOINT.md) 的 \(0.7622\)。后式允许把和式改为
\(\int_0^{2n}M^{5/2}=o(\log n)\)，由 Jensen 和区间有限重叠即可。
若 \(d_j\to0\)，由 \(J=O(\log n)\) 已推出和式条件。

(i) 由 (62) 给出 \(\liminf I(X)/\log X=0\) 或 \(I\) 有界，
再用 [COST (17)](COST.md) 即得。

对 (ii)，记 \(a_j=\int_{2j}^{2j+2} b\)。
由 (61) 有
\[
 a_j\le (a_{j-1}+a_{j-2})/8+C(d_j+d_j^{5/2}).
\]
固定初段可单独支付。求和并吸收前两项得 \(I(2n)=O(\log n)\)。
为核对压力尖峰，固定任意 \(\epsilon>0\)。
将右端强迫分成 \(d_j\le\epsilon\) 与 \(d_j>\epsilon\) 两份。
前者一致为 \(O(\epsilon)\)（取 \(\epsilon<1\)），后者总和为
\(o_\epsilon(\log n)\)，因为 \(d_j\le\epsilon^{-3/2}d_j^{5/2}\) 在后一组成立。
上面的正递推在 \(\ell^1\)、\(\ell^\infty\) 上的算子范数都至多 \(1/4\)，
故可写 \(a_j\le C'\epsilon+r_j\)，其中 \(r_j\ge0,\ \sum r_j=o_\epsilon(\log n)\)，
初段计入 \(r\)。各点 \(s\in[2j,2j+2]\) 有
\(b(s)\le5\int_{s-1}^s b\le5(a_{j-1}+a_j)\)。
因此在 \(r_{j-1}+r_j\le\epsilon\) 的段上，
\(\int b\min(1,b)\le C''\epsilon a_j\)。
其余段总数为 \(o_\epsilon(\log n)\)，\(\sum a_j=o_\epsilon(\log n)\)。
先令 \(n\to\infty\) 再令 \(\epsilon\downarrow0\)，得
\[
        \int_0^{2n} b\min(1,b)=o(\log n).
\]
反设没有共同正隙，由 [COST (19)](COST.md)
得 \(Y=\max_{[0,2n]}F\ge(1-o(1))\log n\)，上端为 \(O(\log n)\)。
[WINDOW](WINDOW.md) 的删峰和 [STATIC](STATIC.md) 说明，
\(I/Y\) 的任意子列极限都严格大于 \(c_0\)。但
\[
        J=I-(F(2n)-F(0))/4\ge I-Y/4 ,
\]
与 (ii) 矛盾。

这些条件所需的热能是普通 Gauss 谱在自身热时长上按 \(e^{-w_i}\) 加权的平均激发能乘时长。
若只能测两个真空归一普通热迹，因热对数凸性可用
\[
 M(x)\le
      \frac{\log K_{1-\delta}(x)-\log K_1(x)}{\delta},
                      \qquad 0<\delta<1 ,
\]
作各处假设的充分上端。用未经真空归一的两个普通迹时，需要另加 \(b(x)\)，
不能把同一盒的首指数当作已相消。

