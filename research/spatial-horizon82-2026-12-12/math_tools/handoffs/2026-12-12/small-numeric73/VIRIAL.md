# 三次能级系数中两类转动的差

使用 [第 72 轮的谱序](../small-numeric72/MOMENTS.md)，\(Y=(y_1,y_2,y_3)\in\mathbb R^{3\times3}\) 是单位叉积的物理标量坐标。本页绝不把它与积分时放大的 Gaussian 坐标混用。记
\[
 r=|Y|,\quad Q=\tfrac12\sum_{i<j}|y_i\times y_j|^2,\quad
 h=-\Delta/2+Q,\quad D_i=y_i\cdot\nabla_i .
\]
取归一的标量波 \(w\)。本次要算的组合为
\[
 \mathcal A(w)=\frac16\sum_i\left(
    \|y_i\times\nabla_i w\|^2
   -\int |y_i|^2(D_i Q)|w|^2\right).                                \tag{V1}
\]
这正是基本 \(SU(2)\) 的 [磁六次项 (1)](../spatial-anisotropy73/SPLIT.md) 与 [电角向项 (E17)](../small-coulomb73/REDUCTION.md) 之和。在原坐标 \(x_i=2^{-1/3}y_i\) 下，\([x_i,[x_i,x_j]]\) 的模方为 \(4|y_i|^2|y_i\times y_j|^2\)，而 \([x_i,\nabla_{x_i}]=2y_i\times\nabla_i\)。故 (V1) 直接乘 \(\kappa^3\)，无需给它再乘 \(2^{2/3}\)。

## 1　Virial 恒等式

写 \(b_i=|y_i|^2 y_i,\ \mathcal G=b\cdot\nabla+\frac12\operatorname{div} b\)。\(\mathcal G\) 在 Schwartz 核上反对称。因
\(\partial_{ia} b_{ib}=|y_i|^2\delta_{ab}+2y_{ia}y_{ib}\)，
\(\operatorname{div} b=5r^2,\ \Delta\operatorname{div} b=90\)，分部积分得
\[
 \begin{split}
 2\operatorname{Re}\langle hw,\mathcal G w\rangle
 ={}&\sum_i\int |y_i|^2|\nabla_i w|^2
       +2\sum_i\|D_i w\|^2-\frac{45}{2}\|w\|^2\\
    &-\sum_i\int |y_i|^2(D_iQ)|w|^2 .
 \end{split}                                                        \tag{V2}
\]
对归一真本征波左侧为零，由叉乘平方得
\[
 \boxed{\quad\mathcal A(w)=15/4-\tfrac12 \mathcal D(w),\qquad
              \mathcal D(w)=\sum_i\|D_iw\|^2.\quad}                  \tag{V3}
\]
真态属于 Schwartz 空间，见 [REDUCE 第 2 节](../spatial-shape72/REDUCE.md)。对整数试探波只算 \(\mathcal D\)，不把 (V3) 直接当成试探波恒等式。

## 2　同一个 \(J=2\) 重态的两个方向

张量等变波 \(F\) 取值在实三维对称无迹矩阵空间 \(\mathcal V\)，用 Frobenius 范数。记 \(\mathcal V_E\) 为对角无迹平面，\(\mathcal V_T\) 为非对角三维空间。若 \(\|F\|=1\)，则
\[
 w_W=\sqrt5\,\operatorname{tr}(W F),\qquad
 W_E=\frac{e_1e_1^{\mathsf T}-e_2e_2^{\mathsf T}}{\sqrt2},\qquad
 W_T=\frac{e_1e_2^{\mathsf T}+e_2e_1^{\mathsf T}}{\sqrt2}              \tag{V4}
\]
在 \(W=W_E,W_T\) 时都归一。此处用五维表示的不可约性。对保旋转的谱投影，两分量有相同的投影范数、方差和径向矩。对 \(\mathcal D\) 只剩立方群对称，各自型值在同类单位向量上恒定。定义共同等变空间上的两个自伴型
\[
 \langle F,\mathcal L F\rangle=(2\mathcal D_E+3\mathcal D_T)/5,\qquad
 \langle F,\mathcal K F\rangle=(\mathcal D_T-\mathcal D_E)/2.          \tag{V5}
\]
对真态有 \(\mathcal A_E-\mathcal A_T=\langle F,\mathcal K F\rangle\)。以下各方向总从 [vectors.txt](../small-numeric72/vectors.txt) 同一个 tensor 整数波取出，真张量态是其完整五维簇投影再归一。对标量基态只用 \(\mathcal L=\mathcal D\) 的旋转压缩。

## 3　加权投影误差

写 \(w\) 为归一试探波，\(P\) 对应真态 \(e\) 的完整投影，\(\mu=\langle w,hw\rangle,\ \sigma=\|(h-\mu)w\|\)，\(v=(1-P)w\)，\(u=Pw/\|Pw\|\)。可用 (V4) 的任一单位方向，也可以用等变张量范数。令 \(b_*\) 为同旋转类型的其余谱下端，固定移位 \(m\) 和 \(|e-m|\le\delta\)。若
\[
 a\ge\sigma/(b_*-\mu),\quad b\ge\sigma+\mu a,\quad
 \omega\ge\|r(h-m)w\|,
\]
则 \(\|v\|\le a,\ \|hv\|\le b\)。\(\omega\) 直接用同一整数波的加权矩计算。令 \(R=\sqrt{1+r^2}\)，由 \(h\succeq3r/2\) 和 \(\sqrt R\) 加权测试 [第 72 轮 (27)–(28)](../small-numeric72/OVERLAP.md)，有
\[
 \tfrac32\|Rv\|^2\le b\|Rv\|+\tfrac{13}8 a^2 .
\]
取 \(X\) 为对应正根上端。对 \(Pw\) 同理得 \(\|rPw\|\le5\)。所以
\[
 J=mX+\omega+5\delta\ \ge\ \|rhv\|,\qquad
 \sum_i\|D_i v\|^2\le \|r\nabla v\|^2
        \le B:=2XJ+9a^2 .                                           \tag{V6}
\]
末式由 \(\operatorname{Re}\langle r^2 v,hv\rangle=\|r\nabla v\|^2/2+
\|r\sqrt Q v\|^2-9\|v\|^2/2\) 得到。未在 \(r\) 与 \(P\) 之间交换次序。

| 量 | 基态 | 张量 |
|---|---:|---:|
| \(b_*\) | 6.38 | 6.4 |
| \(m\) | 4.116719735 | 6.01449916 |
| \(\delta\) | \(1.5\cdot10^{-10}\) | \(10^{-8}\) |
| \(a\) | 0.0000035 | 0.000163 |
| \(b\) | 0.0000225 | 0.001044 |
| \(\omega\) | 0.000043 | 0.000365 |
| \(X\) | 0.000016 | 0.000740 |
| \(B\) 严格上界 | \(3.595\cdot10^{-9}\) | \(7.367\cdot10^{-6}\) |

## 4　先验符号与精算区间

[ALGEBRA](ALGEBRA.md) 的整数计算对张量试探波给出
\[
 15.16851067<\mathcal D_E(w)<15.16851068,\quad
 12.96784704<\mathcal D_T(w)<12.96784705 .
\]
若 \(\bar D=\mathcal D(w)\)，由 (V6) 和三角不等式，
\[
 (\sqrt{\bar D}-\sqrt B)_+^2\le\mathcal D(u)
   \le\frac{(\sqrt{\bar D}+\sqrt B)^2}{1-a^2}.
\]
用 \(\sqrt B<0.002715\)，真态的 \(\mathcal D_E\) 落在 \((15.147,15.190)\)，\(\mathcal D_T\) 落在 \((12.948,12.988)\)。因此不用辅助波已有
\[
 -1.121<\mathcal A_E-\mathcal A_T<-1.0795.                           \tag{V7}
\]

为给出绝对值和更窄的差，取旋转压缩算子 \(O\)，\(p=\langle w,Ow\rangle,\ k=\|v\|^2\)。有
\[
 \langle u,Ou\rangle
 =p+\frac{-2\operatorname{Re}\langle v,(O-p)w\rangle
              +\langle v,Ov\rangle-pk}{1-k}.                        \tag{V8}
\]
对任意同旋转类型的辅助波 \(T\)，令
\[
 \epsilon=\|(O-p)w-(h-m)T\|,\quad c=\operatorname{Re}\langle(h-m)w,T\rangle,
 \qquad l=a\epsilon+\delta\|T\|+|c| .
\]
由 \((h-m)v=(h-m)w-(e-m)Pw\)，(V8) 的第一个配对绝对值至多 \(l\)。三份有理上界如下，\(T\) 的公共分母只与试探波的归一有关。

| \(O\) | 文件 | \(\epsilon\) | \(\|T\|\) | \(|c|\) |
|---|---|---:|---:|---:|
| 张量 \(\mathcal K\) | [dual.txt](dual.txt) | 0.003 | 0.267 | \(10^{-15}\) |
| 张量 \(\mathcal L\) | [isotropic.txt](isotropic.txt) | 0.016 | 1.306 | \(10^{-15}\) |
| 标量 \(\mathcal L\) | [ground.txt](ground.txt) | 0.014 | 0.827 | \(10^{-15}\) |

张量差有 \(|\langle v,\mathcal K v\rangle|\le B/2\)，因为两个方向的 \(\mathcal D(v)\) 均在 \([0,B]\)。代入 (V8)，以试探主项 \(-1.1003318169169\ldots\) 为中心的误差小于 \(4.696\cdot10^{-6}\)。对 \(\mathcal D_E=\mathcal L-\tfrac65\mathcal K\) 和
\(\mathcal D_T=\mathcal L+\tfrac45\mathcal K\)，线性费用 \(l\) 分别用 \(l_{\mathcal L}+\tfrac65 l_{\mathcal K}\) 和 \(l_{\mathcal L}+\tfrac45 l_{\mathcal K}\)，二次项仍各自至多 \(B\)。标量试探有 \(11.092433915<\mathcal D(w)<11.092433916\)。最后只对真态使用 (V3)。结论为
\[
 \boxed{\begin{aligned}
 -1.79621702&<\mathcal A_0<-1.79621689,\\
 -3.834263&<\mathcal A_E<-3.834248,\\
 -2.733931&<\mathcal A_T<-2.733916,\\
 -1.100337&<\mathcal A_E-\mathcal A_T<-1.100327 .
 \end{aligned}}                                                     \tag{V9}
\]
三项绝对数均只包含 (V1)。若求完整能级，尚须合入相同阶数的旋转标量。由 [三阶分离](../spatial-anisotropy73/SPLIT.md)，立方盒这些标量在首个五维簇上相同，故最后一行单独决定三阶分裂。
