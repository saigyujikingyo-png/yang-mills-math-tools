# 只用四个二阶矩阵的手算版本

沿用 [短稿第一节](Matrix.md) 的 \((X,Y)\mapsto(XY,X^{-1}Y^{-1})\) 和单位向量 \(v\)。以下独立证明 A3 的 \(\lambda=428/125\) 版本，因 \(\varphi^2<428/125\)，短稿第二、三节直接给 A1 的次数 \(\log(428/125)/\log\varphi=2.5577290\ldots\)。无需十阶矩阵或数值搜索。

在四份 Hilbert 空间的直和中置
\[
 z=((X-I)v,(Y-I)v,(X^{-1}-I)v,(Y^{-1}-I)v).
\]
令三个酉算子作用如下
\[
 P(a,b,c,d)=(a,c,d,b),\qquad J(a,b,c,d)=(d,c,b,a),\quad
 T(a,b,c,d)=(Xb,Ya,X^{-1}d,Y^{-1}c).
\]
由 \(TJz=-z\) 和 \(z'=P(z+Tz)\)，置 \(h=P^{-1}z'/2=T(I-J)z/2\)。则
\[
 \|h\|^2=\operatorname{Re}\langle z,h\rangle=\|(I-J)z/2\|^2 .        \tag{H1}
\]
第二式用 \(z=-TJz\) 及 \(J\) 在 \((I-J)/2\) 的像上等于负恒等。

在如下正交归一基分解四个坐标，各符号列向量都除以二
\[
 e_0=(++++),\quad e_1=(+--+),\quad e_2=(++--),\quad e_3=(+-+-).
\]
\((I-J)/2\) 的对角为 \(m=(0,0,1,1)\)。\(P\) 固定 \(e_0\)，将 \(e_1,e_2,e_3\) 依次送到 \(e_3,e_1,e_2\)。取
\[
 p=0.5,\quad q=0.7094,\quad r=0.8311,\quad t=0.2688,\quad L=0.856
\]
为精确有理数。令 \(w=(p,p,q,r),\ \widetilde w=(p,r,p,q)\)，\(W(z)=\sum_i w_i\|z_i\|^2\)，这里 \(z_i\) 为上述基下分量。逐个核对
\[
 B_i=\begin{pmatrix}
  L w_i-(1-2t)m_i&-t\\-t&1-\widetilde w_i
 \end{pmatrix}\succ0 .
\]
四个右下角为正，四个行列式均大于 \(1/30000\)。在 \((z_i,h_i)\) 上求和，H1 消去 \(\|h\|^2-(1-2t)\sum m_i\|z_i\|^2-2t\operatorname{Re}\langle z,h\rangle\)，余下
\[
 0\le L W(z)-W(Ph)=L W(z)-W(z')/4 .
\]
由 \(p\|z\|^2\le W(z)\le r\|z\|^2\) 及 \(\|z\|^2=4d_x\)，得所述 A3。这里的抵消完全在同一 \(v\) 的四个位移间进行，对张积槽数或其相关性均无要求。
