# 七种非平凡中心电荷的共同试验

在 [CENTRE](CENTRE.md) 的同一普通真空、基本 SU(2) 原作用上，不要求三根周期相同。对 \(\varnothing\ne A\subset\{1,2,3\}\)，令 \(\rho_A\) 是恰在 \(A\) 中的中心翻转下取负的子空间的一步谱顶，\(L_A=\sum_{i\in A}L_i\)。令
\[
   t=1/\beta,\quad
   b=1+4t-\frac{t}{1+9t+12t^2},\qquad
   d_A=\operatorname{arsinh}\left(\frac{b^{L_A}-1}{2}\right).
\]
则
\[
 \boxed{\quad
     0<-\log\rho_A\le d_A,\qquad
     \mathscr Z(n)\ge1+\sum_{A\ne\varnothing}e^{-n d_A}.
       \quad}                                                     \tag{58}
\]
固定周期时 \(d_A=3L_A/(2\beta)+O_{L_A}(\beta^{-2})\)。
允许独立地改变空间同片磁作用的正 Wilson 系数，式中 \(\beta\) 始终是原电系数。没有于同一非真空态上多次支付热权。

## 一　用别的两条圈作正插入

普通基本环半迹 \(F_i\) 取三条穿过同一顶点的直线绕圈。令 \(F_A=\prod_{i\in A} F_i\)，\(W_A=E F_A^2\)。对每个 \(i\)，以及只读其余两个 \(F_j\) 的任意非负有界 \(G\)，有
\[
               E G(4 F_i^2-1)\ge0,\qquad
               W_A\ge W_{A\setminus\{i\}}/4\ge4^{-|A|}.            \tag{59}
\]
确切地，在有限时间普通圆上以 \(i\) 为时间，两个其余绕圈都在该横截面的一张片上。按 (56) 取正的伴随静荷转移，将其 \(L_i\) 次幂夹在 \(\sqrt G\) 之间取迹。插入与各点的投影对易，迹非负。最后取原时间真空。这个证明不要求两个不同方向的伴随环之间有正关联。

## 二　逐边消去径向噪声

给定单位四元数 \(x\)，令 \(Y=x+\sqrt t\,\xi\)，\(\xi\) 为四维标准正态。取
\[
      R(Y)=[1+\lambda(1+6t-|Y|^2)]Y,\qquad
                 \lambda=\frac1{2(1+9t+12t^2)} .
\]
直接求矩有
\[
 E[R(Y)\mid x]=x,\qquad
 E[|R(Y)|^2\mid x]=1+4t-4t\lambda+4t(1+9t+12t^2)\lambda^2=b .
\]
所用矩为 \(E|Y|^4=1+12t+24t^2\)、\(E|Y|^6=1+24t+144t^2+192t^3\) 和 \(E |Y|^2Y=(1+6t)x\)。在这些无偏的三次径向比较中该系数使二矩最小。

将 \(R\) 作用在每一条需要的边上，用 \(\widehat F_i,\widehat F_A\) 表示以这些四元数代入的实部及其乘积。分布有 \(R(x+\sqrt t\,\xi)\overset{\rm law}=x R(1+\sqrt t\,\xi)\)，右侧单位处的噪声在四元数共轭作用下不变。对任意四元数 \(q\)，设 \(D(q)\) 为在三维虚部上作 \(w\mapsto qw\bar q\) 的实矩阵，则
\[
 D(qr)=D(q)D(r),\quad
 4(\mathrm{Re}\,q)^2=|q|^2+\operatorname{tr}D(q),\quad
 E D(R(1+\sqrt t\,\xi))=\theta b\,I_3,\qquad -1/3\le\theta\le1 .
\]
最后用 \(-|q|^2\le\operatorname{tr}D(q)\le3|q|^2\)。于是对固定整片 \(X\)
\[
 E_\xi\widehat F_i(X+\sqrt t\,\xi)^2
              =\frac{b^{L_i}}4[1+\theta^{L_i}(4F_i^2-1)] .
\]
各圈用到的噪声互不相交。先对一条圈把系数 \(\theta^{L_i}\) 增到 1，其余各因子仍是非负同片插入。按 (59) 平均只会增大。逐个重复得
\[
 E E_\xi\widehat F_A(X+\sqrt t\,\xi)^2\le b^{L_A} W_A,\qquad
 E_\xi\widehat F_A(X+\sqrt t\,\xi)= F_A(X).                        \tag{60}
\]
第二式因为每根边只出现一次。

## 三　用整个二阶行列式

在 (57) 的真实两片、辅助高斯 \(Z\) 下，给定 \(Z\) 的两片独立同律。取两个函数 \(F_A(X)\) 和 \(\widehat F_A(Z/\sqrt\beta-X)\)。取条件均值后的 Gram 除以 \(W_A\) 为
\[
  \begin{pmatrix}u&1\\1&v\end{pmatrix}\succeq0,\qquad
  u=\langle F_A,P F_A\rangle/W_A .
\]
非对角项只用 (60)，例如给 \(X,Y\) 后 \(Z/\sqrt\beta-Y=X+\sqrt t\,\xi\)。同样先给两片再积噪声，\(v-u\) 为两份噪声估计量的平均条件协方差除以 \(W_A\)，故 \(v-u\le b^{L_A}-1\)。于是
\[
   u>0,\qquad u^{-1}-u\le b^{L_A}-1,\qquad
                        \rho_A\ge u\ge e^{-d_A}.
\]
相异的 \(A\) 属于正交且不变的扇区。取真空和这七份谱顶即证 (58)。

## 适用范围

只用正系数的时间作用而令同片磁作用为零时，三个环的电卷积可以分开，\(F_A\) 的实际本征值为 \([I_2(\beta)/I_1(\beta)]^{L_A}\)，首个 \(1/\beta\) 系数达到 (58)。对真各向同性模型只能使用这里的单侧结论。若 \(n\max_i L_i/\beta\to0\)，则普通热迹至少 \(8-o(1)\)。十月的物理细化中 \(n,L_i\) 和 \(\beta\) 的关系不同，且在去掉中心荷后，这七种试验不能保留。因而 (58) 检验零模式解释，不给指定真空相的质量上端。
