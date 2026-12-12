# 从增广 Hessian 回到原固定横切

沿用 [TANGENT (1143)–(1149)](TANGENT.md)。\(H_B\) 对左乘扰动求导。真实快能使用加性指数坐标和相同坐标的商度量，见 [第 73 轮 FRAME (1088)–(1090)](../small-shape73/FRAME.md)。本页将这两份 Hessian 接通。所有反射平均均是固定 \(p\ne0\) 下对三个分量独立反号。

## 1　扣去纵向

用 \(S\) 表示到普通横向 Fourier 块 \(E_p=\ker A(0)^*\) 的固定等距列。置
\[
 \begin{gathered}
   J=\bigoplus_i\int_0^1 e^{v t a_i}\,dv,\qquad
   P_A=I-A\Delta^{-1}A^*,\qquad M=S^*J^*P_A JS,\\
   U=P_A JS M^{-1/2},\qquad T=A\Delta^{-1/2},\qquad
   H_\perp=U^* H_B U,\quad H_\parallel=T^*\mathsf T T .
 \end{gathered}                                                     \tag{1150}
\]
\(M\) 为原商度量的该动量块，\(M(0)=I,\ M'(0)=0\)。\((U,T)\) 为全空间的一组正交归一列，且 \(U^*\mathsf T U=H_\perp\)。由 (1145)
\[
 H_\parallel=\Delta+\Delta^{-1/2}A^*\mathcal R\Delta^{-1/2},
   \qquad U^*\mathsf T T=U^*\mathcal R\Delta^{-1/2}=O(t^3).
\]
在解析函数的迹中两个正交块之间的跃迁至少出现两次，故扣去纵向时可用
\[
   \tfrac12\operatorname{Tr}\omega(H_\perp)=
      \tfrac12\operatorname{Tr}\omega(\mathsf T)
             -\tfrac12\operatorname{tr}\omega(\Delta)
             -\tfrac12\operatorname{tr}\big(h(\Delta)A^*\mathcal R\big)
                     +O(t^6),\qquad h(u)=g(u)/u .                   \tag{1151}
\]
在最后一项循环移迹，未把矩阵当作可交换。

写 \(r_i=\operatorname{ad}G_i\)，则
\[
 \begin{split}
 [t^3]A^*\mathcal R&=-{\rm i}\sum_i s_i r_i,\qquad
 [t^4]\operatorname{tr}(A^*\mathcal R)
     = C\sum_i c_i \langle x_i,G_i\rangle,\\
 \overline{\operatorname{tr}\big(\Delta_1 [t^3]A^*\mathcal R\big)}
     &=2 C\sum_i s_i^2\langle x_i,G_i\rangle .
 \end{split}
\]
第二式用
\(\operatorname{tr}A^*\mathcal R
=-\tfrac12\sum_i\operatorname{tr}((\operatorname{ad}G_i(t))(P_i-P_i^*))\)，
因 \(\operatorname{tr}(\operatorname{ad}G_i(t))=0\)，四次只读一次 \(P_i\) 和三次 \(G_i(t)\)。第三式用
\(\operatorname{tr}a_i r_i=-C\langle x_i,G_i\rangle\)。
所以每个无序对 \(i<j\) 上，(1151) 最后一个迹的四次系数在反射平均后为
\[
     Z_{ij}^{\parallel} f_{ij}
        =-\frac C2\left[(c_i+c_j)h+2(s_i^2+s_j^2)h'\right] f_{ij}.
                                                                    \tag{1152}
\]

## 2　商度量的抬升及加性坐标

\(H_\perp\) 仍不是所求的实际 Hessian。先保持左乘坐标，取固定横切的真正抬升
\[
    JS M^{-1/2}=U+A W,\qquad
    W=\Delta^{-1} A^* JS M^{-1/2}
      =\frac t{2u}\sum_i(1+e^{-{\rm i}p_i})a_i S_i+O(t^2).         \tag{1153}
\]
这是因为 \(A(0)^*S=0\)，对 \(A^*J\) 求一次导即可。\(S_i\) 是 \(S\) 的第 \(i\) 个颜色行块。其左乘 Hessian 与 \(H_\perp\) 的差为
\[
  U^*\mathcal R W+W^*\mathcal R^* U+W^* A^*\mathcal R W.
\]
前两项始于四阶，末项至少五阶。对 \(\tfrac12\operatorname{Tr}\omega\) 求四次系数，只需读前两项乘 \(g/2\) 的迹。用
\[
   S_i S_j^*=\delta_{ij} I-
                  (1-e^{{\rm i}p_i})(1-e^{-{\rm i}p_j})I/u.
\]
不同轴间的交叉都含 \(s_i s_j\) 且反射平均为零。相同轴给出
\[
        C g \sum_i \frac{1-\ell_i/4}{u}\,(1-\ell_i/u)
                                          \langle x_i,G_i\rangle .
\]
该项来自纵向分量乘非零背景梯度，不能将其按驻点消去。

还要将每根边上的加性扰动 \(v_i\) 改写成左乘扰动。由
\(\log(e^{t x_i+v_i}e^{-t x_i})\) 的 BCH 展开，其 \(v_i\) 一次导为 \(J_i\)，二次微分为
\[
  \tfrac t6 [v_i,[x_i,v_i]]+O(t^2|v_i|^2).
\]
因此原 Hessian 相对左乘拉回还多出与 \(G_i(t)\) 的配对。它始于四次，取商度量时只需 \(M(0)=I\)。在 \(E_p\) 求迹，用
\(\sum_a[T_a,[x_i,T_a]]=C x_i\)，
得 \(\tfrac12\operatorname{Tr}\omega\) 的额外四次系数为
\[
          \frac{C g}{12}\sum_i (1-\ell_i/u)\langle x_i,G_i\rangle .
\]
两项合并得到每个 \(i<j\) 的修正
\[
 \boxed{\quad
      Z_{ij}^{\rm sl} f_{ij}=C g(m_i+m_j) f_{ij},\qquad
        m_i=(1-\ell_i/u)\left(\tfrac1{12}+\frac{1-\ell_i/4}{u}\right).
 \quad}                                                           \tag{1154}
\]
这里 \(C m_i\) 正是 [METRIC (1096)](../small-shape73/METRIC.md) 沿单位单轴方向的商度量迹。

## 3　完全对称迹的分离

置 \(X_i=-{\rm i}a_i\)。完全对称伴随迹对一个 \(i,i,j,j\) 词满足
\[
  T_{ij}=\operatorname{str}_{\rm Ad}(X_i^2 X_j^2)
    =\tfrac13\operatorname{tr}\!\left(2 X_i^2 X_j^2+X_i X_j X_i X_j\right)
    =\operatorname{tr}(X_i^2 X_j^2)-C f_{ij}/6 .                   \tag{1155}
\]
这里 \(\operatorname{str}_{\rm Ad}\) 是对每个排列等权平均再做普通迹。最后一式利用
\(\operatorname{tr}(X_i^2 X_j^2-X_i X_j X_i X_j)
       =\|[X_i,X_j]\|_{\rm HS}^2/2\)。
取 \(f(p)=\omega(u(p))\)，把四阶标量角势中的颜色单项式换成完全对称伴随迹，得到
\[
   v_{\rm sym}(p;x)=\sum_i\frac{\partial_i^4 f(p)}{24}
                                      \operatorname{tr} X_i^4
         +\sum_{i<j}\frac{\partial_i^2\partial_j^2 f(p)}4 T_{ij}.
\]
在反射平均后，
\[
 [t^4]\,\overline{\operatorname{tr}\omega(\Delta)}
     =v_{\rm sym}(p;x)+\sum_{i<j} Z^{\rm alt}_{ij} f_{ij},\qquad
 Z^{\rm alt}_{ij}
      =C\left(\tfrac16 g' c_i c_j+
              \tfrac13 g'' (s_i^2 c_j+s_j^2 c_i)\right).
                                                                    \tag{1156}
\]
为核对，\(\Delta_1=2\sum s_i X_i,\ \Delta_2=\sum c_i X_i^2\)。
四个 \(\Delta_1\) 的迹已经完全对称。一个 \(\Delta_1\) 配三次块在反射平均后只有单轴。可能有非对称词的只余
\(g'\operatorname{tr}\Delta_2^2/2+
g''\operatorname{tr}(\Delta_1^2\Delta_2)/2\)，
代 (1155) 即得。反射平均在同一 \(p\) 的全部普通非零标签上求和时不改变总值。

## 4　完整磁式

对 [ANGULAR (1132)](../small-shape73/ANGULAR.md) 的 \(v(p;x)\)，由 (1149)、(1151)、(1152)、(1154)、(1156) 得
\[
\boxed{\begin{split}
   \overline{v(p;x)}&=v_{\rm sym}(p;x)
                   +\sum_{i<j} z_{ij}(p) f_{ij},\\
   z_{ij}(p)&=C\left[\frac{g' c_i c_j}6+
                    \frac{g''}3(s_i^2 c_j+s_j^2 c_i)\right]\\
       &\quad-\frac g4\left[R_\rho(\ell_i+\ell_j)+C(c_i+c_j)\right]
          + Cg'\left[-\frac{s_i^2+s_j^2}4+
                                \frac{(4-\ell_i)(4-\ell_j)}8\right]\\
       &\quad+ Cg(m_i+m_j)
          -\frac C2\left[(c_i+c_j)\frac gu+
                    2(s_i^2+s_j^2)\left(\frac{g'}u-\frac g{u^2}\right)\right].
\end{split}}                                                       \tag{1157}
\]
**每个无序对 \(i<j\) 只计一次。** 若 \(Q_{ij}=f_{ij}/2\)，其系数为 \(2 z_{ij}(p)\)。因此立方上一次总和后的 \(c_Q\) 乘的是 \(Q=\sum_{i<j}Q_{ij}\)，等于任一对的 \(2\sum_{p\ne0}z_{ij}/V\)（按每体积读）。完整磁势还保留对称迹项。它在 \(SU(2)\) 化成点积张量时可以再产生一份 \(|[x_i,x_j]|^2\)，这种改基要在比较常数时单独追踪。
