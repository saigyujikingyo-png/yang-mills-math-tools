# 基本 \(SU(2)\) 两向非交换项的精确 Wilson 格和

取 [FRAME (1086)–(1090)](../small-shape73/FRAME.md) 的三维空间格，周期 \(L_i\ge4\)，常值方向与非常值方向都在原根切片上。生成元为虚四元数单位 \(e_a=-{\rm i}\sigma_a\)，\(|e_a|=1,\ [e_1,e_2]=2e_3,\ c_{\rm ad}=8\)。定义
\(Q_{ij}(x)=|[x_i,x_j]|^2/2=2(|x_i|^2|x_j|^2-\langle x_i,x_j\rangle^2)\)。
每个 \(p\ne0\) 取三个不同的轴 \(i,j,k\)，置
\[
   a=2-2\cos p_i,\quad b=2-2\cos p_j,\quad c=2-2\cos p_k,\quad
   r=a+b+c,\quad u=a+b,\quad v=ab,\quad
   T=r+2,\quad {\mathfrak D}=r(r+4).
\]
本页的 \(u,v\) 只是标量对称函数。令 \(\omega(r)=2\operatorname{arsinh}(\sqrt r/2)\)，则非交换系数的逐动量表达式为
\[
 \boxed{\begin{split}
 f_Q(a,b,c)&=A\omega'+B\omega''+C\omega'''+D_4\omega^{(4)},\\
 A&=\frac{3ur-8u-32r+96}{6r},\\
 B&=\frac{(r+4)(a^2+b^2)-8(r+2)u+24r}{r},\\
 C&=-2(u-4)(v-2u),\qquad D_4=-\tfrac83 v(a-4)(b-4).
 \end{split}}                                                      \tag{Q1}
\]
所有导数在 \(r\) 处。有
\[
 \omega'={\mathfrak D}^{-1/2},\quad
 \omega''=-T{\mathfrak D}^{-3/2},\quad
 \omega'''=(2T^2+4){\mathfrak D}^{-5/2},\quad
 \omega^{(4)}=-6T(T^2+6){\mathfrak D}^{-7/2}.                        \tag{Q2}
\]
特别在任意三个整数周期上，完整的冻结快能四次系数为
\[
 \begin{split}
 V_4(x)=\sum_{p\ne0}\Big[
     &\tfrac{32}{24}\sum_i \partial_{p_i}^4\omega(r)\,|x_i|^4
       +8\sum_{i<j}\partial_{p_i}^2\partial_{p_j}^2\omega(r)
                                             |x_i|^2|x_j|^2\\
     &+\sum_{i<j}f_Q(\ell_i,\ell_j,\ell_k)\,Q_{ij}(x)\Big],
       \qquad \ell_i=2-2\cos p_i .
 \end{split}                                                       \tag{Q3}
\]
偏导作用于整个复合函数。公式保留原磁 Hessian 和真实商度量。以下作有限 Laurent 多项式计算，不对非交换背景假定协变标量公式。

## 1　取系数与四元数插入

按逐轴反射及颜色 \(SO(3)\) 不变性，四次势只含 \(|x_i|^4, |x_i|^2 |x_j|^2,\langle x_i,x_j\rangle^2\)。例如固定 \(x_i\) 后，其稳定子使 \(x_j\) 的二次型分为平行、垂直两块。相互对易时 \(Q_{ij}=0\)，真实快能由 [COVARIANT (C19)–(C25)](../small-coulomb72/COVARIANT.md) 给出，三个颜色频移为 \(0,\pm 2q\)。四次展开给 (Q3) 的前两项。剩余系数逐对读取。

以 \(i=1,j=2\) 为例。对任一背景依赖量 \(U(x)\)，设
\[
 \delta U=U(e_1,e_2,0)
       -\tfrac12 U(e_1,e_1,0)-\tfrac12 U(e_1,-e_1,0).
\]
两份共线背景按反射取平均，这也会在未求和的单动量上去掉奇交叉。因 \(Q_{12}(e_1,e_2,0)=2\)，所求格和就是 \(\delta V_4/2\)。冻结快能前还有 \(1/2\) 的真实振子因子，以下对整迹使用 \(\delta/4\)。

令 \(z_i=e^{{\rm i}p_i}\)。所有矩阵元素均在
\(\mathbb Q[z_1^{\pm1},z_2^{\pm1},z_3^{\pm1}]\) 中，星号是转置再将每个 \(z_i\) 改为 \(z_i^{-1}\)。
在整个九维颜色边空间上取 \(D_s=[t^s]\nabla^2 S(\widehat{t x};p)\)，\(0\le s\le4\)。下面给不用矩阵指数黑箱的有限计算。

* 一张 \((i,j)\) 面上的四个因子依次用方向 \((i,j,i,j)\)、符号 \((+,+,-,-)\) 和空间相位 \((1,z_i,z_j,1)\)。面价为一减四元数乘积的实部。
* 对方向 \(i\)、符号 \(\epsilon\) 的一个因子，若有 \(b\in\{0,1,2\}\) 次坐标导数插入，\([t^s]\) 的结果是在 \(s+b\) 个有序位置上安放 \(b\) 个**带标签**的 \(\epsilon e_\alpha\)，其余放 \(\epsilon x_i\)，每种排列乘积相加再除以 \((s+b)!\)。重复颜色也按标签分别放置。
* 对两份带颜色的插入遍历全部有序因子对，允许落在同一因子。四个因子按幂卷积，取负实部，乘第一插入相位的逆与第二插入相位，累加到对应方向和颜色的矩阵元。所有几何面各取一次。实场 Fourier 变换用全部动量求迹，不加额外的共轭对倍数。

## 2　先清规方向的分母

置 \(T_i=\operatorname{ad}x_i,\ {\cal T}=\operatorname{diag}_i T_i\)。规变列和指数微分分别为 \(I-z_i e^{tT_i}\) 及 \(\int_0^1e^{stT_i}ds\)。规变列的伴随乘指数微分、规变列自身的 Gram 的 Taylor 系数是
\[
 (C_s)_i=\frac{1-(-1)^s z_i^{-1}}{(s+1)!}\,T_i^s,\qquad
 L_s=-\sum_i\frac{z_i+(-1)^s z_i^{-1}}{s!}\,T_i^s\quad(s\ge1).
\]
\(C_s\) 是一份 \(3\times9\) 行块，公式含 \(s=0\)。Gram 常数为 \(rI_3\)。令
\(P=rI_9-C_0^*C_0,\ M=I_3\otimes L_1\)，则 \(\Pi=P/r\) 正交投影到原零场横向面，\(M\Pi=\Pi M\)。按上一节插入直接得
\(D_0=P,\ P D_1 P=r P M\)，亦见 [MOTION (1099)](../small-shape73/MOTION.md)。

对实际横向度量的二至四次 Taylor 系数，在两端限制到 \(\Pi\) 前，分别乘以 \(r,r^2,r^3\) 清分母，得到
\[
 \begin{split}
 G_2&=r{\cal T}^2/12-C_1^*C_1,\\
 G_3&=C_1^*L_1 C_1-r(C_2^*C_1+C_1^*C_2),\\
 G_4&=r^3{\cal T}^4/360+
       r(C_1^*L_1 C_2+C_2^*L_1 C_1+C_1^*L_2 C_1)\\
    &\quad-r^2(C_2^*C_2+C_3^*C_1+C_1^*C_3)-C_1^*L_1^2 C_1 .
 \end{split}                                                       \tag{Q4}
\]
这是 \(J^*J-C^*(A^*A)^{-1}C\) 的逐阶乘法。因 \(C_0\Pi=0\)，只需 Gram 逆至二次。\(J^*J\) 的奇次项为零，故度量没有一次项。

## 3　逐项分母与五份迹

记 \(B_2=D_2-G_2,\ B_3=r D_3-G_3,\ B_4=r^2 D_4^{\rm Hess}-G_4\)，其中 \(D_4^{\rm Hess}\) 表前述磁 Hessian 的四次矩阵，避免与 (Q1) 的标量混淆。置
\(W(t)=g_h(tx;p)^{-1}D_h(tx;p)-rI\)，在横向面取 \(W_j=[t^j]W(t)\)。在迹函数中用这个相似矩阵可免开度量平方根。若 \([\,\cdot\,]_\Pi\) 表压缩到横向面，令
\(g_j=[G_j]_\Pi/r^{j-1}\)，则
\[
 W_1=[M]_\Pi,\quad W_2=[B_2]_\Pi,\quad
 W_3=[B_3]_\Pi/r-g_2 W_1,\quad
 W_4=[B_4]_\Pi/r^2-g_2W_2-g_3W_1 .
\]
因此四阶 Taylor 的五份迹在清分母后为
\[
\begin{array}{ll}
 r^3\operatorname{Tr}W_4
   &=\operatorname{Tr}(PB_4-PG_2PB_2-PMG_3),\\
 r^2\operatorname{Tr}(W_1W_3)
   &=\operatorname{Tr}(PMB_3-PM^2G_2),\\
 \tfrac12 r^2\operatorname{Tr}(W_2^2)
   &=\tfrac12\operatorname{Tr}(PB_2PB_2),\\
 \tfrac12 r\operatorname{Tr}(W_1^2 W_2)
   &=\tfrac12\operatorname{Tr}(PM^2 B_2),\\
 \tfrac1{24}\operatorname{Tr}(W_1^4)
   &=\tfrac1{24}\operatorname{Tr}(M^4)\cdot\tfrac23 .
\end{array}                                                       \tag{Q5}
\]
末行因颜色矩阵 \(L_1\) 在全部空间方向相同，限制到两份横极化留 \(2/3\) 的迹。对各行施加 \(\delta/4\)，按四元数乘法 \(e_1 e_2=e_3,\ e_i^2=-1\) 展开，依次为
\[
 \begin{split}
   &\tfrac16 r^2(3ur-8u-32r+96),\\
   &r\{u^3+(u^2-2v)c-8u^2-8v-4uc+16u\},\\
   &-2r\{uv-2u^2+2uc+4u-12c\},\\
   &-2r(u-4)(v-2u),\\
   &-\tfrac83 v(a-4)(b-4).
 \end{split}                                                       \tag{Q6}
\]
[check.py](check.py) 用仅含整数的稀疏矩阵和公共分母逐个 Laurent 单项式复算 (Q4)–(Q6)。它先按第 1 节以 \((s+b)!\) 为单位构造真实单面插入，再按 (Q5) 的矩阵次序相乘，最后直接以 \(a=2-z_1-z_1^{-1}\) 等替换右侧作恒等比较。中间两份乘 \(\omega''\) 的迹分别核对。由 \(\omega(rI+W)\) 的 Taylor 级数取整迹，第二、三行相加，移除 (Q5) 左侧所乘的 \(r\) 幂即得 (Q1)。这完成原格计算。

## 4　立方平均与主齐次项

由 [AXIS (E35)](../small-coulomb73/AXIS.md) 在本表示 \(d=3,\ t_\rho=9\)。每轴动能的逐频表达式为
\[
 f_K(a,b,c)=\tfrac12-\tfrac56\sqrt{r/(r+4)}(1-a/r)
     +8\frac T{\sqrt{\mathfrak D}}
      \left[\tfrac12(1-a/r)
          \left(\tfrac1{12}+\frac{1-a/4}r\right)
                 -\frac{4a(1-a/4)}{\mathfrak D^2}\right].
\]
原点取 \(f_K(0)=1/2,\ f_Q(0)=0\)，因为常数来自 \(V b_i\) 中的整份体积。方盒三个轴可置换，令上横线表示六个排列的平均。
置 \(X=a^2+b^2+c^2,\ Y=ab+bc+ca,\ Z=abc\)，直接通分得
\[
\begin{split}
 \overline f_Q&=P_Q/(9{\mathfrak D}^{7/2}),\qquad
 \overline f_K=\tfrac12+P_K/(9{\mathfrak D}^{5/2}),\\
 P_Q={}&\{(3r-56)r+144\}(r+4){\mathfrak D}^2
          -T\{6(r+4)X+(120-48r)r\}(r+4){\mathfrak D}\\
       &+(2T^2+4)\{-6(rY-3Z)+24(r-4)r\}{\mathfrak D}\\
       &+48T(T^2+6)\{(16-4r)Y+Y^2+(12-2r)Z\},\\
 P_K={}&(-5r-T){\mathfrak D}^2+3T(8r+X)(r+4)^2-24(4r-X)T .
\end{split}                                                        \tag{Q7}
\]
实际计算使用这个排列平均以缩小枚举量。

取非零 \(p\) 趋于零，\(\theta=p/|p|\)，从 (Q1)–(Q2) 直接得到
\[
 \begin{split}
 f_Q(\ell_i,\ell_j,\ell_k)
   &=|p|^{-3}\big(2\theta_k^2+40\theta_i^2\theta_j^2\big)
                                                  +O(|p|^{-1}),\\
 f_K(\ell_i,\ell_j,\ell_k)
   &=|p|^{-3}\big(4-6\theta_i^2\big)+O(|p|^{-1}).
 \end{split}                                                       \tag{Q8}
\]
具体地，若 \(w=\theta_i^2+\theta_j^2\)，则 \(f_Q\) 四项的主系数依次为
\(8,\ -6+4w,\ -6w,\ 40\theta_i^2\theta_j^2\)。
利用 \(\mathbb E_{S^2}\theta_i^2=1/3,\ \mathbb E_{S^2}\theta_i^2\theta_j^2=1/15\)，两份球均值为 \(10/3\) 和 2。它们和 [MAGNETIC (1117)](../small-shape73/MAGNETIC.md) 与 [KINETIC (1112)](../small-shape73/KINETIC.md) 一致，且 (Q1) 给出了此前未由主齐次项确定的全部有限格部分。
