# 电修正中纯标量的空间求和式

本页单独计算 [REDUCTION (E15)](REDUCTION.md) 的 \(c_F\)。它在一步负对数中出现为 \(-\kappa^3 c_F\)，各能级相减时完全消失。公式保留真实表示以及三维空间的有限几何。

## 1　标量与格算子

取按给定归一内积正交的李代数基，在表示中写作 \(T_1,\ldots,T_d\)。记
\[
 c=c_{\rm ad}d,\qquad
 t_\rho=\frac{\operatorname{ReTr}_{\rho}\!\left[(-\sum_a T_a^2)^2\right]}
                   {\dim_{\mathbb C}\rho}.
\]
这里取的是 Casimir 矩阵的平方再取归一迹。顶点逆 \(R\) 现在只取单色，正交去掉常值方向再在其上延零。记 \(r=R_{00}\)，对正边 \(e=(i,j)\) 记 \(s_e=R_{ij}\)。格平移使全部 \(R_{ii}=r\)。在单色边空间定义
\[
 \begin{split}
 &P=I-D R D^*,\qquad P_0=\text{常值边的正交投影},\qquad P_h=P-P_0,\\
 &U=P_h D_h\omega'(D_h)P_h,\qquad U^+=\text{\(U\) 的 Moore–Penrose 逆},\\
 &A=(T+H_e)/2,\qquad {\cal G}=A R A^*,\qquad p_e=P_{ee},\quad u_e=U_{ee}.
 \end{split}
\]
\(D_h\) 这里是单色的非零动量横向磁 Hessian，快空间外 \(U=U^+=0\)。本页 \(P,U\) 表上述单色边矩阵。\(D\) 为逐边起点减终点，\(T,H_e\) 分别取这两个端点的值，故 \(p_e=1-2(r-s_e)\)。对实对称边矩阵定义
\[
 {\mathfrak M}(S,T')=
       c\left[\tfrac1{12}\sum_e S_{ee}T'_{ee}
                   +\sum_{e,f}{\cal G}_{ef}S_{ef}T'_{ef}\right].
                                                                    \tag{E19}
\]
若 \(S,T'\) 均为横向协方差，给独立的中心 Gaussian 边表 \(w,b\)，分别按 \(S,T'\) 逐色独立，则
\(\mathbf E\langle b,M(w)b\rangle={\mathfrak M}(S,T')\)。
这是因为 (E4) 只用到逐边括号，且
\(\sum_{a,b}|[T_a,T_b]|^2=c\)。
当 \(T'=P\) 时就是 \(\mathbf E\operatorname{Tr}_E M(w)\)。

结果为
\[
 \boxed{\begin{split}
 C(P)&=-\tfrac18{\mathfrak M}(P,P)
                 +c\sum_e\left(\tfrac{p_e^2}{24}+\tfrac{r p_e}{4}\right),\\
 c_F&=-\tfrac c{32}
      +V\left[C(P)-\tfrac18{\mathfrak M}(U^+,U)
         +\sum_e\left(\tfrac{c u_e}{16}-\tfrac{c u_e^2}{48}
                    -\tfrac{t_\rho}{8}(2u_e-u_e^2)\right)\right].
 \end{split}}                                                       \tag{E20}
\]
\(C(P)\) 是没有磁权时的 (E6) 均值。下面给出两种协方差的计算。

## 2　顶点和切片体积

对横向协方差 \(S\)，令 \(a_e=S_{ee}\)，取 \(w\) 为逐色协方差 \(S\) 的零均值 Gaussian。写 \(J(S)=\mathbf E J_2(w)\)，其中 \(J_2\) 是 (E4) 的切片对数体积二次项。对 \(e=(i,j),\,f=(k,l)\)，有
\[
 \begin{split}
 J(S)&=\tfrac c2\left[\sum_e s_e a_e+
                         \sum_{e,f}(R_{il}R_{jk}-R_{ik}R_{jl})S_{ef}\right]
                       -\tfrac12{\mathfrak M}(S,P)\\
     &=\tfrac12{\mathfrak M}(S,P)
                       -c\sum_e (p_e/12+r/2)a_e .                  \tag{E21}
 \end{split}
\]
第一式由 (E4) 得出。每份 \(G_1\) 的顶点矩阵是
\(B_e={\bf e}_j{\bf e}_i^*-{\bf e}_i{\bf e}_j^*\)，颜色矩阵是 \(\operatorname{ad}w_e\)。两份顶点迹为
\(\operatorname{Tr}(R B_e R B_f)=2(R_{il}R_{jk}-R_{ik}R_{jl})\)，两份颜色迹的期望为 \(-c S_{ef}\)。\(G_2\) 项则给 \(c\sum s_e a_e\) 再乘 \(1/2\)。

对第二式，用
\[
 {\cal G}_{ef}P_{ef}
  =\tfrac12\delta_{ef}(r+s_e)
   -\tfrac14(R_{ik}^2+R_{jl}^2-R_{il}^2-R_{jk}^2)
   +\tfrac12(R_{il}R_{jk}-R_{ik}R_{jl}).
\]
中间四项是 \(D(R\circ R)D^*\) 的矩阵元，\(\circ\) 是逐元乘积。与 \(S_{ef}\) 配对求和为零，因 \(D^*S=0\)。代入 (E19) 得第二式。

对规变 Gaussian \(b\) 取顶点协方差 \(R\)。令 \(P_U\) 的单色矩阵是 \(I-{\bf1}{\bf1}^*/V\)，在 (E5) 有
\[
 \begin{split}
   \mathbf E\operatorname{Tr}(P_U B_b^2|_U)&=-c(V-1)r,\\
   \mathbf E\operatorname{Tr}((P_U B_b|_U)^2)&=-c(V-2)r,\qquad
   \mathbf E j_2(b)=-c(V+2)r/24 .                                 \tag{E22}
 \end{split}
\]
第二个顶点求和利用 \(\sum_{ij}(\delta_{ij}-1/V)^2 R_{ij}=(V-2)r\)。

## 3　原弦价的四次项

按正交颜色求和，四个生成元的归一实迹在三份 Wick 配对上分别给
\[
                  t_\rho,\qquad t_\rho-c/2,\qquad t_\rho .
\]
首尾用循环迹。中间的交叉缩并是
\(\sum_{a,b}\operatorname{ReTr}(T_a T_b T_a T_b)/\dim_{\mathbb C}\rho\)，由展开
\(\sum_{a,b}\operatorname{ReTr}[T_a,T_b]^2/\dim_{\mathbb C}\rho=-c\)
得到。因此 (E5) 的单边常数 \(c_z=t_\rho/8-c/16\)。

对 (E6) 的原价 \(P_4\)，若 \(v\) 按 \(S\) 取样、规变 \(b\) 独立，则单边贡献满足
\[
 \boxed{\quad
 F_e(a_e):=\mathbf E P_{4,e}(v,b)
   =-\tfrac{t_\rho}{8}\big(a_e+2(r-s_e)\big)^2+
     \tfrac c2\left[\tfrac{a_e^2}{24}-\tfrac{a_e s_e}{4}
                   +\tfrac{(r-s_e)(r-3s_e)}{12}\right].
 \quad}                                                             \tag{E23}
\]
确实，单边价是一减
\(e^{t v_e/2}e^{t b_i}e^{t v_e/2}e^{-t b_j}\) 的归一实迹。三配对都取 \(t_\rho\) 时，等同于单色可交换矩母函数，方差为 \(a_e+2(r-s_e)\)，四次系数是该方差平方除以 8。补上中间配对的差额时，四份有序因子的逐色协方差为
\[
    \begin{pmatrix}
     a_e/4&0&a_e/4&0\\
     0&r&0&-s_e\\
     a_e/4&0&a_e/4&0\\
     0&-s_e&0&r
    \end{pmatrix}.
\]
在总次数四的各单项式中按序连第 1、3 个位置和第 2、4 个位置。只含边变量的系数为 \(a_e^2/24\)，只含规变的为 \(r^2/12-rs_e/3+s_e^2/4\)，同时含两者仅四份指数各出一次，贡献 \(-a_e s_e/4\)。这给出 (E23) 的中括号。

## 4　合入快基态协方差

令 \(C(S)\) 表 (E6) 在 \(v\) 的逐色协方差为 \(S\) 时的均值。由上三式，
\[
       C(S)=\tfrac14 J(S)-m c_z-c(V+2)r/24-\sum_e F_e(a_e).         \tag{E24}
\]
特取 \(S=P\) 时，(E8) 给 \(C(P)={\mathfrak M}(P,P)/8-J(P)/2\)，与 (E21) 合并即得 (E20) 首行。

根据 (E11)，实际的 \(v\) 和 \(\bar z\) 的逐色协方差分别为
\[
         S_v=P-U,\qquad S_{\bar z}=(U^+-P_h)/4 .
\]
后一式用 \((\tanh(\omega/2)^{-1}-1)/4=1/[2(e^\omega-1)]\)。又
\(\Delta V_e=V{\mathfrak M}(P_0,U)\)，因为 \(\widehat x\) 在标准 \(x\) 下的逐色协方差是 \(V P_0\)。代入 (E15) 得
\[
           c_F=-c/32+ V\left[
                     C(P-U)+{\mathfrak M}(P-U^+,U)/8\right].
                                                                    \tag{E25}
\]
最后
\[
 C(P-U)-C(P)=-J(U)/4+
                         \sum_e\big(F_e(p_e)-F_e(p_e-u_e)\big) .
\]
把 (E21)、(E23) 代入，利用 \(p_e+2(r-s_e)=1\)，所有 \(s_e\) 的显式项抵消，剩余 \(-{\mathfrak M}(P,U)/8\) 及 (E20) 的逐边和。这就证明了 (E20)。

## 5　增长盒中的标量上端

上述系数另有不要求长宽比固定的上端
\[
           |c_F|\le C_G V^2(1+\log^2 L).
                                                                    \tag{E26}
\]
长宽比有界时可去掉对数。证明中必须合并 (E20) 的两份 \({\mathfrak M}\) 和 \(r p_e/4\)，仅估计每一项会在细长盒中留下大电阻。

具体地，令 \(k_p=\sqrt{\ell(p)}\)，\(P_p=I-d(p)d(p)^*/\ell(p)\) 为非零动量的单色横向投影，\(P_{p=0}=I\)。令 \(h_p=k_p/\sqrt{4+k_p^2}\)，\(U_p=h_p P_p\)，\(U^+_p=P_p/h_p\) 在非零动量，零动量均取 0。写 \(Q_b=\operatorname{diag}((1+e^{{\rm i}b_i})/2)\)。则 (E19) 的第二个求和对两组协方差 \((P,P)\) 和 \((U^+,U)\) 分别为
\[
   \frac1V\sum_{b\ne0,p} k_b^{-2} w_{p,b}
             \operatorname{Tr}(Q_b P_p Q_b^* P_{p+b}),
   \qquad
   w_{p,b}=1\quad\text{或}\quad
   w_{p,b}=\begin{cases}h_{p+b}/h_p&p\ne0,\\0&p=0.\end{cases}
\]
这是将 \({\cal G}_{ef}S_{ef}\) 的逐元乘积变成 Fourier 卷积，再与 \(T'_{fe}=T'_{ef}\) 取迹。

两组都将被加权的迹替换为 \(\operatorname{Tr}P_p\)。对 \(p=0\) 差至多常数，对 \(p\ne0\) 差至多 \(C k_b/k_p\)。事实上
\(\|Q_b-I\|\le C k_b,\ |h_{p+b}-h_p|\le C k_b\)，而
\(\|P_p-P_{p+b}\|\le C k_b/k_p\)
由归一向量差得到，\(p+b=0\) 时右侧也是常数。先在未加权的迹上用投影差，再另估 \(w_{p,b}-1\) 即可。因此每组之和是
\[
 r\operatorname{Tr}P+
 O\!\left(r+\frac1V\left[\sum_{p\ne0}k_p^{-1}\right]^2\right).
\]
两组首项恰被 (E20) 中的 \(r\operatorname{Tr}P/4\) 抵消。逐边部分 \(0\le p_e,u_e\le1\)，而
\(\operatorname{Tr}U^+\le C\sum_{p\ne0} k_p^{-1}\)，足以控制 (E19) 的第一项。

最后 \(r\le C L\) 由沿最短路比较得到，例如将顶点到均值的差写为所有顶点差的平均。对最长方向非零的模式，\(k_p^{-1}\le C L/|j|\)，\(j\) 为该方向的中心化整数频率。其余非零模式至多 \(C L\)，点数至多 \(V/L\)。故 \(\sum_{p\ne0}k_p^{-1}\le C V(1+\log L)\)。周期可比时，三个方向同时按频壳求和给 \(C V\)。代回即得 (E26)。此处证明的是已确定标量的增长界，未由它推断整个谱展开在任意增长路径上一致。

## 6　细长盒检验

固定 \(L_2,L_3\ge4\)，令 \(L=L_1\to\infty\)。则
\[
   \boxed{\qquad c_F=-\frac{c}{8\pi^2}L^2\log^2 L
                  +O_{G,L_2,L_3}(L^2\log L).\qquad}                 \tag{E27}
\]
因此纯电分类下的 (E26) 不能统一去掉对数平方。这里未合入磁标量，结论也不涉及相减后已去常数的能级差。

沿用上节的 Fourier 表达式。仍将两份有权迹各减去 \(\operatorname{Tr}P_p\)。零点 \(p=0\) 代价 \(O(r)\)。若 \(p\) 或 \(b\) 在后两轴中有非零分量，则对应的 \(k_p\) 或 \(k_b\) 有正下端。由上一节的乘积估计，该部分代价 \(O(V\log L)\)。逐边项亦至多 \(O(V\log L)\)，以上费用均在外乘 \(V\) 之前计。

剩下 \(p,b\) 都是沿第一轴的非零动量。此时 \(P_p\) 投到另外两轴，\(Q_b\) 在这两轴等于单位。无论 \(p+b\) 是否为 0，未加权的迹均为 2。第一组差正好为零，第二组差在 (E19) 的第二个求和内给出
\[
   \frac2V\sum_{p,b\ne0}\frac{h(p+b)-h(p)}{h(p)\ell(b)},\qquad
   h(t)=\frac{|\sin(t/2)|}{\sqrt{1+\sin^2(t/2)}},\quad
   \ell(b)=4\sin^2(b/2).
\]
此处只对一维频率求和。取代表 \(|p|,|b|\le\pi\)。把 \(b,-b\) 的项平均，即使 \(b=\pi\) 也由周期性成立。\(h(t)-|t|/2\) 在 \([-2\pi,2\pi]\) 内有一致有界二阶导数，端点取单侧。故
\[
 \frac{h(p+b)+h(p-b)}2-h(p)
        =\tfrac12(|b|-|p|)_++O(b^2).
\]
再用 \(h(p)=(|p|/2)(1+O(p^2))\)、\(\ell(b)=b^2(1+O(b^2))\) 及相应的统一两面比较，每个平均被加数等于
\[
                    \frac{(|b|-|p|)_+}{|p|b^2}+O(1/|p|).
\]
误差和为 \(O(L^2\log L)\)。正负动量分别计入，首项和为
\[
    \frac{L^2}{\pi^2}\sum_{m=1}^{\lfloor L/2\rfloor}
         \sum_{j=1}^{m-1}\left(\frac1{jm}-\frac1{m^2}\right)
              +O(L\log L)
      =\frac{L^2}{2\pi^2}\log^2 L+O(L^2\log L).
\]
第一步误差处理偶周期的单份 \(\pi\) 模，第二步用调和和的平方。回代 (E20)，乘 \(2/V\) 和 \(-cV/8\) 即得 (E27)。
