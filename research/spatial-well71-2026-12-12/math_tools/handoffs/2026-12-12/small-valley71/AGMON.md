# 离井尾和原标量步的首个非零修正

沿用 [LIMIT](LIMIT.md)、[SPECTRUM](SPECTRUM.md)。第 1 节容许有号高斯核误差。第 2–4 节只处理 [OSCILLATOR (3)](OSCILLATOR.md) 的常值链接 Wilson 势，时间步是原方差 \(\kappa\) 的欧氏热步。这里的次阶展开没有计入其他模的消元费用。

## 1　低能本征函数的统一尾

设 \(f_\kappa\) 是 \(\widetilde H_\kappa\) 的单位本征向量，本征值 \(\mu_\kappa\le E\)。用 (12)–(13)，并设 \(\widetilde A_\kappa\) 除了实乘法项外的自伴核 \(K_\kappa(x,y)\) 满足
\[
                 |K_\kappa(x,y)|\le C_0 p_{s\kappa}(x-y)
\]
对某些固定 \(C_0,s\)。原步满足，LIMIT 第 3 节的具体核也满足，后者可适当放大 \(s\)。则有 \(\alpha>0\) 与 \(C_E<\infty\)，使充分小 \(\kappa\) 时
\[
 \int \langle x\rangle e^{2\alpha\langle x\rangle^{3/2}}
                  |f_\kappa(x)|^2dx\le C_E,\qquad
 \langle x\rangle=(1+|x|^2)^{1/2}.                                \tag{26}
\]
取 \(F(x)=\alpha\langle x\rangle^{3/2}\)，\(w=e^F\)。在每个固定窗口内有界。由本征方程及核的自伴性，
\[
 \widetilde D_\kappa(w f_\kappa)
    =\kappa\mu_\kappa\|w f_\kappa\|^2+
       \tfrac12\iint (w(x)-w(y))^2
       \operatorname{Re}\{\bar f_\kappa(x) K_\kappa(x,y) f_\kappa(y)\}\,dx\,dy .
\]
任何对角乘法项消去。用
\((w(x)-w(y))^2/(2w(x)w(y))=\cosh(F(x)-F(y))-1\)
及平方均值，余项绝对值至多
\[
 C\int |w(x)f_\kappa(x)|^2
     \int p_{s\kappa}(x-y)[\cosh(F(x)-F(y))-1]\,dy\,dx .
\]
内层可扩至全空间。令 \(z=(y-x)/\sqrt\kappa\)，则
\[
 |F(x)-F(y)|\le C\alpha
 \left[\sqrt{\kappa\langle x\rangle}\,|z|+\kappa^{3/4}|z|^{3/2}\right].
\]
在窗口 \(\kappa\langle x\rangle\le 1+r\) 中，\(0<\alpha\le1,\ \kappa\le1\)。用 \(\cosh v-1\le v^2 e^{|v|}/2\)，对 \(z\) 的高斯密度积分，内层至多 \(C_{s,r,N}\alpha^2\kappa\langle x\rangle\)。据 (7)、(13)，左边至少
\(\kappa\int(c|x|-\epsilon_\kappa)|w f_\kappa|^2\)，其中 \(c=(1-Br/c_r)c_r/2>0\)。固定足够小的 \(\alpha\)，再在一个只依赖 \(E\) 与常数的球外吸收，即得 (26)。将此上端回代也给 \(D_\kappa(w f_\kappa)\le C_E\kappa\)。

例如半径 \(R_\kappa\) 满足 \(R_\kappa^{3/2}/\log(1/\kappa)\to\infty\) 时，低能本征函数在其外的平方质量小于任意固定幂。只由型比较而没有核控制时，本节不主张指数尾。

连续 \(H\) 的本征函数有同样的尾。用
\(w_b=\exp(\alpha\min(\langle x\rangle^{3/2},b))\)
在弱方程中取测试 \(w_b^2 f\)，得
\[
       \mathfrak h(w_b f)-E\|w_b f\|^2
           =\tfrac12\int|\nabla w_b|^2|f|^2
           \le\tfrac98\alpha^2\int\langle x\rangle |w_b f|^2.
\]
以 (17) 吸收后让 \(b\to\infty\)。并且 \(f\) 是 Schwartz 函数。确实在任意中心 \(y\) 的同心球上用
\(\Delta f=2(Q-E)f\) 作内椭圆估计。先用截断平方乘 \(f\) 作测试得到小球内一阶估计，随后对截断后的函数用 Fourier 二阶估计迭代。任意固定阶在单位球上的 Sobolev 范数都至多为稍大固定球上的二范数乘 \(\langle y\rangle\) 的某个固定幂，因系数为固定多项式。已有指数尾吸收全部这些幂。

## 2　单面磁项的六阶齐次多项式

以下要求窗口还包含 \(\{|x|\le c\kappa^{-\delta}\}\)，某个固定 \(c,\delta>0\)。取 [OSCILLATOR (3)](OSCILLATOR.md) 的精确 \(W_\kappa\)，置
\[
 L_6(x)=\frac1{24}\sum_{i<j}
   \big(|[x_i,[x_i,x_j]]|^2+|[x_j,[x_i,x_j]]|^2\big).
\]
则在上端窗口内有
\[
 W_\kappa(x)=\kappa Q(x)-\kappa^3 L_6(x)+O_r(\kappa^5 |x|^8).        \tag{27}
\]
仍用 (3) 的积分。把一对不含 \(\kappa\) 的反 Hermite 矩阵记作 \(X,Y\)，\(C=[X,Y]\)。两变量积分的被积矩阵先除去 \(\kappa^2\)，其范数为常数 \(\|C\|_F\)。一阶 Taylor 项减去自身均值后是
\[
                 -(u-1/2)[X,C]-(v-1/2)[Y,C] .
\]
方差二阶项所以为 \(\kappa^2(\|[X,C]\|_F^2+\|[Y,C]\|_F^2)/12\)。从 \(\|C\|_F^2\) 中减掉方差，再乘 \(\kappa^4/2\)，给出面作用的四、六阶项。将 \(e^{\kappa X},e^{\kappa Y}\) 同时取逆，群交换子变成原交换子的共轭，故面作用是偶函数。八阶余项在 \(\kappa|x|\le r\) 上由光滑性及齐次缩放一致估计。最后乘回 \(\kappa^{-3}\) 即得 (27)。

## 3　一步的非交换 Taylor 项

令 \(T=-\Delta/2\) 与 \(U=Q\) 为微分和乘法算子，\(H=T+U\)。对任意固定 Schwartz 函数 \(\psi\)，将窗口算子零延拓，仍写作 \(A_\kappa\)，有 \(L^2\) 展开
\[
 A_\kappa\psi=
 \left[I-\kappa H+\frac{\kappa^2}2 H^2+
 \kappa^3\left(-\frac{H^3}6+R\right)+
 \kappa^4\left(\frac{H^4}{24}-\frac{HR+RH}{2}\right)\right]\psi
                          +O_\psi(\kappa^5),                       \tag{28}
\]
其中
\[
 R=L_6-\frac1{12}[T,[T,U]]+\frac1{24}[U,[U,T]].                     \tag{29}
\]
先说明余项。乘法 \(M_\kappa\) 可在窗口内用
\(\exp(-\kappa U/2+\kappa^3 L_6/2)\) 的形式 Taylor 多项式取到四阶。只对真实非负 \(W_\kappa\) 的 \(e^{-W_\kappa/2}\) 作标量 Taylor，余项至多 \(C W_\kappa^5\le C\kappa^5 Q^5\)，各低阶乘回用 (27)。因此误差至多 \(\kappa^5\) 乘一个固定的多项式增长函数；不把带正六次项的指数本身当作全空间乘法算子。窗口外由内含幂增长球和 Schwartz 衰减，乘法多项式作用到 \(\psi\) 的尾小于任意幂。中间的热步在 Fourier 空间相应余项至多 \(\kappa^5\|T^5\psi\|/5!\)。按从右向左的次序逐个展开，余项左侧的未展开算子范数至多一，新出现的固定测试函数仍为 Schwartz。由此可以在非交换形式级数中计算系数。

乘开前三次，除去 \(-H^3/6\) 后有 (29)。四次也可用形式恒等式求出。将
\(e^{-\kappa U/2+\kappa^3L_6/2} e^{-\kappa T}e^{-\kappa U/2+\kappa^3L_6/2}\)
在形式级数中作 \(\kappa\mapsto-\kappa\)，恰为其形式逆。两级数相乘取四阶，得 (28) 的该项。这一步没有使用负时热算子。

## 4　各固定谱簇的本征值

固定 \(H\) 的一个本征值 \(E\)，谱投影 \(P_E\)。在该有限维空间上
\[
 \begin{split}
 P_E R P_E
 &=P_E\left(L_6+\frac1{24}|\nabla Q|^2\right)P_E ,\\
 &\hspace{5mm}\rho_{E,1},\ldots,\rho_{E,m_E}>0
    \quad\text{为此压缩的全部本征值}.
 \end{split}                                                       \tag{30}
\]
因为 \([H,[T,U]]\) 的同能压缩为零，故 \([T,[T,U]]\) 与 \([U,[U,T]]\) 压缩相等，而 \([U,[U,T]]=-|\nabla U|^2\)。由 Schwartz 正则性各步均可直接作用。非阿贝尔性使 \(Q\) 为非零多项式，故 \(Q>0\) 几乎处处。Euler 恒等式 \(x\cdot\nabla Q=4Q\) 给严格正性。

按 [LIMIT (16)](LIMIT.md) 取 \((I-A_\kappa)/\kappa\) 中趋于 \(E\) 的整簇，称其零延拓谱投影为 \(P_\kappa^E\)。谱簇的维数最终恰为 \(m_E\)，并可按重数排列使
\[
 \boxed{\quad
   -\kappa^{-1}\log\lambda_{\kappa,E,j}
      = E-\kappa^2 \rho_{E,j}+O_E(\kappa^4),\qquad
       \|P_\kappa^E-P_E\|=O_E(\kappa^2).
       \quad}                                                      \tag{31}
\]
证明记 \(A=A_\kappa,\ P=P_E,\ P'=P_\kappa^E,\ t=e^{-\kappa E}\)。由 (28) 对有限维空间逐基取上端，
\(\|(A-t)P\|=O_E(\kappa^3)\)。
谱簇外的 \(A\) 谱离 \(t\) 至少 \(c_E\kappa\)，包括零延拓的零方向，故
\(\|(I-P')P\|=O_E(\kappa^2)\)。同秩下两方向的主角相同，也可由 \(P P'P=I+O_E(\kappa^4)\) 在 \(P\) 像内可逆，直接得到投影估计。

用等距同构 \(J=P'P(PP'P)^{-1/2}\) 把整簇拉回 \(P\) 像。因 \(P'\) 与 \(A\) 对易，
\[
 \|P(A-t)P-P P'(A-t)P'P\|
       \le\|(I-P')P\|\,\|(A-t)P\|=O_E(\kappa^5).
\]
两端再夹 \((PP'P)^{-1/2}\) 只添 \(O_E(\kappa^7)\)。压缩 (28) 的四次项即得
\(J^*(A-t)J=\kappa^3 e^{-\kappa E}P R P+O_E(\kappa^5)\)。
有限维本征值按算子范数稳定，取对数并除以 \(-\kappa\) 即证。

(31) 只涉及原标量交换子势与精确欧氏热步。若只有 (12) 那一级误差，只可引用 (23) 的首项。所有推论也适用于全局 Ad 不变子空间，只需在该空间取每个谱簇。
## 5　连续态的曲率指数矩

取 \(B(x)=([x_i,x_j])_{i<j}\)，\(R=\langle x\rangle\)。对任意固定连续本征函数 \(f\)，存在 \(\epsilon>0\) 使
\[
 \int e^{2\epsilon(R^{3/2}+|B(x)|^2/R)}(1+|x|+Q(x))|f(x)|^2 dx<\infty .
                                                                    \tag{32}
\]
事实上 \(\|DB\|\le C|x|\)，\(|B|\le C|x|^2\)，故
\[
 |\nabla(|B|^2/R)|\le 2\|DB\||B|/R + |B|^2 |x|/R^3\le C|B|.
\]
将第 1 节的连续测试权换成
\(w_b=\exp(\epsilon\min(R^{3/2}+|B|^2/R,b))\)，能量的附加项至多
\(C\epsilon^2\int (R+Q)|w_b f|^2\)。
由 (17) 与 \(H\succeq Q\) 的平均有
\(H\succeq (3\sqrt2\gamma/8)|x|+Q/2\)。取 \(\epsilon\) 足够小后在一个固定球外吸收，再用单调收敛即可。由 \(2|B|\le R+|B|^2/R\)，(32) 也给
\(e^{c(|x|+|B|)}f\in L^2\)。若另读 \([x_i,B_{jk}]\)，则在给定 \(B\) 后有 \(|[x_i,B_{jk}]|\le C|x||B|\)，可用随 \(B\) 变化的条件指数半径。此处没有断言该三次多项式有固定的无条件指数半径。
