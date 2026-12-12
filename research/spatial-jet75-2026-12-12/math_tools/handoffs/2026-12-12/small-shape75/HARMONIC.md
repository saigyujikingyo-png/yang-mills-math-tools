# 忠实 Wilson 动作中的纯调和四次差

在 \(SU(l)\) 取 \(l\ge4\)，\(F\) 为基本表示，\(d=l^2-1\)。用
\[
  Q=-\operatorname{Tr}_F X^2,\qquad P=\operatorname{Tr}_F X^4,\qquad
  |X|^2=Q/l,\qquad
  \mathcal H(X)=P/l-\alpha |X|^4,\qquad
  \alpha=\frac{2l^2-3}{l^2+1}.
                                                                    \tag{1217}
\]
本页 \(P,Q\) 是一个李代数元的迹多项式。它们与慢三元组的投影和总势无关。

## 1　真实表示的配平

令
\[
 \rho_0=F\oplus 2\Lambda^2F,\qquad \rho_1=aF\oplus b'\operatorname{Ad},
 \qquad
  y=\frac{2(l-2)}{2l-3},\qquad
  \frac{2l b'}{a+2l b'}=y\,\frac{(l-3)(l+1)}{l^2+1}.
                                                                    \tag{1218}
\]
右端是严格介于零和一之间的有理数 \(p/q\)，可取
\(a=2l(q-p), b'=p\)，再除共同因子。同一个表示内的倍数表示直和，\(b'\) 与共同耦合 \(b\) 区分。两表示都含基本表示，故忠实。各自以 [LOCAL §1](LOCAL.md) 的 \(m_\rho\) 归一二次项。

对 \(X\) 的本征值 \({\rm i}t_j\)，有 \(\sum_j t_j=0\)。按 \(t_i+t_j\) 和 \(t_i-t_j\) 求和得各表示的 \(-\operatorname{Tr}X^2,\operatorname{Tr}X^4\) 分别为
\[
 \begin{array}{c|cc}
 & \text{二次}&\text{四次}\\ \hline
 F& Q&P\\
 \Lambda^2 F &(l-2)Q&(l-8)P+3Q^2\\
 \operatorname{Ad}&2l Q&2lP+6Q^2 .
 \end{array}
\]
令 \(W_\rho=\operatorname{Tr}_\rho X^4/(m_\rho\dim\rho)\)，则
\(W_F=P/l\)，
\(W_{\Lambda^2 F}-W_F=(-6P/l+3l|X|^4)/(l-2)\)，
\(W_{\rm Ad}-W_F=3|X|^4\)。
在直和下，相对基本表示的这两种差分别取权 \(y\) 和 (1218) 右端。因
\((l-2\alpha)/(l-2)=(l-3)(l+1)/(l^2+1)\)，得到
\[
  s_1(\exp X)-s_0(\exp X)
    =-\frac{W_{\rho_1}-W_{\rho_0}}{24}+O(|X|^6)
    =-\frac{\mathcal H(X)}{2(2l-3)}+O(|X|^6).
                                                                    \tag{1219}
\]
例如 \(l=4\) 可取 \(a=26,b'=1\)，对应
\(m_{\rho_0}=5/4,\ m_{\rho_1}=8/7\)。
这给两种完全明确的原格忠实 Wilson 动作。

## 2　调和性及首次慢算子

对相同度量的标准 Gaussian \(G\)，以 \(A=-{\rm i}G\) 表无迹 Hermitian 矩阵，有
\(\mathbb E A_{ij}A_{ks}=l\delta_{is}\delta_{jk}-\delta_{ij}\delta_{ks}\)。等价地对固定复矩阵 \(B\)，
\(\mathbb E A B A=l\,\operatorname{Tr}(B)I-B\)。
故 \(\mathbb E A^2=dI\)。在四次迹中两种相邻配对各给 \(d^2\) 的归一迹，交叉配对给 \(-d\)。于是
\[
   \mathbb E P(G)/l=d(2l^2-3),\qquad
   \mathbb E|G|^4=d(l^2+1),\qquad
                 \Delta\mathcal H=0 .
\]
最后一步由 \(\mathbb E\mathcal H(G)=0\) 和 [ORDER (1188)](ORDER.md) 得到，因为其 Laplace 为不变二次型。\(\mathcal H\) 非零可看本征值 \(t=(1,-1,0,\ldots,0)\)，此时 \(P/l\) 与 \(|X|^4\) 的比为 \(l/2>\alpha\)。

在 [BLOCK (1201)–(1203)](BLOCK.md) 中，\(n=2,\ r_2=2,\ N=5,\ h^2 b^{-1}/V=h^5\)。第一份可能的非标量差为
\[
 \boxed{\quad
       \mathcal A_b= -\frac{h^5}{2(2l-3)}
         \left(\sum_{i<j}\mathcal H([x_i,x_j])
                    +\sum_i\mathcal H(-{\rm i}\nabla_{x_i})\right) .
 \quad}                                                             \tag{1220}
\]
真实谱上的误差是 \(O_E(\operatorname{poly}(L)h^6)\)。矩形有限盒的方差在此阶全部消去。这个例子不能靠微调二次项的 \(m_\rho\) 产生或消除。

## 3　对不变慢试态的非零检验

事实上 (1220) 右侧的括号在颜色不变 Schwartz 空间上并非常数。若 \(G,H\) 是独立标准 Gaussian，则
\[
  \boxed{\quad
   \mathbb E\mathcal H([G,H])
       =\frac{2l^4(l^2-1)(l^2-4)(l^2-9)}{l^2+1}>0 .
  \quad}                                                             \tag{1221}
\]
给定 \(G\) 并对角化它，\(Z=-{\rm i}[G,H]\) 为零对角 Hermitian 矩阵，其严格上三角元独立、复圆对称、方差 \(M_{ij}=l(t_i-t_j)^2\)。写 \(s_i=\sum_j M_{ij}=l(lt_i^2+Q)\)。作两种相邻 Wick 配对和一个交叉配对，后者因零对角消失，得到
\[
 \begin{split}
 \mathbb E(\operatorname{Tr}Z^4\mid G)&=2\sum_i s_i^2,\\
 \mathbb E((\operatorname{Tr}Z^2)^2\mid G)&=
                          (\sum_i s_i)^2+2\sum_{ij}M_{ij}^2 .
 \end{split}
\]
第二式也可直接用每个独立复坐标模方的指数分布。代入
\(\sum_{ij}M_{ij}^2=l^2(2lP+6Q^2)\)，再对 \(G\) 平均，分别得到
\(\mathbb E \operatorname{Tr}Z^4/l=10l^6d\) 与
\(\mathbb E(\operatorname{Tr}Z^2/l)^2=4l^4d(l^2+6)\)，即 (1221)。

取归一实慢试态 \(v_\sigma\)，使 \(|v_\sigma|^2 dx\) 为各轴独立的 \(N(0,\sigma^2 I_d)\)。它同时共轭不变，动量律也各自各向同性。电四次期望为零，三张磁面各给 \(\sigma^8\) 乘 (1221)，故括号的期望严格随 \(\sigma\) 变化。

这是对慢算子和符号的检验。它没有把非零试态期望替代真实本征态的对角矩阵元。对特定的重谱或真空扣除后的某条隙，(1220) 必须依 (1203) 压缩，若该压缩的有序差为零，此精度只给更小的上端。
