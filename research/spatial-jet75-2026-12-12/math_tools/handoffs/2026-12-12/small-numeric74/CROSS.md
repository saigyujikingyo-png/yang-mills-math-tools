# 同格四阶真隙、共同系数与跨态比值

取基本 \(SU(2)\) 的原 Wilson 立方空间格，三条周期均为 \(L\ge4\)，裸参数 \(\beta\)，
\(\alpha=(4/\beta)^{1/3}\)，\(\kappa=\alpha/(2^{2/3}L)\)。
在中心中性扇区，记 \(\delta_i=\log(\lambda_0/\lambda_i)\) 为真实一步能隙。
\(i=E,T_2\) 是首个五维簇的两个立方表示，\(T\) 用
\(\delta_T=(2\delta_E+3\delta_{T_2})/5\)。\(s=0'\) 是其上方的首个新标量。
下文 \(\Delta z_i=z_i-z_0\)。谱序由 [MOMENTS](../small-numeric72/MOMENTS.md)、
[CUBE](../spatial-anisotropy73/CUBE.md) 和 [71 轮中性谱收敛](../spatial-well71/SPECTRUM.md)。
四阶可先逐一固定 \(L\) 提取，也可沿 \(L=\beta^{o(1)}\) 使用下列余项。

## 1　完整的有限盒式

以 [RADIAL (R1)–(R2)](RADIAL.md)、[EXTRA](EXTRA.md) 的单位叉积量定义
\[
 \begin{split}
 \mathcal A_i&=\tfrac{15}4-\tfrac12\langle\mathcal L\rangle_i+
                                      \rho_i\langle\mathcal K\rangle_T,\\
 M_i&=-\tfrac12 t_{\mathcal L,i}+\rho_i t_{\mathcal K,T}
                                     -\tfrac16 t_{F,i}-\tfrac16 U_i,\\
 N_i&=M_i+4e_i/9 .
 \end{split}                                                       \tag{C1}
\]
在 (C1) 中 \(\rho_i=3/5,-2/5,0\) 分别取 (R2) 的 \(E,T_2\) 和其他行的方向权。
由 [BLOCK (1125)–(1126)](../small-shape73/BLOCK.md) 和 [KINETIC (1116)](../small-shape73/KINETIC.md)，
\[
 \boxed{\begin{aligned}
 L\delta_i&=d_{1i}\alpha+d_{2i}(L)\alpha^2+d_{3i}(L)\alpha^3+
               d_{4i}(L)\alpha^4+O_i((1+L)^C\alpha^5),\\
 d_{1i}&=\Delta e_i,\qquad d_{2i}(L)=-2d_L\Delta m_i,\\
 d_{3i}(L)&=-4d_L^2\Delta p_i+\frac{\Delta(\mathcal A-b/6)_i}{4L^2},\\
 d_{4i}(L)&=G_L\Delta e_i+J_i(L),\\
 J_i(L)&= B_L\Delta r_{4,i}+(2A_L-B_L)\Delta U_i-8d_L^3\Delta\Gamma_i+
                               \frac{d_L}{L^2}\Delta N_i .
 \end{aligned}}                                                    \tag{C2}
\]
每个标量簇均为单重，其投影可取实。张量的真实投影由立方对称精确分块，每个等型各出现一次，见 [CUBE §1](../spatial-anisotropy73/CUBE.md)。因此所有相关的微扰矩阵均在各等型上是标量。末态 \(s\) 的预解不必非负。用完整谱投影和 (1126) 可保留同一五阶余项。

格系数的约定如下。令 \(f(p)=\omega(\sum_i(2-2\cos p_i))\)，
\(\omega(r)=2\operatorname{arsinh}(\sqrt r/2)\)，格动量间距为 \(2\pi/L\)。
\[
 d_L=-\frac1{2L}\sum_{p\ne0}\partial_1^2 f(p),\quad
 A_L=\frac1{24L^3}\sum_{p\ne0}\partial_1^4 f(p),\quad
 B_L=\frac1{4L^3}\sum_{p\ne0}\partial_1^2\partial_2^2 f(p),\quad
 G_L=\frac1{12L^3}\sum_p(2 f_K+f_Q)(p).                               \tag{C3}
\]
首项即 \(D_L/L\)。末项使用 [SYMBOL (Q1)–(Q3) 和 §4](../small-coulomb74/SYMBOL.md)，
以 \(f_K(0)=1/2,\ f_Q(0)=0\) 算入原点。此书写用径向基
\(|x|^4,U(x),Q(x)\)，不应直接代入对称伴随迹基的 \(Q\) 系数，换基见 [MATCH 末节](../small-shape74/MATCH.md)。
由 (Q3)，快四次磁势除体积后恰为
\(16 B_L |x|^4+32(A_L-B_L/2)U(x)+Q(x)L^{-3}\sum_p f_Q\)。

### 归一与混合项

\(x=2^{-1/3}Y,\ H=2^{2/3}h,\ Q(x)=2^{2/3}Q_c,\ R_H=2^{-2/3}R\)。
\(V_2=D_L W\)，且 \(W=-8|x|^2=-2^{7/3}S\)。于是
\[
 \langle W R_H W R_H W\rangle-
           \langle W\rangle\langle W R_H^2 W\rangle=-2^{17/3}\Gamma .
                                                                    \tag{C4}
\]
反对易项因 \(P W P\) 在各簇上是标量而化成第二项。乘回
\(L\kappa^4/\alpha^4=2^{-8/3}L^{-3}\) 得 (C2) 的 \(-8d_L^3\Delta\Gamma_i\)。
同样，四次坐标乘子另带 \(2^{-4/3}\)。动能和 \(Q(x)\) 压缩后分别为 \(2^{2/3}\cdot2e/3,2^{2/3}e/3\)，故只留下 (C3) 的 \(G_L\)。

再核有限格的混合回返。第三阶中的共同常数与真空相减或经 \(R_H\) 即消失。去常数后
\(D_3=\mathcal A^{\rm op}-F/6\)，其中 \(\mathcal A^{\rm op}\) 的期望由 [第 73 轮 (V1)–(V3)](../small-numeric73/VIRIAL.md) 给出。为取非对角配对，必须保留对易子。写
\(b_i^{\rm vec}=|Y_i|^2Y_i,\ B_{\rm vec}=b^{\rm vec}\cdot\nabla+\operatorname{div}b^{\rm vec}/2\)，则在 Schwartz 核上
\[
 \mathcal A^{\rm op}=\tfrac{15}4-\tfrac12\mathcal D+
                                      \tfrac16[h,B_{\rm vec}].
\]
这是对 (V2) 极化。由于 \((h-e)RSu=(S-m)u\)，实波上有
\[
 \langle RSu,[h,B_{\rm vec}]u\rangle
   =\langle(S-m)u,B_{\rm vec}u\rangle
   =-\tfrac12\langle b^{\rm vec}\cdot\nabla S\rangle=-U_i .
\]
所以 \(M_i=\langle RSu,D_3u\rangle\) 精确为 (C1)。在 (1125) 的两个负混合项中，
\(2\cdot2^{7/3}\cdot2^{-2/3}\cdot2^{-8/3}=1\)，给 \(d_L M_i/L^2\)。
最后 \(-\nabla Q\cdot\nabla V_2/12=(16/3)D_L Q\)，给 \(4 d_L e_i/(9L^2)\)。至此所有有限格四阶项均已计入。前两次慢回返及三阶系数也与 [CUBE (14)](../spatial-anisotropy73/CUBE.md) 相同。

## 2　大盒有限部分

由 [第 73 轮 FINITE (20)–(23)](../spatial-anisotropy73/FINITE.md)、
[第 72 轮 CERTIFICATE](../small-shape72/CERTIFICATE.md) 与 [本轮 FINITE (Q9)](../small-coulomb74/FINITE.md)，
\[
 \begin{array}{rl}
 \bar d=\lim d_L&\in(.1505233062938386,.1505233062938387),\\
 2A=\lim 2A_L&\in(-.0014488846952871,-.0014488846952870),\\
 2B=\lim 2B_L&\in(.0127900860560560,.0127900860560561),\\
 G=\lim(G_L-\frac{11}{36\pi^2}\log L)
  &=(2A_K+c_Q)/12\in(.60251969534691,.60251969534917)/12 .
 \end{array}
\]
定义 \(C_i=\lim_{L\to\infty}(d_{4i}(L)-11\Delta e_i\log L/(36\pi^2))\)，则
\[
 C_i=G\Delta e_i+B\Delta r_{4,i}+(2A-B)\Delta U_i-8\bar d^3\Delta\Gamma_i .
                                                                    \tag{C5}
\]
将 [EXTRA §4](EXTRA.md) 与 [RADIAL §1](RADIAL.md) 的区间代入，[tables.py](tables.py) 得以下有理开区间。每处先用原表端点算完，再按列向外取整。

| \(i\) | \(\Delta r_4\) | \(\Delta U\) | \(\Delta\Gamma\) | \(\Delta N\) |
|---|---|---|---|---|
| \(T\) | (23.274503749,23.274503751) | (12.952553222,12.952553223) | (3.272677071,3.272677101) | (−3.844132000,−3.844116531) |
| \(E\) | 同 \(T\) | (16.325209747,16.325209748) | 同 \(T\) | (−4.168064521,−4.168048272) |
| \(T_2\) | 同 \(T\) | (10.704115539,10.704115540) | 同 \(T\) | (−3.628177506,−3.628161517) |
| \(s\) | (37.771324182,37.771324183) | (21.452320649,21.452320650) | (7.048938153,7.048938694) | (−6.833223044,−6.833215408) |

| \(i\) | \(B\Delta r_4\) | \((2A-B)\Delta U\) | \(-8\bar d^3\Delta\Gamma\) | \(G\Delta e\) |
|---|---|---|---|---|
| \(T\) | (.1488414529,.1488414530) | (−.1015988914,−.1015988913) | (−.0892903227,−.0892903218) | (.0952874567,.0952874568) |
| \(E\) | 同 \(T\) | (−.1280537654,−.1280537653) | 同 \(T\) | 同 \(T\) |
| \(T_2\) | 同 \(T\) | (−.0839623087,−.0839623086) | 同 \(T\) | 同 \(T\) |
| \(s\) | (.2415492433,.2415492434) | (−.1682704527,−.1682704526) | (−.1923202293,−.1923202144) | (.1139584908,.1139584909) |

| \(i\) | \(d_1\) | \(\lim d_2\) | \(\lim d_3\) | \(C_i\) |
|---|---|---|---|---|
| \(T\) | (1.8977794258,1.8977794259) | (−.6285464262,−.6285464261) | (−.1529909174,−.1529909172) | (.0532396957,.0532396966) |
| \(E\) | 同 \(T\) | 同 \(T\) | 同 \(T\) | (.0267848217,.0267848226) |
| \(T_2\) | 同 \(T\) | 同 \(T\) | 同 \(T\) | (.0708762784,.0708762793) |
| \(s\) | (2.2696384879,2.2696384880) | (−.7975331628,−.7975331627) | (−.3194304724,−.3194304723) | (−.0050829477,−.0050829329) |

\(s\) 的有限部分严格为负。原第四阶还包含正的对数项，且不同 \(L\) 的低阶修正可以大于四阶本身。在联合限序直接作相减时，必须使用 (C2) 的真 \(d_2(L), d_3(L)\) 及真 \(\Delta e\)，不能先给这些量取格极限或截短小数。

## 3　精确消去共同标量

取 \(i=T,E,T_2\)，令
\[
 a_i=d_{2i}/d_{1i},\qquad b_i'=d_{3i}/d_{1i},\qquad c_i=J_i/d_{1i}.
\]
同格、同裸耦合的真隙之比满足
\[
 \begin{split}
 \frac{\delta_i/\delta_s}{\Delta e_i/\Delta e_s}
 &=1+r_1\alpha+r_2\alpha^2+r_3\alpha^3+O((1+L)^C\alpha^4),\\
 r_1&=a_i-a_s,\qquad
 r_2=b_i'-b_s'-a_s r_1,\qquad
 r_3=c_i-c_s-a_s r_2-b_s' r_1 .
 \end{split}                                                       \tag{C6}
\]
这是直接乘回分母。\(G_L\) 在每一个有限格都消失，故整条推论不需要 \(f_K,f_Q\) 的具体数值。也可把 (C1) 的 \(4e/9\) 在这一步一并消去。
在大盒极限，
\[
 .0201911657<r_1(\infty)<.0201911658,\qquad
 .0672199479<r_2(\infty)<.0672199480 .
\]
| \(i\) | \(\lim(c_i-c_s)\) | \(r_3(\infty)\) |
|---|---|---|
| \(T\) | (.0302932136,.0302932206) | (.0567554945,.0567555016) |
| \(E\) | (.0163533038,.0163533108) | (.0428155847,.0428155918) |
| \(T_2\) | (.0395864868,.0395864938) | (.0660487677,.0660487748) |

若无精确低阶扣项，可用同一空间格的四份原 Wilson 耦合。令 \(Z_i(b)=\delta_i(L,b)/\delta_s(L,b)\)。有
\[
 \frac{4Z_i(\beta)-48Z_i(8\beta)+108Z_i(27\beta)-64 Z_i(64\beta)}
             {\alpha^3 Z_i(\beta)}
      = r_3(L)+O((1+L)^C\alpha).                                    \tag{C7}
\]
权 \(w=(4,-48,108,-64)\) 满足
\(\sum_{j=1}^4 w_j j^{-k}=\mathbf1_{k=3}\) 对 \(0\le k\le3\)，且
\(Z_i(\beta)=\Delta e_i/\Delta e_s+O((1+L)^C\alpha)\) 保持远离零。
另可用同一权求绝对四阶
\[
 \frac{L}{\alpha^4}\sum_{j=1}^4 j w_j\,\delta_i(L,j^3\beta)
     =d_{4i}(L)+O((1+L)^C\alpha).                                     \tag{C8}
\]
[原环读数](SOURCE.md) 说明所有这些真隙如何换成两份相邻时距的真空相关。

## 4　三个有限盒的复核

[lattice.py](lattice.py) 直接对 \(L=4,6,8\) 的动量坐标 \(\ell=2-2\cos p\) 作离散求和。去重后取值分别是 \((0,2,4),(0,1,3,4),(0,2-\sqrt2,2,2+\sqrt2,4)\)，首尾权 1，其余权 2。以 \(a,b\) 表示前两轴 \(\ell\)，记 \(s=a(1-a/4),t=b(1-b/4), c=1-a/2,d=1-b/2\)。链式法则给
\[
 \begin{split}
 \partial_1^2 f&=2c\,\omega'+4s\,\omega'',\\
 \partial_1^4 f&=-2c\,\omega'+(12c^2-16s)\omega''+
                              48sc\,\omega'''+16s^2\,\omega^{(4)},\\
 \partial_1^2\partial_2^2 f&=4cd\,\omega''+8(sd+tc)\omega'''+
                                         16st\,\omega^{(4)} .
 \end{split}
\]
将上述及 (Q1)–(Q3) 代 (C3)，根号取至 \(10^{-33}\) 的上下有理界。下表的 \(d_4\) 包含共同项和有限盒混合项。

| \(L\) | \(d_{4E}\) | \(d_{4T_2}\) | \(d_{4s}\) | \(r_{3,E}\) |
|---|---|---|---|---|
| 4 | (.07227221,.07227232) | (.14856958,.14856969) | (.09026503,.09026509) | (.00892277,.00892286) |
| 6 | (.12544143,.12544150) | (.18058155,.18058162) | (.13179481,.13179486) | (.02778459,.02778465) |
| 8 | (.14686528,.14686533) | (.19636702,.19636707) | (.14867251,.14867255) | (.03484463,.03484467) |

这些小盒可单独用 (C7)–(C8) 在固定 \(L\) 取极限。它们不提供任意裸参数的误差条，也不涉及固定物理边长的连续极限。
