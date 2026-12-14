# 阈值积分在近似投影中的用法

本文保留 [HEAT](../physical-mean103/HEAT.md) 的同一空间假设和 [APPROX](../physical-mean103/APPROX.md) 的整数频集假设。两条推论都只用[英文稿](chowla.tex)第 1–3 节，不用第 4 节的单调核改进或第 5 节的系数归一化。

* 对 HEAT 的非负、实对称、正半定角差核，得到 \(S\le1600(\delta^2+p)\)。
* 对 APPROX 的任意非负 \(u\in L^2(\mathbb T)\)，得到 \(n\le (8300+300\int u)\|u-F\|_2^2\)。

第一条仍需原来的辅助圆、整数方向和谱极限，才能读成 Wilson 同盒热谱估计。没有推断跨盒传播或质量隙。

## 1　含常数项的阈值估计

底空间取概率测度，角差取概率圆。以下不带星的范数和内积对核变量及角差积分。上横线表示仅对角差取均值。对随尺度变化的两个核，定义
\[
 [V,T]=6\int_0^\infty\langle V_s,T_s\rangle\,ds/s.
\]
令 \(G\ge0\) 逐点非负，\(H=J+H_1\)，\(J\ge0\) 与角差无关，允许 \(H_1\) 取两种符号。设这些核都平方可积。记
\[
 S=\|G-\bar G\|_2^2,\qquad \delta=\|H_1\|_2,\qquad
 p\ge\langle\bar G,J\rangle .
\]
在角差上用英文稿的 \(Q=Q_s,\ \partial=s\partial_\theta\)，置
\[
 U=QG,\quad W=Q^2G,\quad L=Q^2H,\quad R=W+L_+,\quad
 Z=\partial W,\quad C=\partial L,\quad A=UZ/R,\quad X=[A,Z].
\]
分母为零时取零。于是 \([Z,Z]=S,\ [C,C]\le\delta^2,\ 0\le U/R\le2\)。
某个截面的 \(W\) 恒为零时，该截面 \(Z=0\)。其余截面 \(W>0\)，可直接用英文稿引理 2。该引理只用实值和逐点非负，无须每个角截面偶。

沿用 \(\epsilon=113/2304,\ \lambda=23/256,\ A_0<1.526,\ A_1<4.2\)。
对任意 \(\alpha>0\) 都有
\[
 \lambda S \le X-\tfrac34S+[\kappa Z,C]
       +3(1+\alpha) A_0p+(5+3\alpha+2/\alpha)A_1\delta^2 ,
 \qquad 0\le\kappa\le5/9. \tag{T}
\]
关键是阈值 \(t>0\) 上的两端估计。对 \(g=G-tH\) 应用引理 3 的负部平方，得到
\[
 6\iint_{\{W<tL\}} (Z-tC)^2
 \le \tfrac32\left(\|(tH-G)_+\|_2^2-
                    \|(t\bar H-\bar G)_+\|_2^2\right)
 \le 3tp+\tfrac32t^2\delta^2 .
\]
左侧双积分包含 \(ds/s\)。第一项用 \(t^2\|J+H_1\|_2^2\) 控制。第二项用 \(x_+^2\) 在 \(tJ\ge0\) 处的切线得下界
\(t^2\|J\|_2^2+2t\langle J,t\bar H_1-\bar G\rangle\)。因此混合项精确抵消。
对 \(Z=(Z-tC)+tC\) 用带参数的平方上界，再用英文稿式 (5) 的 \(\omega(t)\,dt\) 积分和引理 2，即得 (T)。
对 \(L^2\) 截面，固定尺度的双重平滑足够分部积分，负部的两端由 \(L^2\) 收敛取限。也可先对每个截面作 Fejér 逼近，用 Fatou 在严格子水平集上取限。

## 2　角差核的大根分离

采用 [HEAT §1](../physical-mean103/HEAT.md) 的实对称、逐点非负、正半定 Hilbert–Schmidt 核 \(G\)，角频率有限，\(\|G\|_{\rm op}\le\eta\)。阈值 \(B\ge2\)。下标 \(\ell,h\) 分别取 \(\gamma\le B,\gamma>B\) 的本征值，投影记 \(P_\ell,P_h\)。对 \(G^2-G\) 作谱分解，令
\[
 H_1=\Delta_\ell,\qquad
 J(x,y)=\sum_{\gamma_j>B}\gamma_j(\gamma_j-1)|h_j(x)|\,|h_j(y)|,
 \qquad p=\eta\sum_{\gamma_j>B}\gamma_j(\gamma_j-1).
\]
这里本征向量按 \(h_j(x)e^{im_j\theta}\) 选取，平方 \(G^2\) 指算子复合。
有 \(|\Delta_h|\le J,\ \langle\bar G,J\rangle\le p\)，并且
\[
 0\le U^2=Q^2(G^2)\le W+L\le R .
\]
由三角积分 \(2\langle A,UA\rangle\le\langle A,Z\rangle\)，其中 \(UA\) 指复合。具体地，以 \(U_{12}U_{23}U_{31}\) 乘三条有向边 \(Z/R\) 之和的平方，三个对角项各至多为 \(\langle A,Z\rangle\)，交叉项因交换两端时 \(Z/R\) 反号而为负。令
\[
 T=P_\ell Q^{-1}Z,\qquad Z_h=P_hZ,\qquad E=UT-Z=C-Z_h .
\]
\(Q^{-1}\) 在角频率 \(m\) 上乘 \(1+s^2m^2\)。谱正交给
\[
 [E,E]\le r^2:=\delta^2+p,\qquad [Z,Z_h]=[Z_h,Z_h]\le p .
\]
大根处用了 \(\gamma^2\le\eta\gamma(\gamma-1)\)。
由 \(U\) 正半定，对 \(2A-T\) 配方，得
\[
 2X\le[T,Z+E]-4[A,E]
      =\tfrac32[Z,Z+E]-4[A,E].
\]
末步在每个非零角频率、每个低根上分别积 \(r'(1+r'^2)^{-3}\) 和 \(r'(1+r'^2)^{-4}\)，\(r'=s|m|\)，两个积分之比为 \(3/2\)。高根处 \(Z+E=0\)。于是
\[
 X-\tfrac34 S\le[\tfrac34Z-2A,E]\le\tfrac{13}4\sqrt S\, r .
\]

反设 \(S>1600r^2\)，则 \(X/S<5/6\)。取 \(a=3/4+5/18=37/36\)，用 \([A,A]\le 2X\) 得
\[
 [aZ-2A,aZ-2A]\le a^2 S+(8-4a)X<(21/10)^2 S .
\]
将 \([\kappa Z,C]\) 减去中心 \(5/18\) 后用 \(C=E+Z_h\)，有
\[
 X-\tfrac34S+[\kappa Z,C]
 \le [aZ-2A,E]+[(\kappa-5/18)Z,C]+\tfrac5{18}[Z,Z_h]
 \le (\tfrac{21}{10}+\tfrac5{18})\sqrt S\,r+\tfrac5{18}p .
\]
将此式代入 \(\alpha=1\) 的 (T)，右端除以 \(S\) 后至多为
\[
 \frac{21/10+5/18}{40}+\frac{42+5/18}{1600}<\frac{23}{256} ,
\]
矛盾。故 \(S\le1600(\delta^2+p)\)。在 [HEAT §4](../physical-mean103/HEAT.md) 原有全部极限假设下，式 (7)、(11) 的两个系数相应可取 \(1600,3200\)。此处没有复核那些极限是否在别的体系成立。

## 3　非负近似的平方误差

固定等系数 \(F\)，令 \(u\ge0,\ \mu=\int u,\ b=u-F,\ \rho=\|b\|_2\)。可先反射平均使 \(u\) 为偶，误差只会缩小。底空间取一点，\(P f=F*f\)，令
\[
 G=u,\qquad H_1=(2P-I)b+2P(|b|),\qquad J=3\rho^2.
\]
由于 \(P\) 是正交投影，\(\delta\le3\rho,\ p=3\mu\rho^2\)。
同 [APPROX §1](../physical-mean103/APPROX.md)，
\(u*u+2u*|b|-u\le H\)，因为二次项 \(b*b+2b*|b|\le3\rho^2\)。
三角式中用 \(|Qb|\le Q|b|\) 和两项平方和，得到
\[
 2\langle A,QP A\rangle
 \le\int U(Z/R)^2[U*U+2U*(Q|b|)]\le \langle A,Z\rangle .
\]
这里 \(QP\) 正半定，即使 \(\widehat u\) 有负值也成立。

取 \(T=PQ^{-1}Z,\ E=QP T-Z=(P-I)Z\)，则
\([Z,E]=-[E,E]\)，且 \([E,E]\le\rho^2\)。
同样配方并逐频率积分，得
\[
 X\le\tfrac34(S-[E,E])-2[A,E]
   =\tfrac34 S+\tfrac54[E,E]+2[Z-A,E]
   \le\tfrac34 S+\tfrac54\rho^2+2\sqrt S\rho ,
\]
末步因 \(|Z-A|\le |Z|\)。在 (T) 中取 \(\alpha=1/2\)，用
\([\kappa Z,C]\le(5/3)\sqrt S\rho\)，得到
\[
 \lambda S\le \tfrac{11}3\sqrt S\rho+
   \left(\tfrac{7963}{20}+\tfrac{20601}{1000}\mu\right)\rho^2 .
\]
写 \(x=\sqrt S/\rho\)，\(\rho>0\) 因 \(F\) 非恒且均值零。
于是 \(\sqrt n/\rho\le x+1\)。检查二次式
\[
 8299-2x-x^2+\frac{300000}{20601}
       \left(\lambda x^2-\tfrac{11}3x-\tfrac{7963}{20}\right)>0
\]
的首项系数为正且判别式为负，得
\[
             n\le(8300+300\mu)\rho^2 .
\]
特别地，取 \(u=F_+\) 即得
\(n\le(8300+300\|F_-\|_1)\|F_-\|_2^2\)。常数的有理数核算见 [check.py](check.py)。
