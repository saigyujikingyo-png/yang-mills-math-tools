# 三支慢谱的径向预解矩

取 [HERMITE](HERMITE.md) 的单位叉积 \(h\)，\(S=r^2=|Y|^2\)。以下 \(u\) 是归一、实的真本征波，\(e\) 是相应本征值，\(P\) 是目标谱投影，\(R=(h-e)^\dagger\) 在目标簇上为零。标量用旋转不变空间，自旋二用 [HERMITE §1](HERMITE.md) 的等变空间，\(P\) 在相应空间内秩一。对张量的任一等范数方向，径向预解的结果相同。定义
\[
 m=\langle u,Su\rangle,\quad r_4=\|Su\|^2,\quad
 p=\langle Su,R Su\rangle,\quad
 \Gamma=\langle R Su,(S-m)R Su\rangle.                               \tag{R1}
\]
最后一项即 \(\langle S R S R S\rangle-m\langle S R^2 S\rangle\)。\(0'\) 是次标量。其补空间含真空，\(R\) 有负谱。本页的余项取双侧范数界。

## 1　只用三列试探波的区间

有理开区间由 [radial.py](radial.py) 和 [check.py](check.py) 的基本复算给出。\(T\) 表自旋二的重数平均，\(E,T_2\) 是其立方分量。所有下表中的波均属于色单态。

| 方向 | \(e\) | \(m\) | \(p\) |
|---|---|---|---|
| \(0\) | (4.116719734879705,4.116719734879708) | (3.9014424755213,3.9014424755214) | (1.312322747375,1.312322747379) |
| \(T,E,T_2\) | (6.01449916070493,6.01449916070497) | (5.989313256531,5.989313256536) | (3.0004227044,3.0004227049) |
| \(0'\) | (6.386358222817852,6.386358222817854) | (6.5506440589517,6.5506440589520) | (4.8369147706,4.8369147710) |

| 方向 | \(r_4\) | \(\Gamma\) | \(\langle U\rangle,\ U=\sum_i|Y_i|^4\) |
|---|---|---|---|
| \(0\) | (18.348702,18.348709) | (1.1076714,1.1076718) | (8.813637,8.813642) |
| \(T\) | (41.623160,41.623259) | (4.380340,4.380357) | (21.76616,21.76623) |
| \(E\) | 同 \(T\) | 同 \(T\) | (25.13880,25.13890) |
| \(T_2\) | 同 \(T\) | 同 \(T\) | (19.51771,19.51780) |
| \(0'\) | (56.120014,56.120045) | (8.156606,8.156615) | (30.26595,30.26597) |

表中 \(U\) 一列再用 [第 73 轮的张量差](../small-numeric73/FOURTH.md)。
设 \(\lambda_E=3/5,\ \lambda_{T_2}=-2/5\)，其他行 \(\lambda=0\)。有
\[
 U_i:=\langle U\rangle_i=(3r_{4,i}-8e_i/3)/5+\lambda_i\Delta U,
 \qquad\Delta U=U_E-U_{T_2}.                                         \tag{R2}
\]
确实对单位向量 \(n\) 作球平均得
\(3\mathbb E|Yn|^4=(3r^4-4q(Y))/5\)，而一次齐次伸缩给
\(\langle q(Y)\rangle=2e/3\)。平均张量在空间旋转下不变，故同样可作球平均。
[EXTRA](EXTRA.md) 另有本轮的更窄独立区间。

## 2　真投影与加权误差

令 \(w,T,Z\) 是 [HERMITE §3](HERMITE.md) 中的三列波，后两列为预解辅助波。此处 \(T\) 不表示能级标签。\(\|w\|=1\)，
\[
 \mu=\langle w,hw\rangle,\quad \sigma=\|(h-\mu)w\|,\quad
 v=(1-P)w,\quad u_*=Pw,\quad k=\|v\|^2,\quad u=u_*/\sqrt{1-k}.
\]
引用 [第 72 轮 MOMENTS (17)](../small-numeric72/MOMENTS.md) 的谱计数与隔离。依上述三个主态的次序，其他同类型谱的上侧屏障 \(b_*\) 分别为 \(6.38,6.4,6.4\)，末态的下侧屏障为 4.12。取该文对应的本征值上端 \(e_+\)。算术核实 \(\mu\) 在屏障内，末态的 \(\mu-4.12>b_*-\mu\)，且该态上次证明的下端距 4.12 大于 \(b_*-e_+\)。令
\[
 L=h-\ell,\quad |\ell-\mu|<10^{-20},\quad
 \delta\ge|\ell-\mu|+\frac{\sigma^2}{b_*-\mu},\qquad
 a\ge \frac{\sigma}{b_*-\mu},\qquad g=b_*-e_+ .
\]
于是 \(|e-\ell|\le\delta,\ \|v\|\le a,\ \|hv\|\le\sigma+\mu a,\ \|R\|\le1/g\)。第一项由两侧 Temple 界，其余直接由谱定理。以下 \(L\) 是移位算子，不是盒边长。

由 [第 71 轮 SPECTRUM (17)](../small-valley71/SPECTRUM.md) 取 \(\gamma=\sqrt2\) 得 \(h\succeq3r/2\)。凡 \(\|z\|\le a_1,\ \|hz\|\le b_1\)，有
\[
 \|\sqrt{1+r^2}\,z\|\le X(a_1,b_1):=
 \frac{b_1+\sqrt{b_1^2+39a_1^2/4}}3 .                                \tag{R3}
\]
确实，取 \(R_0=\sqrt{1+r^2}\)，以 \(\sqrt{R_0}z\) 测试，用 \(R_0^2\le1+r R_0,\ |\nabla\sqrt{R_0}|\le1/2\)，得
\(\tfrac32\|R_0z\|^2\le b_1\|R_0 z\|+\tfrac{13}8 a_1^2\)。
各真波、慢预解作用于 Schwartz 波后的结果均属 Schwartz 空间，见 [REDUCE §2](../spatial-shape72/REDUCE.md)。径向权可先光滑化及截断。

记 \(X=X(a,\sigma+\mu a)\)，则 \(\|rv\|\le X,\ \|ru_*\|\le X(1,e_+)<5\)。由 \(Lv=Lw-(e-\ell)u_*\) 得
\[
 J=|\ell|X+\|rLw\|+5\delta\ \ge\ \|rhv\|,\qquad
 \|S v\|\le Y_*:=\frac{J+\sqrt{J^2+27aX/4}}3 .                        \tag{R4}
\]
末式以 \(r^{3/2}v\) 测试，得
\(\tfrac32\|S v\|^2\le J\|S v\|+\tfrac98 aX\)。此处及后续均不令权与谱投影交换。以下 \(a^2=\rho,\ 1-\rho=\zeta>0\)，对 \(U=T,Z\) 记
\[
 P_U=|\langle w,U\rangle|+a\|U\|\ \ge\ |\langle u_*,U\rangle|.
\]

## 3　两份预解残差

取 \(m_0,p_0\) 分别为 \(\langle w,Sw\rangle,\langle w,(S-m_0)T\rangle\) 向零截至 20 位小数，定义
\[
 B=S-m_0,\quad
 E=LT-Bw,\quad D=LZ-BT+p_0w,\quad \varepsilon=\|E\|,\quad f=\|D\|.
\]
由 \((1-k)(m-m_0)=\langle w,Bw\rangle-2\langle v,Bw\rangle+\langle v,Bv\rangle\)，
以及 \(|\langle v,Bw\rangle|\le |\langle Lw,T\rangle|+\delta P_T+a\varepsilon\)，得到
\[
 \begin{split}
 |m-m_0|&\le d_m:=
 \frac{|\langle w,Bw\rangle|+
 2(|\langle Lw,T\rangle|+\delta P_T+a\varepsilon)+X^2+|m_0|\rho}{\zeta},\\
 |r_4-\|S w\|^2|&\le
 \frac{2\|S w\|Y_*+Y_*^2+\|S w\|^2\rho}{\zeta}.
 \end{split}                                                       \tag{R5}
\]
设 \(A=h-e,\ V=RSu_*,\ \eta=T-V\)。精确等式为
\[
 A\eta=E+(\ell-e)T+Bv+(m-m_0)u_*.
\]
在补空间先去掉末项，得 \(\|A\eta\|\le l\)，
\(l=\varepsilon+\delta\|T\|+Y_*+|m_0|a\)，因为 \(A\eta\) 已在补空间内。取 \(j=l/g\)，
\[
 \|\eta\|\le d_\eta=j+P_T/\zeta,\qquad
 \|r\eta\|\le X_\eta=X(j,e_+ j+l)+5P_T/\zeta .                       \tag{R6}
\]
这里 \(P\eta=PT=u_*\langle u_*,T\rangle/(1-k)\)。代码在未加权的 \(\|A\eta\|\) 上直接取略宽的 \(l+d_m\)。

## 4　二次和三次回返的余项

不利用 \(A\) 的符号，先用
\[
 \begin{split}
 (1-k)p&=2\langle T,(S-m)u_*\rangle-\langle T,AT\rangle+
                    \langle\eta,A\eta\rangle,\\
 \langle v,BT\rangle&=\langle Lw,Z\rangle-(e-\ell)\langle u_*,Z\rangle+
                              p_0 k-\langle v,D\rangle .
 \end{split}
\]
于是
\[
 \begin{split}
 \bar p&=2\langle T,Bw\rangle-\langle T,LT\rangle-2\langle Lw,Z\rangle,\\
 |p-\bar p|&\le\frac{2(\delta P_Z+|p_0|\rho+af+d_mP_T)
                +\delta\|T\|^2+d_\eta(l+d_m)+|\bar p|\rho}{\zeta}.
 \end{split}                                                        \tag{R7}
\]
三次项有
\[
 (1-k)\Gamma=\langle T,BT\rangle-2\langle\eta,BT\rangle+
    \langle\eta,B\eta\rangle+(m_0-m)\|V\|^2 .
\]
令 \(c=\langle E,Z\rangle+p_0\langle w,T\rangle\)，则
\[
 \begin{split}
 \langle\eta,BT\rangle-c={}&-\langle\eta,D\rangle
 +(\ell-e)\langle T-\eta,Z\rangle+(m-m_0)\langle u_*,Z\rangle\\
 &+\langle v,BZ-p_0 T\rangle+p_0\langle\eta,v\rangle .
 \end{split}                                                        \tag{R8}
\]
证明只需代 \(BT=LZ+p_0 w-D\)，用 \(L\eta=A\eta+(e-\ell)\eta\) 及
\(\langle\eta,w\rangle=\langle T,w\rangle-\langle T-\eta,v\rangle\)。
所以令
\[
 c_* =d_\eta f+\delta(\|T\|+d_\eta)\|Z\|
       +d_m P_Z+a\|BZ-p_0T\|+|p_0|d_\eta a ,
\]
可取
\[
 \begin{split}
 \bar\Gamma&=\langle T,BT\rangle-2c,\\
 |\Gamma-\bar\Gamma|&\le
 \frac{2c_*+X_\eta^2+|m_0|d_\eta^2+
                     d_m(\|T\|+d_\eta)^2+|\bar\Gamma|\rho}{\zeta}.
 \end{split}                                                       \tag{R9}
\]
所有上界在有理运算中向上取整，开平方用
\((1+\lfloor\sqrt{10^{54}x}\rfloor)10^{-27}\)。中心项如无特别说明按完整有理数计算。[EXTRA](EXTRA.md) 对 (R8) 的 \(\langle v,BZ-p_0T\rangle\) 再作一次双侧估计，不改变等式。
