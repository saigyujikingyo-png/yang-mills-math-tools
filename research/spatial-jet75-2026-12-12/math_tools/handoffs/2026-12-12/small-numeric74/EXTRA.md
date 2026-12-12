# 辅助波缩小四次矩区间并控制有限盒混合项

沿用 [RADIAL](RADIAL.md) 的 \(w,T,Z,v,u_*,u,R,V,\eta\) 与误差记号。本页使用 [extra.py](extra.py) 和 [probes.txt](probes.txt)。全套有理数判别在 [check.py](check.py)。

## 1　要计算的真算子

写 \(\mathcal D=\sum_i (Y_i\cdot\nabla_i)^*(Y_i\cdot\nabla_i)\)，\(F=|\nabla Q_c|^2=S q(Y)+3\det(Y^\top Y)\)。对标量波和等变张量波的 \(\mathcal D\) 分别按 [第 73 轮 (V4)–(V5)](../small-numeric73/VIRIAL.md) 压缩，取
\[
 \mathcal L=\mathcal D_{\rm avg},\qquad
 \mathcal K=(\mathcal D_{T_2}-\mathcal D_E)/2,\qquad
 \mathcal U=U_E-U_{T_2}.
\]
后两者只对张量构造。这里以型压缩为算子，故有交叉配对。各立方方向用
\(\mathcal D_i=\mathcal L-2\lambda_i\mathcal K\)，\(\lambda_i\) 如 (R2)。记
\(o=\langle u,O u\rangle,\ t_O=\langle R S u,O u\rangle\)。全部在同一波的同一方向上配对。

在 [HERMITE](HERMITE.md) 的积分坐标上，\(S^2=\widehat s^2/16\)，
\(F=(\widehat s\,\widehat q+3\widehat d)/64\)。
\(\mathcal L,\mathcal K\) 两者先变回普通单项式，经
[isotropic.py](../small-numeric73/isotropic.py) 与
[signed.py](../small-numeric73/signed.py) 中的整数算子再变回 Hermite 系数，分母为 \(C=4\cdot3\cdot16\cdot945\)。这是 [第 73 轮 ALGEBRA](../small-numeric73/ALGEBRA.md) 的旋转投影，列伸缩导数与整体伸缩可交换。\(\mathcal U\) 使用 [quartic.py](../small-numeric73/quartic.py) 中同一整数作用。该表对原积分坐标上的四次乘子给 \(4C\) 倍，第 73 轮除以 \(4C(7/2)^2=49C\)，本轮 \(Z=2Y\) 故除以 \(4C\cdot 2^4=64C\)。

## 2　通用的配对费用

给定 \(y\) 及任一同类型试探波 \(x\)，取 \(\nu\) 为 \(\langle w,y\rangle\) 截至 20 位小数，令
\[
 E_y=y-\nu w-Lx,\quad \epsilon_y=\|E_y\|,\quad c_y=\langle Lw,x\rangle .
\]
直接展开得
\[
 \langle v,y\rangle=c_y+\nu k+\langle v,E_y\rangle-(e-\ell)\langle u_*,x\rangle .
                                                                    \tag{X1}
\]
在 (R8) 取 \(y=BZ-p_0 T\)，于 (R9) 把 \(c\) 换为 \(c+c_y\)，且将 \(a\|y\|\) 换成
\(|\nu|\rho+a\epsilon_y+\delta\|x\|\)。这给下面新的 \(\Gamma\) 区间。

在 \(y=Ow\) 时令 \(\bar o=\langle w,y\rangle-2c_y\)。由
\((1-k)o=\langle w,y\rangle-2\langle v,y\rangle+\langle v,Ov\rangle\)，得到
\[
 |o-\bar o|\le
 \frac{2a\epsilon_y+2\delta\|x\|+B_O+|\bar o-2\nu|\rho}{\zeta},
 \qquad B_O\ge|\langle v,Ov\rangle|.                                 \tag{X2}
\]
可取
\[
 \begin{array}{c|ccccc}
 O&S^2&\mathcal U&F&\mathcal L&\mathcal K\\ \hline
 B_O&Y_*^2&Y_*^2&4B_v/3&B_v&B_v/2
 \end{array}
 \qquad B_v=2XJ+9\rho.
\]
确实 \(0\le U\le S^2\)，且 \(0\le F\le(8/3)S Q_c\) 由 [RESPONSE (9)](../spatial-anisotropy73/RESPONSE.md)。任一 \(z\) 满足
\[
 H_*(z):=\|r\nabla z\|^2+2\langle z,S Q_c z\rangle
       =2\operatorname{Re}\langle r z,rhz\rangle+9\|z\|^2.
\]
因此对 \(O=F,\mathcal L,\mathcal K\)，有
\(-c_O H_*\preceq O\preceq c_O H_*\)，其中 \(c_O=4/3,1,1/2\)。
对 \(\mathcal K\)，利用 \(\mathcal D_{T_2},\mathcal D_E\) 两个正型各自不超过同一旋转不变型。由极化及对一个波作正数伸缩，有
\[
 |\langle z,O v\rangle|\le c_O\sqrt{H_*(z)H_*(v)}.
\]
特别 \(H_*(v)\le B_v\)。这里对差型 \(\mathcal K\) 保留了 \(1/2\) 的因子。

## 3　有限盒需要的非对角配对

令 \(e_+\) 如 (R3)。以 \(r^{5/2}v\) 测试 \(h\succeq3r/2\) 得
\[
 \begin{split}
 J_2&=|\ell|Y_*+\|S Lw\|+\delta\sqrt{r_{4,+}}\ge\|S hv\|,\\
 Y_3&=\big(J_2+\sqrt{J_2^2+75XY_*/4}\big)/3\ge\|r^3v\|.
 \end{split}
\]
这里 \(r_{4,+}\) 先用 (R5)，而 \(\int r^3 |v|^2\le XY_*\)。由 (R6) 前的 \(A\eta\) 恒等式得
\[
 \begin{split}
 J_\eta&=e_+X_\eta+\|rE\|+\delta\|rT\|+
                  Y_3+|m_0|X+5d_m\ge\|rh\eta\|,\\
 B_\eta&=2X_\eta J_\eta+9d_\eta^2\ge H_*(\eta).
 \end{split}
\]
对 \(O=F,\mathcal L,\mathcal K\) 继续用上述 \(y=Ow,x,\nu\)。把
\[
 (1-k)t_O=\langle T,y\rangle-\langle v,OT\rangle
             -\langle\eta,y\rangle+\langle\eta,Ov\rangle
\]
中的 \(y\) 在第三项写为 \(Lx+\nu w+E_y\)。由 \(L\eta=E+(\ell-e)(T-\eta)+Bv+(m-m_0)u_*\)，将所有一阶配对合并，得到
\[
 \begin{split}
 \bar t_O&=\langle T,y\rangle-\nu\langle T,w\rangle-\langle E,x\rangle,\\
 |t_O-\bar t_O|&\le \zeta^{-1}\Big(
 a\|OT+B x-\nu T\|+d_\eta(\epsilon_y+|\nu|a)\\
 &\hspace{3.5em}+(\delta(\|T\|+d_\eta)+d_m)\|x\|
              +c_O\sqrt{B_v B_\eta}+|\bar t_O|\rho\Big).
 \end{split}                                                        \tag{X3}
\]
计算前还核验了 \(\langle w,OT\rangle=\langle Ow,T\rangle\)。

## 4　严格区间

| 态 | \(r_4\) | \(\Gamma\) |
|---|---|---|
| \(0\) | (18.348705429404,18.348705429407) | (1.10767161628,1.10767161636) |
| \(T\) | (41.62320917930,41.62320917944) | (4.380348688,4.380348717) |
| \(0'\) | (56.120029612315,56.120029612319) | (8.15660977,8.15661031) |

| 态 | \(b=\langle F\rangle\) | \(\langle\mathcal L\rangle\) | \(t_F\) | \(t_{\mathcal L}\) |
|---|---|---|---|---|
| \(0\) | (15.098505896941,15.098505896943) | (11.092433915109,11.092433915111) | (11.4631524,11.4631544) | (−.24660277,−.24660250) |
| \(T\) | (30.05050300603,30.05050300608) | (13.84811248678,13.84811248683) | (28.369951,28.370014) | (−.824571,−.824562) |
| \(0'\) | (38.827123848299,38.827123848302) | (16.065700826081,16.065700826083) | (41.343938,41.343966) | (−1.673750,−1.673745) |

张量方向差为
\[
 \begin{split}
 5.62109420835&<\Delta U<5.62109420841,\\
 -1.100331814633&<\langle\mathcal K\rangle<-1.100331814619,\\
 .3969615&< t_{\mathcal K}<.3969628.
 \end{split}                                                       \tag{X4}
\]
所有区间均以输入整数独立复算，未将第 73 轮相应小数作为本页的先验。前述谱隔离和旋转压缩公式仍是证明输入。
