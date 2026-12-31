# 同盒双切核查与只用两张 Gram 矩阵的检验

2026-12-31。核对 [Window](Window.md) 与 [Kernel](Kernel.md) 的版本分别为 SHA-256 前十二位 `78dea95b51b6`、`f0dd931d19d7`。沿用原式号与原限序。**在列明的输入下，未见两稿的主不等式或选列存在性有缺口。** 下列 (A)、(B) 在每张格成立。

## 1　任意列空间的两种读数可互控

写 \(P=P_U,\ T=(PBP)|_U\)，\(M=\operatorname{Tr}[(I-P)B]\)。记 \(s_i,t_i\) 为 \(B,T\) 的降序谱，不足补零。令 \(f(s)=s^2/(1+s)\)，有
\[
 \boxed{\quad \mathcal R\le\mathcal C_U\le
 C'_U:=H-2\operatorname{tr} f(T)\le\mathcal R+2M\le5\mathcal C_U,
 \qquad \mathcal C_U\le\mathcal L_U\le30\mathcal C_U.\quad} \tag{A}
\]
只需 \(G_0,G_1\) 和线性求解，因为
\(\operatorname{tr} f(T)=\operatorname{tr}(G_0^{-1}G_1)-\operatorname{tr}[(G_0+G_1)^{-1}G_1]\)。
由 \((B^2)_U-T^2\ge0\) 得 \(\mathcal C_U\le C'_U\)。由 \(t_i\le s_i\)、\(0\le f'\le1\) 得 \(C'_U-\mathcal R\le2M\)。

令 \(r(s)=s(s-1)^2/(1+s),\ S=\sum r(s_i)=2\mathcal R-a\)。在 (7) 中把 \((I+B)^{1/2}\) 的下界取为 1，取 \(B\) 的正交归一本征基 \(e_i\)，令 \(d_i=\|(I-P)e_i\|^2\)，得
\[
 2\mathcal C_U\ge a+ S+4\sum_i d_i\frac{s_i^2}{(1+s_i)^2}\ge a+M,
 \qquad r(s)+\frac{4s^2}{(1+s)^2}-s=\frac{s^2(s-1)^2}{(1+s)^2}.
\]
故 \(U\subset\operatorname{ran}Q\) 时 \(D_H+\tau\le3\mathcal C_U\)。这一步不需要 T9。

为证 (A) 末式，令 \(k=\#\{s_i\ge1/2\}\)。由
\[
 H-k=2a+\sum_{s<1/2}s(2-s)-\sum_{s\ge1/2}(s-1)^2
\]
和低、高两侧逐项的 \(9r,3r\) 上界，知 \(|N-H|\le|H-k|\le2a+9S\)。因 \(s_{N+1}^2\le H/(N+1)<1\)，
\(\sum_{i>N}s_i\le6\sum_{s<1/2}r(s)+(k-N)_+\le6S\)。
这里 \((k-N)_+\le2(k-H)_+\le6\sum_{s\ge1/2}r(s)\)。由 \(n_*\le N\) 及 \(\sum_{i\le N}(s_i-t_i)\le M\)，
\(\mathcal L_U\le (N-H)/2+3(a+6S+M)/2\le30\mathcal C_U\)。
故 (A) 包括空表、秩不足及半整数取整。

## 2　积分检验同样能去掉 \(G_2\)

按 (10)、(15) 的 \(m,b,l\)，令 \(Y_l(t)=\int\det(G_0+tG_1)\,d\mathbf x\)，\(L(t)=Y_l'(t)/Y_l(t)\)。则
\[
 \boxed{\quad D_H\le H-2L(0)+2L(1)\le C(D_H+\tau).\quad} \tag{B}
\]
只用同一非负系数多项式。取 \(l\) 个可选谱根的子集 \(I\)，权正比 \(\prod_{i\in I}s_i^{2m}(1+t s_i)\)。由 (15) 的展开，
\(L(t)=\mathbb E_t\sum_{i\in I}s_i/(1+t s_i)\)。
令 \(g(s)=s/(1+s)\)。\(\mathbb E_t\sum_I g(s_i)\) 随 \(t\in[0,1]\) 非减。事实上导数为该和与 \(\sum_I h_t(s_i)\) 的协方差，\(h_t(s)=s/(1+ts)\)。指标协方差矩阵 \(V\) 行和为零，且 \(V_{ij}\le0\) 于 \(i\ne j\)，后者由删去 \(i,j\) 后余权的初等对称式 \(e_{l-1}^2\ge e_{l-2}e_l\) 给出。逐单项式比较时，若有 \(2j\) 个一次因子，左右系数为 \(\binom{2j}{j}\)、\(\binom{2j}{j-1}\)。故导数为 \(-\sum_{i<j}V_{ij}(g_i-g_j)(h_{t,i}-h_{t,j})\ge0\)。先截有限谱再取限，\(l=0\) 直接成立。

因此 (B) 中项介于 \(\mathcal R+2\mathbb E_0\sum_{i\notin I} f(s_i)\) 与 \(\mathcal R+2\mathbb E_0\sum_{i\notin I}s_i\) 之间，漏项含全部 \(Q_i=0\)。后者的漏和恰为 (15) 下的 \(\mathbb E M\)。当 \(s<3/4\) 或 \(s>4\) 时总和由 \(R_H\) 控制，中间段用 \(4\mathbb E_0|A\setminus I|+\tau\)。若 \(l=\operatorname{rank}B_Q\)，所有可选根都在表内。否则原交换论证中 \(w\ge u+b-C\Delta\)，故 \(u>2C\Delta\) 时 \(uw\ge u(1+b)/2\)，无可选弱根时也成立。结合 \(\mathbb E(uw)\le C(1+b)D_H\) 得 (B)。此证还可由 (A) 直接回收 (12) 的期望上端。取 \(m=1\) 时最高只需 \(B_Q^3\)。没有推出非负积分易估算。

## 3　量词与反查

两次方形比较只用同体积的 \(q=4\) 几何。Window 的 (6)–(7) 与 Kernel 的 (8)–(9) 分别给总幂 \(16,32/3\)，其中 (9) 的 \(W\) 取 \(H=X\)。反向半移在 \((3/2,4)\) 与 \((2,3)\) 上保留余缝。[T9](../../2026-12-14/physical-flataudit103/TRIANGLE.md) 对 \(y=d e^{-w}\)、\(s=d'e^{-2w'}\) 分别用 \((1,\sqrt d)\)、\((2,\sqrt{d'})\)，再乘 \(d,d'\)。三轴取并即可，不删首根。固定层先作两限再送平移分母和 Fourier 截断无穷。固定分母子群平均在格上只筛余类。精确全零投影的反向另需 [ALIAS](../../2026-12-13/physical-shift87/ALIAS.md) 及 [READOUT](../../2026-12-13/physical-shift87/READOUT.md) 的条件。若只求 \(\limsup\tau\lesssim D_H\)，逐轴非零的上界可相加，无需三轴简并配对。固定层的高能尾用 \(\sum_{w'>L}s\le d'e^{-L}K'(1)\)，其中 \(K'\) 指第二向热迹。

**仅有固定有理角收敛不够。** 在 \(n=2r!\) 点循环群上取常数和交替字符的秩一投影 \(P_0,P_\pi\)。令 \(\epsilon=1/r,\ c=(2+\epsilon)/((1+\epsilon)^2+1)\)，\(B=c[(1+\epsilon)P_0+P_\pi]\)。每一正幂逐点严格正，且 \(H=\operatorname{Tr}B^2=\operatorname{Tr}B\)。每个固定分母 \(q\) 最终有 \(n/q\) 为偶数，两根在该子群均为零标记。可是 \(D_H=R_H/2\to0\)，真格全零之外的 \(\tau=c\to1\)。此例缺少消混叠输入，只检验单切口，未构造 Wilson 反例。

复算运行 `python3 -IB reviewcheck.py`，仅用标准库，不写文件。有限检验不涉及原史全尾或指定相正隙。
