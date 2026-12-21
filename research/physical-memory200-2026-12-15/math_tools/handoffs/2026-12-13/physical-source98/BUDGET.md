# 任意温度上的有限格两侧界

本页不需要 [PHYSICAL](PHYSICAL.md) 的短时输入。
它把 [ZERO](ZERO.md) 的镜像和 [FRONTIER](FRONTIER.md) 的生成合成一对有限式，
既可用于原低温参数，也可用于选择读数。整页保留实际普通圆。
这里只给有限格界，未证实际低温的右侧足够小。

取 \(4\mid n\)，时间周长 \(n\)，端片 \(X=X_0,Y=X_b\)，
\(b\le n/16,\ 0\le w\le n/16\) 都是格步。
用 \(U=[-w,0],V=[b,b+w]\) 的完整原带，包含相应两端与独立本侧种子。
在两侧任取有限报告 \(A=A(U),B=B(V)\)，置 \(F=(A,B)\)。
给镜像 \(F^\star\) 的种子独立，仍按 \(n/4\) 反射。
定义
\[
 \begin{split}
 {\cal W}_s(X,Y)&=\inf_J[I(J:X,Y)+s^{-1}I(X:Y|J)],\quad 0<s\le1,\\
 S&=S_n,\quad G=S_{\lfloor n/16\rfloor}-S_n,\quad
 \lambda=\log\sum_{p_j>0}\frac{\Pr(F=F^\star=j)}{p_j},
                       \quad p_j=\Pr(F=j),\\
 c&=16(b+w)G/n,\qquad e=16 wG/n .
 \end{split}
\]
假定 \(n\ge16,\ b\ge1\)。同一定义用于 \({\cal W}_s(A,B)\)。
取 \(w=0\) 时约定 \(h_n=S_n\)，来自 \(T^n(x,x)=e^{S_n}\pi(x)\)。
则有
\[
 \boxed{\begin{split}
 S+{\cal W}_s(A,B)-\lambda-c-e/s
       &\le {\cal W}_s(X,Y)\\
       &\le S+{\cal W}_s(A,B)+
       [ I_b-S-I(A:B)+2c+e+2\lambda]/s .
 \end{split}}                                                       \tag{59}
\]
这里除了给跨度 \(b+w\) 和 \(w\) 付的两项，只用报告律、
其镜像同标号频率及未显示的互信息差。
不必在误差里面再加一个完整的 \(S_{\lfloor n/16\rfloor}-S_n\)。
若 \(w=0\)，向外补带的费用严格为零。

## 1　两个小差

置 \(Z=(X_{n/4},X_{3n/4})\)，由 (47) 有 \(I(F:Z)\le\lambda\)。
按 (3) 的非对称版本，
\[
 \begin{split}
 I(U,V:Z)&=S+h_{n/4-w}+h_{n/4-b-w}-h_{n/2}-h_{n-b-2w},\\
 I(V:Z)&=S+h_{n/4+b}+h_{n/4-b-w}-h_{n/2}-h_{n-w}.
 \end{split}
\]
第一行在给 \(U,V\) 后补上二者的内部缺口不会增加信息，
因为缺口桥只依赖 \(X,Y\)。相减得
\[
 I(U:Z|V)\le h_{n/4-w}-h_{n/4+b}\le c,\qquad
 I(V:Z|U)\le h_{n/4-b-w}-h_{n/4}\le c .
\]
两条差的起点均不小于 \(n/8\)，
离散凸性给每步降幅至多 \(G/(n/16)\)。
当 \(w=0\) 时仍用相同公式，只去掉两端额外路径。
设 \(d_0=I(U:Z|V),\ d_1=I(V:Z|U)\)。
另记 \(e_0=I(U:V)-I_b\)，
由 (46) 前的公式及离散凸性有 \(0\le e_0\le e\)。

## 2　两向支付

先给完全没有斜率放大的精确版。(59) 下端中的 \(c\) 可取 \(d_0\)，
上端中的 \(2c\) 可取 \(d_0+d_1\)，两处 \(e\) 均可取 \(e_0\)。
确实，从给 \(X,Y\) 的任一标号按原联合条件补两带，
(46) 中剩余相关增加至多 \(e_0\)。
由 \(I(U:Z)\ge S\)，
\[
 I(U:V|F)\ge I(U:Z)-I(F:Z)-I(U:Z|V,F)\ge S-\lambda-d_0.
\]
用 (49) 和 (55) 前的同一分摊，得到下端。

反过来取报告上的任一 \(J_1\)，给 \(F\) 后按它的后验抽样。
完整生成标号为 \((Z,J_1)\)。
令 \(D_1=I(A:B|J_1)\)，\(H_1=I(J_1:A,B)\)，\(v=I(U,V:Z)\ge S\)。
与 (58) 相同，所需两项满足
\[
 \begin{split}
 H&\le v+H_1,\\
 D&\le I_b+e_0-v+d_0+d_1-I(A:B)+D_1+2\lambda .
 \end{split}
\]
因为 \(I(U:V|Z)=I(U:V)-v+d_0+d_1\)，此处保留同一个 \(v\)。
两行相加时 \(v\) 的系数为 \(1-1/s\le0\)，故可代入 \(v\ge S\) 得上端。
这一步无需从完整的长圆热熵估计 \(v\) 的上端。

例如若沿一个原物理大盒列有 \(S+{\cal W}_s(A,B)\le R^{\alpha+o(1)}\)，
并且 (59) 上端的方括号也有同幂上界，固定 \(0<s<1\) 且 \(\alpha<3\)，
则 \(b a=C\log R+O(1)\) 的真实两片可同时取 \(H,D\le R^{\alpha+o(1)}\)。
沿用[第 97 轮 (13)](../physical-positive97/TIPS.md)的真窗等前提，
每个原指定支撑相有 \(\Delta_\xi\ge(3-\alpha)/(2C)\)。
这里仍缺报告及余量的真实物理估计。
