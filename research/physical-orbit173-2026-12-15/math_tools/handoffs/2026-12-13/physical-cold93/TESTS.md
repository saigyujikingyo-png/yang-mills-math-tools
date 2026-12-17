# 不删压力尖峰的长时判据

取 [DISK](DISK.md) 同一个实际抽取及普通热迹，下列结论中的共同正隙指
原历史所指定支撑相满足 \(\inf_\xi\Delta_\xi>0\)。
这里先证明只依赖普通表的积分上端，再使用
[第 91 轮平台代价](../physical-pressure91/KINETIC.md) 与
[第 92 轮长宽比](../physical-spectral92/ROOF.md) 作逐相回传。
没有在原作用上假定或证明任何候选冷端读数成立。

## 1　固定有理阶梯

在 (D2) 取 \(y=\pi-|\theta|\)，对 \(y\ge1\) 令 \(v=1\)。
\(N=256\)，在 \(j^2/N^2\le y<(j+1)^2/N^2\)，\(0\le j<N\)，取
\[
 \begin{gathered}
 s=((j+1/2)/N)^2,\qquad w=s^2/2-s^4/24+s^6/720-s^8/40320,\\
 v_j=10^{-5}\left\lfloor10^5\min\left(1,
                   [9w/(.925(4-3w))]^{1/4}\right)\right\rfloor .
 \end{gathered}
\]
令 \(a_j,b_j\) 为该段两端，
\(h_j=b_j-a_j,\ c_j=\sin b_j-\sin a_j\)。
则
\[
 \begin{split}
 d&=\pi^{-1}\sum h_j(1-v_j),\qquad k=\pi^{-1}\sum c_j(1-v_j),\\
 \beta&=3+(3/\pi)\sum(h_j-c_j)(v_j^{-3}-1).
 \end{split}
\]
[有理区间复算](check.py) 用 Machin 公式及正弦交错级数夹逼，四次根取整只调用整数平方根。
给出 \(\min v=41/20000,\ r=1-d>3k>0\)，以及
\[
     \boxed{\quad q=\beta/\alpha<3.69971,\qquad
           q^{-1}>.27029,\qquad q^{-1}-1/4>.02029 .\quad}           \tag{T1}
\]
设计此阶梯时，对试探 \(q_0=3.7\) 逐点极小化
\(3\omega v^{-3}+(q_0/4)(4-3\omega)v\) 于 \(0<v\le1\)。
认证只用固定阶梯，不需要证明它在所有比较中最优。

## 2　任意尖峰与绝对热迹代价

若没有共同正隙，写 \(\kappa=q^{-1}-1/4\)，有
\[
 \boxed{\begin{split}
  I(X)&\ge q^{-1}(\log X-\log\log X)-O(1),\\
  J(X)&\ge\kappa(\log X-\log\log X)-O(1).
 \end{split}}                                                       \tag{T2}
\]
证明时分别取 \(D=I,J\)，对应 \(p=q^{-1},\kappa\)。
由 (D7) 与 [LINEAR (L2)](LINEAR.md) 得
\(J\ge(1-q/4)I/8-O(1)\) 对 \(X\ge2\) 成立。
所以 \(F\le C(1+D)\)，而 (D6) 给出更紧的 \(\log K\le D/p+C\)。

对每个非负整数 \(n\) 和每个 \(X\)，取
\([0,X]\cap\{n\le D<n+1\}\)。因 \(D\) 非减，这至多是一个区间。
删去其开头 \(O(\log(n+2))\) 长度后，有 \(b\le C\)，常数不依赖 \(n,X\)。
对于 \(D=I\) 只须删去长度一，因 \(b(x)\le5\int_{x-1}^x b\)。
对于 \(D=J\)，在原区间上 \(b\le F\le C(1+n)\)。
用 [LINEAR (L1)](LINEAR.md) 从任意目标点向前展开长度二的 \(b\) 积分，
每回退两单位乘 \(1/2\)，新增热能积分不超过 1 乘固定常数。
只要向前能退 \(\lceil\log_2(n+2)\rceil\) 步再留长度三即可。最后用 (L2)。

设剩余非空段端点为 \(l,h\)。记 \(Z_n=\sup_{[l,h]}\log K\)，
则 \(F\le Z_n+C,\ Z_n\le n/p+C\)。
在 \(D=J\) 时，\(\int_l^h e^F M\le C e^{Z_n}\) 直接成立。
在 \(D=I\) 时同一上端来自
\[
      \int_l^h e^F M=\int_l^h e^F b+\big(e^{F(l)}-e^{F(h)}\big)/4 .
\]
由[热迹平台下端 (55)](../physical-pressure91/KINETIC.md)，
每个长度 \(C_*(1+\sup_{[l,h]}F)\) 的整段须有 \(\int e^F M\ge\delta_*>0\)。
故剩余长度至多 \(C(1+n)e^{Z_n}\)。
每个原区间长度都至多 \(C'(1+n)e^{n/p}\)，包括整段被删的情形。
求和给
\[
                 X\le C''(1+D(X))e^{D(X)/p}.
\]
若 \(D(X)>2p\log X\) 则 (T2) 显然，否则取对数给出 (T2)。
这也说明沿 \(I(X)=O(\log X)\) 的任意一列，
\(Y=\max_{[0,X]}F\ge(1-o(1))\log X\)，
因上面的 \(Z_n\) 还可由 \(Y\) 上控。

**充分条件。** 取 (T1) 的严格余量，下列任一项都给出共同正隙，
\[
 \begin{array}{ll}
 \displaystyle\liminf_{X\to\infty} I(X)/\log X\le .27029,&
 \displaystyle\liminf_{X\to\infty} J(X)/\log X\le .02029,\\[4pt]
 \displaystyle\int_1^\infty e^{-3.69971 I(X)}\,dX=\infty,&
 \displaystyle\int_1^\infty e^{-J(X)/.02029}\,dX=\infty .
 \end{array}                                                       \tag{T3}
\]
例如第三式在无共同隙时由 (T2) 被 \(X^{-1-\delta}\) 控制，\(\delta>0\) 固定。
更一般地，前两项的右端可取任意严格小于相应精确系数的常数。
若愿意另检验 \(\int_0^X b\min(1,b)=o(\log X)\)，
[STATIC (69)](../physical-pressure91/STATIC.md) 仍给更高的 \(I\) 门槛。

## 3　单个深谷和长宽比幂

固定 \(0<\rho<3\pi/{\rm B}(1/2,1/4)\)。
无共同正隙时，任一 \(u\) 及充分大且有限的 \(m\) 有
\[
 \rho\log m<\log K(u,mu)\le \log K(x)+m^3 b(x)
\]
由[第 92 轮 (R1)](../physical-spectral92/ROOF.md) 和
[伸盒 (20)](../physical-seed89/THREE.md) 得到。这里 \(K(u,mu)\) 表示时长
\(u\)、三个空间长均为 \(mu\) 的归一迹。
故 \(b>0\)，在小 \(b\) 时取 \(m^3=\rho/(3b)\)，大 \(b\) 用 \(\log K\ge0\)，得到
\[
                 \log K(x)\ge(\rho/3)\log(1/b(x))-O_\rho(1).
\]
代入 (D6)，可知若下列任一项成立也有共同正隙，
\[
 \begin{split}
 \liminf_{X\to\infty}
       b(X)\exp\{(3q/\rho) I(X)\}&=0,\\
 \liminf_{X\to\infty}
       b(X)\exp\{3 J(X)/[\rho(q^{-1}-1/4)]\}&=0.
 \end{split}                                                       \tag{T4}
\]
某个有限 \(X\) 有 \(b(X)=0\) 也足够。
这里 \(\rho\) 固定在开区间中，未使用端点，未把充分大的起点设成显式常数。

## 4　稀疏条件只用一级热能

令 \(d_j=\int_{2j-1}^{2j+2}M\)。沿同一列正整数 \(n\to\infty\)，若
\[
 \boxed{\quad J(2n)\le(.53341+o(1))\log n,\qquad
             \sum_{j=1}^{n-1}d_j\min(1,d_j)=o(\log n),\quad}       \tag{T5}
\]
则也有共同正隙。对大于一的部分只按一次幂计费。
首项使用 [MIXED](MIXED.md) 的新系数，第二项放宽了[第 91 轮 (74)](../physical-pressure91/ENERGY.md)
的 \(5/2\) 次幂要求。确实，(T5) 的第二项等价于
\(\sum_{d_j>\epsilon}d_j=o_\epsilon(\log n)\) 对每个固定 \(\epsilon>0\)
都成立，这里用了第一项及 \(\sum d_j\le2J(2n)\)。
\(5/2\) 次幂和为小 \(o\) 即可推出这个形式。

**证明。** 记 \(a_j=I_{2j,2j+2}\)，由 (L1) 取 \(\eta=1/2\) 得
\(a_j\le a_{j-1}/2+2\cdot10^5 d_j\)，所以 \(I(2n)=O(\log n)\)。
对固定 \(0<\epsilon<1\)，把初项和所有 \(d_j>\epsilon\) 的贡献记为 \(r_j\)。
展开几何级数，有
\[
       a_j\le4\cdot10^5\epsilon+r_j,\qquad r_j\ge0,\qquad
                       \sum_{j=0}^{n-1}r_j=o_\epsilon(\log n).
\]
对 \(s\in[2j,2j+2]\)，\(j\ge1\)，有 \(b(s)\le5(a_{j-1}+a_j)\)。
在 \(r_{j-1}+r_j\le\epsilon\) 的段上 \(b(s)=O(\epsilon)\)。
其余段数为 \(o_\epsilon(\log n)\)，这些段上的 \(\sum a_j=o_\epsilon(\log n)\)。
先令 \(n\to\infty\) 再令 \(\epsilon\downarrow0\)，得
\(\int_0^{2n}b\min(1,b)=o(\log n)\)。

假定无共同隙。令 \(Y=\max_{[0,2n]}F\)，由第 2 节
\(Y\ge(1-o(1))\log n\)。因 \(I(2n)=J(2n)+(F(2n)-F(0))/4\)，
有 \(I(2n)/Y\le.78341+o(1)\)。
这与 [WINDOW 第 1、2 节](../physical-pressure91/WINDOW.md) 的删峰平均和
[MIXED 第 4 节](MIXED.md) 的严格下端矛盾。
这里引用的是删峰证明中的 \(I/Y\) 下端，未将 \(Y\) 按 \(\log n\) 从上替换。

若只知同一列上 \(\int_0^{2n}M\min(1,M)=o(\log n)\)，第二项也成立。
固定 \(\epsilon\)，在 \(d_j>\epsilon\) 的每段，\(M\le\epsilon/6\)
的贡献至多 \(\epsilon/2\le d_j/2\)。
将其余部分求和，重叠度至多二即可。
