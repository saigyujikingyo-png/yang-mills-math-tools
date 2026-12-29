# 用同一截面的两个时长估计首指数

在 [SLIT](../physical-propagate107/SLIT.md) 的同一张普通实表上，沿用其全无限体积减法、群、提取次序与长度单位 \(u_n\)。空间固定为 \((4,8,32)\)。记
\[
  S(t)=\log K_n(t),\quad H=S(1),\quad \Delta_n=S(1)-S(4),\quad
  \mu=-S'(4),\qquad a_n=1024u_n^4P(\infty,4u_n,8u_n,32u_n).
\]
实谱给 \(0\le\mu\le\Delta_n/3\)，且 \(0\le\Delta_n\le d_n=S(1)-S(32)\)。
下面两组估计可以分开使用。
\[
 \boxed{\quad a_n\le \min\!\left\{\tfrac35\sqrt{H\Delta_n},
                       (\tfrac35+H/6)\Delta_n\right\}.\quad}        \tag{A}
\]
\[
 \boxed{\quad a_n\le\min\!\left\{\tfrac12 a_{n-1}+12\Delta_n,
          (\tfrac35+8a_{n-1})\Delta_n\right\}\qquad(n\ge1).\quad}   \tag{B}
\]
第一组只读取同尺度两个普通热迹，适用于孤立子列。第二组先收缩再逐层估计。特别地，
\[
 d_n=O(1)\quad\Longrightarrow\quad
 a_n=O(\Delta_n),\qquad b_{n+5}=O(\Delta_n).
\]
这允许 \(\Delta_n\) 只在孤立子列上很小。两组都不需要 \(J_n\) 小。压强、换向和整数重数等输入与 SLIT 相同。没有从这些估计本身推出实际热迹的衰减。

## 1　共同减法和倒根审计

在本层记 \(A(x)=a_n(x,8,32)\)，\(C_0=u_n^4P(\infty,\infty,8u_n,32u_n)\)，
\[
 B(x)=A(x)-256x C_0,\qquad B=B(4),\qquad
 {\cal Z}(t,x)=e^{-256txC_0}Z_n(t;x,8,32).
\]
两轴交换时 \(256tx C_0\) 完全相同。沿任一轴作时间时各能量差保留，首指数才变为 \(B(x)\)。按 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 及 [FLAT (11)](../physical-affinex103/FLAT.md)，
\[
 B\ge(47/64)a_n,\quad A(2)\le8a_{n-1},\quad
 B(4+r)\le 4B/(4+r)\quad(r>0).
\]
具体地，省略公共长度单位与压强单位，把 \(C_0\) 分成
\(P(\infty,\infty,8,32)-P(\infty,\infty,\infty,32)\)
及 \(P(\infty,\infty,\infty,32)\)。分别用短端 4 的 P3 和各轴单调性，乘 \(1024\) 后上界相加为 \((1/4+1/64)a_n\)。前层空间在本层单位为 \((2,4,16)\)，故 \(A(2)\) 的体积和单位倍率为 \(512\cdot16/1024=8\)。

取 [R3](../../2026-12-12/physical-thermal85/ROOTS.md) 的时间单位一。对任意固定 \(\tau>0\)，可以在 R3 选更小的左端，例如 \(\tau/2\)，故行列式在下面所用的整条闭带附近均联合全纯。实轴换向给
\[
 |{\cal Z}(j,z)|\le{\cal Z}(j,\Re z)
       \le e^{jB(\Re z)}K_n(1;\Re z,8,32),\qquad j\ge1.
\]
由 R3 的指数级数，倒根的对数模均不超过 \(B(\Re z)\)。

令 \(s_i(z)\) 为倒根模降序，缺根时补零。固定 \(l\)，
\(F_l=\sum_{i\le l}\log s_i\) 次调和。若第 \(l\) 根非零，取行列式变量 \(w\) 的无零边界圆盘包住这 \(l\) 个零点和全部同模零点。邻域内盘中零点数含重数固定。因 \(D(0,z)=1\)，再挖去以零为心的无零小圆盘。沿所得圆环的两条定向边界对 \(w^{-m}\partial_w\log D\) 作轮廓积分，除以 \(2\pi i\) 得这有限簇倒根的幂和。Newton 恒等式给相应的全纯系数多项式。各不同根能局部全纯编号，例外处至多离散，理由是 R3 后的幂和 Hankel 矩阵最大秩子式不恒零，最大秩处的不同根数局部不变。将每个支按重数重复，\(F_l\) 是所有取 \(l\) 项的对数模和的最大值，在例外处由连续性补回。若某点缺第 \(l\) 根，任取足够大且边界无零的 \(w\) 圆盘，邻域内至多有 \(l-1\) 个盘中零点。故 \(s_l\to0\)，其余根有上述局部上界，\(F_l\to-\infty\)，中心次均值自动成立。

对有限非增概率向量 \(p_i>0\)，令 \(p_{k+1}=0\)。于是
\[
 f(z)=\sum_{i\le k} p_i\log s_i(z)=
     \sum_{l\le k}(p_l-p_{l+1})F_l(z)
\]
次调和，系数为零的项直接略去。这也核对了 SLIT (15) 后所需的重根与根数不足两种情况。

## 2　把负斜率留在整条实缝上

以下 \(0<\tau<4,\ L=4-\tau,\ \delta=S(\tau)-S(4)\)，并记
\[
 s=B/4-\delta/(4L),\quad
 D_r=r/(4+r)+r/4,\quad
 c=\sec\!\left(\frac{\pi r}{2(L+r)}\right)-1,\qquad r>0 .
\]
在空间 \((4,8,32)\) 取前 \(k\) 个有限能量 \(w_i\)，写
\[
 K_k=\sum_{i\le k} e^{-4w_i},\quad p_i=e^{-4w_i}/K_k,\quad
 \mu_k=\sum_{i\le k}p_iw_i,\quad e_k=(S(4)-\log K_k)/4.
\]
有 \(\mu_k\to\mu,\ e_k\to0\)，有限秩时取全体。对 \(x\in[\tau,4]\) 用同一概率向量和整个换向迹，有
\[
  4f(x)+\log K_k+4\mu_k
   \le\log{\cal Z}(4,x)=x B+S(x).
\]
因为 \(S(x)\le S(4)+(4-x)\delta/L\)，函数
\[
 G(\zeta)=f(4+\zeta)-B-s\Re\zeta+\mu_k-e_k
\]
在实缝 \([-L,0]\) 上非正，\(G(0)=-e_k\)。这是 SLIT (16) 的割线版。这里无需给 \(s\) 规定符号。
在两条竖边 \(\Re\zeta=-L,r\) 上，分别有
\[
 \begin{split}
 G&\le M+\mu_k-e_k,\qquad
 M=B(\tau)-\tau B/4-\delta/4=A(\tau)-\tau a_n/4-\delta/4,\\
 G&\le-N+\mu_k-e_k,\qquad N=D_r B-r\delta/(4L).
 \end{split}
\]
第一行的第二个等式来自同一压强减法。

### 实缝两边的调和测度

在开带 \(-L<\Re\zeta<r\) 内去掉 \((-L,-\epsilon]\)，其中 \(0<\epsilon<L\)。保角映射
\[
 w(\zeta)=\tan\!\left(\frac{\pi(\zeta+L)}{2(L+r)}\right),\qquad
 q=\sqrt{w^2-h^2},\qquad h=w(-\epsilon)
\]
取右半平面内的平方根。第一步给右半平面去掉 \((0,h]\)，第二步给整个右半平面。左竖边、右竖边在 \(w\) 平面各落到虚轴模长小于一、大于一的部分。故在 \(q\) 平面，实缝对应虚轴模长不超过 \(h\)，左竖边对应 \(h<|\Im q|<b=\sqrt{1+h^2}\)，右竖边对应 \(|\Im q|>b\)。
中心映到 \(v=\sqrt{w(0)^2-h^2}>0\)，Poisson 核给左右竖边的调和测度
\[
  P_l=\frac2\pi[\arctan(v/h)-\arctan(v/b)],\qquad
  P_r=\frac2\pi\arctan(v/b).
\]
带内 \(G\) 一致上有界，因 \(f\le B(\Re z)\le B(\tau)\)。所以可直接用上端比较，有限个边界交点和无穷远处映到零测的点。也可再映至单位圆盘，以 \(v\) 为圆心的原像，用次均值和上有界的反向 Fatou 不等式。
于是
\[
 -e_k\le P_l(M+\mu_k-e_k)+P_r(-N+\mu_k-e_k).
\]
先固定 \(\epsilon\)，送 \(k\) 至全谱，再除以 \(P_r\) 并令 \(\epsilon\downarrow0\)。此时 \(v\downarrow0\)，
\[
 \frac{P_l}{P_r}\longrightarrow
   \frac{\sqrt{1+w(0)^2}}{w(0)}-1=c .
\]
因此 \(N\le (1+c)\mu+c M\)，即
\[
 \boxed{\quad
  D_r B+\frac{\tau c}4 a_n
     \le (1+c)\mu+c A(\tau)+(r/L-c)\delta/4 .
 \quad}                                                           \tag{C}
\]
若先让 \(\epsilon\downarrow0\)，有限截断误差 \(e_k/P_r\) 一般发散，这给出一种可直接否证的错误限序。

## 3　同尺度上界与收缩常数

首项不小于一的归一热迹给
\[
  4B(\tau)\le\log{\cal Z}(4,\tau)=\tau B+S(\tau).
\]
也即 \(4A(\tau)\le \tau a_n+S(\tau)\)。代回 (C) 得到仅含同尺度谱量的一族上界
\[
 \boxed{\quad
 D_rB\le (1+c)\mu+cS(4)/4+r\delta/(4L).
 \quad}                                                           \tag{D}
\]
取 \(\tau=1\)。由 P3 知 \(4B\le B(1)\)，故
\[
                16B\le4B(1)\le B+H,\qquad 15B\le H.                \tag{E}
\]
若 \(\Delta_n=0\)，则 \(\mu=0\)，在 (D) 令 \(r\downarrow0\) 即得 \(B=0\)。
否则置 \(y=\sqrt{\Delta_n/H}\in(0,1]\)。当 \(y\ge1/6\)，(E) 给
\(a_n/(Hy)\le (64/47)(6/15)\le3/5\)。
当 \(0<y\le1/6\)，取 \(r=3y\)。用 \(\cos x\ge1-x^2/2\) 与 \(\pi^2/8<5/4\) 得
\[
 c\le\frac{5y^2/4}{1+2y-y^2/4}
      \le\frac{30y^2}{24+47y}.
\]
由 \(\mu\le\Delta_n/3\)，(D) 化为
\[
 \frac{a_n}{\sqrt{H\Delta_n}}
 \le\frac{64}{47}\frac{4+3y}{9(8+3y)}
       \left(4+3y+\frac{30(3+y^2)}{24+47y}\right)
 \le\frac35 .
\]
末个不等式清分母后的余式为
\[
 5568+57152y-289551y^2-164160y^3
   \ge 5568+(8667/2)y .
\]
这证明 (A) 的第一项。

为得 (B) 的第一项，在 (C) 取 \(\tau=2,\ r=2/25\)。此时 \(D_r=101/2550\)，
\(c=\sec(\pi/52)-1\le1/540\)。由 \(A(2)\le8a_{n-1}\) 及 \(\delta\le\Delta_n\)，
\[
 [(47/64)D_r+c/2]a_n
   \le8c a_{n-1}+\big[(1+c)/3+1/100\big]\Delta_n.
\]
代入上端 \(1/540\) 核对
\(16c\le(47/64)D_r+c/2\) 及
\((1+c)/3+1/100\le12(47/64)D_r\)，即得收缩式。
原稿 (17) 的中心次均值及所列两个固定半径的常数亦相容。

## 4　用两条逐根上界得到线性估计

本节只用实轴 [R2](../../2026-12-12/physical-thermal85/ROOTS.md)、P3 与换向。仍取 \(L=4-\tau\)，记
\[
 q=1+r/L,\quad v=4/q,\quad P_r^*=4B/(4+r),\quad
 h=\frac rL\left[B(\tau)-\frac{\tau B}{4+r}\right]\ge0.
\]
记 \(w'_i\) 为 \(4+r\) 截面的同序能量。由 R2 和 P3 同时有
\[
 B(4+r)-w'_i\le
 \min\!\left\{P_r^*,\,\frac{B-w_i+(q-1)B(\tau)}q\right\}.
\]
由于 \(B+(q-1)B(\tau)-qP_r^*=h\)，换向即得
\[
 e^{(4+r)B-4P_r^*}K_n(4+r)
 \le\sum_i\min\{1,e^{v(h-w_i)}\}.                                  \tag{F}
\]

对 \(1\le v\le4,\ w\ge0\) 有
\[
 \min\{1,e^{v(h-w)}\}
   \le e^{-4w}+C(h)(e^{-w}-e^{-4w}),\qquad
 C(h)=\frac{e^{4h}-1}{e^{3h}-1},\quad C(0)=4/3 .                   \tag{G}
\]
当 \(0<w\le h\)，所需系数是 \(C(w)\le C(h)\)。当 \(w>h\)，置 \(u=e^{3w}\)，所需系数为
\((e^{vh}u^{(4-v)/3}-1)/(u-1)\)，因分子为凹函数且在 \(u=1\) 处非负，此商非增。取 \(w\downarrow h\) 即可，若 \(h=0\)，商的极限为 \((4-v)/3\)。在 \(w=0\) 两边相等。

在 \(0\le h\le1\) 上，
\[
                         C(h)\le 4/3+3h/2 .                        \tag{H}
\]
事实上写 \(x=e^h\)，则 \(C(h)=x+1/(1+x+x^2)\) 非减。后一项对 \(h\) 的二阶导数分子为 \(x(4x^3+3x^2-3x-1)>0\)，分母是 \((1+x+x^2)^3\)。因此 \(C\) 凸，用 \(e<30/11\) 得 \(C(1)<17/6\)，割线即给 (H)。

将 (G) 对整表累加，使用
\(\log[1+C(h)(e^{\Delta_n}-1)]\le C(h)\Delta_n\)
以及 \(S(4+r)\ge S(4)-r\Delta_n/3\)。由 (F) 得
\[
 a_n\le \frac{64}{47}\frac{4+r}{8+r}
     \left(\frac13+\frac{4}{3r}+\frac{3h}{2r}\right)\Delta_n
 \qquad(1\le v\le4,\ h\le1).                                     \tag{I}
\]

**同一尺度。** 取 \(\tau=1,\ r=36/(3H+4)\le9\)，则 \(v\ge1\)。由 (E)，
\[
 h\le\frac{rH}{12}\left(1+\frac{r}{15(4+r)}\right)\le1 .
\]
最后一步用 \(rH/(4+r)=9H/(3H+13)\le3\)。于是 (I) 中 \(\Delta_n\) 的系数至多
\[
 \frac{64}{47(6H+17)}
 \left[\frac{(3H+13)^2}{27}+\frac{H(3H+13)}8+\frac{3H}{40}\right]
 \le \frac35+\frac H6 .
\]
右侧减去左侧，乘 \(270\cdot47(6H+17)\) 得
\(21278+2343H+450H^2>0\)。这就证明了 (A) 的第二项。

**相邻尺度。** 取 \(a=a_{n-1},\ \tau=2,\ r=6/(1+24a)\le6\)，则 \(v\ge1\)。由 \(B(2)\le8a\) 知 \(h\le4ra\le1\)。这时 (I) 中 \(\Delta_n\) 的系数至多
\[
 \frac{64}{47}\frac{5+48a}{7+96a}
    \left(\frac59+\frac{34a}{3}\right)
 \le\frac35+8a .
\]
右侧减去左侧，乘 \(45\cdot47(7+96a)\) 得 \(883+264a+57600a^2>0\)，从而完成 (B)。
若整尾 \(d_n=O(1)\)，先用 (B) 的第一项得 \(a_n=O(1)\)，再用第二项得 \(a_n=O(\Delta_n)\)。压强单调性给 \(b_{n+5}\le1024 a_n\)。

### 整尾趋零时再用时长 32

在 (F) 固定 \(0<\tau<4\)，取 \(r=3(4-\tau)\)，于是 \(v=1,\ T=4+r<16\)。逐项有
\[
 \min\{1,e^{h-w}\}-e^{-Tw}\le e^h(e^{-w}-e^{-32w}) .
\]
在 \(w\le h\) 时右边至少为 \(1-e^{-31w}\)，在 \(w\ge h\) 时用 \((32-T)w\ge h\)。除以 \(K_n(T)\ge K_n(32)\) 求和，再用
\(\log[1+e^h(e^{d_n}-1)]\le e^h d_n\)，得到
\[
              a_n\le\frac{64}{47}\frac{4+r}{r(8+r)}e^h d_n .
\]
若 \(d_n\to0\)，由 (B) 得 \(a_n\to0\)。对每个固定的 \(\tau>0\)，取固定整数 \(j\) 使 \(4\cdot2^{-j}\le\tau\)。逐轴压强单调给
\(B(\tau)\le A(\tau)\le(\tau/4)16^j a_{n-j}\to0\)，故 \(h\to0\)。
先取 \(n\) 的上极限，再令 \(\tau\downarrow0\)，得到
\[
           a_n\le(64/705+o(1))d_n .                               \tag{J}
\]
在 \(d_n=0\) 的位置 (A) 已给 \(a_n=0\)。上面的极限仅在 \(d_n>0\) 的位置取比值。

## 5　复算范围

从仓根运行

    python3 -B math_tools/handoffs/2026-12-14/physical-slitaudit107/check.py

仅使用 Python 标准库，不写文件。脚本用有理数核对余式、收缩常数及原稿 (17) 的两个半径，并抽样检查调和测度比和逐根估计。解析延拓、次调和性和极限次序由上文论证。脚本不验证 Wilson 原表的输入。
