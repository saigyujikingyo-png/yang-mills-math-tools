# 保留一条任意有理缝，倍角只需单侧界

取[第 89 轮的共同实表及原周期换基](../physical-seed89/SOURCES.md)。坐标沿 \(t,x,y,z\) 排列，量纲取空间立方的边长。记 \(K\) 为真空归一的普通全热迹在 \(1/m\) 时的上界，\(1\le K\le m^2\)。以下证明有绝对常数 \(C\) 使充分大的单个 \(m\) 满足

\[
 E_i\le m\log m,\quad\mathbf n_i\ne0
 \quad\Longrightarrow\quad
 e^{-128E_i/m}\le C\,K(\log m)^2/m^2.                       \tag{A1}
\]

特别地，固定 \(1\le\rho<2,\ K\le m^\rho\) 后，在充分大的 \(m\) 上
\[
 E_i\le \frac{2-\rho}{256}\,m\log m
                     \ \Longrightarrow\ \mathbf n_i=0 .       \tag{A2}
\]
(A1) 还给临界附近的对数余量，例如 \(K\le m^2/(\log m)^{2+\delta}\) 且固定 \(\delta>0\)，则 \(E_i\le(\delta/256)m\log\log m\) 同样只含零动量。均未把纯零动量能级传回原相。

这里需要的定量斜谱输入只剩粗整数上端。[SLICE](SLICE.md) 用单个固定斜空间上的有限格正转移直接给出够用的版本。也可用[第 89 轮 LINES (22) 的证明](../physical-seed89/LINES.md)。若在抽象表上另给
\[
 E_i\le m\log m\ \Longrightarrow\
                       |n_{i,b}|\le m^{294}\quad(b=x,y,z),        \tag{A3}
\]
再给联合整数标记、普通矩形比较和下文的有限周期正转移，则整个论证无需 \(t+x,x-t\) 两方向的谱。这里 \(294\) 可以替换成任意固定正数，相应调整步数和常数。原 Wilson 表仍由[第 87 轮 INTEGER](../physical-shift87/INTEGER.md)给整数性，(22) 的振荡积分给 \(C m K^2 e^{288E_i/m}\le C m^{293}\)。无需第 89 轮 TIGHT 的二阶动量、RADIAL 的复盘和第 90 轮 THERMOMETER 的噪声差分。

## 一、只比较两张普通矩形

设
\[
 m/128\le p\le m/8,\quad p\text{ 为奇素数},\quad u=1/(2p).
\]
记 \(B(Y)\) 为固定 \(x=z=1\) 并扣去 \(t,y\) 两轴同趋无穷时面积项后的首指数。沿 \(Y\) 取[联合实支](../physical-seed89/PLANES.md)，下标 \(i\) 始终带同一整数标记及重数。定义保留首因子的真实热权
\[
 A_i=e^{u(B(1)-E_i(1))},\qquad
 H_i=e^{2u(B(1/2)-E_i(1/2))}.
\]
两只盒的 \(t,y\) 面积均为 \(u\)。记 \(A(f)=\sum_i A_i f_i\)，\(H(f)\) 同理，事件作指示函数，\(E_i=E_i(1)\)。

置 \(\tau=1/m\)。由普通换轴、真空项和 \(B\) 的单调性，
\[
 0\le B(1)\le B(1/2)\le B(\tau)\le\frac{\log K}{1-\tau}.
\]
[ROOTS (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 沿每条实支给
\[
 B(1/2)-E_i(1/2)\le (1-\lambda)B(\tau)+\lambda(B(1)-E_i),
 \qquad 2\lambda=\frac{m-2}{m-1}.
\]
因 \(4\le mu\le64\)，对充分大 \(m\) 有
\[
 A_i,H_i\le 2e^{-3E_i/m},\qquad
 \sum_i(H_i-A_i)_+\ll K\log m/m.                               \tag{A4}
\]
确实 \(\log(H_i/A_i)\le2uB(\tau)+u E_i/(m-1)\)，取正部乘 \(H_i\) 再求和即可。此处尚未认定两只整迹相等。

## 二、同一斜空间上的有符号差

以下 \(c_q(l)\) 为模 \(q\) 的单位字符平均。对任意有理数 \(h\)，有
\[
 \begin{split}
 A\big(c_{2p}(n_y)\cos(2\pi h n_x)\big)
 - H\big(c_p(n_y)\cos(4\pi h n_x)\big)
 &\le \frac{2 A(1)}{p-1}.                                     \tag{A5}
 \end{split}
\]
上端与 \(h\) 及其分母无关。证明只在普通轴上取正转移，允许空间切片有平移粘合。

设 \(c=2ph\)。分别取 \(q=2p,p\)，空间 \(y\) 长 \(qu\)，旧时间周期为
\[
 V_d=(1/q,c/q,d u,0),\qquad d\in(\mathbb Z/q)^\times .
\]
旧 \(y\) 周期为 \(Y_q=(0,0,qu,0)\)，余两根仍为单位向量。取 \(r d-kq=1\)，则
\[
 L=qV_d-dY_q=(1,c,0,0),\qquad
 T_r=rV_d-kY_q=(r/q,rc/q,u,0).
\]
因为变换行列式为一，这两根是同一个周期格的基。用 \(y\) 作新时间，时间长 \(u\)，新空间由 \(L,e_x,e_z\) 生成，时间缝恰为 \(rL/q\)。两张新表的空间、时间和取向都一样。若把 \(c\) 先按整数化简却不改时间缝，会漏掉 \(x\) 相位。

在共同合法有限格上，\(L/(2p)\) 是这个空间的真实平移，阶为 \(2p\)，保持 Haar、面作用、Gauss 投影并与正转移交换，见[三轴换基 (16)](../physical-shear86/CUBE.md)与[空间上有缝的正转移](../physical-shear86/SEAM.md)。将该转移的热迹按这一有限阶平移分成 \(S_l\ge0,\ l\bmod 2p\)。同一面积扣除乘的是正数。取单位 \(d\) 平均，\(r\) 也遍历单位，所以左侧恰为
\[
                  \sum_{l\bmod 2p} S_l\,[c_{2p}(l)-c_p(l)] .
\]
由
\[
 c_p(l)=\frac{p\,{\bf1}_{p\mid l}-1}{p-1},\qquad
 c_{2p}(l)=(-1)^l c_p(l)
\]
知差在奇数 \(p\) 倍处是 \(-2\)，在其余奇数处是 \(2/(p-1)\)，在偶数处是零。这里只能取单侧上端。

\(\sum_l S_l\) 是没有新时间缝的斜空间迹。以旧 \(t\) 作时间，读成时长 \(1\)、空间 \((1,u,1)\)、沿 \(x\) 平移 \(c\) 的普通扭迹。去掉该缝，再交换裸矩形的 \(t,y\)，恰是 \(A(1)\)。这里使用了 \(2pu=1\)。若只固定 \(u\) 而放大 \(p\)，这个上端便失效。对每组固定有理数据先在同一格距上取全部周期的公共倍数，再按原两层提取取限，即得 (A5)。不需把斜空间的 \(S_l\) 逐个取限或赋予整数大小界。

## 三、在一枚素数上同时读任意有理角

固定一个目标 \(\mathbf n_*\) 有 \(n_{*,x}\ne0,\ E_*\le m\log m\)。能循环换轴，所以这样指定坐标足够。可取上述范围的同一素数 \(p\nmid n_{*,x}\)，满足
\[
 \alpha_p:=A(n_y\ne0,\ p\mid n_y)+H(n_y\ne0,\ p\mid n_y)
                           \ll K\log m/m .                       \tag{A6}
\]
事实上取 \(N=2\lfloor m/16\rfloor\)，[LINEAR (9)](../physical-seed89/LINEAR.md) 在 \((N/8,N]\) 给 \(\gg m/\log m\) 枚素数。由 (A3)，低窗上每一非零坐标至多被常数枚这样的素数整除。高窗由 (A4) 在两表各耗 \(O(K/m^2)\)。其余项在素数平均中由共同权 \(2e^{-E_i/m}\) 支付，再剔除目标的常数枚素因子即可。选择与 \(h\) 无关。

设 \(I=\{n_y=0\}\)，
\[
 F_A(h)=A(I;\cos(2\pi h n_x)),\qquad F_H(h)=H(I;\cos(2\pi h n_x)),
 \qquad \varepsilon=K\log m/m .
\]
在 (A5) 两个旧表上将 \(c_q(n_y)\) 换为 \({\bf1}_I\)，所花至多 \(\alpha_p+[A(1)+H(1)]/(p-1)\)。因此同时对所有有理 \(h\) 有
\[
                    F_A(h)\le F_H(2h)+O(\varepsilon).
\]
取 \(h=0\)，与 (A4) 合并得
\[
 \sum_{i\in I}|A_i-H_i|
      = 2\sum_{i\in I}(H_i-A_i)_+ + F_A(0)-F_H(0)
      \ll\varepsilon .
\]
故设 \(D(h)=F_A(0)-F_A(h)\ge0\)，得到
\[
                 D(2h)\le D(h)+O(\varepsilon).                  \tag{A7}
\]
注意 (A5) 的方向同时满足全变差与倍角所需的方向。

取 \(J=\lceil 300\log_2 m\rceil\)。对 \(0\le h\le1\) 的有理数，用 (A3) 以及 \(1-\cos v\le v^2/2\) 得低窗在 \(D(h/2^J)\) 中至多 \(4\pi^2 K m^{-12}\)，高窗由 (A4) 至多 \(4K/m^2\)。反复用 (A7)，
\[
        \sup_{h\in[0,1]\cap\mathbb Q}D(h)\ll K(\log m)^2/m .     \tag{A8}
\]
步数虽随 \(m\) 变，每一步都可在选定的实表上使用。以 \(h=l/p,\ 0\le l<p\) 平均，再由 (A6) 加回别名项，得到
\[
 W_1(1/p;\ p\mid n_y,\ p\nmid n_x)\ll K(\log m)^2/m.             \tag{A9}
\]
这里 \(W_1\) 用真空归一，已用 \(B(1)\ge0,\ 1/p=2u\) 的权重单调。若将所有分母 \(b\) 的平均再令 \(b\to\infty\)，(A8) 还上控 \(A(n_y=0,n_x\ne0)\)，由可和性即可取限。

## 四、模直线的两端

为独立于第 91 轮其他页面，重写末步。记 \(W=W_1(1/p)\)，质数模数和时间都已固定。按[普通换轴 (3)](../physical-seed89/LINEAR.md)，\(d\ne0\bmod p\) 时，缝 \((b,d,0)/p\) 可换为 \((b d^{-1},d^{-1},0)/p\)。取 \(b=-\kappa\)，平均 \(d\)，逐项扣去 \(p\mid n_x\) 后有
\[
 \begin{split}
 W(n_y\equiv\kappa n_x,\ p\nmid n_x)
   &= W(p\mid n_y,\ p\nmid n_x;\cos(2\pi\kappa n_x/p))\\
   &\quad+p^{-1} W(p\nmid n_x;1-\cos(2\pi\kappa n_x/p)).
 \end{split}
\]
故左侧由 (A9) 加 \(2K/p\) 上控。取 \(\kappa=n_{*,y}/n_{*,x}\bmod p\)。

再沿 \(z\) 换轴。在横向 \((x,y)\) 两个相位上 Fourier 反演，记 \(w_{a,b,c}\) 为对应三维余类权，\(e_p(v)=\exp(2\pi i v/p)\)。对 \(d\ne0\bmod p\) 有
\[
          \sum_l w_{a,b,l} e_p(dl)=\sum_l w_{da,db,l} e_p(l/d).
\]
取目标余类 \((a,b,c)\)，乘 \(e_p(-dc)\) 后补上 \(d=0\) 项，再求和取模。因 \(a\ne0\)，右端扫过同一条横向模线的全部非零点，故
\[
  p e^{-E_*/p}\le p w_{a,b,c}
     \le 2 W(n_y\equiv\kappa n_x,\ p\nmid n_x)
     \ll K(\log m)^2/m .
\]
配合 \(p\ge m/128\) 即得 (A1)，(A2) 随之成立。
