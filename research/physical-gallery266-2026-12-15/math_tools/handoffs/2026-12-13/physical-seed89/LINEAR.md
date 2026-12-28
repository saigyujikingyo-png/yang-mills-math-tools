# 一次普通短热迹的线性长宽比

本页采用[公共设定](SOURCES.md)中的一张第二层实形状表，
论证中保持全 Gauss 空间。单位取测量立方的空间边长 \(T\)。
先给物理量纲下的结论。设 \(s=T/m\)，以 \(\mathscr Z\) 表示普通真空归一整迹。
有
\[
 \boxed{\qquad \mathscr Z(s;T,T,T)\le K,\quad m\ge 2^{22}K
  \quad\Longrightarrow\quad
  \Delta_\xi\ge\frac{3}{2^{19}s}\quad\text{对每个指定支撑相}.\qquad} \tag{1}
\]
给出普通纯度 \(Z(2s)/Z(s)^2\ge1/K\) 也足够。这里的 \(K\) 计全体热权之和。
相反，若没有共同正隙，则**每张**相容第二层表对每个 \(T,m>0\) 满足
\[
     -\log\frac{Z(2s)}{Z(s)^2}\ \ge\ \log\mathscr Z(s;T,T,T)
                           \ >\ \log m-22\log2 .                 \tag{2}
\]
后一推论涵盖一相无隙和各相下端的下确界为零两种情况。
真实 Wilson 输入达到 (1) 的情形尚未找到。

## 一、在同一只盒上交换热动量的分子与逆元

下面以 \(T=1\) 书写。任取 \(X,Y,Z>0\) 和素数 \(q\)，令 \(t=Y/q\)。
本段以 \(\mathscr Z(t;X,Y,Z)\) 为普通真空归一整迹，
\(W_{\mathbf u}\) 为联合动量 \(\mathbf n\equiv\mathbf u\bmod q\)
的真空归一热权之和。动量编号依次为 \(n_x,n_y,n_z\)，这些量保留全部重数。
设 \(\omega=\exp(2\pi i/q)\)，
\[
     F(b,a,c)=\sum_{r,d,v\in\mathbb F_q} W_{r,d,v}\omega^{br+ad+cv}.
\]
取 \(a\ne0\)，则
\[
          F(b,a,c)=F(a^{-1}b,a^{-1},a^{-1}c).                  \tag{3}
\]
在时间、\(X,Y,Z\) 的次序下，旧热周期
\((t,bX/q,aY/q,cZ/q)\) 乘 \(q\) 再扣三根整轴给纯时间周期 \(Y\)。
把 \(Y\) 当作时间，旧热周期乘 \(a^{-1}\) 再扣若干整轴，
使新的时间长度正好为 \(Y/q=t\)。两周期格互相包含由整系数与同体积即得。
新空间三边是 \(X,Y,Z\)，新时间缝沿三边的比例为右侧各分量除 \(q\)。
这里可以同时移动三根空间轴。两个普通真空首因子完全相同。
该式在周期均可对齐的真实格点成立，取相容极限时可按
[第 86 轮三向接缝](../physical-shear86/CUBE.md)选共同公倍数。

对 \(b,c\) 在 (3) 两边作离散 Fourier 反演，得到
\[
 \sum_d W_{r,d,v}\omega^{ad}
     =\sum_e W_{ar,e,av}\omega^{a^{-1}e} .                       \tag{4}
\]
只要 \((r,v)\ne(0,0)\)，所有 \((ar,av)\) 在 \(a\ne0\) 时互异，故
\[
\begin{split}
 q W_{r,d,v}
 &\le \sum_e W_{r,e,v}
          +\sum_{a\ne0}\sum_e W_{ar,e,av}\\
 &\le 2\sum_{a\ne0}\sum_e W_{ar,e,av}
 \le 2\sum_{(u,w)\ne(0,0)}\sum_e W_{u,e,w}.
\end{split}                                                       \tag{5}
\]
关键是把横向余类留下再求和。末项甚至不用零横动量的权重。
对一个 \(n_x\not\equiv0\bmod q\) 的能级 \(E\)，得到
\[
                q e^{-YE/q}\le 2\mathscr Z(Y/q;X,Y,Z).          \tag{6}
\]
这是实的有限格不等式，也可直接把格上 \(q\) 阶平移的联合角色作编号。
在任意截面，记 \(L_{\mathbf n}\) 为相同精确动量的能级重数。若
\(N_E\) 个这样的编号能量不高于 \(E\)，左边还可乘 \(N_E\)。
有限格上只有余类时，按余类总重数同样成立。

(5) 的因子 \(q\) 不可由单向相位幂的 \(\sqrt{q/E}\) 粗界达到。
同时也不能把它直接写成 \(q^3\)。例如在每条坐标线的 \(q\) 个余类
各给一份，三条线相加，原点计三次。其 \(F\) 等于
\(q(\mathbf1_{b=0}+\mathbf1_{a=0}+\mathbf1_{c=0})\)，非负且对三组换轴都满足 (3)。
这只是一次模数的反向检验，没有给出全体模数和实形状上的 Wilson 热谱。

## 二、从测量盒到所需形状

在 (1) 右侧的证明中，把输入上端放宽至 \(K=m/2^{22}\ge1\)，
记 \(W=21K/20\)。对所有 \(1\le X,Y,Z\le 8\) 有
\[
      \mathscr Z(u;X,Y,Z)\le W,\qquad
                u=\frac{2XYZ}{m}\le\frac1{4096}.                 \tag{7}
\]
这是[逐轴体积比较](../physical-scale88/STEPS.md)的直接特例。
为确定余量，从 \(r_0=1/m\) 起按三根边 \(X_i\) 依次取
\(r_i=X_i r_{i-1}/(1-X_i r_{i-1})\)。
由[实角度比较 (43)](../physical-scale88/CENTERED.md)，
对数迹的三个放大因子为 \(1+r_i/(1-r_{i-1})\)。
因 \(1/r_3=m/(XYZ)-1-1/Z-1/(YZ)\)，有
\(r_i\le u\le1/(4096K)\)，三因子之积至多 \(\exp(4u)\)。
又 \((\exp(4u)-1)\log K\le8u\log K<\log(21/20)\)，得 (7)。

## 三、排除被所有素数同时掩盖的动量

有限格的一条标记可能对很多有理平移都不变。
这里用[整数标号](../physical-shift87/INTEGER.md)和
[斜轴振荡积分](../physical-shift87/CHIRP.md)的同表版本。
对 (7) 的每只截面，每条非零 \(x\) 标号 \(n_x\) 都满足
\[
           \log |n_x|\le 20+6\log W+\frac94 X E .                \tag{8}
\]
细节和对斜方向普通迹的常数核算见[动量上端](FREQUENCY.md)。
该估计限制整数的大小，不要求有限盒的线性动量锥。

取偶数 \(N=2\lfloor m/256\rfloor\)，故 \(N\ge32766K\) 且 \(N\le m/128\)。
若 \(E\le300K\)，对全部素数 \(N/8<q\le N\)，由
\(Y/q\ge u\)、\(YE/q\le8\cdot300K/(N/8)<1\) 和 (7)，
(6) 将给 \(q<6W\)，与 \(q>N/8\) 矛盾。
所以每个这种 \(q\) 都整除 \(n_x\)。若 \(n_x\ne0\)，则
\[
         \log|n_x|\ \ge\ \sum_{N/8<q\le N,\ q\ {\rm prime}}\log q
                \ >\ N/4 .                                     \tag{9}
\]
而 (8) 的上端至多 \(20+6K+5400K<N/4\)，矛盾。
每个方向可分别作 \(x\)，故
\[
       E\le300K\quad\Longrightarrow\quad\mathbf n=\mathbf0
             \qquad(1\le X,Y,Z\le8).                           \tag{10}
\]

给出 (9) 的初等依据。设 \(\vartheta(n)=\sum_{p\le n}\log p\) 对素数求和。
用 \({n\choose\lfloor n/2\rfloor}\) 覆盖
\(\lceil n/2\rceil<p\le n\)，归纳得 \(\vartheta(n)\le3n\log 2\)。
中心二项式至少为 \(2^N/(N+1)\)。
每个 \(p\) 的指数为各 \(p^j\le N\) 的整部差（每项 0 或 1），
所以 \(p\le\sqrt N\) 的所有贡献至多 \(\sqrt N\log N\)，其余各至多一次。
因此
\[
 \vartheta(N)-\vartheta(N/8)
 \ge \tfrac58N\log2-\sqrt N\log N-\log(N+1)>N/4 .
\]
最后两项除以 \(N\) 各自递减，在 \(N\ge 2^{14}\) 直接成立。

## 四、从整阶尾和接到所有相

取 \(h=\lceil3K/2\rceil\le9K/4,\ k=h-1\)。
(7) 下第 \(h\) 项不超过 \(W/h\le7/10\)。
在时间 1 上，[普通秩尾和半周期平移差](../physical-scale88/CUBIC.md)分别满足
\[
 \begin{split}
 \sum_{i>k}e^{-E_i}&\le W e^{-(7/20)(1/u-1)},\\
 A_b(1)&=2\sum_{n_{i,b}\ {\rm odd}}e^{-E_i}
                       \le2 W e^{-300K(1-u)}.
 \end{split}                                                      \tag{11}
\]
首式用了 \(\log(10/7)>7/20\)，次式仅用 (10) 的负号部分。
以 \(1/u\ge4096 K,\ \log(2W)\le2K,\ 112h\le252K\) 代入，
两式严格小于 \(e^{-112h}\)，且在所需的所有实形状上一致。
于是[第 88 轮 (49)–(52)](../physical-scale88/CUBIC.md)
给 \(T\Delta_\xi\ge16h\ge24K=3m/2^{19}\)，即 (1)。

这里的递推始于固定第二层表上的严格余量。
先传给沿原提取的充分大盒各自的第一层表，
再对每个这样的表分别迭代到时长在 \([R/4,R/2]\)。
最后利用[原低窗计数 (73)](../../2026-12-12/physical-cooling85/RANK.md)
与秩尾上端矛盾。没有把一张固定物理截面的能级直接认作粒子。
原作用与真实 \(R^3\) 的时间轴未改。对纯度的陈述只用
\(\mathscr Z(2s)\le\mathscr Z(s)\) 和同一截面真空因子的消去。
