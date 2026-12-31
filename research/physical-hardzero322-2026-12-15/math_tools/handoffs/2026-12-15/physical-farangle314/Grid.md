# 斜时间和斜空间同时变化，恢复同一张普通谱

2026-12-30。沿 [B1–7](Angle.md)、[N5–8](../physical-plateau313/Disk.md) 的原同史输入，\(T\to\infty\)，\(x,y,z\) 在预定正紧段，\(\log(2+h_n)\le C_*T\)。温度 \(x\) 的全热律 \(p_x(i)=e^{x\mu_i(T)}/Z(T,x)\)，\(k_i\) 是纵整数。下文证明
\[
 \boxed{\quad p_x\{|k|\ge K\}\le C\exp[-c\min(K^2/T^3,T)] \quad(K\ge0).}\tag{G1}
\]
\(c,C\) 与层号、\(K,T\) 无关。更精确地把 \(K\) 截在任何固定小倍数的 \(T^2\) 以内时，指数就是高斯尺度。与 [C5](Cut.md) 并用，对任意固定 \(0<p<2\) 在 \(|k|\ge\eta T^2\) 有
\[
 E_{p_x}\{|k|^p;\ |k|\ge\eta T^2\}\le C_\eta T^{3p}e^{-c_\eta(1-p/2)T}.
\]
G1 本身在 \(K>T^2\) 的指数不再增长，仍须处理指数远端。证明不需要 B14、额外方差假设或 \(\mu\) 和 \(k\) 之间的逐根比较。

## 1　一个等距取样式

置 \(j=\lceil T/x\rceil,\ \delta\in[0,1],\ q=j+\delta,\ t=T/q\)。本页的实形变为
\[
 \phi=-1/(2q),\qquad U=\frac{t}{1-w/q},\qquad V=\frac{2T}{1+w/q},\qquad
 G_\delta(w)=D_\phi(U,V;y,z)/Z(T,x).
\]
在 B2 中取 \(c=t/\sqrt{1-w^2/q^2},\ S=cq\)。此时 \(c,S\) 随 \(w\) 改变，缝角始终相同。在普通坐标中两列为
\[
 (s,sw/q),\quad (-T/(1+w/q),T/(1+w/q)),\qquad
 s=\frac{t}{1-w^2/q^2}.
\]
当 \(w=r+\delta,\ r\in\mathbb Z\)，给第二列加 \(j-r=q-w\) 倍第一列恰为 \((0,T)\)。沿用真实的两步、同奇偶与实际四体积 \(sTyz\)，于是
\[
 G_\delta(w)=\frac{\sum_i e^{s\mu_i(T)}\,e(k_i w/(q^2-w^2))}{Z(T,x)},
 \qquad e(v)=\exp(2\pi i v).                                      \tag{G2}
\]
整段使用同一张谱。起点按长轴热时间读数，N12 给
\[
 G_\delta(0)=Z(T,t)/Z(T,x)+O(e^{-cT}).
\]
因 \(|t-x|\le C/T\)，右侧首项在两个常数间。实角由有理角及相容菜单逼近。也可先在有理偏移上证明以下求和，再只延拓 G2 中的普通角和两个实热时刻。

对某个固定 \(\rho>0\) 有
\[
                  |G_\delta(w)|\le C e^{C |w|^2/T}
                      \qquad (|w|\le \rho T,\ w\in\mathbb C).       \tag{G3}
\]
实节点上由 G2 和 \(|s-x|\le C(T^{-1}+w^2/T^2)\) 直接成立。对实段中间点，把 N5 第 1.3 节联合复方盒限制在上式 \(U,V\) 的曲线上，参数为 \(w/T\)，在各实基点有固定半径。N8 用同一正旁观谱和同一指数率，给该曲线对数迹一条二次下支撑，误差为 \(CT|\Delta w/T|^2\)。按距离反比合并两邻节点即可上控中间点，实际迹小于 \(1/2\) 可直接略去。复点仍用 B5–7 的 Schatten 插值和有限压缩三角化，实径正性、四分之一热时上端以及同一实基点盘上的 \(N\asymp T\) 不变。这里的两根斜边同时变动，已按原体积减法计入 \(s\)，未要求形变恒面积。

取 \(T^{-1/2}\le b\le1/32\)，频率窗
\[
 H_b(\xi)=b^{-1}\int_b^{2b}\mathbf 1_{\{|\xi|\le a\}}\,da,\quad
 W_b(w)=\frac{\cos(2\pi b w)-\cos(4\pi b w)}{2b\pi^2 w^2},
 \quad W_b(0)=3b .
\]
它们互为 Fourier 变换，\(0\le H_b\le1,\ H_b=1\) 于 \([-b,b]\)。
\(|W_b(w)|+b^{-1}|W'_b(w)|\le C b/(1+b^2w^2)\)。特别
\(\sup_\delta\sum_r (|W_b|+|W'_b|)(r+\delta)\le C\)。固定充分大 \(A\)，取固定小 \(\rho_0>0,\ 4\rho_0<\rho\)。用偶光滑截断 \(\zeta(w/T)\)，在 \(|w/T|\le \rho_0\) 等于一，\(|w/T|\ge 2\rho_0\) 时为零。写
\[
 L(w)=\zeta(w/T)e^{-A w^2/T}.
\]
则
\[
 \sum_r W_b(r+\delta)L(r+\delta)G_\delta(r+\delta)
      =G_\delta(0)+O(e^{-c b^2 T}).                                \tag{G4}
\]

下面给出 G4 和后文共用的 Fourier 尾估计。若 \(F\) 在 \(|w|\le4\rho_0T\) 全纯，\(|F(w)|\le C e^{C_0 |w|^2/T}\)，并令 \(A\) 大于 \(C_0+1\)，则对实 \(\xi\)
\[
 |\widehat{LF}(\xi)|\le
       \frac{C\sqrt T}{1+\xi^2}\exp(-c T\min\{\xi^2,1\}).          \tag{G5}
\]
\(|\xi|\le1\) 在中心实段移到 \(\Im w=-c_1 T\xi\)，\(c_1\) 固定且足够小。中心费用由高斯积分给 \(C\sqrt T e^{-cT\xi^2}\)，竖边和实过渡带均为 \(O(e^{-cT})\)。\(|\xi|\ge1\) 先在实轴分部两次，导数落在截断上的各项都在实过渡带。中心段对二阶导数移固定比例的高度，按 \(\xi\) 符号选向，Cauchy 在单位圆上所加的指数至多常量，保住 \(C\sqrt T e^{-cT}/\xi^2\)。可把 \(\rho_0\) 预先缩小。G5 的全尾在 \(|\xi|\ge b\) 的积分为 \(O(e^{-c' b^2T})\)。Poisson 求和把 G4 左侧写为
\(\sum_{m\in\mathbb Z}e(m\delta)\int H_b(\xi)\widehat{LG_\delta}(m-\xi)d\xi\)。
各窗支撑互不相交，零号窗覆盖 \([-b,b]\)，故直接得到 G4。

## 2　过渡带内为什么不能反向补偿

对每个 \(-DT\le\mu\le CT\)，在 G2 中提出 \(e^{t\mu}\)；\(D\) 是下文固定的充分大常数。在 \(w=r+\delta\) 设 \(\nu=k/q^2\)。剩余单项求和为
\[
 R_{\delta,\mu,k}=
 \sum_r W_b(w)L(w)
       \exp\Big[\mu t\,\frac{w^2}{q^2-w^2}\Big]\,
       e\Big(\nu w+\frac{\nu w^3}{q^2-w^2}\Big).                    \tag{G6}
\]
当 \(|\nu|\le1/4\)，有一致的
\[
 \Re R_{\delta,\mu,k}\le1+C e^{-cT},\qquad
       |R_{\delta,\mu,k}|\le C e^{-c b^2T}\quad(|\nu|\ge3b).       \tag{G7}
\]
最重要的是上端第一条没有 \(T^{-1/2}\) 这样的误差。

用 G5，其中
\(F(w)=\exp(\mu t\, w^2/(q^2-w^2))\,e(\nu w^3/(q^2-w^2))\)。
固定 \(D\) 后先选小盘，再定 \(A\)。实轴上 \(\widehat{LF}\) 为实数。除了 G5，存在与 \(T\) 无关的 \(\xi_0>0\) 使得
\[
                      \widehat{LF}(\xi)>0\quad(|\xi|\le\xi_0)       \tag{G8}
\]
对充分大 \(T\) 一致成立。为核实，置 \(v=w/T,\ \alpha=q/T,\ d=\mu t/T\)，未截断的 Fourier 被积函数为 \(\exp(T f(v))\)，其中
\[
   f(v)=-Av^2+d\,v^2/(\alpha^2-v^2)
          +2\pi i \nu v^3/(\alpha^2-v^2)-2\pi i \xi v .
\]
沿虚轴 \(f(iy)\) 为实，二阶 \(y\) 导数在零点为 \(2(A-d/\alpha^2)\)，有统一正下端。在固定小邻域内有唯一临界点 \(iy_\xi\)，\(|y_\xi|\le C|\xi|\)，
\(-C\xi^2\le f(iy_\xi)\le0\)。把中心段移到该高度，竖边及实过渡带是 \(O(e^{-c_0 T})\)，可先缩小 \(\xi_0\) 使 \(C\xi_0^2<c_0/2\)。中心段上对实 \(u\)
\[
 f(iy_\xi+u)=f(iy_\xi)-a_\xi u^2+O(|u|^3),\qquad
 0<c\le a_\xi\le C .
\]
各三阶导数一致有界。缩小 \(\rho_0\) 并相应选定 \(\xi_0\)，余项实部不超过 \(a_\xi u^2/2\)。用
\(|e^z-1|\le |z| \max(1,e^{\Re z})\)
逐段积分，得
\[
 \widehat{LF}(\xi)=
 \sqrt{T}\,e^{T f(iy_\xi)}
             \left(\sqrt{\pi/a_\xi}+O(T^{-1/2})\right)+O(e^{-c_0T}).
\]
这证明 G8。高斯振幅用到的 \(A,\rho_0\) 可以一次选定以兼容 G3、G5 和 G8。

因此 \(\|\widehat{LF}\|_1\le1+Ce^{-cT}\)，因为带符号总积分恰是 \(L(0)F(0)=1\)。G6 的 Poisson 式把 G4 的频率平移 \(\nu\)，所有平移窗仍互不相交，逐项绝对值之和至多上述一范数。若 \(3b\le|\nu|\le1/4\)，每个窗都避开 \((-b,b)\)，再用 G5。这就给出 G7 的两条估计。若对同样的 \(F\) 只做实轴三次项的绝对值比较，则边缘窗可能多出幂误差，无法得出下文的指数尾。

## 3　去掉整数混叠

定义
\[
 d_\mu(\delta)=e^{\mu(t-x)},\qquad
 B_{\mu,k}=\int_0^1 d_\mu(\delta)\big[1-\Re R_{\delta,\mu,k}\big]\,d\delta.
\]
在 \(-DT\le\mu\le CT\) 有 \(c_D\le d_\mu\le C_D,\ |d'_\mu|\le C_D\)。存在 \(K_0,c>0\) 使对 \(K_0/\sqrt T\le b\le1/32\)
\[
 B_{\mu,k}\ge-Ce^{-cT},\qquad
 B_{\mu,k}\ge c\quad\text{若 }|k|\ge 4b(j+1)^2.                  \tag{G9}
\]
以下取 \(k\ge0\)，负数由共轭。若 \(k/j^2\le1/4\)，G7 直接适用，\(K_0\) 选大即可。

若 \(1/4\le k/j^2\le C_1\)，先在 G6 以
\[
 \widetilde R_\delta=\sum_{r}
   W_b(r+\delta)\exp[-a(r+\delta)^2/T]\,e((k/j^2)(r+\delta)),
 \quad a=A-\mu (T/j)T/j^2
\]
代替。误差 \(O_{D,C_1}(T^{-1/2})\) 对所有 \(\delta\) 一致。确实 \(|\nu-k/j^2|\le C/T\)，在高斯下分别估计 \(|w|/T,|w|^3/T^2,w^2/T^2,w^4/T^3\)，各乘 \(e^{-c w^2/T}\) 的上确界均可接受，远端指数小。\(W_b\) 的格点绝对和有界。取离 \(k/j^2\) 最近的整数 \(l\)，Poisson 给
\[
 \widetilde R_\delta
       = e(l\delta)\,(H_b*\varphi_{a,T})(l-k/j^2)+O(e^{-cT}),
 \quad \varphi_{a,T}(\xi)=\sqrt{\pi T/a}\ e^{-\pi^2 T\xi^2/a}.
\]
非最近的整数距中心至少 \(1/2\)。系数在 \([0,1]\) 内且与 \(\delta\) 无关。若 \(l=0\)，系数指数小。若 \(l\ne0\)，用 \(d_\mu\ge c_D\) 及 \(1-r\cos(2\pi l\delta)\ge0\) 对 \(0\le r\le1\) 积分，得到统一正余量。这里没有把随 \(\delta\) 变化的热权按常数处理。

最后 \(k/j^2\ge C_1\)。保持整数 \(r\) 不变，\((q-w)'=0,\ (q+w)'=2\)，相位有
\[
 \theta(w)=\frac12\left(\frac{1}{q-w}-\frac{1}{q+w}\right),\qquad
              (k\theta)'=\frac{k}{(q+w)^2}.                       \tag{G10}
\]
在截断支撑内，导数倒数及其一阶导数的模分别至多 \(C T^2/k,\,CT/k\)。其余实振幅连同 \(d_\mu\) 的绝对值格和、一次导数绝对值格和均为 \(O_D(1)\)，因为 \(s=Tq/(q^2-w^2),\ s'=-T/(q+w)^2\)，而 \(|\mu|\le CT\)。含 \(-Aw^2/T\) 的总实指数至多 \(C_D-c w^2/T\)。在每个 \(r\) 的积分内分部一次，两个端点一并求和，故
\[
 \left|\int_0^1 d_\mu R_{\delta,\mu,k}\,d\delta\right|\le C_D T^2/k .
\]
选定 \(C_1\) 足够大，再在中间段取 \(T\) 充分大，即得 G9。无须 \(k\) 的先验上限。

把 G4 的实部对 \(\delta\) 积分，利用 G2 与起点，得
\[
 \left|\sum_i p_x(i)B_{\mu_i,k_i}\right|\le C e^{-c b^2 T}.
\]
\(\mu<-DT\) 的所有项可在展开前删去，总代价 \(O(e^{-T})\)。事实上 \(s\ge t\ge x-O(1/T)\)，用 \(Z(T,x/2)\le e^{C T}\) 及 \(Z(T,x)\ge1\)，先取 \(D\) 充分大，余下格点权绝对和有界。于是由 G9 得
\[
 p_x\{|k|\ge4b(j+1)^2\}\le C e^{-c b^2T}.
\]
小于起始尺度时用一，大于末尺度时直接用末次，证明 G1。所有换基在完整同史谱出现后才取实变量和长边极限。
