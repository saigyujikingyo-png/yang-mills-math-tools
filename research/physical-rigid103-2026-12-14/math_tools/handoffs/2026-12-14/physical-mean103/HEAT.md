# 角度零模、近似投影误差和大本征值

本页在 [WILSON §1、§3](../physical-idemaudit103/WILSON.md) 同一辅助圆、谱与极限假设下证明
\[
 \boxed{\quad
 M(t)\le 31000\sum_j e^{-tw_j}
     \left[\mathbf1_{\lambda_j\le B}(1-\lambda_j)^2+
            \mathbf1_{\lambda_j>B}\eta(1-1/\lambda_j)\right],\qquad
 \lambda_j=\eta e^{-tw_j/2},\quad B\ge2 .\quad}                               \tag{7}
\]
取 \(B\ge\max(2,\eta)\) 给全平方差界。大根一侧的系数不随 \(B\) 变动，
可去掉 [HEAT (G)](../physical-cosineaudit103/HEAT.md) 的对数。全部界都留在同一空间。

## 1　核的记号与上端

设 \(G\) 是底概率空间与圆的积上的实对称、逐点非负、正半定 Hilbert–Schmidt 核，
只依角差 \(\alpha\)，且 \(\|G\|_{\rm op}\le\eta\)。写 \(\bar G\) 表示零角块，
\(S=\|G-\bar G\|_2^2\)。先在角频率有限时工作，足够用于上述辅助圆。
上标平方 \(G^2\) 指算子复合，希尔伯特空间上的核内积及范数为 Hilbert–Schmidt。
把 \(G^2-G\) 按 \(G\) 的谱分成 \(\Delta_\ell,\Delta_h\)，阈值为 \(\lambda\le B,\lambda>B\)。
记
\[
 \delta=\|\Delta_\ell\|_2,\qquad p=\eta\!\sum_{\lambda>B}\lambda(\lambda-1),\qquad
 r_*^2=\delta^2+p .
\]
各根连重数计。高谱用可同时选定角频率的本征函数
\(h_j(x)e^{im_j\theta}\)，有限项逐点取绝对值得
\[
   |\Delta_h(x,y,\alpha)|\le J(x,y)
   :=\sum_{\lambda_j>B}\lambda_j(\lambda_j-1)|h_j(x)|\,|h_j(y)|,
   \qquad \langle \bar G,J\rangle\le p .
\]
最后一步用 \(\|h_j\|_2=1,\ \|\bar G\|_{\rm op}\le\eta\)。
还记 \(H=|\Delta_\ell|_{\rm pt}+J\)，其中绝对值按核值取。

在角差上用 [指数均值](MEAN.md) \(Q=Q_s\)，置
\[
 U=QG,\quad W=Q^2G,\quad V=QH,\quad L=Q^2H,\quad R=W+L,\quad
 Z=s\partial_\alpha W,\quad C=s\partial_\alpha L,\quad A=UZ/R .
\]
分母为零取零。代数上 \(U^2=Q^2(G^2)\)，所以逐点 \(0\le U^2\le R\)，这里 \(U^2\) 仍是算子复合。
同时 \(U\le2W,\ |Z|\le W-U/2,\ |A|\le2|Z|\)。
交换积空间两变量时 \(Z/R\) 反对称。在三角积分中用三边 \(U\) 之积乘
三边 \(Z/R\) 之和的平方，与 [原式 (2)](MEAN.md) 的三角展开相同，得
\[
 2\langle A,UA\rangle\le\int U(U^2)(Z/R)^2\le X_s,\qquad
 X_s:=\int UZ^2/R=\langle A,Z\rangle .
\]
第一个内积中 \(UA\) 是算子复合。反对称使交叉项变号，三边反向不改变乘积。无需每个角截面自身偶。

下文 \(\iint\) 包含角差和底空间核变量的积分及 \(ds/s\)。
置 \(P_\ell=\mathbf1_{\{G\le B\}}\) 为谱投影，
\(T=P_\ell Q^{-1}Z,\ E=UT-Z\)。在角块 \(m\) 上 \(Q^{-1}\) 乘 \(1+s^2m^2\)。
则
\[
 E=s\partial_\alpha Q^2(\Delta_\ell-GP_h),\qquad P_h=I-P_\ell .
\]
谱块正交，且 \(\sum_{\lambda>B}\lambda^2\le p\)，因为有高根时 \(\eta\ge B\ge2\)。
与 [原式 (4)](MEAN.md) 相同的单频积分给
\[
 I_0:=\iint Z^2=S/6,\quad \iint (U-W)^2=S/12,\quad
 \iint C^2\le\delta^2/6,\quad\iint(V-L)^2\le\delta^2/12,\quad
 \iint E^2\le r_*^2/6,\quad\iint T^2\le S/2 .
\]
\(J\) 对角差是常数，故不计入 \(C,V-L\)。
由 \(U\) 正半定，对 \(2A-T\) 配方得
\[
 2 X_s\le\langle T,Z\rangle+\langle T-4A,E\rangle.
\]
第一项由投影收缩至多为 \(\langle Q^{-1}Z,Z\rangle\)，后者沿尺度积分等于 \(S/4\)。
第二项用 Cauchy，得到
\[
          2\int X_s\,ds/s\le\tfrac32 I_0+
                     \tfrac{8+\sqrt3}{6}\sqrt S\,r_* .                       \tag{8}
\]

## 2　角变分母的下端

置 \(b=Z/R,\ a=|b|,\ d=L/R,\ u=s\partial_\alpha Z/R\)。
仍有 \(u\ge2a-1+d\)。用 [一元修正](SHARP.md) 的 \(\Psi\) 和 \(H(a,d)\)，
为免与本页的核 \(H\) 混淆，把该多项式记成 \(H_0(a,d)\)。
现在 \(s\partial_\alpha R=Z+C\)，故 \(s\partial_\alpha(R^2\Psi(b))\)
多出
\[
 RC(2\Psi(b)-b\Psi'(b))
        =-\frac{1+8a}{15}a^2 Z C.
\]
而 \(X_s=\int (1-d)Z^2-\frac13\int (a^2Z^2+a^2 ZC)\)。
合并上面两项，并用 \(H_0(a,d)\ge\min(8d,1+4d)\ge5d\)，得
\[
 X_s\ge\frac89\int(1-d)Z^2-\frac8{15}\int |Z C|.
\]
这里 \(8/15=1/3+9/45\)。对每个角截面 \(R\) 或严格正，或该截面上两种输入均为零。平滑核足以作周期分部积分。
令 \(P=\iint dZ^2\)，于是
\[
        \int X_s\,ds/s\ \ge\ \tfrac89(I_0-P)-\tfrac4{45}\sqrt S\,\delta .         \tag{9}
\]

## 3　二元尺度积分

取 \(\epsilon=1/32,\ h(t)=(1/(1+t)-\epsilon)_+\)，记
\[
 a_0=\int_0^\infty h(t)\,dt=\log32-1+1/32<5/2,\qquad
 b_0=\int_0^\infty t h(t)\,dt=16-\log32-1/64<13 .
\]
对 \(w,k\ge0\) 令
\[
 \Phi(w,k)=k^2\int_0^{w/k}(w/k-t)h(t)\,dt,\qquad\Phi(w,0)=0 .
\]
这给出
\[
 a_0kw-b_0 k^2\le\Phi(w,k)\le a_0kw,\qquad
 \Phi_{ww}=h(w/k),\quad 0\le\Phi_{wk}\le a_0,\quad -2b_0\le\Phi_{kk}\le0 .
\]
两个混合估计可以对 \(z=w/k\) 直接算
\(\Phi_{wk}=\int_0^z(-t h'(t))dt,\ \Phi_{kk}=\int_0^z t^2 h'(t)dt\)。
因 \(\Phi_k(0,k)=0\)，还有 \(0\le\Phi_k(w,k)\le a_0w\)。
在 \(k=0,w>0\) 时取 \(h(w/k)=0\)。原点处用连续的一阶导数及有界的二阶导数沿线段积分。

记 \(Y=(W,L),\ Y_1=(U,V),\ D_1=Y_1-Y\)。
周期分部积分给
\[
 \int (Z,C)^{\mathsf T}\nabla^2\Phi(Y)(Z,C)=\int D_1\cdot\nabla\Phi(Y).
\]
左边保留 \(ww\) 项并付 \(2a_0|Z C|+2b_0 C^2\)。
右边把 \(\nabla\Phi(Y)\) 换成 \(\nabla\Phi(Y_1)\)，
沿线段积分只需再付 \(2a_0|(U-W)(V-L)|+2b_0(V-L)^2\)。
由于 \(s\partial_s Y_1=-2D_1\)，沿尺度积分得
\[
 P-\epsilon I_0
 \le\frac12\int\!\big[\Phi(G,H)-\Phi(\bar G,\bar H)\big]
       +\frac{a_0}2\sqrt S\,\delta+\frac{b_0}2\delta^2 .
\]
输入和圆平均两端用 \(L^2\) 收敛与至多线性增长的梯度。
对边界项，先用 \(0\le\Phi_k(w,k)\le a_0 w\) 删去 \(J\)，
代价至多 \(a_0 p\)（未乘 \(1/2\)）。余下用 \(\Phi\) 上下端的线性主项作差，得到
\[
 a_0\langle G-\bar G,|\Delta_\ell|_{\rm pt}\rangle+
 b_0\|\overline{|\Delta_\ell|_{\rm pt}}\|_2^2
 \le a_0\sqrt S\,\delta+b_0\delta^2.
\]
因此
\[
                 P\le I_0/32+a_0\sqrt S\,\delta+b_0\delta^2+a_0p/2 .              \tag{10}
\]
零角块大小完全没有代入 \(\sqrt S\)。

## 4　常数与应用

由 (8)–(10)，\(r_*^2=\delta^2+p\)，有
\[
 \frac{S}{54}\le
   \left(\frac{20}{9}+\frac4{45}+\frac56\right)\sqrt S\,r_*+
      \frac{104}{9}r_*^2 .
\]
若 \(r_*>0\)，代入 \(\sqrt S/r_*=174\) 检验二次式，得
\(S\le174^2 r_*^2<31000 r_*^2\)。若 \(r_*=0\) 则 \(S=0\)。
只取底空间为一点、\(B\ge\eta\)，已给非负实偶 Fourier 级数且 Fourier 系数非负时的近似投影估计。
这里 \(S\) 只读非零角频率，右侧 \(\delta^2\) 读全部频率。

对辅助圆用 [WILSON §3](../physical-idemaudit103/WILSON.md) 的次序。
固定整数方向、Fejér 阶数 \(N\) 和有限群阶数 \(q>2N\) 先过原两层极限，谱上阈值避开极限块根。
再令 \(q\to\infty\)，余类逐根精确，令 \(N\to\infty\)，Fejér 系数逐根趋一。
固定 \(\eta\) 时各项受常数乘 \(\sum_j\lambda_j^2\) 支配。最后除 \(\eta^2\)，
方向取 \((1,k,k^2)\) 送 \(k\to\infty\)，用每个非零整三元组仅有有限多个根。
从上方逼近 \(B\) 使等号归入低组，即得 (7)。三轴合用须有联合角色。

若沿用 [HEAT (G)](../physical-cosineaudit103/HEAT.md) 的 \(Z,Q,U,R_*\)，
令 \(\eta=(K(5t/4)/K(3t/2))^2\le R_*\)，取
\[
 B=\max\{2,(1+\sqrt{1+4R_*})/2\}.
\]
与 \((1-\sqrt\lambda)^2\) 相比，低组因子至多 \((1+\sqrt B)^2\)，高组至多
\(\eta(\sqrt B+1)/(B(\sqrt B-1))\le(1+\sqrt B)^2\)，用 \(B(B-1)\ge R_*\)。
因此同一三读数下
\[
           0\le Z(t)-\Re Z_\theta(t)\le2 e^{at} M(t)
                    \le 62000(1+\sqrt B)^2 Q .                              \tag{11}
\]
大 \(R_*\) 代价为 \(O(\sqrt{R_*})\)。没有得到绝对常数，也没有建立跨盒 Wilson 的初值或质量隙。
