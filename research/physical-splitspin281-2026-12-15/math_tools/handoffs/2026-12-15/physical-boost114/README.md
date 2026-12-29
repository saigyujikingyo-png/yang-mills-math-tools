# 第 114 轮独核　任意有界纵动量的逐行最低能量

沿用 [B16–B23](../physical-boundary114/PRIMITIVE.md) 和 [B24](../physical-boundary114/SHELL.md) 的同一张剩余表。固定 \(Y,Z>0\)，假定 [C15–C30](../physical-cusp114/README.md) 的条件成立，特别是 \(D=0\) 且非零纵标记非空。取 C25 的 \(0<\gamma<\infty\)。令 \(p_m=2\pi|m|/x\)，\(E_m(x)\) 为纵标记 \(m\ne0\) 中允许全部旁观标记的最低能量，空行记 \(+\infty\)。

**结论。** 对任意固定 \(P<\infty,\ P>0\)，有
\[
 \boxed{\quad
 \lim_{x\to\infty}\sup_{0<p_m\le P}
       \left|E_m(x)-\sqrt{\gamma^2+p_m^2}\right|=0 .
 \quad}                                                        \tag{U1}
\]
再用 [K52](../physical-cone110/EXCESS.md)，有
\[
 \boxed{\quad \lim_{L\to\infty}
       \sup_{\substack{x>0,\ m\ne0\\x+|m|\ge L}}
       \left|\frac{E_m(x)}{\sqrt{\gamma^2+p_m^2}}-1\right|=0 .
 \quad}                                                        \tag{U2}
\]
**定量加强。** §6 在目标纵长不变时另证
\[
        \sup_{0<p_m\le P}\left|E_m(x)-\sqrt{\gamma^2+p_m^2}\right|
                        =O_P((1+\log x)/x),\qquad x\to\infty .
\]
这条证明只需 §§1–3 的 U4–U8 及原实表接口，独立于 §§4–5 的二重积分变形。§7 进一步给出任意两行的定量热和比、固定整数间的一阶修正、\(m\) 在 \(\sqrt x\) 尺度上的局部高斯极限和全部固定阶矩。§8 另接 [B31](../physical-boundary114/BESSEL.md) 的初等积分恒等式，证明质量平方误差在 \(p_m=o((x/\log x)^{1/5})\) 内趋零，能量的绝对误差在 \(p_m=o((x/\log x)^{1/2})\) 内趋零，U2 有 \(O((\log L/L)^{1/3})\) 速度。

以上均为条件结论。未断言对任意增长的动量都能控制质量平方误差、指定旁观行的极限、最低根孤立或实际 Wilson 层满足前置假设。

证明的关键是只在实时间的一小段加权。先在实轴截断原始绕向，再用 [K58](../physical-cone110/SHELL.md) 将不同半径同时读成一个**固定实热时间、固定实空间、复平移**的函数。这个函数的复域上端由真实正热和给出。最后只变形鞍点附近的小矩形，逐面估算误差。全程不用对 \(\Phi_A\) 作解析延拓，也不用 B24。

## 1　取实时间权和固定的截断

由反射取 \(m>0\)。给定 \(H=P/\gamma\)，按目标纵长 \(x\) 及目标整数 \(m\) 记
\[
 h=\frac{2\pi m}{\gamma x}\in(0,H],\quad q=\sqrt{1+h^2},\quad
 \eta=h/q,\quad a=\frac1{2q^5},\quad
 Q(u)=\sqrt{1+h^2u^2},\qquad w(u)=uQ(u)-\tfrac a2(u-1)^2 .
\]
下文所有局部常数可对 \(0\le h\le H\) 统一，包括 \(h\to0\)。选一个充分大的固定 \(C\)，令
\[
 R=x/C^2,\quad N=\gamma R,\quad A=C^2R^2,\quad
 X(u)=x/u,\quad t=Ru,\quad
 I=\int_{1-\delta}^{1+\delta}\frac{X(u)}R\,e^{Nw(u)}
                 K_m(Ru;X(u))\,du ,\qquad 0<\delta<1/2 .           \tag{U3}
\]
这里 \(p_m(X(u))=\gamma h u\)。目标是 \(\log I/N\to0\)。实轴上预期的指数恰为 \(w(u)-uQ(u)=-a(u-1)^2/2\)，权函数无需在远端保持解析或衰减。

为明确常数次序，先取 \(W=2\sqrt{1+4H^2}\)，则 \(w(u)\le W\) 在 \(1/2\le u\le3/2\) 成立。取整数 \(J>4(W+2)\)、实数 \(V>2(W+2)\)，再选正数 \(T,C\) 满足
\[
 S=J^2(9/4+V^2),\quad T^2>S+5J^2,\qquad
 C>2T,\qquad \min\{4C/5,\ C^2/(16T^2\sqrt S)\}>W+2 .              \tag{U4}
\]
只在固定这些数之后才取 \(R\to\infty\)。下文取足够小的固定 \(\delta\)。

在 B17 的第 \(d\) 项把实位移改写为 \(R d v\)。积分的雅可比 \(R d\) 与 \(1/d\)、U3 的 \(1/R\) 恰好抵消，得到
\[
 I=\sum_{d=1}^{J} c_d(m)
  \int_{1-\delta}^{1+\delta}\int_{-V}^{V}
   e^{N(w(u)-ihu v)}
    \Phi_A\big(Rd\sqrt{u^2+v^2}\big)\,dv\,du+O(e^{-N}).            \tag{U5}
\]
确实 B17 可取 \(c=4\gamma/5\)。原支持在 \(d\le2C,\ |v|\le C\)，且 \(|c_d(m)|\le d\)。B23 取 \(\epsilon=\gamma/2\)，在 \(d>J\) 或 \(|v|>V\) 时，\(d\sqrt{u^2+v^2}/2>W+2\)，足以支付全部多项式。保留的矩形中 \(d\sqrt{u^2+v^2}<C\)。这一步不经过小时间端点。

## 2　同一个实空间上的解析替代

置 \(X_T=C^2R/T\)，在 \(\Re s<T^2,\ |\Re\sqrt{T^2-s}|<T\) 内取正实部平方根，定义
\[
 f(s)=G^{-iR\sqrt{T^2-s}/X_T}(RT;X_T)-G(\sqrt A;\sqrt A),\quad
 b_T(s)=\sqrt{T^2-(\Re\sqrt{T^2-s})^2}
       =\sqrt{\frac{T^2+\Re s-|T^2-s|}{2}} .
\]
由 [K4、K42](../physical-cone110/README.md) 的非零纵标记热和，\(f\) 在上述域全纯。需要两个不同的估计。

1. 对 \(s\in[1/4,S]\) 实，有
\[
        f(s)=\Phi_A(R\sqrt s)+O(e^{-N(W+1)}) .                    \tag{U6}
\]
   在 K58 中取原时间参数 \(R\sqrt s\)，双曲余弦 \(T/\sqrt s\)，双曲正弦 \(\sqrt{T^2-s}/\sqrt s\)，原空间 \(X_T\)。换轴后实时间为 \(U=C^2R/\sqrt s\)，实空间为 \(R\sqrt s\)，虚位移模与时间之比 \(\lambda=\sqrt{1-s/T^2}\)。去缝的绝对费用不超过 \(2M((1-\lambda)U;R\sqrt s)\)，因为 \(E\ge |p|\)。有 \(1-\lambda\ge1/(8T^2)\)，C25 给最低能量至少 \(\gamma/2\)，留一个热时间付 \(M(1;R\sqrt s)=O(R^2)\)，再用 U4 即得。此论证对任一固定的实紧段 \(s\in[s_-,S]\) 同样成立，只需把 U4 分母 \(16\) 换成 \(4/s_-\)。

2. 对上述复域内的每个固定紧集，有
\[
                      |f(s)|\le e^{-Nb_T(s)+o(N)}                 \tag{U7}
\]
   且余量一致。在零角先用 C17 和 C25 把方形差上控为 \(2M(RT;X_T)\le e^{-NT+o(N)}\)。其余部分只需估计非零纵标记热和。由 C28 第一式，\(E_i^2-p_i^2\ge\gamma^2-o(1)\) 对这些根同时成立。写 \(\xi=|\Re\sqrt{T^2-s}|\)，则
\[
  (T-1/R)E_i-\xi|p_i|
       \ge\sqrt{\gamma^2-o(1)}\sqrt{(T-1/R)^2-\xi^2}.
\]
   留下的 \(M(1;X_T)=O(R^2)\) 可吸收。也可只用 C30 估有界 \(|p_i|\)，较大动量用 \(E_i\ge |p_i|\) 和紧集上的 \(T-\xi>0\)。这给出 U7，未假设复形状上的最低能量或指数率。

用 U6 在 U5 的**实矩形**将 \(\Phi_A\) 换成 \(f(d^2(u^2+v^2))\)，总误差为 \(O(e^{-N})\)。后面的复变形只作用于替换所得的积分。

## 3　先移位移积分，再去掉非主绕向和远弧

令
\[
 z_0(u)=\frac{hu^2}{Q(u)},\qquad \rho(u)=\frac u{Q(u)},\qquad
 u^2-z_0(u)^2=\rho(u)^2,\qquad uQ(u)-hu z_0(u)=\rho(u).
\]
对每个实 \(u\)，将 \(v\) 积分向下移 \(i z_0(u)\)。在整个移线矩形中写复位移为 \(v-i z\)，\(|v|\le V,\ 0\le z\le z_0(u)\)，取 \(s=d^2(u^2+(v-i z)^2)\)。有 \(\Re s\le S\)，且
\[
 \begin{split}
 b_T(s)^2
 &\ge \Re s-\frac{(\Im s)^2}{4(T^2-\Re s)}
 \ge d^2(u^2-z^2+v^2/2).
 \end{split}                                                     \tag{U8}
\]
最后一步因 \(d^2z^2/(T^2-S)<1/2\)。故整个变形在 U7 的紧集内。竖边上实指数除以 \(N\) 至多 \(W-dV/\sqrt2+o(1)<-1\)。下横边上至多
\[
       -\tfrac a2(u-1)^2+\rho(u)-d\sqrt{\rho(u)^2+v^2/2}+o(1).
\]
于是 \(d\ge2\) 以及 \(d=1,\ |v|\ge\delta\) 的贡献均为 \(O(e^{-c_\delta N})\)，其中 \(c_\delta>0\) 可在下文减小。这里只剩 \(c_1(m)=1\)。令复变量 \(z=i(v-i z_0(u))=z_0(u)+iv\)，得到
\[
 I=\int_{\Sigma_0} e^{N(w(u)-hu z)} f(u^2-z^2)
                  \frac{du\wedge dz}{i} +O(e^{-c_\delta N}),       \tag{U9}
\]
其中 \(\Sigma_0\) 参数为 \(u=1+X,\ z=z_0(u)+iY,\ |X|,|Y|\le\delta\)，按 \(dX\,dY\) 正定向。

## 4　小矩形转成实半径和复角

记 \(r_0=1/q,\ \beta_0=\operatorname{arsinh}h\)。在 \((u,z)=(1,\eta)\) 附近用全纯坐标
\[
       l=u-1,\quad b=z-z_0(u),\quad s=u^2-z^2,\quad
       F(u,z)=w(u)-hu z-\sqrt s .
\]
根号取 \(r_0\) 附近的分支。直接配方给出
\[
 \begin{split}
 F&=-\tfrac a2 l^2+\frac{Q(u)^2 b^2}{uQ(u)-hu z+\sqrt s}
    =-\tfrac a2 l^2+\tfrac{q^3}{2} b^2+O((|l|+|b|)^3),\\
 s&=q^{-2}+2(q^{-4}l-\eta b)+O((|l|+|b|)^2).
 \end{split}                                                     \tag{U10}
\]
这里 \(z_0'(1)=\eta(1+q^{-2})\)，所以 \(1-\eta z_0'(1)=q^{-4}\)。

对实 \(r,\beta\) 写
\[
   L(r,\beta)=w(r\cosh\beta)-h r^2\cosh\beta\sinh\beta .
\]
则 \(L(r_0,\beta_0)=r_0\)，\(L_\beta(r_0,\beta_0)=0\)。固定半径的 \(\beta\) 切向在 \((l,b)\) 坐标为 \((\eta,q^{-4})\)，故
\[
      L_{\beta\beta}(r_0,\beta_0)=q^{-5}-a\eta^2
                       =q^{-5}(1-\eta^2/2)>0 .
\]
存在唯一局部实解析函数 \(\beta(r)\) 经过 \(\beta_0\) 且 \(L_\beta(r,\beta(r))=0\)。沿此曲线，U10 给一阶关系 \(db=a h\,dl\)，于是 \(dr=\kappa\,dl\)，其中
\[
              \kappa=q^{-3}-a h^2=q^{-3}(1-\eta^2/2)>0 .
\]
定义终面 \(\Sigma_1\) 仍用 \(|X|,|Y|\le\delta\)，取
\[
    r=r_0+\kappa X,\quad \theta=q^4Y,\quad
    u=r\cosh(\beta(r)+i\theta),\qquad z=r\sinh(\beta(r)+i\theta).
                                                                    \tag{U11}
\]
此时 \(s=r^2\) 为实，且 \(du\wedge dz/i=r\,dr\wedge d\theta\) 保持正定向。U11 在 \((l,b)\) 中的一阶部分为 \((X+i h q^3Y,\ a h X+iY)\)。

**核对四个边面。** 在 \((l,b)\) 中对两张参数面作直线同伦，参数 \(\tau\in[0,1]\)。其一阶部分为
\[
                (X+i\tau h q^3Y,\ \tau a h X+iY).
\]
实指数上端所用的 \(b_T\) 与解析根号有差。令 \(s_0=q^{-2}\)，由实 Taylor 展开，
\[
   \Re\sqrt s-b_T(s)=\frac{q^3}{8}
         \frac{T^2}{T^2-s_0}(\Im s)^2+O(|s-s_0|^3).
\]
用 U10 与 \(\Im s=-2\eta(1-\tau)Y+O((|X|+|Y|)^2)\)，记
\[
          A_0=a h^2q^3=\eta^2/2,\qquad
          B_0=\frac{\eta^2T^2}{T^2-q^{-2}}<1 .
\]
最后一个严格号恰由 \(T>1\) 给出。得到
\[
 \begin{split}
  2\{\Re(w(u)-hu z)-b_T(s)\}
    ={}&-a(1-A_0\tau^2)X^2\\
       &-q^3[1-A_0\tau^2-B_0(1-\tau)^2]Y^2
                      +O((|X|+|Y|)^3).
 \end{split}                                                     \tag{U12}
\]
因 \(A_0\tau^2+B_0(1-\tau)^2\le\max(A_0,B_0)<1\)，二次型一致严格负定。所有局部半径、导数界及严格余量对 \(h\in[0,H]\) 取紧性即可统一。缩小 \(\delta\) 后同伦留在 U7 的全纯域，U12 在 \(\max(|X|,|Y|)=\delta\) 时上端严格负。全纯二形式闭合，对参数立方体用 Stokes 公式，四个边面的雅可比一致有界，由 U7 各只耗 \(O(e^{-c_\delta N})\)。故 U9 可把 \(\Sigma_0\) 换成 \(\Sigma_1\)。

## 5　正角积分和逐行结论

在终面，缩小 \(\delta\) 使 \(r\in[r_0-\kappa\delta,r_0+\kappa\delta]\) 始终满足 \(r>0,\ r/C<1/\sqrt2\) 且 \(r^2<S\)。此处 \(r^2\) 可以小于 \(1/4\)。直接按 U6 的换轴，用 \(1-\lambda\ge r^2/(2T^2)\)，得到
\[
  |f(r^2)-\Phi_A(Rr)|
      \le \exp[-N C^2r/(4T^2)+o(N)] .
\]
因 \(C>2T\) 且 \(r\) 在正紧段，由 B21 有 \(f(r^2)>0\) 及 \(\log f(r^2)/N=-r+o(1)\) 一致成立。这里 \(f\) 在实轴取实值，由虚位移的实指数及反射可见。

在这个实半径段上 \(L_{\beta\beta}(r,\beta(r))\) 一致严格正。缩小 \(\delta\) 后有
\[
 \int_{-q^4\delta}^{q^4\delta}e^{N L(r,\beta(r)+i\theta)}\,d\theta
 =e^{N L(r,\beta(r))}
        \sqrt{\frac{2\pi}{N L_{\beta\beta}(r,\beta(r))}}\,(1+o(1)).
                                                                    \tag{U13}
\]
线性项为零，实部的二次项为 \(-L_{\beta\beta}\theta^2/2\)，三阶余项统一有界。换元 \(\sqrt N\theta\) 后用高斯支配即得一致余量。积分由共轭对称为实，故充分大时在整段上为正。此处不需要远角的保号。

将 U13 乘 \(r f(r^2)\) 后积分。在 \(r_0\) 有 \(L(r_0,\beta_0)-r_0=0\)，取任意小的固定邻域给出 \(\liminf N^{-1}\log I\ge0\)。严格指数小的边界及远弧误差不影响下端。反向上端可由 U3 和 C30 得到，留一个时间单位付 \(M(1;X(u))=O(R^2)\)，归一对数上端为
\[
                     w(u)-uQ(u)=-a(u-1)^2/2 .
\]
因此 \(N^{-1}\log I\to0\)，在离 \(u=1\) 任意固定正距离的部分有严格指数损失。

若沿一列有 \(E_m(x)\ge\gamma q+\epsilon\)，按 [K7](../physical-cone110/README.md) 在 \(u=1\) 的某固定邻域有 \(E_m(X(u))\ge\gamma Q(u)+\epsilon/2\)，因为倍率趋一且 \(h\) 有界。空行在整个区间均为空。于是 U3 的近段上端也严格下降，矛盾。另一方向由 C30，故 U1 成立。取 \(m\) 固定再用 K7，得每个 \(m\ne0\) 在全部 \(x>0\) 都有根。

最后若 \(p_m\to\infty,\ |m|\to\infty\)，固定 \(P>0\) 并取 \(X=2\pi |m|/P\ge x\)。由 K52 和 U1（此处 K7 也足够），
\[
  1\le \frac{E_m(x)}{p_m}\le
     1+\frac{E_m(X)-P}{P}
      \longrightarrow_{\text{右端}}\sqrt{1+\gamma^2/P^2}.
\]
再送 \(P\to\infty\)。在 \(x+|m|\to\infty\) 下，动量有界的子列必有 \(x\to\infty\)，直接用 U1，动量趋无穷的子列必有 \(|m|\to\infty\)。于是得到 U2。

## 6　保持目标纵长不变的另一证明与误差界

这一节可以直接接在 U8 后。只用 \(u=1\)，不对 \(u\) 积分。思路是把 \(f\) 再展开成辅助空间 \(X_T\) 上的真实正热和，允许每个辅助纵动量分别选择一条短移线。先给不依赖 U1 的实轴定量界。

### 6.1　两向伸长和定量锥界

写 \(e_*(x)=\min_{m_i\ne0}E_i(x)\)。有
\[
           |e_*(x)-\gamma|\lesssim (1+\log x)/x\qquad (x\ge1).   \tag{U14}
\]
由 C20 送 \(k\to\infty\) 及 \(b(x)=x e_*(x)=O(x)\) 得 \(e_*(x)\le\gamma+O((1+\log x)/x)\)。另一向在 B20 和 C17 取短边 \(x/2\)、长边 \(2x\)，得
\[
  e^{-(x/2)e_*(x)}
  \le M(x/2;x)
  \le 2M(x/2;2x)+2M(x;x/2).
\]
由 C25 和固定时间二次上端，末项对左边指数小。第一项至多 \(C x^2 e^{-(x/2)e_*(2x)}\)，故 \(e_*(2x)\le e_*(x)+O((1+\log x)/x)\)。沿二进层相加，再用 C25 即得 U14。

对任一纵标记非零的根，取 \(p_i=2\pi|m_i|/x,\ g=\sqrt{1+p_i^2/\gamma^2}\)。对 \(x\) 充分大，有
\[
       E_i(x)\ge \gamma g-C_0\frac{1+\log x+\log g}{xg}.           \tag{U15}
\]
事实上在 [C29](../physical-cusp114/README.md) 的前几步取 \(t=x/2,\ s=g+p_i/\gamma\)。保留一根，反射到正纵向，有
\[
 (1-e^{-3\pi/s})e^{-t(gE_i-p_i^2/\gamma)}
        \le \mathcal D(t,2gt)+M(t;2t)
        \le 2M(t;2gt)+M(t;2t)
        \le C_1(1+gt)^{C_2}e^{-\gamma t}.
\]
第二步用 C17，末步由 U14 对 \(X\ge2t\) 得
\(M(t;X)\le C(1+X)^2 e^{-(t-1)e_*(X)}\le C(1+X)^{C_2}e^{-\gamma t}\)。
又 \(1-e^{-3\pi/s}\ge (1-e^{-3\pi})/s\) 且 \(s\le2g\)。取对数即得 U15。这里从 C29 的精确比较开始，未把其中最终的 \(C_s\) 视作与 \(s\) 无关。

### 6.2　实半径处的热和集中在唯一辅助动量

继续记 \(r_0=1/q,\ \eta=h/q\)。令
\[
       D_1=\sqrt{T^2-1},\qquad b_*=\sqrt{T^2-r_0^2},\qquad
       p_*=\frac{b_*}{r_0}=\sqrt{T^2q^2-1}.
\]
本节单写 \(p_j=2\pi m_j/(\gamma X_T)\) 为**有符号、已除以 \(\gamma\)** 的辅助动量，\(e_j=E_j(X_T)/\gamma\)。由 K4 直接写
\[
   f(s)=c_0+\sum_{m_j\ne0}e^{N[-T e_j+p_j\sqrt{T^2-s}]},\qquad
   |c_0|\le3M(RT;X_T).                                           \tag{U16}
\]
常数项是零角方形差减 \(M(RT;X_T)\)。在 \(s=r_0^2\)，B20、U14 和 U6 的去缝估计给某个固定 \(B\) 使
\[
                       e^{Nr_0} f(r_0^2)\ge N^{-B}.               \tag{U17}
\]
具体用短边 \(Rr_0\)、长边 \(C^2R/r_0\)。B20 的正项至少
\(\exp[-Rr_0 e_*(C^2R/(2r_0))]\ge e^{-Nr_0}N^{-O(1)}\)。
另一项的时间为 \(C^2R/(2r_0)\)，指数严格较小。去缝误差由 \(1-\sqrt{1-r_0^2/T^2}\ge r_0^2/(2T^2)\) 上控为
\(\exp[-NC^2r_0/(4T^2)+o(N)]\)。因 \(C>2T\)，两笔均可吸收。

函数
\[
                  F_*(p)=T\sqrt{1+p^2}-b_*p-r_0
\]
严格凸，在 \(p_*\) 处最小值和一阶导数均为零。对固定的充分大 \(K\)，记 \(w_N=K\sqrt{\log N/N}\)。则
\[
       \sum_{|p_j-p_*|\le w_N}
               e^{N(r_0-T e_j+b_*p_j)}\ \ge\ \tfrac12 N^{-B}.     \tag{U18}
\]
证明时先取充分大的固定 \(P_1>\max_{0\le h\le H}p_*+1\)。在 \(|p_j|>P_1\) 用 \(e_j\ge |p_j|\) 以及 \(T-b_*>0\) 的一致下端。留一单位热时间支付 \(M(1;X_T)=O(R^2)\)，使此尾指数小。在 \(|p_j|\le P_1\) 上，U15 给 \(e_j\ge\sqrt{1+p_j^2}-O(\log N/N)\)。同样留一单位热时间后，窗外总和至多
\[
        N^{B_1}\exp[-c N w_N^2]
\]
其中 \(B_1\) 固定，\(c>0\) 来自 \(F_*''\) 在该紧段的下端。取 \(cK^2>B_1+B+2\)，再用 U16 的常数项指数小，即得 U18。

### 6.3　只给近窗中的每一项重选移线

目标是 \(J_m=e^{Nq}(x/R)K_m(R;x)\)。U5–U8 的估计逐个实 \(u\) 成立，直接取 \(u=1\)。去掉其他 \(d\) 及实部 \(|v|\ge\epsilon\) 的远弧，保留 \(d=1\)。对固定充分小的 \(\epsilon>0\)，得到
\[
  J_m=e^{Nq}\int_{-\epsilon-i\eta}^{\epsilon-i\eta}
      e^{-iNh v} f(1+v^2)\,dv+O(e^{-c_\epsilon N}).               \tag{U19}
\]
将 U16 代入。负 \(p_j\) 和常数项用 \(T>r_0\) 直接支付。对正 \(p_j\)，在此线段有
\(\Re\sqrt{D_1^2-v^2}\le b_*\)，由 U8 得到，且 \(q-h\eta=r_0\)。因此对任何固定小 \(\alpha>0\)，\(|p_j-p_*|>\alpha\) 的项按 U18 的尾估计为指数小。**此处保留的是固定宽窗**，不能因 U18 的窄窗外只剩小幂次便直接把它们丢掉。

取 \(\alpha\) 足够小使 \(|p-p_*|\le\alpha\) 蕴含 \(p>h\)，这在紧段上一致可行，因为 \(p_*^2-h^2=D_1^2q^2\)。对这些项分别令
\[
    z_p=\frac{hD_1}{\sqrt{p^2-h^2}},\qquad
    \Psi_p(v)=p\sqrt{D_1^2-v^2}-ihv .
\]
有 \(z_{p_*}=\eta\)。将各自的积分线从 \(-i\eta\) 移至 \(-iz_p\)，保持实部区间不变。两竖边的总费用为 \(O(e^{-cN})\)。确实原端点上
\[
     q-T\sqrt{1+p^2}+\Re\Psi_p(\pm\epsilon-i\eta)
       \le -F_*(p)-p\big[b_*-\Re\sqrt{D_1^2-(\pm\epsilon-i\eta)^2}\big]
       <0 .
\]
方括号在固定 \(\epsilon\) 下由 U8 有一致正下端。先固定 \(\epsilon\)，再缩小 \(\alpha\)，连续性使两条竖边保留严格余量。U15 和 \(M(1;X_T)=O(R^2)\) 于是支付全部副本。原线段上换序由 U16 绝对收敛得到，移线在各个解析指数项上进行。

在新中点有
\[
    \Psi'_p(-iz_p)=0,\quad \Psi_p(-iz_p)=D_1\sqrt{p^2-h^2},\quad
   -\Psi_p''(-iz_p)=\frac{pD_1^2}{(D_1^2+z_p^2)^{3/2}}=:d_p>0 .
\]
这些量及三阶导数在所用紧段上一致受控，\(d_p\) 一致离零。可先在较宽的固定 \(p\) 邻域选取高斯估计所需的 \(\epsilon\)，然后再按端点条件缩小 \(\alpha\)。由共轭对称和高斯支配，
\[
   \int_{-\epsilon-iz_p}^{\epsilon-iz_p}e^{N\Psi_p(v)}\,dv
      =\sqrt{\frac{2\pi}{Nd_p}}\,
         e^{ND_1\sqrt{p^2-h^2}}(1+o(1))                           \tag{U20}
\]
对全部保留项一致为正。特别得到逐行的正和公式
\[
 J_m=(1+o(1))\!
      \sum_{|p_j-p_*|\le\alpha}\sqrt{\frac{2\pi}{Nd_{p_j}}}
      \exp\!\left[N\big(q-T e_j+D_1\sqrt{p_j^2-h^2}\big)\right]
       +O(e^{-c N}).
\]

### 6.4　将正和与窄窗对齐

此时可以只保留 U18 的窄窗。两套归一指数之差为
\[
  \Lambda(p)=b_*p-h\eta-D_1\sqrt{p^2-h^2},\qquad
  \Lambda(p_*)=\Lambda'(p_*)=0,\quad
  \Lambda''(p)=\frac{D_1 h^2}{(p^2-h^2)^{3/2}}\ge0 .
\]
二阶导数一致有界，故窗内 \(0\le N\Lambda(p)\le C_3\log N\)。U18 和 U20 给 \(J_m\ge N^{-B_2}\) 对某个固定 \(B_2\) 成立。由 U15 也有 \(J_m\le N^{B_3}\)。最后用真实热和
\[
       K_m(R;x)\le M(1;x)e^{-(R-1)E_m(x)},\qquad M(1;x)=O(x^2).
\]
因 \(x=C^2R\)，下端迫使该行存在并给 \(E_m(x)\le\gamma q+O_H((1+\log x)/x)\)。与 U15 合并得
\[
 \boxed{\quad
  \sup_{0<p_m\le P}\!
      \left| E_m(x)-\sqrt{\gamma^2+p_m^2}\right|
                 \lesssim_P (1+\log x)/x \qquad (x\to\infty).
 \quad}                                                         \tag{U21}
\]
同样得到有界动量内 \(E_m(x)^2-p_m^2=\gamma^2+O_P((1+\log x)/x)\)。U21 直接推出 U1，U2 的证明不变。

## 7　热和比、固定整数的修正和局部高斯极限

保留 §6 的 \(C,T,R=x/C^2,\ N=\gamma R\)。允许 \(m=0\)，并记
\[
 L_m=K_m(R;x)-{\bf1}_{m=0}G(\sqrt A;\sqrt A),\qquad
 \sigma_m=\left(\frac{2\pi m}{\gamma x}\right)^2,\qquad
 c_G=\frac{2\pi^2}{\gamma C^2}.
\]
这里 \(c_G\) 只作高斯常数。在 B17 中 \(\Phi_A(x)=0\)，正好留下上述 \(L_0\)。因此 U19 的左侧改成 \(e^{Nq}(x/R)L_m\) 后也适用于 \(m=0\)，此时 \(h=0,\ \eta=0\)。U16–U20 的正下端均无须预知 \(L_0\) 的符号。下文有 \(L_m>0\) 对所有整数及充分大的 \(x\) 成立。对非零整数直接用 U1 和 K7 对固定整数的存在性，对零整数用本节的正和。

对 \(\sigma_m,\sigma_n\le H^2\) 同时有
\[
 \boxed{\quad
 \log\frac{L_n}{L_m}
  =-N\big(\sqrt{1+\sigma_n}-\sqrt{1+\sigma_m}\big)
     +O_H\big(\sqrt{N\log N}\,|\sigma_n-\sigma_m|+e^{-cN}\big).
 \quad}                                                         \tag{U22}
\]
这给 [B30](../physical-boundary114/BESSEL.md) 的定量加强，本节从移线公式独立证明，不用 Bessel 渐近。特别是 \(n=m+k,\ k=o(\sqrt{x/\log x})\) 时，热和比除以首项指数趋于一。在固定整数上还有
\[
              \frac{L_n}{L_m}
           =1-c_G\frac{n^2-m^2}{x}
              +O_{m,n}(\sqrt{\log x}/x^{3/2}).                    \tag{U23}
\]

### 7.1　按动量平方对正和求导

对 \(0\le h\le H\) 的全部实数沿用 §6 的 \(q,\eta,b_*,p_*\)，把 \(\sigma=h^2\) 作为变量。U17、U18 只在辅助空间 \(X_T\) 读数，和 \(m\) 的取整无关，故在该实区间一致成立。取 §6.3 允许的小常数 \(\alpha\)，再取光滑函数 \(0\le\chi\le1\)，在 \([-\alpha/2,\alpha/2]\) 为一、支撑于 \((-\alpha,\alpha)\)。写
\[
 \begin{split}
  B_N(p,h)&=\sqrt N\int_{-\epsilon}^{\epsilon}
        \exp\!\left(N[\Psi_p(v-iz_p)-D_1\sqrt{p^2-h^2}]\right)\,dv,\\
  S_N(\sigma)&=\frac1{\sqrt N}\sum_j
       \chi(p_j-p_*)\, B_N(p_j,h)\,
       \exp\!\left[N\big(q-T e_j+D_1\sqrt{p_j^2-h^2}\big)\right].
 \end{split}                                                     \tag{U24}
\]
只在截断支撑内计算根号。这里 \(B_N\) 保留**精确积分**。把 U20 前的移线用于每个保留项，对 \(\alpha/2\le|p_j-p_*|\le\alpha\) 用 U18 的固定宽窗外估计。由 §6.4 的 \(\Lambda\ge0\)，改成光滑截断只耗指数小量，故
\[
   e^{N\sqrt{1+\sigma_m}}\frac{x}{R}L_m=S_N(\sigma_m)+O(e^{-cN}),
      \qquad N^{-B_2}\lesssim S_N(\sigma)\lesssim N^{B_3}.          \tag{U25}
\]
两端多项式界对所有实 \(\sigma\in[0,H^2]\) 一致。下端仍用 U18 的窄窗，上端直接用 U15、U16 及 \(\Lambda\ge0\)。

在支撑上 \(B_N\) 一致有正下端和有限上端，且 \(\partial_\sigma B_N\) 一致有界。前两项由 U20，导数可直接在 U24 第一式中验证。其方括号记作 \(b(v,p,h)\)，对每个 \(h\) 有 \(b(0,p,h)=\partial_v b(0,p,h)=0\)，因而 \(\partial_h^j b=O(v^2)\) 对 \(j=1,2\) 一致。由 \(\Re b\le-cv^2\)，两次求导的绝对积分均由
\[
     \sqrt N\int_{\mathbb R}
       (1+Nv^2+N^2 v^4)e^{-cNv^2}\,dv=O(1)
\]
控制。将 \(h\) 取负、同时令 \(v\) 反号可见 \(B_N\) 关于 \(h\) 为偶函数。靠近 \(h=0\) 时可把 \(p\) 邻域略微放宽并保持 \(p>|h|\)，故 \(\partial_h B_N=O(|h|)\)，给出所需的 \(\sigma\) 导数界。

U24 中指数除以 \(N\) 后的导数为
\[
                \frac1{2q}-\frac{D_1}{2\sqrt{p_j^2-h^2}}.
\]
在 \(p_j=p_*\) 处恰为零，支撑内绝对值至多 \(C|p_j-p_*|\)。U18 的估计允许将 \(K\) 再增大，使 \(|p_j-p_*|>K\sqrt{\log N/N}\) 处的贡献，连同一阶导数一起，均为 \(O(N^{-B_2-2})\)。确实 \(\Lambda\ge0\)，求导只多付 \(O(N)\) 和截断导数，后者在离中心固定距离处。其余项用上面的消失及正权求和，得
\[
                   |\partial_\sigma\log S_N(\sigma)|
                                 \lesssim_H\sqrt{N\log N}.
\]
固定 \(N\) 的换序由有界辅助动量窗和正热和支配。积分此式再用 U25 即 U22。这里没有对仅知 \(1+o(1)\) 的渐近式求导。

### 7.2　整数分布与方形差的常数

对所有 \(\sigma_m\le H^2\)，把 U22 的分母行取为零、分子行取为 \(m\)，得到
\[
 \log\frac{L_m}{L_0}
   =-c_G m^2/x+
     O_H\!\left(\frac{m^4}{x^3}
       +\frac{m^2}{x}\sqrt{\frac{\log x}{x}}+e^{-cx}\right).
                                                                    \tag{U26}
\]
因此 \(L_m/L_0\sim\exp(-c_G m^2/x)\) 一致到任意
\(|m|\le o(x^{3/4}/(\log x)^{1/4})\)。同时由未经展开的 U22 有
\(L_m/L_0\lesssim e^{-c m^2/x}\) 在整个有界动量段成立。
给定 \(k\ge0\) 固定，用 \(|e^a-e^b|\le|a-b|\max(e^a,e^b)\) 及 U26 可得
\[
 \sum_{m\in\mathbb Z}(1+|m|/\sqrt x)^k
     \left|\frac{L_m}{L_0}-e^{-c_Gm^2/x}\right|\lesssim_k\sqrt{\log x}.
\]
这里 \(\sigma_m>H^2\) 的高斯尾指数小。真实尾由 C28 和 \(p_m>P\) 给出 \(E_i\ge\gamma+c\)，用 \(|m|\le xE_i/(2\pi)\) 和两个单位热时间吸收幂以及 \(M(1;x)\)，再由 U25 在零点的下端可得相同结论。

又 \(\Phi_A(R)=\sum_m L_m=M(R;x)+L_0\)，故高斯 Riemann 和给出
\[
 \boxed{\quad
     \frac{L_0}{\Phi_A(R)}
       =\sqrt{\frac{2\pi}{\gamma C^2 x}}\,
          \big(1+O(\sqrt{\log x/x})\big).
 \quad}                                                         \tag{U27}
\]
归一后 \(m/\sqrt x\) 的密度极限为
\(\sqrt{c_G/\pi}\,e^{-c_G y^2}\)，全部固定阶矩收敛。严格地说，上述加权绝对差除以 \(\sqrt x\) 给 \(O_k(\sqrt{\log x/x})\)，且对各个 \(m\) 用 U26 及高斯上端得到
\[
 \sup_m\left|
     \sqrt x\frac{L_m}{\Phi_A(R)}
        -\sqrt{\frac{c_G}{\pi}}e^{-c_Gm^2/x}\right|
                           =O(\sqrt{\log x/x}).
\]
若只计 \(m\ne0\) 的真实热和，归一常数改成 \(M(R;x)\)，同一局部结论在非零整数上一致，矩极限不变。零整数处始终使用扣过同面积方形项的 \(L_0\)，未对原始 \(K_0\) 施加正性。

## 8　允许动量增大的误差界

本节使用 U14、U15 和 [B31](../physical-boundary114/BESSEL.md) 的实半圆积分恒等式。重新选择 \(T,C\)，不给前文的固定紧段余项增加量词。这里 \(p_m=2\pi|m|/x\)，\(h=p_m/\gamma,\ q=\sqrt{1+h^2}\)。存在只依赖固定表和旁观边的 \(c,c_1,c_2>0\)，使对充分大 \(x\) 和全部 \(m\ne0\) 有
\[
 \boxed{\quad
    q^5\log x\le c x
    \quad\Longrightarrow\quad
   -c_1\frac{\log x}{xq}
    \le E_m(x)-\gamma q
    \le c_2\frac{q^4\log x}{x}.
 \quad}                                                          \tag{U28}
\]
进而
\[
 \boxed{\quad
    \sup_{\substack{x>0,\ m\ne0\\x+|m|\ge L}}
    \left|\frac{E_m(x)}{\gamma q}-1\right|
              \lesssim(\log L/L)^{1/3}\qquad (L\to\infty).
 \quad}                                                          \tag{U29}
\]
右端常数无需预选任何动量上限。以下字母 \(B\) 表示固定的有限幂，在不同上端可增大。所有多项式费用写成 \(x^B\)。

### 8.1　让半圆半径随目标动量选择

取
\[
  T=4q,\qquad C=8T,\qquad R=x/C^2,\quad N=\gamma R,\quad
  X_T=x/T,\qquad A=Rx .
\]
将 U28 的小常数条件等价地写成 \(N\ge K_0 q^3\log x\)，\(K_0\) 为最后选定的充分大常数。证明中的幂次与其他常数先在 \(K_0\ge1\) 下选择。特别 \(q\le x,\ T,C\lesssim x\)，\(R/q,\ X_T\) 一致趋无穷。写 \(r_0=1/q,\ \eta=h/q\)，沿用 §6 的 \(b_*,p_*,D_1\)。

在 B17 改变量为 \(Rd v\)，半径为 \(Rs\)，\(s=d\sqrt{1+v^2}\)。在 \(T\le s\le C\)，有 \(x/s\ge Rs\)，由 U14 和 C17，
\[
             \Phi_A(Rs)\le 2M(Rs;x/s)\le x^B e^{-Ns}.
\]
原支持 \(d,|v|\le C\)，截去 \(s\ge T\) 仅耗 \(x^B e^{-NT}\)。B17 的初始误差乘 \(x/R\) 也在这个界内。

在 \(r_0\le s\le T\) 上以 §2 的 \(f(s^2)\) 代换，在 \(s=T\) 取零角连续值。K58 换轴后时间 \(U=x/s\)，空间 \(Rs\)，虚位移比 \(\lambda=\sqrt{1-s^2/T^2}\)。这里需要比 U6 更强的去缝上端。因 \(Rs\ge R/q\to\infty\)，C28 给所有相关根 \(E_i^2-p_i^2\ge\gamma^2/2\)，其中 \(p_i\) 暂为有量纲动量。又
\[
             (U-1)^2-\lambda^2 U^2=x^2/T^2-2x/s+1
                          \ge x^2/(2T^2)
\]
由 \(x\ge4T^2q\) 可见。留一个单位热时间支付 \(M(1;Rs)\)，余下指数至少 \(\gamma x/(2T)=32NT\)。所以
\[
           |f(s^2)-\Phi_A(Rs)|\le x^B e^{-32NT}.                  \tag{U30}
\]
在 \(s=r_0\) 处由 B20、U14 与 U30 得 \(e^{Nr_0} f(r_0^2)\ge x^{-B}\)。具体地，B20 保留的最小根在纵长 \(x/(2r_0)\)，对数损失 \(O(Rr_0^2\log x/x)=O(\log x)\)。反向项的时间是 \(x/(2r_0)\)，按 C25 和 \(Rr_0\to\infty\) 指数小。

改记 \(p_j=2\pi|m_j|/(\gamma X_T)>0,\ e_j=E_j(X_T)/\gamma\)，含原两种符号的每一副本。由反射，U16 的指数项可以换成 \(\cosh(Np_j\sqrt{T^2-s^2})\)。在每个 \(d<T\) 取实半圆半径 \(a_d=\sqrt{T^2/d^2-1}\)，用 B31 得
\[
 \begin{split}
  \frac{x}{R} K_m(R;x)
   &=\sum_{1\le d<T} c_d(m)
      \sum_{p_j>h/d} e^{-NT e_j}
        \pi N a_d^2 d p_j\,\frac{I_1(Z_{dj})}{Z_{dj}}
               +O(x^B e^{-NT}),\\
 Z_{dj}&=N\sqrt{T^2-d^2}\sqrt{p_j^2-h^2/d^2}.
 \end{split}                                                     \tag{U31}
\]
若 \(T\) 为整数，\(d=T\) 的积分区间长度为零。每个固定 \(x,d\) 的逐项积分由 \(s=d\) 时的正热和支配。B31 的余项、虚轴及零参数部分和 U16 的常数项，至多付 \(x^B\sum_j(1+p_j)e^{-NT e_j}\)。用 \(p_j\le e_j\) 留两个单位热时间，再用 U14 和 \(RT/X_T=1/64\)，得 \(x^B e^{-NT}\)。这里直接重估了所有含 \(T\) 的费用。

### 8.2　统一支付热尾和非主绕向

写 \(g(p)=\sqrt{1+p^2}\)。U15 和 \(RT/X_T=1/64\) 给所有 \(p_j\)
\[
               NT e_j\ge NT g(p_j)-B\log x .
\]
因为 \((\log g)/g\) 有界。为了求和，实际可先留
\(\tau=1/(\gamma Tq)\) 的热时间。由 K7，
\[
  \sum_j(1+p_j)e^{-\tau E_j(X_T)}
  \lesssim(1+Tq)M(\tau/2;X_T)
  \le C'(1+Tq)M(\tau/(2X_T);1)\le x^B .
\]
因此估余下指数只额外付 \(g(p)/(Tq)\)，这是将 \(NT\) 换成 \(NT-1/(Tq)\) 后应用 U15 的结果。在 \(p\le8Tq\) 上此项有界。在 \(p>8Tq\) 上，下面的线性损失可吸收它。

将 U31 乘 \(e^{Nq}\)，用 \(I_1(Z)/Z\le e^Z/2\) 于 \(Z>0\)。其第 \(d\) 项的损失函数为
\[
 G_d(p)=Tg(p)-\sqrt{T^2-d^2}\sqrt{p^2-h^2/d^2}-q
       \ge\sqrt{d^2+h^2}-q,\qquad p\ge h/d .
\]
不等式由对 \(\sqrt{p^2-h^2/d^2}\) 配方得到。当 \(d\ge2\) 时右端至少为 \(1/q\)，因 \(\sqrt{4+h^2}+q\le3q\)。若 \(p>8Tq\)，还有
\(G_d(p)\ge p/(2T)-q\ge p/(4T)\)。于是所有 \(d\ge2\) 的绝对和至多 \(x^B e^{-c' N/q}\)，其中 \(c'>0\) 固定。

为给主项取下端，再对 U30 后的 \(e^{Nr_0} f(r_0^2)\) 作 §6.2 的集中。负向指数和常数项至多 \(x^B e^{-N(T-r_0)}\)。正向指数的损失是 \(F_*(p)\)。在 \(p>8Tq\) 时
\[
    F_*(p)\ge p/(2Tq^2)-1/q\ge p/(4Tq^2),
\]
因 \(T-b_*=q^{-2}/(T+b_*)\)。故 \(g(p)/(Tq)\) 可由 \(N\ge K_0q^3\log x\) 吸收，尾端仍至多 \(x^B e^{-c'N/q}\)。在 \(0\le p\le8Tq\)，有 \(F_*''(p)\ge c'/(T^2q^3)\)。因此选充分大的固定 \(K\)，再增大 \(K_0\)，便有
\[
 w=K T q^{3/2}\sqrt{\log x/N},\qquad
 \sum_{|p_j-p_*|\le w} e^{N(r_0-T e_j+b_*p_j)}\ge x^{-B}.          \tag{U32}
\]
这里 \(\cosh\) 的 \(1/2\) 只改变固定因子。窗外 \(p\le8Tq\) 的总量至多 \(x^{B-c'K^2}\)。取 \(K\) 把此幂压到 U30 后的多项式下端以下，再取 \(K_0\) 确保 \(w\le Tq/4\)，没有令 \(K\) 依赖 \(K_0\)。

### 8.3　核对两种损失、取回每一行

在 U32 窄窗内有 \(p\asymp Tq,\ \sqrt{p^2-h^2}\asymp Tq\)，因为 \(T\ge4,\ p_*=\sqrt{T^2q^2-1}\)。U31 的 \(d=1\) 项均非负，窗内 \(Z_{1j}\asymp NT^2q\)，故由 B31 下的实积分式或其正实渐近，核的前因子和 \(I_1(Z_{1j})e^{-Z_{1j}}/Z_{1j}\) 只损固定幂。U31 的归一化指数相对 U32 恰损 \(N\Lambda(p)\)，这里有
\[
  \Lambda(p_*)=\Lambda'(p_*)=0,\qquad
   0\le\Lambda''(p)\lesssim 1/(T^2q),\qquad
   N\Lambda(p)\le C'K^2 q^2\log x .
\]
于是 \(d=1\) 主项至少为 \(\exp[-B' q^2\log x]\)，\(B'\) 与 \(K_0\) 无关。非主绕向的总费用为 \(x^B e^{-c'N/q}\)，只需最后再取 \(c'K_0>B+B'+2\) 即可吸收。得到
\[
                   e^{Nq}K_m(R;x)\ge \exp[-B''q^2\log x].
\]
按 \(K_m(R;x)\le M(1;x)\exp[-(R-1)E_m(x)]\) 取回最低根。因 \(R=x/(1024q^2)\)，上端误差为 \(O(q^4\log x/x)\)。下端用 U15，U28 得证。

### 8.4　去掉动量上限

令 \(y=xq=\sqrt{x^2+(2\pi m/\gamma)^2}\asymp x+|m|\)，\(Q=(\delta y/\log y)^{1/6}\)，\(\delta>0\) 固定充分小。若 \(q\le Q\)，则 \(x\ge y/Q\to\infty\)，\(q^5\log x/x\le\delta\)。由 U28，相对误差至多
\[
                 C'\frac{q^4\log y}{y}\lesssim(\log y/y)^{1/3}.
\]
若 \(q>Q\)，令 \(X=2\pi|m|/(\gamma\sqrt{Q^2-1})>x\)，则 \(y\le XQ\le2y\) 对充分大的 \(y\) 成立。故 \(Q^5\log X/X\le2\delta\)，可在 \(X\) 用 U28。由 K7 和锥界，
\[
    1\le \frac{E_m(x)}{p_m(x)}
       \le\frac{E_m(X)}{p_m(X)}
       \le\frac{Q}{\sqrt{Q^2-1}}\big(1+O((\log y/y)^{1/3})\big).
\]
又 \(p_m(x)/(\gamma q)=1+O(Q^{-2})\)。这就给出 U29。由 U28，
\(|E_m(x)^2-p_m^2-\gamma^2|\lesssim q^5\log x/x\) 在该式条件下成立。由 U29，能量绝对误差至多
\(O((q^2\log(xq)/x)^{1/3})\)，从而在 \(p_m=o(\sqrt{x/\log x})\) 时趋零。

## 9　对 B16–B28 的独核和否证条件

* B16–B17 只计原始列模去同时变号，半径严格小于 \(\sqrt A\) 的独立两列会违反面积下端。B17 的 \(1/d\) 来自角的雅可比，U5 在第二次换元后该因子消失。全族统一指数的引用需保留 C34 的全族条件。
* B18–B21 与 [实伸长 (67)](../../2026-12-14/physical-cusp108/REAL.md) 相容。B20 的每条弦贡献是 \(2e^{-z}-e^{-2z}-(2e^{-z'}-e^{-2z'})\)，下端的严格指数差用 \(r/\sqrt A<1/\sqrt2\) 的紧子段。
* B22 结论足够。若使用 [#108 §2](../../2026-12-14/physical-cusp108/README.md) 的逐轴二次上端证明，二进层移把 \(Y,Z\) 也变成 \(O(1/r)\)。直接给出 \(M(r;A/r)\lesssim(1+A^2/r^4)(1+r^{-2})^2\lesssim A^2 r^{-8}\) 于 \(0<r<1,\ A\ge1\)。只写 \(1+A^2/r^4\) 会漏掉两根旁观边的增长。此修正仍推出 B22，U5 只用 B23。
* B25 的 \(d^{-2n-2}\)、B26 的相位符号、B27 的 \(y_*,u_*\) 和 B28 的 \(u^{2n-1}\) 一致。B26 用于 \(k_n y^2\le7/50\) 足够，未发现 B24 所述小区间结论的问题。U1 依赖 B17、B21 和 B23，独立于 B25–B28 的角积分近似。
* 反向检验可把 \(w(u)\) 中的 \(a\) 改为 \(1\)。当 \(h=4/3,\ q=5/3\) 时，仍有唯一实轴极大点 \(u=1\)，但 \(L_{\beta\beta}=q^{-5}-\eta^2<0\)。这时 U13 的角高斯论证失效。若漏掉 U12 中的 \(B_0\)，则即使 \(T\) 接近 \(1\) 也会误读位移方向的衰减常数。

从项目根运行只读标准库复算

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-boost114/check.py
~~~

程序以 Laurent 多项式核对 U10–U12 的同伦全参数二次型、U15–U21 的临界值和两个损失函数的二重零点，以有理数核对 1,080 组远弧和端点参数、1,250 组动量平方与高斯尺度、576 项半圆核混合系数、384 组增长窗参数及 B26–B27 的余量。反向测试还把 U20 移线反号，此时在 \(h=4/3\) 的指定样本上相位导数除以 \(i\) 从零变为 \(-8/3\)。程序不验证输入表、指数极限或解析延拓。
