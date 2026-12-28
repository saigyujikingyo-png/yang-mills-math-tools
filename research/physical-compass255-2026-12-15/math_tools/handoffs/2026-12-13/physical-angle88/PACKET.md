# 任意有理斜切的局部谱传递

以下是纸面推导。取 [复核](AUDIT.md) 的同一形状表，用 \(Z_\theta(t,x)\) 和 \(D_\phi(U,V)\) 表示扣同一裸四体积项的原轴、斜轴配分，另两根周期省略。用 \(B\) 表示原首指数，\(B_D(V)\) 表示斜首指数，零点归一能量为 \(E_j\) 及 \(E^D_i(V)=B_D(V)-\Lambda_i(V)\)，整数标记分别为 \(m_j,n_i\)。\(u,v\) 仍是未除 \(\sqrt2\) 的斜坐标。所有结论局部一致于 \(x,y,z\) 的正紧形状盒。

## 1　结论

固定正整数 \(p\) 和 \(0<\delta<1/4\)。任取与 \(p\) 互素的 \(q\ge1\)，设
\[
 T=px/q,\quad U=x/q,\quad V=2px,\qquad
 H=1+T E+ q^3 (1+\log q)^A,
\]
其中 \(A\ge0\) 是[普通短时迹](../../2026-12-12/physical-axis84/UV.md)允许的固定幂。取任一能量不超过 \(E\) 且正动量标记为 \(m\) 的原轴态，记
\[
 \mathcal A_m(T,E)=\sum_{m_j=m,\ E_j\le E}e^{-T E_j}.
\]
有常数 \(c,C>0\)，只依上述盒、\(p,\delta\) 及普通形状预算。若 \(m\ge C q H^2\)，则
\[
 \boxed{\displaystyle
 \sum_{\substack{|n_i-2p^2m|\le\delta\, 2p^2 m}}
 e^{-(1-\delta)U E^D_i(V)}
 \ \ge\ \frac{c}{H}\sqrt{\frac m q}\ \mathcal A_m(T,E).
 }\tag{1}
\]
换负动量只需反射。右边取一项即可。第 87 轮的非线性积分用整个斜热迹支付，(1) 要求相应热量来自指定的频带。这里增加的步骤是以双曲正割兼顾保号和复移线，沿复斜空间周长对全部整数扇区求绝对和，随后只在驻相带内回到实轴。

尤其，令
\[
 L_E=1+\log(2+E),\qquad K_E=(1+E)^{7/4} L_E^{A/4}.
\]
任给 \(0<\varepsilon<1\)，有 \(C_{\varepsilon,p}\)，若 \(m\ge C_{\varepsilon,p} K_E\)，就存在一个斜态满足
\[
    \left|\frac{n_i}{2p^2m}-1\right|\le \varepsilon,\qquad
          E^D_i(2px)\le (1+\varepsilon)p E.\tag{2}
\]
小能窗可加大 \(C_{\varepsilon,p}\) 排空前件。由 (2) 再用一次真实斜切，换回原坐标后对每个正整数 \(d\) 有
\[
 \boxed{\displaystyle
 x'=2d x,\qquad
 \left|\frac{m'}{4d^2m}-1\right|\le\varepsilon,\qquad
 E'(x')\le (1+\varepsilon)2d E.
 }\tag{3}
\]
(3) 的足够大常数允许依赖于 \(d\)。另外两根原周期保持不变。特别地，在任何 \(m/K_E\to\infty\) 的反例列上，每个固定 \(2d\) 的扩边都会伴随物理动量至少按 \(2d(1-o(1))\) 放大、能量最多按 \(2d(1+o(1))\) 放大的真态。这里没有把频带内的配对当成逐个本征向量的同构。

## 2　复周长上同时控制全部整数扇区

记 \(d_n(U,\zeta)=\int_0^1 D_\phi(U,\zeta)e^{-2\pi i n\phi}\,d\phi\)。在实 \(V\) 上它是 \(\sum_{n_i=n}e^{U\Lambda_i(V)}\)。任取右半平面中固定复紧集 \(\mathcal K\)，有
\[
   \sup_{\zeta\in\mathcal K}\ \sum_{n\in\mathbb Z}|d_n(U,\zeta)|
         \le \exp[C_{\mathcal K}(1+q^3(1+\log q)^A)] .\tag{4}
\]
这里 \(U=x/q\)。证明如下。用 [COMPLEX](../physical-shift87/COMPLEX.md) 的一对略大上下矩形、调和测度下端 \(\gamma\)、整数 \(k>1/\gamma\)，令 \(\eta=U/k\)。在矩形上记 \(A_\eta=\max(1,\sup D(\eta,\operatorname{Re}\zeta))\)。无扭斜迹沿 \(V\) 也有正谱，故
\[
      |D(j\eta,\zeta)|\le D(j\eta,\operatorname{Re}\zeta)
                                \le A_\eta^j .
\]
Newton 递推给普通行列式系数上端 \(A_\eta^j\)，实边是 \(A_\eta^j/j!\)。传播后为 \(A_\eta^j/(j!)^\gamma\)。由该页 (29)–(30)，对任一离散模数 \(M\) 都有
\[
   \sum_{r\bmod M}\left|\frac1M\sum_{a\bmod M} e^{-2\pi i r a/M}
                  D_{a/M}(U,\zeta)\right|
                          \le C_{\gamma,k} A_\eta^k .
\]
任取有限多个不同整数 \(n\)，对充分大 \(M\) 属于不同余类。实扭角的连续性延到复紧集，可直接对任何收敛角列用正规族与实轴唯一性。于是各项 Riemann 和收敛，随后取全体有限集的上确界。[SECOND (8)](../physical-shift87/SECOND.md) 给 (4) 的所列增长。此处从始至终没有复化扭角。

## 3　双曲正割保留正热权

令 \(w\) 为小实数，取 \(t=T(1+w)\) 且 \(h=-Tw\)。[两周期换基](AUDIT.md) 给出
\[
 \sum_j e^{-T(1+w)E_j} e^{-2\pi i p m_j w/q}
 = e^{-T(1+w) B}
    \sum_n d_n(U,V(1+w))\,
       \exp\!\left(2\pi i n\left[\frac1{2pq(1+w)}-\frac a q\right]\right),
       \qquad ap=1\bmod q .\tag{5}
\]
先对每个固定有理 \(w\) 作共同合法格，再由实连续性延到区间。\(q=1\) 时 \(a=0\) 也可用。

取 \(0<r<1/8\) 足够小，稍后只按 \(\delta,p\) 和形状盒再缩小。用
\(\exp(2\pi i p m w/q)/\cosh(Lw)\) 乘 (5)，在 \([-r,r]\) 积分，取实部为 \(I\)。其中 \(L=C_0 H\)，\(C_0\) 为足够大的固定常数。对 \(0\le b\le L/2\)，
\[
 \operatorname{Re}\!\int_{\mathbb R}
          \frac{e^{-bw+i\omega w}}{\cosh(Lw)}\,dw
   =\frac{\pi}{L}\operatorname{Re}\operatorname{sech}
              \frac{\pi(\omega+i b)}{2L}\ \ge0.\tag{6}
\]
例如令 \(z=Lw\)，将实线平移 \(i\pi\)，跨过 \(i\pi/2\) 处单极点即得。实部的符号由 \(\cos(\pi b/(2L))>0\) 给出。零频至少为 \(\pi/L\)。

左边先截取 \(b=T E_j\le L/2\)，只对这些项补足整条实线。所加尾项绝对和至多
\[
           \frac C L e^{-Lr/2} Z^{\rm vac}(T).
\]
其余项只用原区间，绝对和至多 \(C L^{-1}e^{-L/8} Z^{\rm vac}(T/2)\)，因为 \(1-r-1/2\ge1/4\)。选择 \(C_0\) 后两误差之和不超过 \((\pi/2L)e^{-T E}\)。因 \(\mathcal A_m(T,E)\ge e^{-T E}\)，有
\[
                       I\ge\frac{\pi}{2L}\mathcal A_m(T,E).\tag{7}
\]
这一步保留目标能窗内同一动量的全部重数。对大能量也把时间积分延到负无穷会破坏收敛。

## 4　带外只移动复周长

相位略去 \(2\pi\) 和常数后为
\[
     \Phi_n(w)=\frac1q\left(pm w +\frac{n}{2p(1+w)}\right).
\]
在带外 \(|n-2p^2m|>2\delta p^2m\)，按差号分成两组。写 \(w=u+i v\)，有
\[
  \operatorname{Im}\Phi_n(w)=\frac vq
                 \left(pm-\frac{n}{2p((1+u)^2+v^2)}\right).
\]
可按 \(\delta,p\) 选定 \(r\)，使得在 \(|u|,|v|\le r\) 内，括号始终与 \(2p^2m-n\) 同号，绝对值至少 \(c_{\delta,p}(m+|n|)\)。对每组把积分线移到同号高度 \(1/(2L)\)。被积函数按每一项移线，余弦双曲分母无零点，模倒数至多 \(C e^{-L|u|}\)。

在水平边按 (4) 求和。在两条短竖边只用指数相位模至多一、双曲正割模至多 \(C e^{-Lr}\)，仍然按 (4) 先求和再积分。两组的总模至多
\[
       \frac C L e^{C(1+q^3(1+\log q)^A)}
             \left(e^{-c_{\delta,p}m/(qL)}+e^{-Lr}\right).\tag{8}
\]
因此先定 \(C_0\)，再取 \(m\ge C q H^2\)，可使 (8) 不超过 \((\pi/4L)e^{-TE}\)。这给出加条频带限制的原因。原点附近的复移线高度约为 \(1/H\)，代价中另外一个 \(H\) 来自正热下端与复迹上端。

## 5　带内的代价和能量

在带内，\(\Phi_n''(w)=n/[pq(1+w)^3]\ge c_p m/q\)。沿实轴任何子区间，指数相位的原函数模至多 \(C_p\sqrt{q/m}\)，可按 [CHIRP §3](../physical-shift87/CHIRP.md) 分开一阶导数小的区间及两侧。对每条标记支，以初始 \(V\) 处的 \(E_i^D\) 计，
\[
  a_i(w)=\frac{\exp[-T(1+w)B+U\Lambda_i(V(1+w))]}{\cosh(Lw)},\qquad
     |a_i(-r)|+\int_{-r}^r|a'_i(w)|\,dw
                 \le C_{\delta,p}e^{-(1-\delta)U E^D_i(V)} .
\]
确实，取 \(M\) 比所用稍大实区间的首指数上端大一。[SECOND (9)](../physical-shift87/SECOND.md) 使 \(M-\Lambda_i\) 的比值在 \(e^{\pm C r}\) 之间。先令 \(e^{-Cr}>1-\delta/2\)，再以余下的 \(\delta/2\) 吸收 \(1+U E_i^D\)。双曲正割的总变差至多二。枝条相交时用带同一标记的实解析接续即可。分部积分后与 (7)–(8) 合并，得到 (1)。

最后取 \(q\) 为 \(c_*(1+E)^{1/4}L_E^{-A/4}\) 附近满足 \(q\equiv1\bmod p\) 的整数。对固定 \(c_*>0\)，有 \(qH^2=O_{c_*,p}(K_E)\)。先取 \(\delta,\rho>0\) 小到 \((1-\delta-\rho)(1+\varepsilon)>1+\varepsilon/2\)，同时 \(\delta\le\varepsilon\)。若带内全部能量均大于 \((1+\varepsilon)pE\)，(1) 左边至多
\[
    \exp[-(1+\varepsilon/2)TE+C_{\rho,p}(1+q^3(1+\log q)^A)] .
\]
取 \(c_*\) 足够小，第二项至多 \(\varepsilon TE/4\)，对大 \(E\) 与 (1) 矛盾。这里用到 \(q^3(1+\log q)^A/(TE)=O_p(c_*^4)\)。由紧盒上 [CHIRP (11)](../physical-shift87/CHIRP.md) 调整有限能窗的常数即得 (2)。

应用 (2) 两次，第二次取 \(u,v\) 为出发坐标，\(u+v=2x,v-u=-2t\) 为目标坐标。此时目标空间的坐标周长要除二，能量要乘二。取两次的分子为 \(p,p'\)，使 \(pp'=d\)，并把各次的相对误差取为充分小的固定数，便得 (3)。若第一次输出能量小，第二次的门槛只会更容易满足。全程的新有理分母可在极限表上依待检能级选取，每个具体等式原先只使用固定分母。

## 6　边界

式 (1) 没有把带外振荡估计套到驻相带内部。特别是 \(n=2p^2m\) 时在 \(w=0\) 恰好驻相。若只逐项取绝对值，带内的 \(\sqrt{q/m}\) 不能统一换成指数小量。式 (2)–(3) 对高动量异常给出具体的跨形状伴随谱要求，尚未给出这样的异常不存在的证明。
