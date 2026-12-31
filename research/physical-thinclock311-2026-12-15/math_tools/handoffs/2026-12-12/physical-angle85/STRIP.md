# 两条竖边同时钉住的能级斜率

本页沿用 [ENERGY (E1)](ENERGY.md) 的 \(F,g,\lambda_j=g-E_j\)。在 \((0,\infty)\) 上 \(g\) 凸，是 \(x\) 作时间的对数热迹除以长边并取极限的结果。取 \(0<l<x<u\)，令 \(G\) 为连接 \((l,g(l)),(u,g(u))\) 的仿射函数，定义
\[
 \kappa=\frac{\pi}{(u-l)\sin(\pi(x-l)/(u-l))}.
\]
对每个有限序号，右差商和左差商的任一聚点 \(a_j\) 都有
\[
 \boxed{\qquad |a_j-G'|\le\kappa [G(x)-g(x)+E_j(x)].\qquad}        \tag{S1}
\]
这比直接代入常数 \(g(l)\) 的估计保留了真空斜率。没有假设首谱点简单。

## 1　竖条中的角度

在 \(l<\Re z<u\)，用 [ANGLE (3)–(4)](../physical-cooling85/ANGLE.md) 的原行列式。其每个倒根 \(\mu\) 满足
\[
 |\mu \exp[-\eta(G(z)+\varepsilon)]|
    \le e^{-\eta\varepsilon},\qquad\varepsilon>0,
\]
因为 \(\Re G(z)=G(\Re z)\ge g(\Re z)\)。取
\(\left|\arg(1-\mu\exp[-\eta(G(z)+\varepsilon)])\right|\)
的上包络，另纳入 0。如 [审计 §1](AUDIT.md)，这个函数次调和，且在两条竖边小于 \(\pi/2\)，在实线为零。

上半条带经
\[
 w=\tan(\pi(z-l)/(2(u-l)))
\]
映到第一象限。实区间落在正实轴，两条竖边落在正虚轴。\(\Im z\to\infty\) 时 \(w\to i\)，该处上界 \(\pi/2\) 足够。由象限屏障，上包络不超过 \(\arg w\)。沿虚方向靠近 \(x\) 时，\(\partial_y\arg w(x+iy)|_{0}=\kappa\)。在每个可解析分支上先取实导数，再送 \(\eta\downarrow0,\ \varepsilon\downarrow0\)，得 (S1)。实碰撞点上，沿相邻实段积分并利用连续性即可。该估计在区间中每个点都成立，\(\kappa\) 随点改变。

## 2　局部平滑与拐角

若 \([x-h_0,x+h_0]\) 上 \(g'\) 存在且 Lipschitz 常数为 \(A\)，在 (S1) 中取 \(l=x-h,u=x+h\)。对 \(0<h\le h_0\)，有
\[
 |E'_j(x)|\le \frac{\pi E_j(x)}{2h}
                 +\left(\frac12+\frac{\pi}{4}\right)Ah.           \tag{S2}
\]
不等式也适用于差商聚点，因为 \(|G'-g'(x)|\le Ah/2\)，\(0\le G(x)-g(x)\le Ah^2/2\)。取 \(h=\min(h_0,\sqrt{E_j/A})\) 得
\[
 |E'_j|\le C(\sqrt{A E_j}+E_j/h_0).
\]
\(E_j=0\) 时送 \(h\downarrow0\)，\(A=0\) 时用 \(h_0\)。所以在任何共同有此 \(A,h_0\) 的区间内，\(\sqrt{E_j}\) 在正值处导数的绝对值至多 \(C(\sqrt A+\sqrt{E_j}/h_0)\)。积分至零点再分别接续即可。对任意 \(z,w\) 在这个区间，
\[
  \sqrt{E_j(w)}\le e^{C|w-z|/h_0}
          \left(\sqrt{E_j(z)}+C\sqrt A\,|w-z|\right).
\]
尤其在上述光滑条件下，能级从真空分出的上端为二次。隔离的首根群在实轴上重数恒定时，其幂和给出解析的 \(g\)。没有把这一条件默认扩到所有形状。若 \(g\) 有角点，两个解析能级相交即可给 \(E_2(x)=|x-x_0|\)，不能在那一点使用 (S2)。

## 3　无需光滑性的单侧界

取 \(d=x-l>0,\ h=u-x\in(0,d]\)，写 \(D=g(l)-g(x+h)\ge0\)。此时 \(G'=-D/(d+h)\)，\(G(x)-g(x)\le-hG'\)。由 (S1) 有
\[
 a_j\le \frac{\pi E_j(x)}{2h}+\frac{\pi^3}{12}\frac{D h^2}{d^3}.   \tag{S3}
\]
事实上对 \(q=\pi h/(d+h)\in(0,\pi/2]\)，
\(\kappa h=q/\sin q\le\pi/2\)，
\(\kappa h-1\le\pi q^2/12\)。最后一式用 \(\sin q\ge2q/\pi\) 及 \(q-\sin q\le q^3/6\)。先保留负的 \(G'\) 再与弦线误差相消是二次小量的来源。特别地，取 \(D_0=g(x-d)-g(x+d)\) 和 \(h=d\min(1,(E_j/D_0)^{1/3})\) 得
\[
 (a_j)_+\le C d^{-1}[E_j+D_0^{1/3} E_j^{2/3}].
\]
零能和零振幅分别用极限和 \(h=d\)。这里只上控 \(\lambda'_j\) 的正向，不可把它写成绝对值界。

## 4　热平均和一阶幂的饱和

按 [ENERGY (E3)](ENERGY.md) 对 (S3) 求热平均，取 \(v=x\)。得到
\[
 g(x)\le \left(1+\frac{\pi x}{2h}\right)m(x)
                    +\frac{\pi^3 x}{12d^3}D_0h^2.
\]
在 \(x\ge2,\ Y,Z\ge1\) 时取 \(d=x/2\)，则 \(D_0\le2CW/x\)。不妨增大 \(C\ge1\)，使 \(0\le xg(x)/(CW)\le1\)。记 \(A_x=xg(x)/(CW)\)，取 \(h=x\sqrt{A_x}/12\)，末项小于 \(g(x)/2\)。故
\[
 \boxed{\qquad
 \frac{x\,M_{x,Y,Z}(x)}{W}
     \ge c\,\left(\frac{xg(x)}W\right)^{3/2}.
 \qquad}                                                        \tag{S4}
\]
\(A_x=0\) 时直接成立。常数 \(c>0\) 可依赖统一上端 \(C\)。在 \(Y=Z=2x\) 上，由 (E4) 右端还可改成 \(c'[x e_p(x)]^{3/2}\)。

对单张形状表，\(A=\lim_{x\to\infty}x e_p(x)\in[0,C]\) 存在。若 \(A>0\)，则 \(M_{x,2x,2x}(x)\ge c A^{3/2}x\) 对所有 \(x\ge2\) 成立。反之，若 \(A=0\)，[同时放开多轴的推导](SCALES.md) 给 \(p(x,x,x,x)=o(x^{-2})\)，于是
\(M_{x,2x,2x}(x)\le 2 S_{x,2x,2x}(x/2)/x=o(x)\)。
所以
\[
 \lim_{x\to\infty}x e_p(x)=0
 \quad\Longleftrightarrow\quad
 \liminf_{x\to\infty}M_{x,2x,2x}(x)/x=0
 \quad\Longleftrightarrow\quad
 \lim_{x\to\infty}M_{x,2x,2x}(x)/x=0.                              \tag{S5}
\]
相较于 (E5)，这里能检验一阶幂是否饱和。(E5) 仍是保留指数的那条估计。
