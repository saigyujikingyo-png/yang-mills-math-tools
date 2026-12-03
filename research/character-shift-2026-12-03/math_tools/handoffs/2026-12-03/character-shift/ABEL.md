# 快度相位与任何实平移表的同源误差

使用 [PHASE](../boost-prefix/PHASE.md) 的平面零角正源，已去真空。\(d\mu=d\nu(M)du,\ E=M\cosh u,\ p=M\sinh u,\ M>0\)。\(D(T)=\int e^{-TE}d\mu\)，有正时间缓冲。令 \(\alpha=\delta\sqrt T,\ f_\alpha=e^{-TE/2+i\alpha u}\)。任何实平移候选是同一源在 \(T/2+\tau_j,x_j\) 的线性组合，\(\tau_j\ge0\)。旧半盒和对跖边界一起平移时，对相位波及所有候选施同一个反平移，以下误差不变。

[原有实布局](../boost-prefix/REAL.md) 给存在性，本页给任意候选表一个事后可复算的相对误差。仅需要同源正时间配对。它可筛掉无法逼近目标的表，不能从全空间逼近推断实际半侧已有信号。

## 1　一个实时间积分

置 \(a=T+\tau,\ R=\sqrt{a^2+x^2},\ \phi=\arctan(x/a)\)，定义
\[
 B_\alpha(v)=\frac2\pi\int_0^{\pi/2}
       \cos\big(\alpha\operatorname{arsinh}(\sinh v\sin\theta)\big)d\theta .
\]
则相位波与单个实平移波之间有精确式
\[
 \boxed{\
 \int e^{-aE+ixp-i\alpha u}\,d\mu
 = e^{\alpha\phi}\int_{0}^{\infty} B_\alpha(v)
                         [-dD(R\cosh v)] .\ }                       \tag{7}
\]
这里是**负** Stieltjes 微分，权总和为 D(R)。平移采用 \(e^{ixp}\)，所以指数是 \(+\alpha\phi\)。反向移 x 后两项之比为 \(e^{2\alpha\phi}\)（分子分母非零时）。不能把它替换为偶化核。

先固定 M。因 \(a\cosh u-ix\sinh u=R\cosh(u-i\phi)\)，在 \(|\phi|<\pi/2\) 内移动路径，两端指数衰减，得到
\(e^{\alpha\phi}2K_{i\alpha}(MR)\)。余下就是下面的实积分恒等式，z>0，
\[
 K_{i\alpha}(z)=\int_1^\infty F(t)[-dK_0(zt)],\qquad
                    F(t)=B_\alpha(\operatorname{arcosh}t).
\]

写 \(g(y)=\cos(\alpha\operatorname{arsinh}\sqrt y)\)。令
\(C(b)=F(\sqrt{1+b})=\pi^{-1}\int_0^b g(y)/\sqrt{y(b-y)}\,dy\)，\(C(0)=1\)。
在每个紧区间它可微，且 \( |C'|\le\alpha^2/4\)，这由 \(|g'|\le\alpha^2/2\) 和 arcsine 均值 \(1/2\) 得到。把 C 的左极限在 0 规定为零，微分含单位原子。由
\(\int_y^b[(r-y)(b-r)]^{-1/2}dr=\pi\)
得 \(\int_0^b C(r)(b-r)^{-1/2}dr=\int_0^b g(y)y^{-1/2}dy\)。求导即
\[
 \int_{[0,b]}(b-r)^{-1/2}\,dC(r)=g(b)/\sqrt b .
\]
将 \(K_0(zt)=\int_t^\infty e^{-zy}(y^2-t^2)^{-1/2}dy\) 代入
\(\int_{[1,\infty)}K_0(zt)dF(t)\)。交换积分后用 \(b=y^2-1\) 得 \(\int_1^\infty e^{-zy}\cos(\alpha\operatorname{arcosh}y)(y^2-1)^{-1/2}dy=K_{i\alpha}(z)\)。固定 z 的指数尾和上述导数界保证交换。最后分部积分把微分移到 \(K_0\)，0 端原子已经计入。由于 \(|B|\le1\)，各壳右端绝对值积分受 \(D(R)\) 控制，故可再混合。无需对趋零质量壳上的导数取一致上确界。

## 2　只用真实时距行的上下端

取网格 \(0=v_0<\cdots<v_n=V\)，\(D_i=D(R\cosh v_i)\)。因
\[
 |\partial_v\operatorname{arsinh}(\sinh v\sin\theta)|
 =\frac{\cosh v\sin\theta}{\sqrt{1+\sinh^2v\sin^2\theta}}\le1,
\]
函数 B 的 Lipschitz 常数至多 \(|\alpha|\)。用中点 \(b_i\) 近似每个区间的 B 值，若自身绝对误差至多 \(\epsilon_i\)，则去掉 \(e^{\alpha\phi}\) 后，(7) 与
\(\sum b_i(D_i-D_{i+1})\) 之差绝对值不超过
\[
 D_n+\sum_i (D_i-D_{i+1})(\epsilon_i+|\alpha|(v_{i+1}-v_i)/2).      \tag{8}
\]
若 D 有同步区间，宜将内和展开成 \(b_0D_0+\sum_{i=1}^{n-1}(b_i-b_{i-1})D_i-b_{n-1}D_n\) 再按号支付。小间隙时不许自动设尾为零。

另有更简单的有理网格。置 \(w=\sinh^2v\)，则 Lipschitz 常数可取 \(\alpha^2/4\)。用 \(t=\cosh v\) 有理节点，\(w=t^2-1\)，D 只读 \(Rt\)。\(g(y)\) 的级数也可避免反三角函数。由 \((1+y)y g''+(1/2+y)g'+(\alpha^2/4)g=0\) 得
\[
 C(b)=\sum_{n\ge0}d_n b^n,\quad
 d_0=1,\qquad d_{n+1}=-\frac{n^2+\alpha^2/4}{(n+1)^2}d_n .         \tag{9}
\]
当 \(b<1,\ b\max(1,\alpha^2/4)<1\) 时，交替截断上下包络有效。[abel.py](abel.py) 在此范围对任意同步有理 D 区间给出含尾上端和下端。超出时可继续按 (8) 积分。单独限制 \(b<1\) 有时会使尾费过大。对同一八阶应力源可用 [第 24 轮角权](../half-shift/EVEN.md) 的 \(D(Rt)\le t^{-22}D(R)\)。更一般时尾可以直接测量。

## 3　实表的完整误差与真实半侧试词

记 \(\psi=\sum_j a_j e^{-(T/2+\tau_j)E+ix_jp}\)，系数为实，\(I_j\) 是 (7) 的结果。则
\[
 e^2:=\|\psi-f_\alpha\|^2/D(T)
 =1+\frac{\sum_{i,j}a_i a_j D(\sqrt{(T+\tau_i+\tau_j)^2+(x_i-x_j)^2})
                         -2\sum_j a_j I_j}{D(T)} .                  \tag{10}
\]
先以同一源同一混合和分母逐表匹配。热圆本身没有连续快度，不能在固定有限圆上给径向等式加等号。逆问题仅用正时间差，无需识别单个谱壳。

若旧域可测 g 对 \(\psi\) 的得分为 \(S=2\operatorname{Re}E[\bar g O_\psi]-\|g\|^2\)，原分母为 D(T)，则相位目标可见份额至少
\[
                    (\sqrt{[S/D(T)]_+}-e)_+^2 .
\]
因为投影是收缩。另一条行用 \(S-2e\|g\|\sqrt{D(T)}\)。若允许重标单个试词，还可用未归一配对模除 \(\|g\|\)。这些下端只转移已经在同一半盒测到的 g。相位波在总快度比较投影上的等号不保证存在这样的 g。

固定 \(b\in\mathbb R,\ x=b\sqrt T,\ \tau=0\) 时补一项反向检查。若正能谱底 \(m>0\)，由 \(\sqrt T p\Rightarrow N(0,m)\) 和 \(u/p\to1/m\) 得
\[
 I/D(T)\longrightarrow e^{-(\delta-bm)^2/(2m)} .
\]
若 \(m=0,\delta>0\)，两个波的快度频率除以 \(\sqrt T\) 分别收敛到 0、\(\delta\) 的点质量，取两个不交小区间再用 Cauchy 即得 \(I/D(T)\to0\)。所以在有隙分支取 \(b=\delta/m\) 可以逼近，在无隙分支任何固定 b 的单位平移波与相位波的相对平方距离趋于 2。此结论只谈全空间，旧域配对误差可以更小。

## 4　无质量与有质量的核对

用无质量幂 \(D(T)=T^{-2n}\)，取 \(a=T,x=0\)。快度剖面正比于 \(\operatorname{sech}^{2n}u\)，故独立真值为
\[
 \frac{I}{D(T)}=\frac{\pi\alpha/2}{\sinh(\pi\alpha/2)}
              \prod_{j=1}^{n-1}\big(1+\alpha^2/(4j^2)\big).
\]
可对 \(\operatorname{sech}^{2n}\) 分部积分递推，起点用 beta 积分。取 n=11 即第 24 轮十阶横导数的无质量标量对照。程序用有理上、下端比较。固定正 M 的数值程序 [shell.py](shell.py) 则从原快度线、改阶 Bessel 核和实时间积分三路独立检查 x 的符号、指数因子及尾误差。没有用这些对照作 Wilson 输入。
