# 把热时间和长轴实际位移取成同一长度

沿[首页](LineMain.md)的同一实表。记 \(s\ge T\)，短热时间 \(x\) 落在固定正紧段，两旁观轴为一。以下常数可用稍宽正紧段。写
\[
 Z^\theta(y;s)=\sum_i e^{y\mu_i(s)+2\pi i k_i(s)\theta},
 \qquad F(y)=Z^{-y/s}(y;s).
\]
每个实角上 \(Z^\theta\ge0\)，由有理角的原格正权和实角连续性。多条平移同时插入也一样。按 A277.2，从一时沿长边积分两次，用 \(\lambda_i(y)\le a_n(y)\le C\)，有
\[
 Z(s,y)\le h_n+C(1+s)^2e^{s a_n(y)}\le e^{C's}.
                                                               \tag{L369.8}
\]
末步用 \(\log h_n=O_m(T)\)。所有正紧短时，包括所需的较短时长，均适用。

## 1　两次同格斜切

在原热时间 \(t\) 和长轴 \(b\) 平面用 \((U,V)=(t+b,b-t)\)。两坐标均不除 \(\sqrt2\)。令 \(D_\theta(q,v)\) 为斜时间 \(q\)、斜空间 \(v\) 和其余两边一的带缝迹，\(D=D_0\)，共同扣除用实际体积 \(qv/2\)。沿 [#87 DIAGONAL](../../2026-12-13/physical-shift87/DIAGONAL.md)、[SECOND (7)–(10)](../../2026-12-13/physical-shift87/SECOND.md) 保留对角切口半面变量、真的偶整步和平移。\(D_\theta\) 有整数标记正热谱，实角上非负。以下只用这两条实际切面。

原周期 \((y,-y),(0,s)\) 写成斜坐标为 \((0,-2y),(s,s)\)。故
\[
                 F(y)=D_{s/(2y)}(s,2y).                         \tag{L369.9}
\]
其次，在斜时间 \(v\)、空间 \(q\) 上，若缝的实际位移为 \(v\)，斜列 \((v,v),(0,q)\) 在原平面是 \((0,v),(-q/2,q/2)\)。因而
\[
  D(q,v)=D(v,q)\ge D_{v/q}(v,q)= Z^{\pm q/(2v)}(q/2;v).
\]
首个等号用原坐标反射交换两条斜轴，符号由实反射无关。在 \(q/(2v)\) 为正整数时末项就是普通无缝迹。令
\[
      d_n(v)=\max_i\Lambda_i(v),\qquad
      D_\theta(q,v)=\sum_i e^{q\Lambda_i(v)+2\pi i b_i\theta}.
\]
在固定层取 \(q=2jv\) 并令整数 \(j\to\infty\)，得到
\[
                       d_n(v)\ge a_n(v)/2\ge0 .                 \tag{L369.10}
\]
这里仅在固定层的两个离散热和中用首根极限，可由一时热迹乘余下首因子直接夹出。等式先在有理长度比、相容奇偶整格上成立，实参数由连续性恢复。没有令 \(q\) 与裸格加细联动，也没有将斜时间生成元认作普通生成元。

## 2　围绕一个整数平均

取正整数 \(N\) 离 \(s/(2x)\) 最近，并置
\[
    v(z)=s/(N+z),\qquad y(z)=v(z)/2,\qquad v_0=v(0).
\]
对 \(|z|\le1/4\)，有 \(|y(z)-x|\le C/s\)，\(|v(z)-v_0|\le C|z|/s\)。按 (L369.9)，\(F(y(z))=D_z(s,v(z))\)。关键是可先冻结空间，再作保号积分。

**冻结代价。** 在略大正紧段有 \(D(q,v)=h_n+O(1)\) 于固定正紧 \(q\)，且 \(\sum_{b_i\ne0}e^{\Lambda_i(v)}\le C\)，见 [#106 (14)](../../2026-12-14/physical-additive106/README.md)。中心差给 \(\sum_i\Lambda_i^2 e^{\Lambda_i}\le C\) 与 \(d_n(v)\le C\)。与 (L369.8) 同法得
\[
  1\le D(s,v),\qquad \log D(s/2,v)\le Cs .
\]
沿 \(s\) 的对数凸性给
\[
    \partial_s\log D(s,v)
        \ge 2[\log D(s,v)-\log D(s/2,v)]/s\ge-C'.
\]
由 SECOND (9) 在固定空间紧段上按标记实支配对，统一有
\[
  |\Lambda_i'(v)|\le C(M_0-\Lambda_i(v)),\qquad
             M_0>\sup_v d_n(v),\quad M_0\text{ 可固定}.
\]
故沿这些实支
\[
 \sum_i |\partial_v e^{s\Lambda_i(v)}|
       \le Cs(M_0-\partial_s\log D(s,v))D(s,v)
       \le C's D(s,v).
\]
先在有限组支上积分再用正项和，或用半时和在固定层上支配。总迹得到 \(D(s,v)\le e^{C's|v-v_0|}D(s,v_0)\)。对任意固定实缝保持角色再沿同一段积分，得
\[
 |D_z(s,v(z))-D_z(s,v_0)|\le C|z|D(s,v_0) .
                                                               \tag{L369.11}
\]
这里微分始终保持缝不变，最后才令这份缝等于 \(z\)。

**保留精确斜零。** 写 \(W_b=\sum_{b_i=b}e^{s\Lambda_i(v_0)}\)。由 \(D_\theta(s,v_0)\ge0\)，每个 Fourier 系数 \(W_b\le W_0\)，从而 \(W_0\ge e^{s d_n(v_0)}\)。再由 #106 (14) 及 (L369.10)，
\[
       D(s,v_0)-W_0\le C e^{(s-1)d_n(v_0)}\le C W_0.
\]
取固定小 \(0<\delta\le1/4\) 和 \(K_\delta(z)=\delta^{-1}(1-|z|/\delta)_+\)。其整数 Fourier 系数为 \(\operatorname{sinc}^2(\pi b\delta)\ge0\)，零次为一。故 \(\int K_\delta D_z(s,v_0)\,dz\ge W_0\)。由 (L369.11) 将 \(\delta\) 选得足够小，实际平均仍至少 \(W_0/2\)。又 \(|y'(z)|\asymp1/s\)，\(K_\delta\le1/\delta\)，\(F\ge0\)。因此有固定 \(H,c>0\) 使
\[
      \int_{|y-x|\le H/s} F(y)\,dy
            \ge c s^{-1} e^{s d_n(2x)} .                         \tag{L369.12}
\]
末步用 \(v_0=2x+O(1/s)\) 和 SECOND (9) 对首根的统一 Lipschitz 界。该界可由对达到最大值的支双向积分得到。

## 3　长整数截断只付多项式

令 \(h=H/s,\ J=\lceil s\rceil\)，取均匀概率 \(\nu\) 在 \([-h/J,h/J]\) 上，置
\[
     \chi(y)=(\mathbf1_{[-2h,2h]}*\nu^{*J})(y-x).
\]
有 \(0\le\chi\le1\)，在 \(|y-x|\le h\) 等于一，支撑在 \(|y-x|\le3h\)。因此 \(\int\chi F\) 仍有 (L369.12) 的下端。对 \(p=\mu-2\pi i k/s\)，逐项有
\[
 \left|\int \chi(y)e^{p y}\,dy\right|
 \le 4h e^{x\mu+3h|\mu|}
       \left(\min\left\{1,\frac{Js}{2\pi h|k|}\right\}\right)^J .
                                                               \tag{L369.13}
\]
零频括号取一。确实均匀一步的积分为 \(\sinh(ph/J)/(ph/J)\)，可按几何上端 \(e^{h|\mu|/J}\) 或按两端差再除 \(|p|h/J\)。迹的绝对可和性由两端 \(Z(s,x\pm3h)\) 保证。

固定 \(K\) 足够大，\(|k|>K s^3\) 时括号至多 \(1/(\pi H K)\)。由 (L369.8)，整段高频项的绝对和至多 \(e^{-s}\)。再取 \(D_*\) 充分大，\(\mu<-D_*s\) 的项总和也至多 \(e^{-s}\)，用 \(x-3h\ge3x/4\) 和 \(Z(s,x/2)\) 即可。其余根有 \(|\mu|\le C s\)，因为首根 \(a_n(s)\le s a_n(1)\) 由压强单调。于是 (L369.12)–(L369.13) 给
\[
    \sum_{|k_i|\le K s^3,\ \mu_i\ge-D_*s} e^{x\mu_i}
                           \ge c' e^{s d_n(2x)} .                 \tag{L369.14}
\]
若愿把热时留在 \(|y-x|\le3h\) 的固定小邻域，可取 \(h\) 固定，截断为 \(K s^2\)。此时 (L369.14) 换成在邻域中某个热时达到 \(c's^{-1}e^{s d_n(2x)}\)，因为对筛后正和按 \(\chi\) 平均取上确界即可。不能无代价把这个较低截断的时间改回中心。

## 4　回到普通三维全零

由[横整数 (L369.4)](Moments.md)，(L369.14) 左端最多涉及 \(e^{o(s)}\) 个精确三维整数。固定 \(s,x\)，全实角上
\[
  Z^{\theta,\psi}(x;s)=
        \sum_i e^{x\mu_i+2\pi i(\theta k_i+\psi\cdot\ell_i)}\ge0.
\]
这是未筛谱的真实热迹。故每个精确三维整数 \(p\) 都有
\[
       \sum_{i:(k_i,\ell_i)=p} e^{x\mu_i}\le Z_0(s,x).
\]
左端保留部分根时仍有这一上端。于是
\[
       Z_0(s,x)\ge \exp\{s d_n(2x)-o(s)\}
                   \ge\exp\{s a_n(2x)/2-o(s)\}.
\]
正性只用于完整热迹，没有对深带单独作正性假设。这里没有声称所有长整数只有多项式大，也没有把所有纵向不同的本征函数直接相乘。
