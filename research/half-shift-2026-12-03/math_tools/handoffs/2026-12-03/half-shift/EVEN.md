# 同一应力源的半侧上端

在 [第 24 轮的原格条件](../quarter-plane/SHELL.md) 下使用同一正号分量 \(Z=T_{33}\) 或 \(T_{33}+\Theta/4\)，沿 z 轴作 k 阶导数。每张表固定一种，k 为非负整数。原 Y 为两张对跖时间墙，A 为两墙上通过源心的闭负 x 半侧，F 为给定 Y 的预测，\(D=F^*F\)，\(V=D-F^*P_A F\)。以下上端均逐固定表、先细化、再扩盒、再撤去平滑，在各极限聚点上成立。对时间组合分母为零的方向只用未归一式。

| 源 | 任意有限时间表旧侧上端 | 单个正时间插入旧侧上端 |
|---|---:|---:|
| \(T_{33}\)，k=0 | \(1-3\pi/32 < .705476\) | 只对已去常值的单个正谱波给 .6875 |
| 去迹 33，k=0，有剪切项 | \(1-3\pi/32 < .705476\) | 同样限制下 .6875 |
| 去迹 33，k=0，另知没有剪切项 | \(435\pi/2048 < .667282\) | 同样限制下 .65625 |
| 任一固定 33，k=8 | \(13439367283090749\pi/72057594037927936 < .585935\) | \(612467/1048576\) |

k=0 表中时间差消除各相常值。单个插入的结论需要在原格接口上另行付清常值，k>0 时横向导数自动消去。两种 33 混合、任意空间模板或受限旋转标签须另算。

## 1　有限原格的时间对称和极限校正

这一步采用同步工作稿 boost-prefix/PROJECT 的时间对称，以下给出独立证明。G 的所有插入在时间和 x 两个开正半盒内。令 \(G_e=(G+\theta_t G)/2\)。由于 \(\theta_t\) 逐点固定旧信息 A，且 \(P_AP_Y=P_A\)，
\[
 \|P_AF\|\le \sqrt{K_t(O-G)}+\sqrt{K_x(G_e)} .
\]
在 x 反射平面上要保留完整四维切向链接，包括时间键。两种投影无需交换。两种 K 都只读分离反射平方。

用 [PROJECTION](../quarter-plane/PROJECTION.md) 的符号。快度 u 的 Fourier 变量为 \(\omega\)，时间向量写 f，G 的时间向量写 g。x 表示里时间反射交换正负频率，正号投影记 \(C_+=(1+J)/2\)，\(Jg(\omega)=g(-\omega)\)。于是第二费用为 \(\|C_+ Lg\|^2\)，\(L=e^{-\pi\omega/2}\)。每对 \(\omega>0,-\omega\) 上，置 \(r=e^{-\pi\omega}\)，
\[
 \Pi=\frac1{1+r^2}\begin{pmatrix}r^2&r\\r&1\end{pmatrix}.
\]
取 \(g=(I-\Pi)f\)，则 \(C_+Lg=0\)，且 \(\|Lg\|\le\|g\|\)。对同点时间表的每列 f 为偶函数，g 是乘子乘该列。因此按每列的有限实角稠密性即可逼近这个值，无需复数位移。对带平移的一般 f 的完整论证见 [核查](AUDIT.md)。故
\[
 \limsup\frac{\|P_AF\|^2}{D}\le
 \frac12+\frac12\,E_f\operatorname{sech}(\pi\omega),\qquad
 E_f\operatorname{sech}(\pi\omega)
   =\frac1{2\pi}\int_{\mathbb R}\operatorname{sech}(t/2)\,
      \frac{\langle f,U_t f\rangle}{\|f\|^2}\,dt.                    \tag{1}
\]
这里 \(U_t\) 是快度平移，第二式用 \(\int e^{it\omega}\operatorname{sech}(\pi\omega)d\omega=\operatorname{sech}(t/2)\)。后文把 f 同时用于平移前的快度波，内积按对应表示读取。

## 2　实际壳权多付出的两个横向幂

固定原质量平方 s 和 E，写 \(w=s/E^2,\ v=p_x/E,\ y=w/(1-v^2)\)。正壳未归一角权可按两种 \(c\in\{1,1/4\}\) 中适用的项相加，标量及剪切项都形如 \(p_z^{2k}(c+p_z^2/s)^2\)，另有光锥项 \(p_z^{2k+4}\)。令
\[
 A_j=4^{-j}\binom{2j}{j},\quad
 B(y)=A_{k+2}(1-y)^2+2c A_{k+1}y(1-y)+c^2 A_k y^2.
\]
从 \(d^3p/E=dp_x\,dE\,d\varphi=E\,dv\,dE\,d\varphi\) 出发，方位平均后得到关于 \(dv\,dE\) 的密度，省略只依赖壳的正因子，
\[
 E^{2k+5}(1-v^2)^{k+2}(1-y)^k B(y)\,1_{y\le1}.
\]
每个正质量壳的公共 \(s^{-2}\) 留在壳权里。光锥直接取 \(y=0\) 并采用其自身系数。

k≥1 时，\((1-y)^kB(y)\) 随 y 不增。写成次数 \(k+2\) 的 Bernstein 多项式，三个非零候选系数依次为
\[
 A_{k+2},\quad 2c A_{k+1}/(k+2),\quad c^2 A_k/\binom{k+2}{2}.
\]
由 \(A_{j+1}/A_j=(2j+1)/(2j+2)\) 它们递减。k=0 且 \(c=1/4\) 也成立。对 k=0 的剪切项仍为 c=1，所以实际去迹源若含剪切权，应按下段共同指数处理。

取 \(n=k+2\) 用于 k≥1。对 k=0 且 c=1，改取 \(n=1\)。除以 \(E^3(1-v^2)\) 后的比值是
\(s[3(y+y^{-1})/8+1/4]\)，在 \(0<y\le1\) 不增。c=1/4 时也可沿用这个较弱的 n。零质量光锥用原式即可。统一取所有非零项所允许的最小 n。由此得到两件事。

1. 固定 E 后，\(|v|\) 的概率由密度正比于 \((1-v^2)^n\) 的对称律随机上控。因为除这项后的比值在 \(|v|\) 上不增。
2. 未作时间处理的正能边缘可写成 \(E^{2n+1}W(E)dE\)，W 非负不减。因为固定 v 后同一比值随 E 不减，随后对壳与 v 作正积分。当 k=0 两种分量共用 n=1，只有已知无剪切项的纯 c=1/4 表才可取 n=2。

## 3　任意时间表的尖锐角频比较

任意时间组合只改变 \(g(E)=\sum c_j e^{-r_j E}\)，横向权对沿 x 的 boost 不变。令 \(E'=E(\cosh t+v\sinh t)\)。对交乘用带权算术几何平均
\[
  2|g(E)g(E')|
  \le |g(E)|^2(E/E')^{n+1}
       +|g(E')|^2(E'/E)^{n+1}.
\]
第二项作反 boost，再按 v 反射，积分与第一项相同。正负 v 配对后
\((\cosh t+v\sinh t)^{-n-1}\) 的对称化随 \(|v|\) 递增。用第 2 节，在任意时间相消下都有
\[
 \frac{|\langle f,U_t f\rangle|}{\|f\|^2}\le
 \frac{\int h_n(u)h_n(u+t)\,du}{\int h_n(u)^2du},\qquad
 h_n(u)=\operatorname{sech}^{n+1}u.                                  \tag{2}
\]
这里只需代入 \(v=\tanh u\)。故在 (1) 中用 \(h_n\) 自身的 Fourier 能量即给出全部有限表的共同上端。此步依赖 (1) 中逆变换核为正。它不主张对所有频率事件有随机支配。

n 偶时，\(|\widehat h_n|^2\) 正比于
\(P_n(\omega^2)\operatorname{sech}^2(\pi\omega/2)\)，
\(P_n(X)=\prod_{j=1,3,\ldots,n-1}(j^2+X)^2\)。
由 \(\operatorname{sech}^2(y/2)\operatorname{sech}y=2\operatorname{sech}y-\operatorname{sech}^2(y/2)\)，式 (1) 的旧侧上端为
\[
 q_n=\frac{\pi}{4}\,
 \frac{[P_n(-\partial_t^2)\operatorname{sech}(t/2)]_{t=0}}
      {[P_n(-\partial_t^2)(t/\sinh t)]_{t=0}}.                       \tag{3}
\]
n 奇时换用正偶数 j 小于 n 的乘积和 \(\omega^2\operatorname{csch}^2(\pi\omega/2)\)。利用 \(\operatorname{csch}^2(y/2)\operatorname{sech}y=\operatorname{csch}^2(y/2)-2\operatorname{sech}y\)，以及
\(\int \omega^{2l}\operatorname{csch}^2(\pi\omega/2)d\omega=8(2l)!\zeta(2l)/\pi^{2l+1}\) 对 \(l\ge1\)，得到 [even.py](even.py) 的有理递推。后式可按正半轴展开 \(4\sum j e^{-j\pi\omega}\) 验证。

## 4　单个原插入

一个未作时间差、已经去零能的正时间插入满足
\[
 \frac{\langle f,U_t f\rangle}{\|f\|^2}=
 \frac{D(T\cosh(t/2))}{D(T)}\le\operatorname{sech}^{2n+2}(t/2).
\]
等号用两份波在快度上各反移一半。上端由第 2 节将能量伸缩后用 W 单调性。代入 (1) 得
\[
          q_n^{(1)}=\frac12+\frac12\,4^{-n-1}\binom{2n+2}{n+1}.     \tag{4}
\]
因此固定八阶的原检验 [GAP (14)](../quarter-plane/GAP.md) 可把 .749 换成 \(q_{10}^{(1)}=0.58409404754638671875\)。同一单侧 g 与原两臂分母保持不变。无质量分支不能越过此门槛，理由是固定 \(L=s_0\sqrt T\) 的未调制位移使内积比趋一。若严格越过，进入正质量分支，还可用 [角度试验](ANGLE.md) 的 r=0 高斯上端。
