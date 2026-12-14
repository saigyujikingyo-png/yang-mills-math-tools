# 余弦和的负部矩与非负近似

圆取概率测度，卷积和 Fourier 系数采用同一归一。令 \(E=-E\subset\mathbb Z\setminus\{0\}\) 有限非空，\(n=|E|\)，\(F(x)=\sum_{m\in E}e^{imx}\)。本页独立推导如下加强，常数不依赖频率直径或种类。
\[
 \boxed{\quad n\lesssim(1+\|u\|_1)\|F-u\|_2^2\qquad
               \text{对每个非负 }u\in L^2(\mathbb T).\quad}           \tag{A}
\]
取 \(u=F_+\)，令 \(v=F_-\)，\(\ell=\|v\|_1=\|F\|_1/2\)，\(\sigma^2=\|v\|_2^2\)，\(K=\max v\)。任取一个单位 Fourier 系数给 \(2\ell\ge1\)。故
\[
 \boxed{\, n\lesssim\ell\sigma^2\le K\ell^2\le K^3.\,}                  \tag{B}
\]
若 \(E=A\cup(-A)\) 来自 \(N\) 个互异正整数，则 \(n=2N\)，\(K=-2\min\sum_{a\in A}\cos(ax)\)。没有使用类别、直径或加法三元组假设。若 \(\ell\lesssim K^{1-\delta}\)，可得 \(K\gtrsim n^{1/(3-2\delta)}\)。若只知 \(\sigma^2\lesssim K^{2-\delta}\)，则得 \(K\gtrsim n^{1/(3-\delta)}\)。此处两个改善都有附加条件。

## 1　一个奇算子

记 \(V(g)=\|g-\bar g\|_2^2\)。存在平移不变的实向量值奇卷积 \(L\) 和 \(0<c\le1, W\ge1\)，满足
\[
 \|Lg\|_2^2\le V(g),\qquad
 |\{|Lg|>a\}|\le W\|g\|_1/a,\qquad
 \int\min(g^2,|Lg|^2)\ge c V(g)\quad(g\ge0).                          \tag{C}
\]
先给仅需存在常数的证明。取 \(Lg=(t\partial_x P_tg)_{t>0}\)，向量范数用 \(dt/t\)，\(P_t\) 乘子为 \(e^{-t|m|}\)。Parseval 给精确值 \(V(g)/4\)。实线核为 \(-2t^2x/[\pi(t^2+x^2)^2]\)，作用在周期提升上。空间导数的向量范数至多 \(\sqrt3/(\pi x^2)\)，用 \(\int_0^\infty u^3(1+u^2)^{-4}du=1/12\) 即得。

在 \(a\ge\|g\|_1>0\) 时取 \(|g|\) 均值大于 \(a\) 的极大二进弧。弧上以 \(g\) 的均值替换得到好部，其平方积分至多 \(2a\|g\|_1\)。余下各块均值零，一范数和至多 \(2\|g\|_1\)。长 \(d\) 的弧以弧心为零，三倍弧外可从核减去以弧心为源的值。每个 \(|y|\le d/2\)，所得实线差核的向量范数在 \(|x|\ge3d/2\) 上至多 \(9d/(8x^2)\)，积分至多 \(3/2\)。各周期像之差绝对可积，圆的归一因子抵消。三倍弧并的概率至多 \(3\|g\|_1/a\)，其外对好坏部各用阈值 \(a/2\) 的二阶和一阶估计，得到 \(W=3+2+6=11\)。无限多弧可先取有限和再由 \(L^2\) 收敛取限。其余阈值直接成立。

设 \(g\) 支撑在 \(G\)，\(|G|>0\)。记 \(U=P_tg,\ v=P_t1_G,\ I=\int t|\partial_x U|^2\,dx\,dt=V(g)/4\)。两个调和函数配方给
\[
 \Delta(U^2/\sqrt v)\ge (2/3)|\nabla U|^2/\sqrt v .
\]
于是 \(D(t)=\int U^2/\sqrt v\) 凸，且由 \(U^2\le vP_t(g^2)\) 得 \(D(t)\le\|g\|_2^2\)，\(D(\infty)=\bar g^2/\sqrt{|G|}\ge\bar g^2\)。在 \([a,b]\) 积分 \((t-a)D''\)，用 \(D'(b)\le0\) 后放开区间，得 \(\int t|\partial_x U|^2/\sqrt v\le6I\)。因此 \(v<2^{-10}\) 的贡献至多 \(3I/16\)。

在其余点，实线 Poisson 核 \(1/[\pi(1+X^2)]\) 给 \(A=\{X\in[-4096,4096]:x+tX\in G\}\) 长度至少 \(2^{-10}\)。令 \(B=(-4097,4097)\times(1/2,3/2)\)。对每个 \(\varepsilon>0\) 和调和 \(w\)，
\[
 |w(0,1)|^2\le\varepsilon\int_B w^2+C_\varepsilon
              \int_{A\times(3/4,5/4)} w^2 .
\]
否则归一 \(\int_Bw^2=1\)，反例序列在内闭矩形上一致收敛到中心非零的调和函数（子列由内圆盘均值公式及一阶导数估计取得）。极限在 \(T=1\) 上实解析，故纵向平方积分几乎处处正。选一正阈值使其下方的集合长度小于 \(2^{-11}\)，则任意这些 \(A\) 上的积分有一致正下界，矛盾。

应用于 \(w(X,T)=\partial_x U(x+tX,tT)\)，乘 \(t\,dx\,dt\) 积分。固定 \(X,T\) 的变量替换 \((x,t)\mapsto(x+tX,tT)\) 给权因子 \(T^{-2}\)。第一项为至多 \(O(\varepsilon)I\)，第二项保留 \(1_G(x+tX)\) 后至多 \(O_\varepsilon(\int_G |Lg|^2)\)。取小 \(\varepsilon\) 吸收，得 \(V(g)\lesssim\int_G |Lg|^2\)。最后对 \(f\ge0\) 取 \(G=\{|Lf|\le f\}\)、\(g=f1_G\)，则 \(\|f-g\|_2^2\) 和 \(\int_G|Lf|^2\) 之和为重叠积分。用 \(L\) 与去均值投影的收缩性即得 (C)。

## 2　三角

只需圆卷积版。给非负偶 \(u\)、奇向量 \(A\)，都平方可积。置
\[
 z=A/\max(u,|A|),\quad X=uz,\quad Y=2A\cdot z-u|z|^2,\quad
 H=\int |X|^2=\int\min(u^2,|A|^2).
\]
零分母取零。有 \(|X|\le u,\ 0\le Y\le2|A|\) 和
\[
 H\le 2\langle X,A-u*A\rangle +\int Y(u*u-u).                       \tag{D}
\]
先令 \(u>0\)，在 \(x_1+x_2+x_3=0\) 的概率 Haar 平面上令 \(a_i=A(x_i)/u(x_i)\)，\(z_i=z(x_i)\)。单位球投影给
\[
 \sum_{i\ne j}z_i\cdot(a_i+a_j)\ge\sum_{i<j}|z_i+z_j|^2
             \ge\sum_i |z_i|^2 .
\]
首步是对 \(a_i,-a_j\) 的两个投影不等式相加。乘三边 \(u\) 的积并积分，左侧每项为 \(\int(z\cdot A)(u*u)-\langle X,u*A\rangle\)，后者的负号来自奇性。右端每项为 \(\int u|z|^2(u*u)\)，六对三即为 (D)。全部一阶绝对积分由 \(\|A\|_2\|u*u\|_2\) 控制。对 \(u+\varepsilon\) 取极限，\(X,Y\) 分别受 \(|A|,2|A|\) 控制，得到一般式。

## 3　截断与非负近似

反射平均不增加误差，可设 \(u\) 偶。写 \(u=F+b,\ \sigma=\|b\|_2,\ \mu=\int u,\ V=V(u)\)，则 \(\mu\le\sigma,\ n\le 2V+4\sigma^2\)。若 \(V=0\) 即毕。设 \(P\) 为与 \(F\) 卷积的正交投影，\(A_0=Lu\)，取
\[
 \tau=c V/(64W\mu),\qquad A=A_0\,1_{\{|A_0|>\tau\}} .
\]
由 (C) 的分布估计积分得 \(\|A-A_0\|_2^2\le2W\mu\tau=cV/32\)，\(H\ge cV/2\)，又 \(\|A\|_1\le V/\tau\lesssim\mu\)。因 \((I-P)LF=0\)，故
\[
 2\langle X,(I-P)A\rangle\le H/2+2\sqrt H\,\sigma .
\]
**误差 \(b\) 附加的卷积须保留配对。** 用 \(|X|\le u\) 得
\[
 |\langle X,b*A\rangle|\le\int |A|(u*|b|)
 \le \sqrt V\,\sigma+\|A\|_1\sigma^2 .
\]
这里 \(u*|b|=P|b|+b*|b|\)，第一项二范数至多 \(\sigma\)，第二项一致至多 \(\sigma^2\)。同理 \(u*u-u=(2P-I)b+b*b\)，反射 \(2P-I\) 等距，故
\[
 \int Y(u*u-u)\le 2\sqrt V\,\sigma+2\|A\|_1\sigma^2 .
\]
代入 (D) 得 \(cV/4\le6\sqrt V\,\sigma+O(\mu\sigma^2)\)，配方即得 (A)。若把 \(\|b*A\|_2\) 单独按 \(\|b\|_2\|A\|_1\) 粗估，最后会多付一个 \(\mu\)。

## 4　显式回代

若改用[指数预解核](../physical-idemaudit103/RESOLVENT.md)，则 \(c=1/4000000,\ W=9,\ \|Lg\|_2^2=V(g)/2\)。取 \(\tau=cV/(1024W\mu)\) 得 \(\|A-A_0\|_2^2\le cV/512,\ H\ge511cV/512,\ \|A\|_1\le220\mu\)。后一式按 \(\tau,V/(2W\mu)\) 三段积分。于是 (D) 给
\[
 \frac{8c}{9}V\le 6\sqrt V\,\sigma+880\mu\sigma^2,\qquad
 V\le\Big(\frac{729}{16c^2}+\frac{1980\mu}{c}\Big)\sigma^2,
\]
末步用 \(6\sqrt V\,\sigma\le4cV/9+81\sigma^2/(4c)\)。更精确地 \(n\le(\sqrt V+\sigma)^2\)，因 \(F\) 均值零。对 \(u=K+F\) 直接用 (D) 且 \((I-P)A_0=0\)，\(A\) 奇使 \(u*A=PA\)，右侧余项至多 \(440K^2(K-1)\)，这里 \(\sigma=K\) 且 \(K\ge1\)。恢复原稿 \(n\le 1980000000K^2(K-1)\)，正整数余弦深度严格大于 \(N^{1/3}/2000\)。

另取 \(u=(F-t)_+\) 得到对每个 \(t\ge0\) 的必要条件
\[
 n\lesssim\left(1+\int(F-t)_+\right)
 \left(\|F_-\|_2^2+\int\min(F_+,t)^2\right).
\]
固定 \(u\) 的质量时，截去低值并平移是二范数最优的非负近似（点态先最小化 \((F-u)^2+2tu\)）。若允许所有非负 \(u\)，在 (A) 右侧取下确界只需这族 \(t\)，因质量超过 \(\int F_+\) 时 \(F_+\) 同时不增两因子。
