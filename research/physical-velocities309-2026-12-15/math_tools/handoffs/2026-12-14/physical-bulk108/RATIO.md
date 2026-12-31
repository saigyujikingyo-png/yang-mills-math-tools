# 可变时长和任意实区间

沿用 [CUBE](CUBE.md) 的上游实表与结论。在空间 \(u^3\) 选时长 \(\tau u\)。任取 \(1/2\le\tau\le\tau_*<1\)，不必在各层选同一个比例。记
\[
 k_\tau=K_u(\tau)/K_u(2\tau),\quad
 X_\tau=k_\tau K_u(\tau),\qquad
 Q_\tau=X_\tau\left(\frac{K_u(\tau)K_u(3\tau)}{K_u(2\tau)^2}-1\right).
\]
只需一只短圆的完整对径表。取 \(u_j=2^j u_0\) 时下标 \(j\) 取代 \(\tau_j\)。若无严格初值，则
\[
 \boxed{\quad b-a\le C\left(1+\log X_a+
                          \sum_{a\le j<b}\log(1+Q_j)\right).\quad}     \tag{16}
\]
这里 \(X_a\) 也是选定的原时长 \(\tau_a u_a\)。常数 \(C\) 可以依赖 \(\tau_*\)，不依赖任何一次选择。本页只要求 \(u_0>0\) 固定。可将 \(Q_j\) 换成 [CUBE 末段](CUBE.md) 中同一时长的其它读法。

## 1　立方压强

仍用 \(w_i=u E_i,\ y_i=k_\tau e^{-\tau w_i}\)，于是
\[
 X_\tau=\sum y_i=\sum y_i^2,\qquad Q_\tau=\sum y_i(1-y_i)^2.
\]
仿照[第 105 轮 (2)–(5)](../physical-masslower105/CUBE.md)有
\[
         b(u)\le C_{\tau_*}\log(1+\sqrt{Q_\tau}).                     \tag{17}
\]
给出参数核对。选 \(1<\rho<11/10\) 使
\[
 r=(\rho-\tau)/(1-\tau),\qquad
       \tau r^3<1,\qquad \tau(r^6-1)\le1
\]
在 \(\tau=\tau_*\) 成立，故在整个区间成立。依次将三条边由 1 伸到 \(\rho\)。按已伸长根数 \(j\)，记热对数为 \(S_j(t)=\log K_u(t;S^{(j)})\)，另两根作旁观轴时的有限边压强差为该稿的 \(g_j\)。由 (X2) 有 \(S_j(\tau)\le r^j\log X_\tau\)。由 (X1) 及凸性有
\[
 g_j(\tau)-g_j(1)\le S_j(\tau),\quad
 g_j(\tau)-g_j(\rho)\le r[g_j(\tau)-g_j(1)].
\]
将 (R2) 的左端取在 \(\tau\)，得同序能级
\(E_{j,i}\ge r^{-j}E_{0,i}-(r^j-r^{-j})\log X_\tau\)。在 \(s_j=\tau r^j\) 取指数乘子，余部的放大至多 \(X_\tau^{\tau(r^{2j}-1)}\le X_\tau\)。第一张表上 \(y_i\le1/2\) 的尾权之和至多 \(4Q_\tau\)，其余编号至多 \(X_\tau+2Q_\tau\) 个。故
\[
 S_j(1)\le S_j(s_j)\le L=\log X_\tau+\log(1+6Q_\tau).
\]
以 \(W_j=L-S_j(1)\) 记费用，\(W_0\le 2\log k_\tau+\log(1+6Q_\tau)\) 因为 \(2\tau\ge1\)。仍有
\(W_{j+1}+(\rho-1/\rho)g_j(1)\le(\rho-s_j)W_j/(1-s_j)\)。
由同稿 (5) 下的三次放轴得 (17)。这个步骤用了 \(1-\tau_*>0\)。

## 2　旧层的三点差只付深尾

令 \(c_j=b(u_j)-\tau_j^{-1}\log k_{\tau_j}\)，\(R_j\) 按 [CUBE §1](CUBE.md) 取同一实盒的上确界，改用本页的 \(c_j,X_j\)。记
\[
 P_j=\prod_{l\in\{j,j-1,j-4\}}(1+Q_l),\quad
 \theta=\frac{1/3-1/4}{\tau_* -1/4}\in(0,1).
\]
对 \(j\ge4\)，有
\[
          R_j\le C P_j^C(Q_j+Q_j^\theta R_{j-1}^{1-\theta}).        \tag{18}
\]
先看单位立方。此时 \(Z_{c_j}(t)=\sum_i y_i^{t/\tau_j}\)。在 \(1/2\le t\le11/5\) 及 \(y\ge1/2\) 上，[CUBE §2.1](CUBE.md) 的二次多项式及其误差上端对 \(p=t/\tau_j\in[1/2,22/5]\) 仍适用。\(y<1/2\) 区的多项式绝对和至多 \(C Q_j\)，若 \(p\ge1\) 真幂也同样。以下只需 \(t<\tau_j\)。

在 \(y_i<1/2\) 中，另分出
\[
 w_i>b(u_j)+16|c_{j-1}|+4\log2 .
\]
这里的 \(w_i\) 取当前尺度。前一尺度在空间 \(2,2,2\)、时长 \(1/2,1,3/2\) 读到的三个迹之二阶差为
\[
 \sum_i p_i(1-p_i)^2\le4R_{j-1},
 \qquad p_i=\exp[(b(u_j)-16c_{j-1}-w_i)/4].
\]
在分出部分 \(p_i<1/2\)，所以该部分的 \(\sum e^{-w_i/4}\le16e^{4|c_{j-1}|}R_{j-1}\)。它的 \(\sum e^{-\tau_jw_i}\le4Q_j\)。对两个和插值至 \(t\)，新层指数为
\((t-1/4)/(\tau_j-1/4)\ge\theta\)。\(k_{\tau_j}^{p}\) 付至多 \(C P_j^C\)。在未分出部分，用 \(w_i\) 上限直接给 \(y_i^p\le C P_j^C y_i\)。用 \(x^\lambda z^{1-\lambda}\le x+x^\theta z^{1-\theta}\) 于 \(\theta\le\lambda\le1\)，即得单位立方的 (18)。

同理，非零动量的 \(M_u(\tau_j)\le C Q_j\) 用 (T9) 保留。旧层的 \(M_u(1/4)\) 仍由 [CUBE (4) 之前](CUBE.md) 的三点差上控，不需新的阈值。插值至 \(1/3\) 得
\[
        M_u(1/3)\le C P_j^C (Q_j+Q_j^\theta R_{j-1}^{1-\theta}).
\]
其余 [CUBE (6)–(7)](CUBE.md) 只用这两项、\(b(u),|c_j|,b(u/16)\) 和 \(b(u/2)\)。由 (17) 各乘子仍为 \(C P_j^C\)，得到 (18)。旧中心与新中心的差只用于深尾阈值和有限乘子，没有乘本层的全部热权。

## 3　段首、两短臂和实区间

写 \(L_j=\log(1+R_j)\)，由 [CUBE §3](CUBE.md) 同样得
\[
    L_j\le (1-\theta)L_{j-1}
                  + C\sum_{l\in\{j,j-1,j-4\}}\log(1+Q_l).
\]
段首 \(u_a\) 的 \(R_a\) 可不付。对 \(1\le h\le4\)，\(R_{a+h}\) 所用的所有热时间都至少为 \(\tau_a u_a\)。在时间 \(\tau_a\) 且三边从一伸至不超过 \(32\) 时，用 (X2) 三次，\(\log K\le C_{\tau_*}\log X_a\)。因此在新盒子上 \(\log X_{a+h}\le C_{\tau_*}\log X_a\)。由 \(Q_l\le X_l^2\)、(17) 和共同减法，
\(L_{a+h}\le C(1+\log X_a)\)。迭代得
\[
 \sum_{a<j<b}L_j\le C\left(1+\log X_a+
                                  \sum_{a\le j<b}\log(1+Q_j)\right).
\]

现在在各 \(j>a\) 的**同一立方空间**，改读 \(1/2\) 时长的 \(Q^\circ_j\)。用 [CUBE (10)](CUBE.md) 的三个迹 \(A',B',C'\)，空间改成单位立方。若 \(2R_j<X_j\) 则 \(Q^\circ_j\le72R_j\)。否则 \(A',C'\le3R_j\) 而 \(B'\ge e^{b-c_j}\ge1\)，故 \(Q^\circ_j\le(3R_j)^5\)。\(\log(1+Q^\circ_j)\le C L_j\) 在两支都成立。对 \([a+1,b)\) 用 [CUBE (1)](CUBE.md)，段首 \(\log X^\circ_{a+1}\) 由刚才的 (X2) 上控。加一即得 (16)。

**任意实区间。** 设 \(u=u_0e^x\)，\(\tau(x)\) 可测且在上述紧区间。无严格初值蕴含
\[
 v-u'\le C\left(1+\log X_{\tau(u')}(u_0e^{u'})
        +\int_{u'}^v\log(1+Q_{\tau(x)}(u_0e^x))\,dx\right)
                 \qquad(0\le u'<v).                              \tag{19}
\]
常数可取为与可测选择无关。反之若有违反的一列区间、选择，令长度趋于无穷且右方括号与段长之比趋零。对各 \(\sigma\in[0,\log2)\)，在网格 \(\sigma+j\log2\) 上读数，只取 \([u'+\log2,v)\) 内的点。第一点相对 \(u'\) 的伸长倍率在 \([2,4]\)，同一 (X2) 估计对所有选择一致。对每个固定 \(\sigma\) 用 (16)，费用和除以段长的下极限严格为正。对 \(\sigma\) 积分并用 Fatou 即矛盾。无需为所有 \(\sigma\) 预设同一离散常数。

取固定 \(\tau\) 时，[ACTION (11)–(14)](ACTION.md) 因此全保留。按相应比例选择原格时，四面常数和 \(nV_{\rm lat}\) 按真实格点数算。若 \(\tau\) 依赖 \(x\)，(19) 仍成立，但不得在 (15) 直接忽略改变形状的导数。
