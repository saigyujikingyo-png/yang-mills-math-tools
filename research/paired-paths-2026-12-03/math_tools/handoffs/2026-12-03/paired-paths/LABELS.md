# 从短圆预测到长圆序号，允许删掉小概率标签

以下是有限格不等式。读出物理隙另需主线的极限和局部谱传递。使用普通完整热圆，不交换空间尺寸和耦合。\(P=Na,\ 0<m<N,\ \theta=m/N\)，使用偶步切片。归一热权按非增序计重数。写
\[
 p_i=\lambda_i^N/Z_N,\quad q_i=\lambda_i^m/Z_m=p_i^\theta/S,\quad
 S=\sum_i p_i^\theta,\quad u_N=\sum_i p_i^2 .
\]
\(F_n=K_{n/2}/\sqrt{Z_n}\) 既是对径片联合密度的逐点正平方根，也是 Hilbert–Schmidt 范数为一的核。奇异值为该圆热权平方根。

## 1　短圆必须同组后验，长圆须包含异组

短圆首片 x 律为 \(\rho\)。标记概率 \(\alpha_j(x)\)，组质量 \(\pi_j=\int\alpha_jd\rho\)。次片条件密度平方根为 \(f_x\)。从同一标签独立重取首片时，配对律为
\[
 d\rho(x)d\rho(x')\sum_{\pi_j>0}\frac{\alpha_j(x)\alpha_j(x')}{\pi_j}.
\]
两个独立标签偶然相同再筛选会把标签权变成正比于 \(\pi_j^2\)。给定首片对，从次片第一个空间块依序向后读。前缀密度为 a,b，下一块条件亲和度是 \(1-h\)，则该前缀的亲和度下降为 \(\int\sqrt{ab}\,h\)。逐层求和后取上式真权，得
\[
 \eta=1-\sum_j d_j,\qquad d_j=\pi_j\|\mathbb E[f_x\mid j]\|^2 .
\]
条件律各自积分掉未读后缀。若标签随机，在首片增添独立币，等距提升 \(F_m\)。组指示乘 \(\sqrt\rho/\sqrt{\pi_j}\) 形成正交系，\(d_j\) 是提升后的 \(F_m F_m^*\) 在这些方向的对角元。这给 [LIBRARY (7)](../face-library/LIBRARY.md)，连同对角元的凸性给出更细的
\[
 S^{-1}=\|q\|_{1/\theta}\ge(\sum_j d_j^{1/\theta})^\theta
            \ge (1-\eta)r^{\theta-1}.                                  \tag{7}
\]
最后一步也适用于任意固定 r 维空间保留短圆份额 \(c=1-\eta\)，由 Ky Fan 与 Hölder，毋需按标签构造。令 \(S_*\) 为得到的 S 上端，例如 \(r^{1-\theta}/c\)。另可对带符号试核 L 取
\(S_*= \|L\|_{2/(2-\theta)}^2/|\langle L,F_m\rangle_{HS}|^2\)，
由 Schatten 对偶。这些上端取小。若 \(\theta\le1/2\)，以 q 为抽样权取 Jensen 还给 \(S_*\le u_m^{\theta-1}\)，这里表示可另选该上端。

长圆两端标签独立掷币，\(C_{jk}\) 为标签联合概率的平方根。用乘积块写 \(F_N=(F_{jk})\)，则 \(\|F_{jk}\|_{HS}=C_{jk}\)。矩阵乘积逐块用三角和 Hilbert–Schmidt 不等式
\[
 \|(F_NF_N^*)_{ji}\|_{HS}\le\sum_k C_{jk} C_{ik},\qquad
 u_N\le\mathrm{Tr}(CC^*)^2.                                             \tag{8}
\]
随机标签也可先等距提升两端再分块。这复核了 [LIBRARY (8)](../face-library/LIBRARY.md)。若两端在独立片上共用一个公平币，真秩一而标签对角表会报告 1/2，错误方向不能使用。

## 2　直接控制三圆

\[
 \boxed{ X= S\sum_i p_i^{2-\theta}
        \le S_* u_N^{1-\theta}\le (r u_N)^{1-\theta}/c }                \tag{9}
\]
其中最后一步采用秩上端或与其取小。中间一步在 p 抽样下对 \(x^{1-\theta}\) 用 Jensen。均匀 r 重热权、全保留时取等。沿 \(am\sim C_0\log P\)，只需 \(c\ge P^{-a_0-o(1)},\ r u_N\le P^{b_0+o(1)}\) 即有 \(X\le P^{a_0+b_0+o(1)}\)，可取 \(a_0,b_0\ge0\)。不需要 r 自身多项式，也不需短圆预测误差趋零。依 [real-crossing 的条件传递](../real-crossing/SPECTRUM.md)，\(2j+1>a_0+b_0\) 时共同谱隙下端为
\((2j+1-a_0-b_0)/(C_0\,4^{(j-1)(j+2)/2})\)。这里没有验证原格上 c 与 r 的增长。

## 3　只付删去标签的概率，不乘字典大小

在长圆标签表任选要保留的格子，遮去其余格子得到 \(C_g\)。丢掉的**真实联合概率**记 \(\zeta\)。设 \(d\ge2\) 为整数，
\(U_d=\mathrm{Tr}[(C_gC_g^*)^d]\)。
对序号放大整数 \(M\ge2\)、物理能差 E，定义
\(I=\{i:p_i>0,\ p_i\le e^{PE}p_{Mi}\}\)，\(\epsilon=\sum_{i\in I}p_i\)。有
\[
 \boxed{\displaystyle
 \sqrt\epsilon\le\sqrt\zeta+
 \left(U_d^{(1-\theta)/(d-1)}\,S_*\,e^{amE}/M\right)^{(d-1)/(2(d-\theta))}.} \tag{10}
\]
证明如下。删去同一组块后核为 G，\(\|F_N-G\|_{HS}^2=\zeta\)。
按交替闭链展开迹，各项的绝对值用各块 HS 范数乘积上控，故
\(\mathrm{Tr}[(GG^*)^d]\le U_d\)。取原核左奇异向量 \(e_i\)，置 \(s_i=\|G^*e_i\|^2,\ b_i=\min(s_i,p_i)\)。对角凸性给 \(\sum b_i^d\le U_d\)。反三角给 \(\sum(\sqrt{p_i}-\sqrt{b_i})^2\le\zeta\)。另一方面
\[
 \sum_{I} b_i^\theta\le e^{amE}\sum_i p_{Mi}^\theta
       \le e^{amE} S_*/M .
\]
最后一步按连续 M 项分组取末项，含重数。把 \(b_i=(b_i^d)^{(1-\theta)/(d-\theta)}(b_i^\theta)^{(d-1)/(d-\theta)}\) 代入 Hölder，再对平方根用三角即得。**删去的质量不能从 (9) 的纯度中直接扣除。** (10) 的目标已经换成异常序号概率。

因此若 \(\zeta=o(1)\)，且 \(S_* U_d^{(1-\theta)/(d-1)}\le P^{b+o(1)}\)，则对任意 \(0<E<(2j+1-b)/C_0\) 可选 \(P^{b+C_0 E+o(1)}\ll M<P^{2j+1-\delta}\)，其中 \(\delta>0\)。由[序号传递](../rank-shift/RANK.md)并让 E 逼近端点，仍得 \((2j+1-b)/(C_0\,4^{(j-1)(j+2)/2})\) 的条件下端。先在固定物理盒细化，再沿原指定提取扩盒。若副本和测试表由数据选取，须给统一误差或另行留出。

## 4　严格区分两个目标

抽象正对角转移，长圆有一个权 \(1/L\) 和 \(D=\lceil e^L\rceil\) 个相等其余权。令 \(P=L,\ \theta\sim C_0\log L/L\)，格步可取偶整数近似。短圆取全部 \(D+1\) 个方向。长圆按本征坐标取标签，删去第一个格子后 \(\zeta=1/L\)，\(U_2=(1-1/L)^2/D\)。于是 (10) 中 \(S_*U_2^{1-\theta}\le(1+1/D)^{1-\theta}\)。但是 \(X\ge D^{1-\theta}(1-1/L)^\theta L^{\theta-2}\) 超过一切固定幂。该例只分离两个有限谱输入，未经 Wilson 动力学实现。
