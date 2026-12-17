# 原 Wilson 单边卷积的两侧乘子，紧连通矩阵群

群 \(G\) 是正维紧连通矩阵群，表示 \(\rho:G\to U(q)\) 忠实。取
\[
 \phi(g)=\operatorname{ReTr}\rho(g)/q,\quad
 z_t=\int e^{t(\phi-1)},\quad
 k_t(g)=e^{t(\phi(g)-1)}/z_t .
\]
李代数以 \(\rho\) 上的归一 Frobenius 内积取正交基 \(e_j\)，\(d=\dim G\)。在不可约复表示 \(\lambda\) 上写 \(S_j^\lambda=-i\,d\lambda(e_j)\)，\(\sum_j(S_j^\lambda)^2=C_\lambda I\)，\(r_\lambda=\sqrt{C_\lambda}\)。记 \(k_t\) 在该表示上的卷积乘子为 \(c_\lambda(t)\)。

**定理。** 有只依赖群与所选表示的常数 \(a,A>0\)，对所有 \(t\ge1\) 及所有不可约表示
\[
 a\,\exp[-A\,r_\lambda\log(1+r_\lambda/t)]\le c_\lambda(t)
     \le A\,\exp[-a\,r_\lambda\log(1+r_\lambda/t)] .                \tag{1}
\]
\(t\) 在这里是裸电耦合，不是传播时间。小荷区的指数是 \(C_\lambda/t\) 量级，高荷尾是 \(r_\lambda\log(r_\lambda/t)\) 量级。两个常数一般不同。定理比较原 Wilson 核，不把它换成热核。

## 1　张量分解给出一个精确的过程

记 \(\Sigma=\rho\oplus\bar\rho\)，\(d_\lambda=\dim\lambda\)。在不可约表示上定义一步转移 \(M\)，
\[
 M(\lambda,\nu)=\frac{[\lambda\otimes\Sigma:\nu]\,d_\nu}
                              {2q d_\lambda},\qquad P_t=e^{t(M-I)} .
\]
每行和为一，且相对于 \(d_\lambda^2\) 可逆，因为 \(\Sigma\) 与对偶同构。用张量特征标乘法、Haar 正交及指数级数，
\[
 P_t(\lambda,\nu)=\frac{d_\nu}{d_\lambda}\int
           \chi_\lambda(g)\overline{\chi_\nu(g)}e^{t(\phi(g)-1)}dg ,
 \qquad
 P_t(\lambda,0)=z_t c_\lambda(t),\quad
 P_t(\lambda,\nu)\le d_\nu^2 z_t .                                  \tag{2}
\]
\(0\) 表平凡型。\(z_t\asymp(1+t)^{-d/2}\)，由单位元处二次展开和紧性即得。所有乘子非负且至多一。

在 \(\nu\) 按 \(M(\lambda,\cdot)\) 选取时，置 \(X=C_\lambda,\ Y=C_\nu,\ \Delta=Y-X\)。以 \(\Sigma\) 的 Casimir 矩阵记为 \(C_\Sigma\)，\(k=\|C_\Sigma\|^{1/2}\)。有
\[
 |\sqrt Y-\sqrt X|\le k,\qquad E\Delta=d,\qquad
       E\Delta^2=4X+(2q)^{-1}\operatorname{Tr} C_\Sigma^2.            \tag{3}
\]
第一项在张量积的 \(\nu\) 子空间中对任一单位向量，给全部生成元的直和范数用正反三角。后两项只需在 \(\lambda\otimes\Sigma\) 上对
\[
  I\otimes C_\Sigma+2\sum_j S_j^\lambda\otimes S_j^\Sigma
\]
及其平方取归一迹。按内积的选取，
\((2q)^{-1}\operatorname{Tr}S_i^\Sigma S_j^\Sigma=\delta_{ij}\)，且 \(\operatorname{Tr}S_j^\Sigma=\operatorname{Tr}C_\Sigma S_j^\Sigma=0\)，后者由共轭对消。没有要求 \(\rho\) 不可约。

## 2　由两个半程推出上端

固定 \(t\ge1\)，令 \(R(X)=\sqrt{X+t}\)。每步增量 \(u=R(Y)-R(X)\) 满足 \(|u|\le k\) 和
\[
 |E u|={|d-Eu^2|\over 2R(X)}
                 \le {d+k^2\over 2\sqrt t}.
\]
由指数级数对任意 \(\theta>0\) 有
\[
 E e^{\pm\theta u}\le 1+C\theta/\sqrt t+e^{k\theta}-1-k\theta .
\]
迭代后再对均值 \(t/2\) 的 Poisson 步数求和，任意起点的半程径向增量 \(W\) 均满足
\[
 E e^{\pm\theta W}
   \le \exp\{C\theta\sqrt t+(t/2)(e^{k\theta}-1-k\theta)\}.
\]
故当 \(h\ge C'\sqrt t\) 时，
\(\Pr(|W|\ge h)\le2\exp[-c h\log(1+h/t)]\)。
例如先选 \(C'\ge2C\)，再令 \(k\theta=\log(1+h/(kt))\)，余项由
\((1+z)\log(1+z)-z\ge z\log(1+z)/2\)
给出。

令 \(r=r_\lambda\ge C''\sqrt t\)。在 (2) 中将从 \(\lambda\) 到零的时间 \(t\) 分为两半。中间 \(r_\nu\le r/2\) 的部分，用 \(P_{t/2}(\nu,0)\le z_{t/2}\) 提出，上端为该常数乘下行的概率。余下部分用 \(P_{t/2}(\lambda,\nu)\le d_\nu^2 z_{t/2}\) 和可逆性，上端为同一常数乘从零上行的概率。两种径向变化都至少为 \(r/4\)。因 \(z_{t/2}/z_t\le C\)，除以 \(z_t\) 后没有留下额外 \(t^{d/2}\)。较小的 \(r\) 直接用 \(c_\lambda\le1\)，得 (1) 右边。

## 3　用向下跳的二矩得到高斯下端

对某些 \(c_1,C_1>0\) 有
\[
 E(\Delta_-)^2\ge c_1 X-C_1,\qquad \Delta_-=\max(-\Delta,0).
\]
由 (3)，\(E|\Delta|\ge 4X/(2k\sqrt X+k^2)\)，
\(E\Delta_-=(E|\Delta|-d)/2\)，再用 Jensen 即得。对 \(s\ge1\)，取
\[
 u(s,X)=s^{-b}e^{-A_0 X/s}.
\]
则
\[
 \frac{(M-I)u}{u}\ge -A_0d/s+
            {A_0^2\over 2s^2}(c_1 X-C_1)
       \ge -b/s+A_0 X/s^2 =\partial_s\log u
\]
只需 \(A_0\ge2/c_1,\ b\ge A_0d+A_0^2C_1/2\)。第一式只在 \(\Delta<0\) 时保留指数的二次项。在有界函数上 \(M\) 是收缩，对 \(P_{\alpha-v}u(T+v)\) 求导并积分，得到
\[
                P_\alpha u(T,\cdot)\ge u(T+\alpha,\cdot)
                              \quad(T\ge1,\ \alpha\ge0).             \tag{4}
\]

对一常数 \(c_0>0\)，当 \(s\ge1,\ X\le c_0s\) 时 \(c_\lambda(s)\ge1/2\)。事实上在单位元附近用指数坐标 \(Z\)，
\[
  1-\operatorname{Re}\chi_\lambda(e^Z)/d_\lambda
       \le X\,|Z|^2/2 .
\]
在小球外用 2，\(k_s\) 下小球内的二矩是 \(O(1/s)\)，球外质量是指数小。非平凡型的 Casimir 值有正的共同下限，故较小有界 \(s\) 可让条件只包含平凡型。

置 \(s=t/2\ge1,\ y=X/s\)。把 (4) 用在
\[
 \mathbf1_{\{X\le c_0s\}}
         \ge e^{-A_0 X/T}-e^{-A_0 c_0s/T},\qquad
                  T=\epsilon s/(1+y).
\]
若 \(T\ge1\)，得
\[
 P_s(\lambda,\{C_\nu\le c_0s\})\ge
        \left({\epsilon\over2(1+y)}\right)^b e^{-A_0 y}
                       -e^{-A_0c_0(1+y)/\epsilon}
        \ge c_2 e^{-C_2 y}.                                         \tag{5}
\]
最后一式对所有 \(y\ge0\) 只须选一个充分小的 \(\epsilon\in(0,1)\)。用 \(\log(1+y)\le y\) 后，第二项至多第一项的一半。再由第二个半程的 \(P_s(\nu,0)\ge z_s/2\) 及 \(z_s\ge z_t\)，(5) 给出 \(c_\lambda(t)\ge c e^{-C X/t}\)。当 \(t\) 足够大，条件 \(T\ge1\) 覆盖 \(r_\lambda\le c_3t\)，\(c_3\) 为某个固定正数。这一步省去了从微小时间的热核下界延拓时可能出现的额外 \(t^{-b}\)。

## 4　任意远的尾

令 \(\ell_\lambda\) 为 \(\lambda\) 在 \(\Sigma^{\otimes j}\) 中出现的最小 \(j\)，则
\[
            r_\lambda\le k\ell_\lambda,\qquad
            \ell_\lambda\le C_G(1+r_\lambda).                       \tag{6}
\]
第一式迭代 (3)。第二式用[紧连通群的最高权分类](https://www.math.stonybrook.edu/~aknapp/download/Beyond2-clickable.pdf#page=353)。极大环面的特征格与闭正室组成有理多面锥内的格点。把锥剖成有限个由线性无关格向量生成的锥，中心的自由方向先分正负号。每个格点写成这些向量的非负整数组合加上基本平行体内的一个余点，系数总和至多 \(C(1+|\lambda_{\rm hw}|)\)，余点表有限。用李代数的同一内积，在最高权向量上只取环面方向平方得 \(|\lambda_{\rm hw}|\le r_\lambda\)。每个生成元与余点对应的不可约表示均在某个有限次张量幂中，因为忠实表示与其共轭的矩阵元分点，Stone–Weierstrass 与字符正交即可。两个最高权向量的张量积给最高权之和的分量。因此所需总次如 (6)。同一论证保证有界 Casimir 区只有有限多个表示，且只有平凡表示的 Casimir 为零。

在 (2) 中保留 \(j=\ell_\lambda\) 一项，利用 \(d_\lambda\le(2q)^j,\ z_t\le1\)，得到
\[
                  c_\lambda(t)\ge e^{-t}(t/(2q)^2)^j/j! .
\]
对 \(r_\lambda\ge c_3t,\ t\ge1\)，其负对数至多
\(t+j\log_+((2q)^2j/t)\le C r_\lambda\log(1+r_\lambda/t)\)。
剩余有界的 \(t,r_\lambda\) 区间用同一有限项给出正下端。与第 3 节合成 (1) 的下界。整个比较作用于**单边**，尚未抵消空间磁面与边数。
