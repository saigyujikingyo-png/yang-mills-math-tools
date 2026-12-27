# 由有限传播的二次型推出更新隙和物理隙

沿用 [SUM](SUM.md) 的单个平移分量。记 \(k\ge2,\ \rho=(1-\delta)^{1/k}\) 及 \(\sigma=\operatorname{arcosh}\sec(\pi/(2k))\)。本页证明
\[
 \boxed{\displaystyle
   \operatorname{spec}(P)\ \subset\ [0,\rho\cosh^2(w\sigma)]\cup\{1\}.
       }                                                           \tag{15}
\]
同时 \(P\) 的不动空间只含时间平移不变向量。结论在 [ODD (5)](ODD.md) 所用的 \(k\) 上有严格间隔。

## 1　只对局域差使用 Remez

令 \(T_j\) 是第一类 Chebyshev 多项式。对时间支架半宽 \(b\) 的任意局域 \(f\)，令
\[
 L_j=(1-P)T_j(2P/\rho-1)^2,\qquad
 H_j(p)=\sum_{t\in\mathbb Z}e^{-itp}\langle f,\tau^t L_j f\rangle.
\]
\(L_j\) 半正，且其多项式在一处取零。故由 [ODD (1)](ODD.md)，\(H_j\) 是非负三角多项式，次数至多
\(m_j=2b+(2j+1)w+2\)。非负性亦由对易性及正测度唯一性得到。此处 \(H_j\) 始终是一个有限和，没用 \(a_f\) 在零附近可能发散的 Fourier 级数。

当 \(p\ne0,\ \theta(p)\le \rho\)，在 \(\mathcal H_p\) 用 \(0\le P_p\le\rho\) 得
\[
              0\le H_j(p)\le a_f(p).
\]
左边在该点就是局域多项式的密度，因为 \(P\) 的每个固定有限幂保持局域性。取任意小 \(s>0\) 去掉 \(|p|<s\)，其余部分的 \(a_f\) 有有限统一上界 \(C_{s,f}\)，与 \(j\) 无关。由 (12) 至少还有弧长 \(2\pi-2\pi/k-2s\) 的好频率。[Tikhonov 与 Yuditskii 的定理 1.1](https://arxiv.org/pdf/1809.09726#page=2) 对任意次数 \(m\) 的三角多项式，在弧长至少 \(2\pi-s'\) 的集合上界为一时，给整圆上界 \(T_{2m}(\sec(s'/4))\)。严格长度版本先增大 \(s'\) 后取极限。于是
\[
   \langle f,L_j f\rangle
       \le C_{s,f}\exp\{2m_j\operatorname{arcosh}
                               \sec(\pi/(2k)+s/2)\}.              \tag{16}
\]
若 \(x>\rho\)，则
\[
      T_j(2x/\rho-1)^2
                 \ \ge\ \tfrac14\exp\{2j\operatorname{arcosh}(2x/\rho-1)\}.
\]
令 \(s\downarrow0\) 比较指数。任一位于
\((\rho\cosh^2(w\sigma),1)\) 内的闭区间，\(1-x\) 有正下端且
\(\operatorname{arcosh}(2x/\rho-1)>2w\sigma\)。先选足够小的固定 \(s\)，再令 \(j\to\infty\)，(16) 排除该区间上的全部谱质量。以稠密性得到 (15)。不能删去 \(1-P\) 直接用 \(T_j^2\)，否则远距 Fourier 系数不再消失。

## 2　不动空间

写 \(E={\bf1}_{\{1\}}(P)\)。它与 \(\tau\) 对易。对局域 \(f\)，在 \(p\ne0\) 处
\[
  d\mu_{E f}
     \ \le\ d\mu_{P^j f},\qquad
  a_{P^j f}(p)\le \theta(p)^{2j}a_f(p).
\]
故 \(\mu_{E f}\) 在非零频率只能落在 \(\theta=1\) 的集合上。由 (12) 让 \(k\to\infty\)，该集合为零测集，且 \(\mu_{E f}\le\mu_f\) 在非零频率绝对连续。因此 \(\tau E=E\)，先在局域读数再由稠密性。这一步不需要认定整个未选相空间只有一个真空，也不要求有限裸环面的近不动谱个数有界。

## 3　传回指定热谱

取 \(r=\rho\cosh^2(w\sigma)<1\)，置
\[
   \mathcal T_j(x)=\frac{T_j(2x/r-1)}{T_j(2/r-1)},\qquad
   \alpha=\operatorname{arcosh}(2/r-1)=2\operatorname{arcosh}(1/\sqrt r).
\]
\(\mathcal T_j(1)=1\)，由 (15) 在 \(1-E\) 上的算子范数至多 \(2e^{-j\alpha}\)。对 [WINDOW (9)](WINDOW.md) 的 \(U=(1-\tau)V/2\) 有 \(EU=0\)。故若 \(t>jw+C_V\)，(1) 给
\[
  |\langle JU,\tau^t U\rangle_\lambda|
    =|\langle JU,\tau^t\mathcal T_j(P) U\rangle_\lambda|
    \le2e^{-j\alpha}\|JU\|_{2,\lambda}\|U\|_{2,\lambda}
    \le 2e^{-j\alpha}.                                              \tag{17}
\]
所有分量共用同一 \(j\) 和 \(C_V\)。取混合平均后，令 \(j\) 为给定 \(t\) 的最大允许整数，得 \(|Q_t|\le C e^{-\alpha t/w}\)。[WINDOW (9)](WINDOW.md) 的正谱矩与此上端即给每个指定支撑相的下端 \(\alpha/w\)。任取合格 \(k\)，得 [ODD (5)](ODD.md)。

本证明没有要求真实的低能谱在某一物理动量上先有密度。沿时间平移变号只用于欧氏随机场中辅助更新的检验。只有最后的 (17) 才使用反射后的指定真空热谱。
