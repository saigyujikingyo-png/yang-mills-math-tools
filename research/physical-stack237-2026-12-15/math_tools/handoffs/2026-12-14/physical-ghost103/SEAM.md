# 若把正有理高斯直接拿来替代真实时间键

本页只检验一种用途。给相邻两片，试把 [BOSON (15)](BOSON.md)
直接用作时间键涨落的条件**协方差**。若其本意是磁源的作用、
原场附加变量、试流或预条件器，不能套用本页的否证。
沿用 [LAW (10)–(11)](../physical-stiff102/LAW.md)、
[GAUSSIAN (20)–(23)](../physical-stiff102/GAUSSIAN.md) 的全部纸面条件，
取基本 \(SU(2)\)，同 [POLY §2](POLY.md) 的固定物理形状和对数裸轨道。

## 1　每个空间格点的相对熵有确定极限

给定原相邻片 \(X,Y\)，取该页的最近后验中心提升 \(\hat q\)，
\(u_x=\sqrt\beta\log_{SU(2)/\{\pm1\}}(q_x\hat q_x^{-1})\)。
\(H=H_X\)。取确定的 \(f_\beta\) 如 (15)，项数不限，允许随格调参。
假定 \(0<c_*\le f_\beta(12)\le C_*\)，且在 \((0,12]\) 的紧集上一致趋于
\(f\)。写 \(\lambda(p)=\sum_{i=1}^3(2-2\cos p_i)\)，
\(\langle g\rangle=\int_{[-\pi,\pi]^3}g(\lambda(p))\,d^3p/(2\pi)^3\)。
则在原两片外层 \(L^1\) 中，
\[
 \boxed{\quad
 \frac1V {\rm KL}\!\left(\operatorname{Law}_*(u)\,\Vert\,
                  N(0,f_\beta(H))\right)
   \longrightarrow
   \frac32\left\langle\frac1{x f(x)}-1+\log(x f(x))\right\rangle .
 \quad}                                                            \tag{36}
\]
\(x\) 是被平均函数的自变量。右端非负，只在 \(f(x)=1/x\) 于整个
\((0,12]\) 成立时为零。每个固定正极点表都有严格正的极限，
即使逐模逼近某个其它谱函数十分精确。
例如 \(f_\beta(x)=(x+s_\beta)^{-1},\ s_\beta\downarrow0\) 则极限为零。
零极限只指按格点归一的熵。

**推导。** 由正系数有
\[
           c_*\le f_\beta(x)\le 12 C_*/x,\qquad 0<x\le12.
\]
令 \(m_X=(3V)^{-1}\sum_i\delta_{\lambda_i(H)}\)。
对固定多项式，\(m_X\) 积分在外层 \(L^1\) 趋于自由平均。
确实每一固定闭回路在充分大的周期上由有限个面填充，原单面矩给
其伴随迹趋三。由一致逼近，这对固定连续函数也成立。
由 (10) 中惰性回返的**逐时刻**上端，
\(m_X([0,r])\le C(r^{3/2}+V^{-1})\) 于 \(0<r\le1\) 成立，
取 \(k=\lfloor1/r\rfloor\) 即得。对正根的低频对数分部积分可得
\[
 \int_{x\le r}|\log x|\,dm_X
 \le C r^{3/2}(1+|\log r|)+
       C V^{-1}(|\log r|+\log_+\|H^{-1}\|_{\rm op}).
\]
由 [POLY §2](POLY.md) 逆矩，末项期望趋零。
故 \(V^{-1}\log\det f_\beta(H)\to3\langle\log f\rangle\) 于 \(L^1\)。

记 \(G_t=\sum_{i<t}(I-H/12)^i/12,\ t=\lfloor\min(\beta^{3/4},L^2/16)\rfloor\)。
原耦合给 \(E\|u-W\|^2/V=o(1)\)，给定两片的 \(W\) 为
协方差 \(G_t H G_t\) 的中心高斯，二矩按点有界。
所以交叉熵的二次项可换成 \(W\)，因 \(\|f_\beta(H)^{-1}\|\le1/c_*\)。
在 \(x\ge r>0\)，\(xG_t(x)^2\) 一致趋 \(1/x\)，
在 \(x<r\) 用 \(\min(t/12,1/x)\) 和前述计数分部积分，
归一迹代价至多 \(C(\sqrt r+t/V)\)。故
\[
 V^{-1} E_*\langle u,f_\beta(H)^{-1}u\rangle
       \to3\langle 1/(x f(x))\rangle
\]
于 \(L^1\)。扣去 [GAUSSIAN (22)](../physical-stiff102/GAUSSIAN.md)
的真实切空间熵 \(\tfrac32(\log(2\pi e)-\langle\log x\rangle)\) 得 (36)。
\(z-1-\log z\ge0\) 且自由频率测度支撑全 \([0,12]\)，给等号条件。

## 2　不解矩阵就能核对的必要充分条件

不再预设 \(f_\beta\) 有极限，仍设 \(f_\beta(12)\) 上下有固定正界。
对 \(s_j\) 按 \(w_j/[(12+s_j) f_\beta(12)]\) 给质量，
常数项按 \(c/f_\beta(12)\) 放到无穷，所得概率为 \(\pi_\beta\)。
则 (36) 左侧在外层 \(L^1\) 趋零等价于
\[
      f_\beta(12)\longrightarrow1/12,\qquad
      \pi_\beta([\delta,\infty])\longrightarrow0
                     \quad\text{对每个固定 }\delta>0.               \tag{37}
\]
确实 \(f_\beta(x)/f_\beta(12)\) 是 \((12+s)/(x+s)\) 的平均，
在 \(s=\infty\) 处取一。它于 \(x\ge r\) 一致有界等度连续，
且 \(0<x<12\) 时只在 \(s=0\) 达到 \(12/x\)。
对任意子列取 \(f_\beta(12)\) 和把半轴末端补上无穷而紧化后的 \(\pi_\beta\) 的收敛子列，
应用 (36) 和等号条件即得两向结论。固定 \(s_j\) 但随格改变正权重，
若全部 \(s_j\ge\delta>0\)，仍不可能消除此熵密度。

## 3　回到群上的反向判别

若第 1 节的 \(f\ne1/x\)，则给两片后的**整张**真实时间键与
下列试抽的总变差在外层 \(L^1\) 中趋一。先抽 \(z\sim N(0,f_\beta(H))\)，
再设 \(q^{\rm tr}_x=\sigma_x\exp(z_x/\sqrt\beta)\hat q_x\)，
其中每点 \(\sigma_x=\pm1\) 可任意依赖两片、\(z\) 与额外随机数。
这是直接可观察的商群结论，未把 (36) 的相对熵下端反向套到投影。

选支撑避开零的实连续 \(g\)，使
\(\langle g/x\rangle\ne\langle gf\rangle\)。用
\(T(v)=(3V)^{-1}v^T g(H)v\) 判别。
由耦合与条件方差公式 \(2\operatorname{Tr}[(g(H)G_t H G_t)^2]/(3V)^2=O(1/V)\)，
真 \(T(u)\) 依概率趋 \(\langle g/x\rangle\)。
同理试抽 \(T(z)\) 依概率趋 \(\langle gf\rangle\)。
在 \(H\succeq a I,\ a=c/\beta\) 时
\(f_\beta(H)\preceq12C_*H^{-1}\preceq24 C_*(H+aI)^{-1}\)，
(10) 给每点协方差有确定上端。由高斯尾，试抽后取回最短商群对数
\(\tilde z_x=\sqrt\beta\log(q^{\rm tr}_x\hat q_x^{-1}\bmod\{\pm1\})\)
时 \(E_*\|\tilde z-z\|^2/V\le C e^{-c'\beta}\)。
此处 \(E_*\) 对试抽取条件期望，只用 \(|\tilde z_x|\le |z_x|\)
及在固定注入半径内二者相等。坏盒概率由 [TILT §4](TILT.md) 趋零。
故 \(T(\tilde z)\) 和 \(T(z)\) 之差依概率趋零。
取两个极限中点为阈值，两侧平均错误率都趋零，得到所述条件总变差结论。
不要求全片无割点越界。此处 \(\hat q\) 对两假设相同，
未将该检验偷换为同一时间圆的对径两片亲和度。


## 4　通过单格熵检验时，更不能省归一

(37) 成立时，\(\partial_x^j f_\beta(6)\) 对 \(0\le j\le4\)
都趋于 \(\partial_x^j(1/x)|_{x=6}\)，只需在第 2 节的平均式下求导，
各导数关于 \(s\in[0,\infty]\) 连续有界。
故 [BOSON §2](BOSON.md) 的 \(\ell_4\to6^{-4}>0\)。
交错性给 [TILT §5](TILT.md) 的 \(\Gamma\le1\)，即使项数发散也成立。
若在一张相邻片上给原律附加 \(N(0,f_\beta(H_X))\)，
省略这**一份合并高斯**的条件归一后再整体归一，
其 \(X\) 边缘与真片的负对数亲和度至少为 \(c V/\beta^2\)。
这一反向检验同时保留了 (36) 的零极限和实际 Wilson 原作用参照。
若仅在同一给定的 \(X,Y\) 内重新归一抽 \(z\)，该因子已被除回，
当然没有这种偏差。

