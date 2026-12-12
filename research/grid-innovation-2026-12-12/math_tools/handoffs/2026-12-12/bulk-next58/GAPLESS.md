# 紧自旋无隙检验

本页检验 [KERNEL](KERNEL.md) 和 [TRANSFER](TRANSFER.md) 的逻辑边界。只用一个实自旋，无规范群。它保留紧状态、原场正核、双切口高斯中介、任意端点交叉比以及定量侧壁转移。仍有非零慢变量，且局部观测在物理极限有幂律尾。

## 1　模型与时间核

在同样的四维周期格取 \(x_v\in[-1,1]\)，测度对乘积 Lebesgue 的密度正比于
\[
    \exp\!\left[-\frac{\gamma}{2}
        \left\{\sum_{v\sim w}(x_v-x_w)^2+L^{-2}\sum_v x_v^2\right\}\right],
     \qquad \gamma=\kappa\beta .
\]
每条无向边收一次。固定 \(\kappa\) 足够大。每个时间核有交互因子 \(e^{\gamma X\cdot Y}\)，两端的其余势各自吸入。因此给定
\(G=\sqrt\gamma(X+Y)+\xi\) 时两端条件独立，这对两缝同时成立。由 [BLOCK](../coherent-tube/BLOCK.md) 的证明，全部预测、平均及截断界适用，导数归一化用 \(\gamma\)。

以空间矩形室的壁面自旋为墙。室内二次型的空间 Dirichlet 条件给 Hessian 下界 \(c\gamma r^{-2}\)，相邻时间块耦合范数至多 \(\gamma\)。直接对整条桥使用 [KERNEL (7)](KERNEL.md)，无需判好，内部区间恒为 \((-1,1)\)。端片梯度的混合导数范数至多 \(\gamma\)，端片直径 \(O(r^{3/2})\)。于是对任意墙和任意端片，
\[
                  \mathcal D(K_{u,v})\le
                     C\gamma r^5e^{-c(v-u)/r},\qquad v-u\ge3 .
\]
这比该页 (1)–(2) 的门槛更小。[TRANSFER (10)–(16)](TRANSFER.md) 因此都适用。

## 2　有限盒慢方向

先不截断。记 \(\widehat x_k(t)\) 为第 \(t\) 张空间片上单位二范数 Fourier 向量的系数。写
\[
 \lambda_k=L^{-2}+4\sum_{j=1}^3\sin^2(\pi k_j/L),\qquad
 2(\cosh\omega_k-1)=\lambda_k .
\]
在时间上反演三对角精度矩阵得到
\[
 \gamma E[\widehat x_k(t)\overline{\widehat x_k(0)}]
  =G_k(t)=\frac{\cosh((L/2-t)\omega_k)}
                  {2\sinh\omega_k\,\sinh(L\omega_k/2)},
                 \qquad 0\le t\le L.                                \tag{17}
\]
确实对 \(t\ne0\bmod L\) 右端满足齐次递推，\(t=0\) 处的单位跳跃由双曲函数差公式给出。四维 Fourier 展开与按 \(|k|\) 的壳计数给
\[
 \gamma E x_v^2
 \le C L^{-4}\sum_{k\in[-L/2,L/2]^4\cap\mathbb Z^4}
                          \frac{L^2}{1+|k|^2}\le C .
\]
于是整个场超出自旋区间的概率至多 \(2L^4e^{-\gamma/(2C)}\)。取固定 \(\kappa\) 使它为 \(o_R(a^2)\)。紧模型恰为对未超出事件的条件化。下文所有有界读数的一阶或二阶矩因此只变 \(o_R(a^2)\)。

取 \(Z_t=\sqrt{\gamma/L}\widehat x_0(t)\)，\(U=\sin Z_0\)。由 (17) 有 \(\operatorname{Var} Z_0\to\tfrac12\coth(1/2)\)，且
\(E|Z_0-Z_t|^2\le Ct/L\) 对 \(0\le t\le L/2\) 成立，先在未截断模型中计算。第一条切口从 0 向负时移动，第二条从 \(L/2\) 向正时移动。由取 \(\sin Z_{-b}\) 作为末片预测和正交投影，
\[
 \liminf\|U\|_2^2>0,\qquad
  C_0-C_b\le \|U-\sin Z_{-b}\|_2^2
                 \le Cb/L+o_R(a^2).
\]
所以侧壁条件均值仍保留非零方差。这里也可用任意固定的有界 Lipschitz 三角多项式替换正弦并中心化。若要求消掉某个有限阶数以内的单变量 Hermite 分量，可在极限 \(Z_0\) 律下取足够多个互异频率的正弦，解有限个齐次正交条件。线性无关保证非零余项。这些解析有界读数的 Hermite 展开不会在某个有限阶结束。

还可避开任意固定个数的最低空间 Fourier **整数指标**。取 \(k=(k_*,0,0)\)，\(k_*\) 超过所删指标的最大模，选 \(L\) 是 \(2k_*\) 的倍数。把 \(\widehat x_0\) 换成 \(\sqrt2\operatorname{Re}\widehat x_k\)，仍取正弦。由 (17) 方差趋向依赖 \(k_*\) 的正常数，差平方仍为 \(O_{k_*}(b/L)\)。沿第一轴平移 \(L/(2k_*)\) 格令读数变号，故其平移谱只含第一整数指标为 \(k_*\) 的奇数倍的频率。沿另两轴不变。预测和未截断的中介平滑均与平移对易，也保留该性质。此例未去掉整个固定物理动量球。

## 3　局部物理观测也没有指数尾

取实光滑紧支撑 \(f\) 且 \(\int f\ne0\)。物理周期 \(R\) 足够大让支撑放在中间。考虑
\[
        \Phi(t)=\sqrt\gamma\,a^2\sum_{\mathbf x} f(a\mathbf x)
                                              x_{(\mathbf x,t)} ,
                  \qquad A(t)=\sin\Phi(t).
\]
先在全高斯模型计算。当 \(at\to\tau\in[0,R]\) 时 (17) 给极限协方差
\[
 V_R(\tau)=R^{-3}\sum_{k\in\mathbb Z^3}
   |\widehat f(2\pi k/R)|^2
   \frac{\cosh(E_k(R/2-\tau))}{2 E_k\sinh(E_k R/2)},\quad
            E_k=\sqrt{|2\pi k/R|^2+R^{-2}} .
\]
这里 \(\widehat f(p)=\int e^{-ipx}f(x)\,dx\)。离散式中对应因子为 \(aG_k(t)\)，而 \(a^3\sum f(a\mathbf x)e^{-2\pi i k\mathbf x/L}\) 在居中指标上由反复差分得到任意阶的 \(C_{R,N}(1+|k|)^{-N}\) 上界，故可逐项取极限。再令 \(R\to\infty\)，得到
\[
             V(\tau)=\int_{\mathbb R^3}
                  \frac{|\widehat f(p)|^2 e^{-|p|\tau}}{2|p|}
                     \,\frac{dp}{(2\pi)^3}.
\]
零频项为 \(O(R^{-2})\)，其余 \(|p|<\delta\) 的项合计为 \(O(\delta^2)\)，由壳计数即可。对固定 \(\delta\) 外部用 Riemann 和与快速衰减。换元 \(p=u/\tau\) 得 \(V(\tau)\sim c_f\tau^{-2}\)，\(c_f>0\)。

由二元高斯特征函数，有界局部读数的两时协方差极限为
\(e^{-V(0)}\sinh(V(\tau))\)。第 2 节的整体截断不改变该极限。因此这个紧模型在同样的短管和两缝方差转移下仍有局部幂律相关。任何进一步的正隙推理都需引入能排除此类长波的额外信息。
