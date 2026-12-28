# 在同一热迹上分别限制每个动量的总权和每个投影方向的总权

[SHARP (S1)](SHARP.md) 还控制同一精确动量上的全部重数。本页给一个可用热平移直接检查的形式。仍设 \(L=\log m,\ \log K\le m/L^2,\ H=\log(mK)\)，\(M=W_1(1/m;\mathbf n\ne0)\)。对任意固定 \(\gamma>0\) 写
\[
 w(v)=W_1((1+\gamma)/m;\ \mathbf n=v),\qquad
 M_\gamma=\sum_{v\ne0}w(v).
\]
当 \(m\) 充分大时，
\[
 \begin{split}
 \sup_{v\ne0} w(v)&\ll_\gamma M H^2/m^2,\\
 \sup_{\ell}\sum_{\substack{v:(v_x,v_y)\in\ell\\ (v_x,v_y)\ne(0,0)}}w(v)
                         &\ll_\gamma M H^2/m .                  \tag{M1}
 \end{split}
\]
第二式取全部过零的有理直线 \(\ell\subset\mathbb Q^2\)，另两种投影亦可。若 \(MH^2/m\) 很大，第二式也可以与 \(M_\gamma\) 的平凡上端取小。

## 一、在低窗上先保留整份热权

设 \(A\ge 2\) 为任意固定常数。对 \(0\le X\le A L\) 取 \(r=[10(1+X)]^{-1}\)。[素数窗口证明](PRIMES.md) 在 \(r\ge c_A/L\) 仍一致有效，因为 \(L^{-2}\log^{36}(3+1/r)=o(r)\) 不变。[固定斜空间 (D1)](SLICE.md) 在任意固定倍数 \(mL^2\) 的能窗上同样有效，只需在 \(N\le q/8\) 的核算里用 \(E/q=O_A(L^2)\)。

对 \(v\ne0\)，若在此动量上有 \(E_i/m\le X\)，任选一根非零坐标作为 \(x\)。按 (S1) 以 \(X\) 选两批素数，第二批固定 \(q\nmid v_x\)。模线下端的 \(w_{a,b,c}\) 是整个余类权，因此包含这个动量上所有能量不超过 \(mX\) 的热权之和。由 \(X(m/q-1)\le2\) 得
\[
 W_1(1/m;\ \mathbf n=v,\ E_i/m\le X)
    \ll_A \frac{M}{m^2}(1+X)[\log K+(1+X)L]^2 .                  \tag{M2}
\]
对精确投影方向 \(\ell\)，若指定窗内有任意非零投影，选其中一项的非零坐标为 \(x\)，同样让第二枚素数避开它。对这条线上的非零投影，\(n_x\ne0\)。其中 \(q\nmid n_x\) 的项全落在同一模线。其余 \(q\mid n_x\) 的非零坐标项按 (S3) 后的别名估计支付。选第二枚素数时需把 \(x,y\) 的两份别名质量先加起来取平均，费用至多加倍。于是该方向的原时长低窗上端是 (M2) 的右侧乘 \(m\)。不必统一为全部有理方向选择同一个素数，也不用分别限制其原始分子、分母。

## 二、沿能窗求和

取 \(A> 2+3/\gamma\)，对 \([k,k+1)\) 的 \(E_i/m\) 用 \(X=k+1\) 以及额外热因子 \(e^{-\gamma k}\)。因
\[
 (1+X)[\log K+(1+X)L]^2\le(1+X)^3 H^2,\qquad
                     \sum_{k\ge0}(k+2)^3e^{-\gamma k}<\infty ,
\]
对 \(k+1\le A L\) 求和给 (M1)。剩余尾至多 \(M e^{-\gamma(A L-1)}=O_\gamma(M/m^3)\)。

## 三、角平均的平方与方向分散

令
\[
       F_\gamma(\theta)=\sum_{v\in\mathbb Z^3}
                             w(v)e^{2\pi i v\cdot\theta}.
\]
按 Haar 概率积分，Parseval 与 (M1) 给
\[
 \int_{\mathbb T^3}\left| F_\gamma-\int_{\mathbb T^3}F_\gamma\right|^2
             =\sum_{v\ne0}w(v)^2
             \ll_\gamma M_\gamma M H^2/m^2 .                     \tag{M3}
\]
这里去掉的常数项是整块零动量热权，未假设真空单重。若 \(M_\gamma\ge a M>0\)，则有动量子表的最大点概率为 \(O_\gamma(H^2/(a m^2))\)，每个非零二维方向的概率为 \(O_\gamma(H^2/(a m))\)。这些概率的分母都是 \(M_\gamma\)。若 \(M_\gamma/M\) 很小，就不能借 (M3) 获得相同的归一化分散结论。

例如有额外谱输入保证某个低能非零动量存在时，其同标记、同能量的重数至少为 \(m^\alpha\)，则在 \(K\le m^\rho\) 下用 (M2) 得
\[
          E_i/m\ge(2+\alpha-\rho)\log m-5\log\log m-O_{\alpha,\rho}(1).
\]
这是额外重数假设的条件推论。普通立方群的有限轨道没有提供这种幂次重数。
