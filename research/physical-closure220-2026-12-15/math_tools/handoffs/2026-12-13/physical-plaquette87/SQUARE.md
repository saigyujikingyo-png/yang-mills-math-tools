# 不加外场的平方和，端片每边只需对数次数

这里给 [ELECTRIC (1)](ELECTRIC.md) 的另一个上端。只用真实普通 Wilson 的开圆柱和端片多项式。正项可按空间边集分类，全部可用整步时间。为上控总和仍须处理指数多的空间图。这个表示不要求单个非阿贝尔环的期望或一般两个环的协方差具有固定符号。

## 1　用一条长开圆柱近似真空方向

沿用 \(T,M,V,D_k\)，写 \(v=M{\bf1}\)，\(\lambda=\|T\|_{\rm op}\)，
\(W_j=\langle v,T^j v\rangle\)。这相当于长 \(j\) 步的开圆柱，两端的磁面补足为完整权。给正整数 \(d\)，令
\[
 r=2d+n-1,\qquad h=T^{r/2}v,\quad
          D^\star=\log\frac{Z_n W_r}{W_{r+n}} .
\]
有
\[
     0\le D^\star-D_k\le
                    \frac{12\beta V n}{r}+\frac{12\beta V}{k}.   \tag{30}
\]
确实 \(u_j=\log W_j-j\log\lambda\) 凸且非增。对单位最大本征向量 \(\phi\ge0\)，因核 \(T(x,y)\le v(x)v(y)\)，有
\[
     1\ge W_0,\quad W_j\lambda^{-j}\ge\langle v,\phi\rangle^2
              \ge\lambda\ge e^{-12\beta V}.
\]
最后一个下端对每个 \(x,y\) 逐面估计 \(T\) 后取常数试验函数。故
\(0\le u_r-u_{r+n}\le n(u_0-u_r)/r\)。
又 \(S_j=\log Z_j-j\log\lambda\) 非负非增，\(Z_1\le1\) 由对角核即得。于是
\(D^\star-D_k=u_r-u_{r+n}+S_{kn}/k\)，证毕。若以 \(\log Z_n-n\log\lambda\) 作目标，右侧可去掉 \(1/k\) 项。

## 2　每边的有界次数坐标

此节把群矩阵的实化单位向量记作 \(w(x)\)。给 \(J\ge1\)，单边有限核为
\[
 K_J(x,y)= e^{-\beta}\sum_{j=0}^J
          \frac{\beta^j}{j!} (w(x)\cdot w(y))^j.
\]
它以实张量内积作 Gram 分解。将整个直和向量的 Haar 均值拿出来，写
\[
       K_J(x,y)=c_J+\sum_i f_i(x)f_i(y),\quad
        c_J>0,\qquad \int f_i(x)\,dx=0 .
\]
因为均值与任一 \(x\) 的内积恒等于均值模方，这是卷积的 Haar 不变性。每个 \(f_i\) 是原矩阵实坐标次数不超过 \(J\) 的多项式。令 \(f_0=\sqrt{c_J}\)。在空间各边独立选取下标 \(\alpha_e\)，写 \(f_\alpha(x)=\prod_e f_{\alpha_e}(x_e)\)。若所有非零下标边构成的图有叶子，\(\Pi f_\alpha=0\)，在该点作一次 Haar 平均即可。

对 \(J=\lceil32(\beta+\log n)\rceil\)，单边相对误差至多
\[
 \left|\frac{K_J(x,y)}{e^{-\beta s(xy^{-1})}}-1\right|
 \le e^{2\beta}\Pr\{\operatorname{Poisson}(\beta)>J\}
 \le \exp((e+1)\beta-J)\le n^{-32}.
\]
第二步对随机整数取一次指数矩。故 \(K_J\) 严格为正。只把一整张时间层改为此截断，任一正积分的对数代价至多 \(6V n^{-32}\)，Gauss 积分保留该界。其余所有层的作用一概未变。

## 3　可以按图逐组付费

定义下列原开圆柱读数
\[
 \begin{split}
       U_\alpha&=\langle M f_\alpha,T^{n-1}M f_\alpha\rangle,\\
       Y_\alpha&=\langle v,T^{d+n-1}M f_\alpha\rangle,\qquad
       R_\alpha=W_r U_\alpha-Y_\alpha^2 .
 \end{split}
\]
每个 \(R_\alpha\ge0\)。确实令 \(B=T^{(n-1)/2}M\Pi\)，则
\(U_\alpha=\|B f_\alpha\|^2\)，\(Y_\alpha=\langle h,Bf_\alpha\rangle\)，\(\|h\|^2=W_r\)。
即使 \(n\) 偶，上述三个开圆柱读数也全部使用整数次幂。按含一张截断层的周期算子作分解，
\[
      A_J=\sum_\alpha |B f_\alpha\rangle\langle B f_\alpha|,
       \quad \operatorname{Tr}A_J=\sum_\alpha U_\alpha,\qquad
              \langle h,A_J h\rangle=\sum_\alpha Y_\alpha^2.
\]
没有截断时 \(A_\infty=T^n\)。因此
\[
  D_J^\star=\log\left(1+
          \frac{\sum_\alpha R_\alpha}{\sum_\alpha Y_\alpha^2}
                  \right),\qquad
           |D_J^\star-D^\star|\le12 V n^{-32}.                     \tag{31}
\]
分母非零，仅全常数一项已严格正。分子可按边集、连通分量或次数分组，各组独立非负。分子取上端、分母取下端可直接代入。只截取分子某一部分会得到相反方向。开圆柱的非负平方来自同一 Hilbert 空间的正交投影，不能逐端擅自把单个带符号的期望改成正量。

取 \(L=d=n^6,\ k=n^5\)，(30)、(31) 的误差乘 \(n^3/V\) 后至多
\[
                       18\beta/n^2+12n^{-29}.
\]
因此在同一原时钟，(31) 给出 \(t^3e_P(t)\) 的另一个精确极限表达。此处的 \(J=O_G(1+\log n)\) 只约束每边次数。面积有 \(3V\) 根边，不能解释成总次数对数阶。
