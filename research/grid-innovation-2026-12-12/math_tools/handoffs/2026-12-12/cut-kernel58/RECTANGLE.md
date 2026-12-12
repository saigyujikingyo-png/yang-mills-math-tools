# 单个可缩 Wilson 矩形与偶扇区的慢本征向量

在 [WILSON](WILSON.md) 的同一单顶点十自环模型中，原源可直接取一个由时间电面拼成的可缩 Wilson 矩形。该源对每条自环沿全时间圆同时变号均不变。以下使用 \(p=e^{-g_0a},\ n=L/2-1,\ t=p^n,\ g_0R\ge10\)，以及 WILSON 的真实双片算子 \(P_n\) 和内弧两端点 \(X\)。所有隐常数允许依赖固定物理周期 \(R\)。

## 1　真矩形的读数及时间键

固定同一条自环 \(i\)，取 \(l_i' a\to D_i,\ 0<D_1<D_2<R/4\)。为免下标混淆，下文将两个时刻直接写成 \(l_1,l_2\)，\(d=l_2-l_1\)。令
\[
  G_{12}=\prod_{j=l_1}^{l_2-1} g_j,\qquad
  \mathcal W=\operatorname{Re}\big[
          U_i(l_1)G_{12}U_i(l_2)^{-1}G_{12}^{-1}\big].
\]
该闭路为这条自环对应的连续 \(d\) 张时间电面的边界，故可缩，\(|\mathcal W|\le1\)。在每个顶点的完整规范变换下不变。时间键两次反向穿过，空间自环也在两时刻反向各穿过一次。记
\[
    w=e(x_0)e(x_n),\qquad
    m_\beta=\langle e,\operatorname{Re}U_i\rangle_{\pi_{\rm g}},\qquad
    f=E[\mathcal W-E\mathcal W\mid X].
\]

原群转移中，矩形前后两段仍用 \(T_{\rm g}\)，中间一段用 \(T_{\rm raw}\)。具体来说，把中段从 \(l_1\) 开始的每片自环按之前累积时间键同时共轭，端点 \(l_2\) 也变换。乘积 Haar 和各片的磁势都保持不变，电面上的时间键逐一消去，矩形插入变成 \(V_i\cdot W_i\)，其中 \(V,W\) 是变换后的两端自环数组。其后 \(T_{\rm g}^{\,n-l_2}\) 的核对第一个端点的同时共轭不变，所以换元不会改动第三段。所有中段时间键可积去。因此
\[
 E[\mathcal W\mid X]=
 \frac{\displaystyle\int T_{\rm g}^{\,l_1}(X_0,V)
        T_{\rm raw}^{\,d}(V,W)\,T_{\rm g}^{\,n-l_2}(W,X_n)\,
                   (V_i\cdot W_i)\,dV\,dW}
      {T_{\rm g}^{\,n}(X_0,X_n)} .                                  \tag{C1}
\]
WILSON 第 5 节已对 \(T_{\rm raw}\) 和 \(T_{\rm g}\) 证明相同的径向慢谱及非径向隙，所以 (W11) 的长弧展开对中段也成立。各段的物理长度固定且严格为正。将三段展开代入 (C1)，主项只在两内部点各自的方向上留下独立均匀积分，故 \(V_i\cdot W_i\) 在主项中变为 \(\operatorname{Re}V_i\operatorname{Re}W_i\)。对各自角变量再用奇偶性，只有中段取 \(e(V)e(W)\) 或两外段各取一次 \(e\) 的两项有贡献。对每个 \(A>0\) 一致有
\[
     E[\mathcal W\mid X]
       =m_\beta^2\,\frac{p^d+p^{n-d}w}{1+t w}+O_A(a^A).
                                                                        \tag{C2}
\]
这里 \(m_\beta\to1/2\)，由主井缩放和 (R6) 得到。

## 2　唯一非常数偶慢方向

取
\[
      V_{\rm ev}(X)=\frac{w-tp^2}{1+t w},\qquad
      q_{\rm ev}=\frac{p^2(1-t^2)}{1-t^2p^4}.
\]
在 WILSON 第 6 节的辅助律下，边缘相对于独立平稳两端点的密度正比于
\((1+t w)(1+t p^2 w)\)。因独立律下 \(Ew=0,\ Ew^2=1\)，有
\[
     E_{\widetilde\pi_n} V_{\rm ev}=0,\qquad
     \|V_{\rm ev}\|_2\asymp1,\qquad
     \widetilde P_n V_{\rm ev}=\frac{p^2(w-t)}{1+t p^2 w}.
\]
真实律与辅助律的相对误差为 \(O_A(a^A)\)，中心化 (C2) 得
\[
       f=b_\beta^{\rm rec} V_{\rm ev}+O_A(a^A),\qquad
       b_\beta^{\rm rec}=m_\beta^2
                 \frac{t(p^{-d}-p^d)}{1+t^2p^2}\gtrsim1 .           \tag{C3}
\]
这个正下界用于固定 \(R\)，其大小随 \(R\) 增大可变得很小。

直接通分有
\[
   (\widetilde P_n-q_{\rm ev})V_{\rm ev}
       =\frac{t p^2(1-p^2)(1+t^2 p^2)(w^2-1)}
              {(1+t w)(1+t p^2 w)(1-t^2p^4)} .
\]
由 \(\|e-s\|_2=O(\sqrt a)\)、\(s^2=1,\ \|e\|_\infty\le1+o(1)\)，得到真实算子上 \(O(a^{3/2})\) 的二范数余量和 \(O(a)\) 的一致余量。总体反演偶子空间中，独立算子 \(P_{\rm raw}\otimes P_{\rm raw}\) 只有 \(1\) 和 \(e_0 e_n\) 两个方向的本征值趋近一至 \(O(a)\)，其余距一至少 \(c/(1+\beta)\)。由 (W12) 的 Dirichlet 比较，\(P_n\) 在这个扇区只有一个非常数慢方向。记 \(v_{\rm ev}\) 为模板在该方向的投影，\(\lambda_{\rm ev}\) 为其本征值。常数方向的投影为 \(O_A(a^A)\)，故
\[
 \begin{split}
      \|V_{\rm ev}-v_{\rm ev}\|_2&\le C\beta a^{3/2},\qquad
      \lambda_{\rm ev}=q_{\rm ev}+O(a^{3/2}),\\
      \lim\frac{-\log\lambda_{\rm ev}}{a}
        &=2g_0\coth(g_0R/2)
          =g_0\tanh(g_0R/4)+g_0\coth(g_0R/4).                        \tag{C4}
 \end{split}
\]
按 WILSON (W14) 后的幂迭代，也有 \(\|V_{\rm ev}-v_{\rm ev}\|_\infty=O(\beta^2a)\)，先减去模板的真实均值再迭代。该能量是相邻双片条件算子的偶扇区读数。

## 3　原梯度、窄带和物理周期

在 \(x_0\in\mathcal B_\beta,\ x_n\in I_{a_+}\) 的薄层上，第一端点有两个正概率条件分支，另一端点留在正主井。模板作为 \(z_0=e_0,\ z_n=e_n\) 的函数，其第一偏导为
\[
             \frac{z_n(1+t^2p^2)}{(1+t z_0 z_n)^2}.
\]
当 \(z_n=1+O(e^{-c\beta})\) 时有严格正下界。因此 WILSON 第 7 节的原群条件协方差下界直接适用。上端用 [REPLICA 第 4 节](REPLICA.md) 的符号模板估计。由 (W16)、(C3)、(C4)，对 \(h=f,v_{\rm ev}\) 均有
\[
          \|h\|_2\asymp1,\qquad
          D_n(h)\asymp a,\qquad Q_n(h)\asymp\sqrt\beta\,a .          \tag{C5}
\]
给定 \(g_*>0\)，先取 \(R>40/g_*\)，再取 \(g_0\in(g_*/4,g_*/2)\) 使 \(2g_0\coth(g_0R/2)=g_*\)。足够窄的固定物理区间中，(C3) 的真实输入只投影到 \(v_{\rm ev}\)，系数为 \(b_\beta^{\rm rec}+O_A(a^A)\)。这给单一可缩矩形的窄带版本。

固定 \(D_1,D_2\) 时，(C3) 系数的极限含 \(e^{-g_0R/2}\)。因此这项中性读数在随后 \(R\to\infty\) 时衰减，不能由它识别非零的真空谱矩阵元。若改令 \(l_1 a\) 与 \((n-l_2)a\) 各保持固定正数，则 \(t p^{-d}=p^{l_1+n-l_2}\) 可保正下界，代价是矩形自身的物理长度随 \(R\) 增长。这两个量词须分开使用。

## 4　同时指定非零空间动量

仍可用 [MOMENTUM](MOMENTUM.md) 的独立位置阵列，每个位置只需一份单元。给定 \(p_*,g_*>0\)，选 \(R=2\pi k_1/p_*>\max(16,40/g_*)\)，\(k=(k_1,0,0)\)，\(q=2\pi k/L\)，其余沿用该页的 \(N=L^3,c_r=N^{-1/2}\cos(q\cdot r),B_k\)。每位置取本页同一固定物理尺寸的原矩形 \(\mathcal W_r\)，统一有界输入
\[
           U=B_k\exp\!\left(i\sum_r c_r\mathcal W_r\right),
           \qquad |U|\le1.
\]
由于 \(\sum_r c_r=0\)，可设 \(Z_r=\mathcal W_r-E\mathcal W_r\) 代入指数而不改变输入。令 \(\phi(c)=E e^{ic Z_r}\)，\(M=\prod_r\phi(c_r)\)。由 \(\operatorname{Var}\mathcal W_r\le1\)，有 \(|1-\phi(c)|\le c^2/2\)，遂 \(|M|\ge3/4\)。恰一个活跃位置的分量由
\[
         E\!\left[e^{i\sum c_sZ_s}\mid\text{位置 }r\right]-M
              =M\left(\frac{e^{ic_r Z_r}}{\phi(c_r)}-1\right)
              =iM c_r Z_r+O(c_r^2)
\]
得到。每个余量均值为零，合计的二范数至多 \(C(\sum c_r^4)^{1/2}=O(N^{-1/2})\)。因此 \(f_{\rm arr}=E[U\mid X]\) 的单位置部分为
\[
     \Pi_1 f_{\rm arr}
           =\frac{iM}{2\sqrt N}\sum_r e^{iq\cdot r} f(X_r)
                                        +O_{L^2}(N^{-1/2}).
\]
输入在各位置分别为反演偶。按 MOMENTUM 第 3 节的精细比较，每个活跃位置至少花 \(1.8g_0\) 的物理能量，两个位置至少 \(3.6g_0>2g_0\coth(g_0R/2)\)。于是足够窄的目标带只保留一个活跃位置的偶本征方向。空间 Fourier 投影再压成一维，得到
\[
           h=C_\beta N^{-1/2}\sum_r e^{iq\cdot r}v_{\rm ev}(X_r),
                   \qquad |C_\beta|\asymp1 .
\]
对 \(h\) 和原 \(f_{\rm arr}\)，(C5) 都成立。具体下端按活跃集合的梯度正交性，余量只花 \(O(\beta/N)=o(\sqrt\beta\,a)\)。上端用位置因子 \(G_r=E[e^{ic_r Z_r}\mid X_r]=1+i c_r f+O(c_r^2)\)，故
\[
       D_n(G_r)\lesssim c_r^2 a+c_r^4,\qquad
       Q_n(G_r)\lesssim c_r^2\sqrt\beta\,a+\beta c_r^4 .
\]
乘积范数与梯度估计按 MOMENTUM 第 4 节、REPLICA 第 4 节逐项相加，空间 Fourier 平均仍为收缩。这个推广保留独立位置阵列的限制，未引入时空旋转协变。

