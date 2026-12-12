# 从有界相对熵到变换后指数权的一致可积

用[第 68 轮试分布](../spatial-pressure68/TRIAL.md)。固定平坦图与有界长宽比，\(N\asymp m^4\)，\(\tau=\beta^{-1/2}\)，\(m\to\infty,\ m\tau\le c_0\)，先按图与截断取 \(c_0\) 充分小。本页只用辅助高模体积，最后四组真实低模列另外处理。

在反向估计上有一个方便的办法。真实测度可能看到试分布截断外的区域，故不能直接把上轮的相对熵反过来用。我们只把高概率好集转成真实测度下有固定正概率的集，再用真实测度的集中扩大它。

## 1　变换与好集

记标准 Gaussian 为 \(\gamma\)，\(\Omega=\{x:\tau\|Rx\|_4<\delta_a\}\)，\(d\mu=1_\Omega e^F d\gamma/\mathcal Z\)。按 [OUTPUT](../spatial-pressure68/OUTPUT.md)，
\[
 T(\xi)=\xi+\tau v(\xi),\quad A(\xi)=Dv(\xi),\quad
 \mathcal F(\xi)= F(T\xi)-\tfrac12\big(|T\xi|^2-|\xi|^2\big)
                                     +\log\det(I+\tau A(\xi)).
\]
设 \(\mathcal U=\{\tau\|A\|_{\rm op}<1/2,\ T\xi\in\Omega\}\)，\(B=\tau^2 E_\gamma Q\)。上轮给出
\[
 \log\mathcal Z-B=O(1),\qquad
       D_{\rm KL}(\nu\Vert\mu)\le C,\qquad
        E_{\widehat\gamma}|\nabla\mathcal F|^2\le C,
 \quad \nu=T_\#\widehat\gamma ,
 \tag{1}
\]
其中 \(\widehat\gamma=\psi^2\gamma/E\psi^2\) 的支撑上
\(\tau\|A\|_{\rm op}\le1/4,\ \tau\|RT\xi\|_4\le\delta_a/2\)。由 [WICK (5)](../spatial-pressure68/WICK.md) 的梯度界和 Gaussian Poincaré，\(\tau^2(Q-EQ)\) 二阶矩有界。由 [REMAINDER (8)](../spatial-pressure68/REMAINDER.md) 控制均值与梯度。对乘截断的余项使用 Gaussian Poincaré 时，截断微分只在概率指数小的区域，权函数和所有未微分多项式或对数项在那里至多按 \(1/\tau\) 的固定幂增长。因此
\[
        E_{\widehat\gamma}|\mathcal F-B|^2\le C.
\]
例如可对 \(\psi(\mathcal F-\tau^2 Q)\) 使用此论证，均值由 (8) 取权 \(w=\psi\) 得界。

还需要一个通常较大的量。令 \(M_\xi(h,k)=\langle\xi,D^2v[h,k]\rangle\)，则
\[
                       E_\gamma \|M_\xi\|_{\rm op}^6\le C N m^2.   \tag{2}
\]
事实上 \(M_\xi\) 是实对称 Gaussian 随机矩阵，对任意 \(h\) 有
\(E|M_\xi h|^2=\|Dv(h)\|_{\rm HS}^2\le C\sum_p\kappa_p^{-2}|h_p|^2\)。
用 [OUTPUT (4)](../spatial-pressure68/OUTPUT.md) 的六次迹方法即可。

记 \(\mathcal G\) 为 \(\psi>0\) 且下列各量至多 \(C_0\) 的集合，
\[
  |\mathcal F-B|,\quad|\nabla\mathcal F|,\quad
  \tau\|M_\xi\|_{\rm op},\quad\tau^2|v(\xi)|,\quad
                               \tau|\nabla F(T\xi)|.
\]
最后一项若从 \(\nabla F(0)=0\) 直接用 \(|\xi|\) 粗估会多花一阶。
在试分布支撑上 \(\nabla F(T\xi)\) 由链式法则和逆导数上端，至多为
\[
  2\left(|\nabla\mathcal F|+
    \tau|\nabla P|+\tau^2\|A\|_{\rm op}|v|
           +|\nabla\log\det(I+\tau A)|\right).
\]
行列式梯度由 \(\operatorname{Tr} A=0\)、(3) 的 Hilbert–Schmidt 界，至多 \(C\tau^2 m\|A\|_{\rm HS}\)。故以上各量二阶矩都一致有界。取 \(C_0\) 为充分大的固定常数，有 \(\widehat\gamma(\mathcal G)\ge1/2\)，由 (1) 与二元熵
\[
                  \mu(T\mathcal G)\ge\exp[-2(C+\log2)]>0.          \tag{3}
\]

## 2　从正概率扩张到近乎全概率

到 \(T\mathcal G\) 的欧氏距离是 1-Lipschitz。由 [TRIAL (11)](../spatial-pressure68/TRIAL.md) 对所有域内 Lipschitz 函数的浓集，(3) 使这个距离的均值一致有界。具体地，在原凸域上有
\(\mu\{\pm(f-E f)>x\}\le e^{-x^2/4}\)；
可由同一光滑凸延拓和域外二次势极限对全空间 Lipschitz 延拓应用对数 Sobolev 得出。因此对 \(r\) 充分大，
\[
             \mu\{\operatorname{dist}(x,T\mathcal G)>r\}
                            \le e^{-c r^2}.                        \tag{4}
\]
先固定 \(r\)，再送 \(\tau\to0\)。对任意 \(\xi_0\in\mathcal G\)，半径 \(3r\) 球全在 \(\mathcal U\)。这是因为 \(\tau A\) 的 Lipschitz 常数是 \(O(\tau)\)，\(T\) 的导数在此球至多 \(3/2\)，\(\tau R\) 从二范数到四范数的界是 \(C\tau\)。若 \(|x-T\xi_0|\le r\)，在半径 \(2r\) 球内迭代 \(\xi\mapsto x-\tau v(\xi)\) 即得原像。由此 \(T\mathcal U\) 包含 \(T\mathcal G\) 的开 \(r\) 邻域。

在同一球内 \(\|\nabla^2\mathcal F\|\le C\)，常数可取与固定的 \(r\) 无关，只需让格极限充分靠后。逐项核对如下。
* 由[原高模 Hessian 控制](../variance62/STEIN.md)，\(\|\nabla^2 F\|\le C\)。合成中的另一项至多 \(C\tau|\nabla F(T\xi)|\)，由中心点和上式控制。
* \(|T\xi|^2/2\) 的二阶项是 \(DT^*DT+\tau M_\xi+\tau^2 M_{v(\xi)}\)。由 \(D^2v\) 的一致双线性界、(2) 的好集条件及 \(\|Dv\|\le1/(2\tau)\)，范数有界。
* 对速度行列式作两次微分，沿 \(h,k\) 的量至多 \(4\tau^2\|Dv(h)\|_{\rm HS}\|Dv(k)\|_{\rm HS}\le C\tau^2 m^2 |h||k|\)。

结合中心点的函数值和梯度上端，整个像内对应的 \(\mathcal F-B\) 至多 \(C(1+r^2)\)。由真实换元、(1) 和 (4)，
\[
   E_\gamma[1_{\mathcal U}\, e^{\mathcal F-B}
                      1_{\mathcal F-B>C(1+r^2)}]
        +e^{-B}\mathcal Z\,\mu(\Omega\setminus T\mathcal U)
                                               \le C e^{-c r^2}.   \tag{5}
\]
若距离等于边界，取 \(2r\) 扩张即可调整常数。这里没有假设 \(T\) 在全空间单射。于是若 \(\mathcal F-B\) 在原 Gaussian 下弱收敛到 \(Y\)（在 \(\mathcal U\) 外可任意赋有限值），就有
\[
               \log\mathcal Z=B+\log E e^Y+o(1).                  \tag{6}
\]
先对指数作有界截断，再用 (5) 并令 \(r\to\infty\)。新项有有限指数矩的结论也包含在这一步中。

