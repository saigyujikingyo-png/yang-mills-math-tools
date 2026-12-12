# 原转移在固定比例低能窗中的计数极限

取 [VACUUM (C10)](VACUUM.md) 的同一格族，三条偶空间周期 \(L_i/m\to a_i>0\)，\(m\to\infty,\ m=o(\sqrt\beta)\)。所有特征值按重数计，略去零特征值。以未归一转移的首值 \(\lambda_0\) 定义
\[
                  E_j=-m\log(\lambda_j/\lambda_0),\qquad
                 s=3d/2,\qquad v=a_1a_2a_3 .
\]
为描述极限测度，取指标 \((q,r)\) 满足 \(q\in\mathbb Z^3\setminus\{0\}\)，\(1\le r\le 2d\)。令 \(\mathbf n=(n_{q,r})\) 遍历有限支撑的非负整数族，包括全零族。定义
\[
 \epsilon_q=2\pi\left(\sum_i q_i^2/a_i^2\right)^{1/2},
              \qquad \Omega(\mathbf n)=\sum_{q,r} n_{q,r}\epsilon_q .
\]
对任意固定 \(E>0\)，
\[
 \boxed{\quad
  e^{-H_\beta-C_G}\#\{j:E_j\le E\}
       \longrightarrow
    \frac{v^{d/2}}{\Gamma(s+1)}
          \sum_{\mathbf n}\big(E-\Omega(\mathbf n)\big)_+^s .
       \quad}                                                      \tag{C15}
\]
右端对每个 \(E\) 是有限和，可以包括 \(E\) 恰为某个激发阈值的情况。特别对 \(0<E\le 2\pi/\max_i a_i\)，和中只有 \(E^s\)。这里的 \(\mathbf n\) 给出极限测度的系数，并未逐一对原谱态指定振子或颜色。

## 1　测度的直接识别

设 \(\nu_\beta=e^{-H_\beta-C_G}\sum_j\delta_{E_j}\)。由 (C10)，对每个 \(K>0\)
\[
  \lim_{\beta\to\infty}\int e^{-K x}d\nu_\beta(x)
       =v^{d/2} K^{-s}
                   \prod_{q\ne0}(1-e^{-K\epsilon_q})^{-2d}.          \tag{C16}
\]
右边按指数衰减绝对收敛。展开每个几何级数，以单调收敛可知它恰为测度
\[
      d\nu(x)=\frac{v^{d/2}}{\Gamma(s)}
                \sum_{\mathbf n}(x-\Omega(\mathbf n))_+^{s-1}\,dx
\]
的 Laplace 变换。因每份 \(\epsilon_q\) 都有共同正下端且任意有界窗内的 \(q\) 有限，紧区间上只出现有限个非零项。该测度没有原子。

把有限测度 \(e^{-x}d\nu_\beta\)、\(e^{-x}d\nu\) 用 \(u=e^{-x}\) 推到 \([0,1]\)。第 \(k\) 次矩的收敛由 (C16) 在 \(K=k+1\) 得出。总质量一致有界，以多项式一致逼近连续函数，于是弱收敛。再用 \(u^{-1}1_{\{u\ge e^{-E}\}}\) 作测试，唯一可能的间断点在极限测度下零质量，给出 (C15)。因右端连续非减，左端也非减，在每个有界 \(E\) 区间上还得到一致的绝对误差收敛，可用有限分割夹逼证明。

## 2　热圆上的能量涨落

对任意固定 \(K>0\)，以原热律 \(e^{-K E_j}/\sum_i e^{-K E_i}\) 读出 \(E_j\)，则所有固定阶矩都收敛。确实对任意整数 \(k\ge0\)，测试函数 \(x^k e^{-Kx}\) 在大于 \(R\) 的尾由 \(C_{k,K}e^{-K R/4}e^{-K x/2}\) 控制。该尾一致趋零，截断内由上节收敛。等价地，极限热分布为一个形状 \(s\)、率 \(K\) 的 Gamma 变量，加上独立的几何随机数 \(\sum_{q,r}\epsilon_q n_{q,r}\)，每个 \(n_{q,r}\) 的概率为
\((1-e^{-K\epsilon_q})e^{-K\epsilon_q j}\) 于 \(j\ge0\)。这些随机数的非零概率之和有限，故几乎处处仅有限个非零。于是
\[
 \begin{split}
   \lim E_{K m} E_j
       &=s/K+2d\sum_{q\ne0}\frac{\epsilon_q}{e^{K\epsilon_q}-1},\\
   \lim \operatorname{Var}_{K m} E_j
       &=s/K^2+2d\sum_{q\ne0}
                    \frac{\epsilon_q^2 e^{K\epsilon_q}}{(e^{K\epsilon_q}-1)^2}.
 \end{split}                                                       \tag{C17}
\]
这一步是正谱测度的指数尾控制，可读出方差。仅用凸函数的两根割线通常只能确定一阶导。

(C15) 还蕴含任意固定序号的 \(E_j\to0\)，因 \(H_\beta\to\infty\) 且任意 \(E>0\) 的计数趋于无穷。在十月指定裸轨迹上 \(m a_{\rm lat}\to0\)，将这里的 \(E_j\) 换成物理能量需再除以这个趋零因子。上述结论对固定物理盒的正质量隙没有直接的正反推论。
