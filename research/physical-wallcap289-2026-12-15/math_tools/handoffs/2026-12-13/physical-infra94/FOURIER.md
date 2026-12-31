# 原 Wilson 归一 Fourier 系数在高裸强度下一致向上

固定一个十月原紧矩阵群及其忠实酉表示。采用表示给出的归一实迹内积，
\(s(g)=1-\Re\operatorname{Tr}(g)/d\)，
\(z_\beta=\int e^{-\beta s}\,dg,\ d\nu_\beta=z_\beta^{-1}e^{-\beta s}\,dg\)。
对任意不可约酉型 \(\pi\) 写
\[
 \varphi_\pi(g)=\Re\operatorname{Tr}\pi(g)/d_\pi,\qquad
 a_\pi(\beta)=\int e^{-\beta s}\varphi_\pi,\quad
 r_\pi(\beta)=a_\pi(\beta)/z_\beta,\qquad
          -\Delta\varphi_\pi=\lambda_\pi\varphi_\pi .
\]
\(\Delta\) 是该内积的双不变 Laplace 算子。
\(G\) 可不连通，\(\lambda_\pi=0\) 允许有限分支型。
\(a_\pi\) 是群卷积算子的实际特征值，因面价为实对称类函数。

**命题。** 存在只依赖这份表示的 \(\beta_*,c>0\)，
对所有 \(\beta\ge\beta_*\) 同时有
\[
 \begin{split}
     &0\le r_\pi(t)\le r_\pi(\beta)
                    &&(0\le t\le\beta,\ \text{所有 }\pi),                  \tag{1}\\
     &\partial_\beta\log r_\pi(\beta)
        \ge c\min\{\lambda_\pi/\beta^2,\sqrt{\lambda_\pi}/\beta\}
                    &&(\lambda_\pi>0).                                   \tag{2}
 \end{split}
\]
非平凡有限分支型在此范围也有 \(r_\pi'>0\)，未给它们 (2) 中正的多项式下端。
固定任意 \(K<\infty\)，在 \(0<\lambda_\pi\le K\beta\) 上还有
\[
 \begin{split}
     r_\pi(\beta)&=e^{-\lambda_\pi/(2\beta)}+O_K(\lambda_\pi/\beta^2),\\
     \partial_\beta\log r_\pi(\beta)&=\lambda_\pi/(2\beta^2)
                                        +O_K(\lambda_\pi/\beta^3).         \tag{3}
 \end{split}
\]
由 (2) 向无穷积分，若 \(\sqrt{\lambda_\pi}\le\beta\) 则
\(-\log r_\pi\ge c\lambda_\pi/\beta\)，否则
\(-\log r_\pi\ge c\sqrt{\lambda_\pi}(1+\log(\sqrt{\lambda_\pi}/\beta))\)。
[下页](DELETION.md) 将 (1) 用在同一原格的全部面上。

## 1　严格正性

取底层实矩阵空间的正交实坐标，使 \(|g|=1\)，
\(s(g)=|g-I|^2/2\)。坐标维数取 \(m=2d^2\) 即可。对 \(\beta>0\)，
\[
 K_\beta(g,h)=e^{-\beta|g-h|^2/2}
          =\int_{\mathbb R^m}e^{i\langle\xi,g-h\rangle}\,d\gamma_\beta(\xi),
 \qquad \gamma_\beta=N(0,\beta I_m).
\]
它在每个非零矩阵系数上二次型严格正，因为有限测度的 Fourier 变换连续，
若在正密度高斯下平方积分为零，则测度本身为零。
故 \(a_\pi>0\)。在 \(\beta=0\) 非平凡型系数为零。
对有限 \(\beta\)，非平凡型有 \(r_\pi<1\)，而固定型在无穷端趋一。

## 2　用矩阵 Fourier 变换处理全部高型

写 \(F(\xi)=\int_G e^{i\langle\xi,g\rangle}\pi(g)\,dg\)，则
\[
   d_\pi a_\pi(\beta)=\int\|F\|_{\rm HS}^2\,d\gamma_\beta,\qquad
   u=\frac{\int|\xi|^2\|F\|_{\rm HS}^2\,d\gamma_\beta}
           {\int\|F\|_{\rm HS}^2\,d\gamma_\beta}.
\]
直接求高斯密度的导数得
\[
          \partial_\beta\log a_\pi
                  =-\frac m{2\beta}+\frac{u}{2\beta^2}.                    \tag{4}
\]
矩阵空间的左乘作用为实正交作用。取李代数标准正交基 \(X_j\)，
相应的矩阵空间生成元记 \(L_j\)。由 \(F(g\xi)=\pi(g)F(\xi)\)，
\[
  \lambda_\pi\|F\|^2
      =\sum_j\|dF(\xi)[L_j\xi]\|^2
      \le C|\xi|^2\|\nabla F\|^2 .
\]
先开平方，乘 \(\|F\|\) 后积分，再用 Cauchy 不等式。这一步只用二阶矩 \(u\)。
又 \(\Delta_{\mathbb R^m}F=-F\)，因为 \(G\) 在单位球面上。
从 \(\tfrac12\Delta\|F\|^2=\|\nabla F\|^2-\|F\|^2\)
把 Laplace 移到高斯密度，得到
\[
        \lambda_\pi
          \le C u\left(1-\frac m{2\beta}+\frac{u}{2\beta^2}\right)
          \le C u(1+u/(2\beta^2)).                                       \tag{5}
\]
于是 \(u\ge c_1\min(\lambda_\pi,\beta\sqrt{\lambda_\pi})\)。
选固定 \(K\) 充分大，当 \(\lambda_\pi\ge K\beta,\ \beta\ge1\) 时
\(u\ge 2m\beta\)。由 (4) 和 \(z_\beta'\le0\) 得 (2)。

同一估计还保证对每个固定 \(B>0\)，当 \(\lambda_\pi\) 足够大时
\(r_\pi'(t)>0\) 在整个 \(0<t\le B\) 上成立。确实
\(u/t\ge c_1\min(\lambda_\pi/B,\sqrt{\lambda_\pi})\)。
这可排除早期某一高型曾经越过后期上端的可能性。

## 3　低型不损失最低正 Casimir

在单位元指数坐标 \(g=\exp X\) 中有
\(s=|X|^2/2+O(|X|^4)\)，
\(|\nabla s|^2=|X|^2+O(|X|^4)\)，
\(\Delta s=D+O(|X|^2)\)，\(D=\dim G\)。
因为 \(s\) 忠实且反演不变，补集指数小，标准换元 \(X=Y/\sqrt\beta\)
给 \(\mathbf E_{\nu_\beta}|X|^j=O_j(\beta^{-j/2})\)（只计坐标邻域）及
\(\bar s_\beta=\mathbf E_{\nu_\beta}s=D/(2\beta)+O(\beta^{-2})\)。
后式也可由 \(\int\Delta e^{-\beta s}=0\)、前两项展开和
\(\mathbf E|X|^4=O(\beta^{-2})\) 直接算出。

把密度记 \(p_\beta\)。恒等式
\[
    \partial_\beta p_\beta+\frac{\Delta p_\beta}{2\beta^2}
      =p_\beta\left(\tfrac12|\nabla s|^2-s
                           +\bar s_\beta-\frac{\Delta s}{2\beta}\right)    \tag{6}
\]
两边总积分为零。小邻域上括号为
\(O(|X|^4+\beta^{-1}|X|^2+\beta^{-2})\)。
又 \(0\le1-\varphi_\pi(\exp X)\le\lambda_\pi |X|^2/2\)，
由酉对角化、\(1-\cos v\le v^2/2\) 及 Casimir 平方和即得。
正的 \(\lambda_\pi\) 有一个固定正下界，因紧群 Laplace 算子谱离散，
零空间为分支常值函数。把 (6) 与 \(\varphi_\pi-1\) 配对，得到
\[
      |r_\pi'(\beta)-\lambda_\pi r_\pi(\beta)/(2\beta^2)|
                                 \le C\lambda_\pi/\beta^3.                 \tag{7}
\]
右侧额外的 \(\lambda_\pi/\beta\) 因子来自减去常数，
否则最低正型的导数主项与粗余项同阶。

当 \(\lambda_\pi\le K\beta\)，在 \([\beta,\infty)\) 上用积分因子
\(e^{\lambda_\pi/(2t)}\le e^{K/2}\)，由 \(r_\pi(\infty)=1\) 得 (3) 第一式。
所以 \(r_\pi\ge e^{-K/2}/2\) 对足够大 \(\beta\) 成立。
代回 (7) 得第二式及 (2) 的剩余范围。

非平凡的 \(\lambda_\pi=0\) 型在 \(G^\circ\) 上平凡，
\(s\) 在其余分支有统一正下界。于是对足够大的 \(\beta\)
\[
       r_\pi'=\mathbf E_{\nu_\beta}
                 [(1-\varphi_\pi)(s-\bar s_\beta)]>0 .
\]
至此所有型在某个共同 \(B\) 以后都单调。
第 2 节末段表明，只有有限多个型需要再同 \([0,B]\) 比较。
对每个非平凡的这种型，\(r_\pi\) 在该紧区间的最大值严格小于一，
故再提高共同门槛即得 (1)。
