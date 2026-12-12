# 原高模积分的三次项与半方差

沿用 [FOURIER](FOURIER.md)、[VOLUME](VOLUME.md) 的固定常值低模 \(b\)，取 \(\xi\in E\simeq\mathbb R^r\)，\(Z= D_b^{-1/2}\xi\in E\)，\(y=Z/\sqrt\beta\)。在标准高斯 \(\gamma\) 下 \(Z\) 的全边协方差为 \(K_b\)。记
\[
 \Omega=\{\xi:\|Z\|_4<\delta_a\sqrt\beta\},\quad
 U(y)=\mathscr S(e^y e^b)-\mathscr S(U^b)-\tfrac12\langle y,D_b y\rangle ,
\]
并以 \(V_{b,3},V_{b,4}\) 表 \(U\) 在零点的三次与四次齐次项。一次项由平移不变性为零。令
\[
   F=-\beta U(y)+j_b(y),\qquad
         Q=-\beta^{-1/2}V_{b,3}(Z),\qquad G=F-Q .
\]
以下在 (1) 的范围内证明
\[
 \boxed{\ 
 \log\int_\Omega e^F\,d\gamma
      =\beta^{-1}\!\left(
          E_\gamma[J_{b,2}(Z)-V_{b,4}(Z)]
                +\tfrac12 E_\gamma V_{b,3}(Z)^2\right)
        +O_a\!\left(\frac{mN\ell}{\beta^{3/2}}+\frac1\beta\right).
       \ }                                                         \tag{31}
\]
由于 \(N\asymp m^4,\ \beta\ge c^{-2}m^{7/2}\ell^6\)，余项为 \(O(1)\)。中间的 \(N/\beta\) 项可以增长，故不能仅按其绝对大小估算。

## 1　欧氏标准坐标中的曲率

设 \(v\in E\)。有
\[
  |V_{b,3}''(y)[v,v]|\le C_a\|y\|_4\|v\|_{\rm h}^2,\qquad
  |(U-V_{b,3})''(y)[v,v]|\le C_a\|y\|_4^2\|v\|_{\rm h}^2 .        \tag{32}
\]
在 \(b=0\)，由 \(s(P)=|I-P|^2/2\)，三次项是每个面的
\(\langle C_0 y,\partial_y^2P(0)[y,y]\rangle/2\) 之和。\(C_0 y\) 只含两个一阶差。若一阶差作用在 \(v\) 上，则按二、四、四次 Hölder 和 (9) 得第一式。若差作用在 \(y\) 上，先在扭曲周期上作一次分部求和，差作用在局部两项的乘积上。每项都含一份 \(v\) 的移位差和一份 \(v\) 值，因为乘积与共同共轭相容，且普通扭曲差满足带移位的乘积法则。仍得同一上端。实际 \(b\) 的三次项与此式的局部系数差至多 \(C|b|\)，由
\(|b|\|y\|_4\|v\|_4\|v\|_2\le C_a\|y\|_4\|v\|_{\rm h}^2\)
控制。面函数在固定小邻域的其余 Hessian 系数至多 \(C\sum_{e\in p}|y_e|^2\)，再用 (9) 得第二式。

由 (11)、(28)、(32)，在整个 \(\Omega\) 有
\[
 \begin{split}
   \|\nabla_\xi^2 Q\|&\le C_a\|Z\|_4/\sqrt\beta,\qquad
   \|\nabla_\xi^2 F\|\le C_a(\delta_a+\delta_a^2+m^2/\beta)\le1/2,\\
   \|\nabla_\xi G\|_2
      &\le \frac{C_a m}{\beta}
            \left(\|Z\|_2+\left(\sum_e |Z_e|^6\right)^{1/2}\right).
 \end{split}                                                       \tag{33}
\]
取 \(\delta_a\) 充分小后用 (1)。最后一式中 \(j_b'(0)|_E=0\) 和 (28) 给第一项，其余作用在各边的一阶余项至多相邻 \(C|y|^3\) 之和，换到 \(\xi\) 坐标只损失 \(C_a m/\sqrt\beta\)。另有
\[
             \|\nabla_\xi^2 Q\|_{\rm HS}^2
                        \le C_a\ell\,\|Z\|_2^2/\beta .             \tag{34}
\]
确实令 \(M=V_{b,3}''(Z)\) 先作用在全部边上，系数是相邻 \(Z\) 的固定线性组合，每行列非零块数有固定上端。所需平方和是 \(\beta^{-1}\operatorname{Tr} M K_b M K_b\)。固定两处局部块，两个核系数绝对值的乘积由 (13) 至多 \(C_a(1+r)^{-4}\)，\(r\) 为两处的周期距离。对其中一处求和至多 \(C_a\ell\)。再将两处的 \(|Z|\) 乘积以各自平方和控制，得 (34)。

## 2　均匀凸概率的方差工具

给 \(\Omega\) 上的 \(e^{sF}d\gamma\) 归一，记为 \(\mu_s\)，\(0\le s\le1\)，相应的期望和方差记 \(E_s,\operatorname{Var}_s\)。由 (33)，每个 \(\mu_s\) 对光滑函数满足
\[
                \operatorname{Var}_s f\le2 E_s|\nabla_\xi f|^2 .  \tag{35}
\]
以下给一个证明以说明截断边界不增加常数。先在全欧氏空间取光滑势 \(V\)，\(\nabla^2 V\succeq\kappa I,\ \kappa>0\)，密度 \(w\propto e^{-V}\)，\(L=\Delta-\nabla V\cdot\nabla\)。对紧支撑光滑 \(u\)，两次分部积分给
\[
     \int(Lu)^2 w=\int\big(\|\nabla^2u\|_{\rm HS}^2+
                    \langle\nabla u,\nabla^2 V\nabla u\rangle\big)w
                      \ge\kappa\int|\nabla u|^2 w .
\]
\(Lu\) 的像在零均值子空间稠密。若 \(h\in L^2(w)\) 与全部像正交，分布意义下
\(\Delta(hw)=-\operatorname{div}(hw\nabla V)\)。乘局部光滑截断 \(\chi\)，\(\Delta(\chi h w)\) 可写成紧支撑二次可积向量场的散度加一项二次可积函数。由 Fourier 变换在频率大于一处除以频率平方，得 \(h\) 局部有一阶弱导且局部二次可积。因而 \(\operatorname{div}(w\nabla h)=0\)。取半径 \(D\) 内为一、支撑在半径 \(2D\) 内、梯度至多 \(C/D\) 的光滑截断 \(\eta\)，用 \(\eta^2 h\) 作测试，可由局部光滑逼近实现。Cauchy 给
\(\int \eta^2|\nabla h|^2 w\le C D^{-2}\int h^2 w\)，故 \(h\) 为常值。现在由
\(|\int f Lu\,w|\le\|\nabla f\|_{L^2(w)}\|Lu\|_{L^2(w)}/\sqrt\kappa\)
及稠密性得全空间的方差上端。

在本题取 \(\kappa=1/2\)，闭凸球 \(\bar\Omega\) 上的势减去 \(\kappa|\xi|^2/2\) 后是光滑凸函数。先取其在所有闭球点的支撑平面的上确界，给出全空间凸延拓。给该延拓加 \(D\operatorname{dist}(\xi,\bar\Omega)^2\)，卷积紧支撑光滑概率核，最后补回 \(\kappa|\xi|^2/2\)。先令卷积半径趋零，再令 \(D\to\infty\)，由固定支撑平面的仿射下端和高斯支配收敛，得到 (35)。只需将测试函数从闭球附近用光滑截断延拓即可。此证明对每个有限维度分别作极限，所得方差常数统一。

## 3　所有插值律下的矩

\(\mu_s\) 在扭曲平移群下不变，且 \(E\) 不含不动向量，所以 \(E_s Z=0,\ E_s\nabla_\xi Q=0\)。也有
\[
            \Delta_\xi Q=0,\qquad
                      \langle \xi,\nabla_\xi Q\rangle=3 Q .        \tag{36}
\]
前者因左端为平移不变的线性函数，后者由齐次性。这个消去一次项的步骤需要在整个高模子空间上进行。

由 (13) 在原点的上端，\(Z_e\) 每个标量分量的梯度二范数至多 \(C_a\)。由 (35) 及均值为零，所有固定阶矩均有统一上端。具体地先取二次矩，再对标量分量的 \(p\) 次幂用 (35)，它的 \(2p\) 次矩至多该 \(p\) 次幂均值的平方加 \(C_a p^2\) 倍的 \(2p-2\) 次矩，按整数 \(p\) 归纳。特别对任意固定 \(p\ge1\)，
\[
       \big(E_s\|Z\|_4^p\big)^{1/p}\le C_{p,a}m,\qquad
     \mu_s\{\|Z\|_4>\delta_a\sqrt\beta/2\}
                      \le C_{p,a}(m/\sqrt\beta)^p .               \tag{37}
\]
标准高斯本身也满足这些式子。按 (1)，任意预定负幂的 \(\beta\) 都可通过取足够高的固定矩得到。故可在 (36) 的积分分部中加一个光滑截断，等于一于半径一半以内，在半径四分之三以上为零。取 \(\|Z\|_4^4/(\delta_a^4\beta^2)\) 的光滑函数即可，梯度上端由 (9) 为 \(C_a/\sqrt\beta\)。在 \(\Omega\) 内相关函数及其导数最多为 \(\beta\) 的固定次多项式，因为 \(\|Z\|_2\le C m\|Z\|_4\)，\(m\le\beta\)，且 (11)、(28)、(33) 已给相应上端。所有被截掉的项和截断导数项总计可取 \(O_a(\beta^{-2})\)，无需估计高维球的表面积。

## 4　插值计算

由 (33)–(35)、(37)，记 \(A=\|\nabla_\xi Q\|_2^2\)，有
\[
 \begin{split}
 E_s A&\le C_a N\ell/\beta,\qquad
 E_s\|\nabla_\xi G\|_2^2\le C_a m^2 N/\beta^2,\\
 \operatorname{Var}_s F&\le C_a N\ell/\beta,\qquad
 \operatorname{Var}_s G\le C_a m^2 N/\beta^2,\\
 \sqrt{\operatorname{Var}_s A}
                    &\le C_a (m/\sqrt\beta)\sqrt{N\ell/\beta}.
 \end{split}                                                       \tag{38}
\]
第一式逐分量对均值为零的 \(\nabla Q\) 使用 (35)、(34)。对最后一式，先由 (35) 及 (33) 得
\[
  \operatorname{Var}_s A\le C_a E_s(\|Z\|_4^2 A/\beta)
                      \le C_a m^2 (E_s A^2)^{1/2}/\beta .
\]
用 \(E_s A^2=(E_s A)^2+\operatorname{Var}_s A\) 即得
\((E_s A^2)^{1/2}\le C_a N\ell/\beta\)，代回即证。

对任意不依赖 \(s\) 的 \(B\)，有 \(\partial_s E_s B=\operatorname{Cov}_s(B,F)\)。将 (38) 分别用于 \(G,A\) 并积分，有
\[
        |E_s G-E_0G|+|E_s A-E_0 A|
                           \le C_a mN\ell/\beta^{3/2}.
\]
另一方面用 (36) 在 \(\mu_s\) 下对 \(Q\) 分部积分，按第 3 节处理截断，得
\[
      3E_s Q=s E_s\langle\nabla Q,\nabla F\rangle+O_a(\beta^{-2})
             =s E_0 A+O_a(mN\ell/\beta^{3/2}+\beta^{-2}).          \tag{39}
\]
交叉项由 (38) 前两项的平方根乘积控制。高斯上 \(\Delta Q=0\) 给 \(E_\gamma A=3E_\gamma Q^2\)。由 (37) 对高斯和截断高斯的比较，\(E_0 A=E_\gamma A+O_a(\beta^{-2})\)，\(\log\gamma(\Omega)=O_a(\beta^{-2})\)。对 \(G\)，Taylor 余项和 (30) 给
\[
 \left|E_0 G-\frac1\beta E_\gamma
              [J_{b,2}(Z)-V_{b,4}(Z)]\right|
       \le C_a\frac{mN}{\beta^{3/2}}+O_a(\beta^{-2}).              \tag{40}
\]
确实先在截断高斯下，局部作用五阶余项总期望至多 \(C_a N/\beta^{3/2}\)，体积三阶余项由
\(C_a\beta^{-3/2}E_0[\|Z\|_4\|Z\|_2^2]\le C'_a mN/\beta^{3/2}\)
控制。保留的多项式再放回完全高斯，按 (37) 的高阶矩处理。最后对
\(\partial_s\log\int_\Omega e^{sF}d\gamma=E_s G+E_s Q\)
从零到一积分，\(\int_0^1 s\,ds=1/2\)，得到 (31)。没有将可能增长的三次项取绝对值后求和。

