# 两步后仍存在体积级的可读原场信息

取 [SETUP](SETUP.md) 的同一短历史及原周期 \(n_2 T\)。令 \(\mathbb P\) 为原场和第二输出轨道 \((U,[W])\) 联合律，\(\mathbb P_0\) 为其两个边缘的乘积。则
\[
 \boxed{\quad
   \frac{I([U];[W])}{n_2^4}
       =\frac{I(U;[W])}{n_2^4}
                    \ge c_{G,b_0}\,\frac{(\log K)^3}{K^2}.
 \quad}                                                            \tag{322}
\]
还存在可测事件 \({\cal A}\)，满足
\[
       \mathbb P({\cal A})\to1,\qquad
       \mathbb P_0({\cal A})\le
                       e^{-c n_2^4(\log K)^3/K^2}.
\]
\(K=J(N-1)\) 是第二次粗化的卷积次数。与末步一次核相比，(322) 在再粗一层的体积归一化下给出同阶下端。按更强的实际日历界，[READOUT (343)](READOUT.md) 另给出相同归一化的匹配上端。两个粗层的核、标签和 \(\beta\) 均按照真实历史保留。

## 1　紧方向和真实两层的平坦主项

设 \(\epsilon=\nu=1/(256g)\)，\(g=\dim G\)。采用 [SETUP (309)–(312)](SETUP.md) 的 \(D_b,x_i,h,S,q,w\) 以及 [DIRECTION (315)–(317)](DIRECTION.md) 的 \(j_i,Z_i\)。取 \(D\) 足够大，依群和 \(\epsilon\)，不依历史截止。以下均在原格的同一盒提升内。令 \(P_T\) 是原正 \(12\) 方向 \(T\times T\) 方块面指示。将输出面表 \(\gamma_w\) 的位置乘以 \(T\)，所得概率记为 \(\gamma^\uparrow\)。令 \(P_T,\gamma^\uparrow\) 的基点均取相对坐标零。于是 \(j_i\) 是下面面表的原格伴随旋度平移到 \(x_i\)
\[
        j=d^*[\omega_* *P_T *\gamma^\uparrow].
\]
取固定非零非负光滑函数 \(\zeta\)，支撑于 \((-1/128,1/128)^4\)。令 \(u(x)=\zeta(x/h),\ \check u(x)=u(-x)\)，置
\[
 \begin{split}
     \psi_0&=h^{-4}u*\check u,\\
     \psi&=T^{-2}P_T *\gamma^\uparrow
               *\mu_L^{*(J\bmod 2)}
               *(\mu_{L'}^{\uparrow L})^{*(K\bmod 2)}
               *\psi_0,\qquad H=d^*\psi .
 \end{split}                                                       \tag{323}
\]
只在方向 \(12\) 放面表。记 \(H_j\) 为 \(H\) 在 \(x_j\) 的平移。它表示一上链，应与前文的补丁半宽 \(H_1,H_2\) 区分。有
\[
 d_0^* H_j=0,\quad \|H_j\|_\infty\le C/h,\quad
 \|d H_j\|_\infty\le C/h^2,\qquad
                     c\le\|d H_j\|_2\le C .                         \tag{324}
\]
前两种差分上端由 \(\psi_0\) 的相应界，因为其余卷积因子均为概率。因 \((w+3)T/h\to0\)，各 \(H_j,d H_j\) 支撑在中心半宽 \(h/8\) 内，彼此不交，故有二范数上端。下端也可直接由 Fourier 证明。在
\(\Theta=2\pi h^{-1}\hat1+[-\pi/h,\pi/h]^4\)
上，\(\widehat{\psi_0}=h^{-4}|\widehat u|^2\ge c h^4\) 由支撑和非负性。其余各因子支撑直径为 \(o(h)\)，位移也为 \(o(h)\)，模统一近一。\(dH\) 的 \(12\) 分量的乘子是
\(\lambda_{12}=4\sin^2(\theta_1/2)+4\sin^2(\theta_2/2)\ge c/h^2\)。
在 \(\Theta\) 上的平方积分已给固定正下端。

在这些方向上的平坦响应记为
\[
                  T^0_{ij}=K\langle j_i,H_j\rangle .
\]
有
\[
           T^0\ge K^{-\epsilon}I_q,\qquad
                    \max_i\sum_j|T^0_{ij}|\le C\log K .             \tag{325}
\]
确实它是格点平移的 Gram 型矩阵，Fourier 权为
\[
 K\lambda_{12} T^{-2}|\widehat P_T|^2
             |\widehat{\gamma^\uparrow}|^2\,
 \widehat\mu_L^{\,J+(J\bmod2)}
 \big(\widehat{\mu_{L'}^{\uparrow L}}\big)^{K+(K\bmod2)}
                                     h^{-4}|\widehat u|^2 .
\]
两种均匀偏移分别对称，均配成偶次幂，故整权非负。这里
\(\widehat{\mu_{L'}^{\uparrow L}}(\theta)=\widehat\mu_{L'}(L\theta)\)。
在 \(\Theta\) 上两种幂的乘积至少
\(\exp(-C K T^2/h^2)\)，由二次余项、\(J\le K+1\) 及 \(T/h\to0\) 得到。另有
\(|\widehat P_T|\ge c T^2,\ |\widehat{\gamma^\uparrow}|\ge c\)，因为 \(\gamma^\uparrow\) 是支撑半径 \(O(wT)=o(h)\) 的概率。对任意系数 \(a_i\)，在 \(\Theta\) 上按 \((2\pi)^{-4}d\theta\) 积分
\(\big|\sum_i a_i e^{i x_i\cdot\theta}\big|^2\) 恰为 \(h^{-4}\sum_i|a_i|^2\)。故有下界
\[
           c\frac{K T^2}{h^2}\exp(-C K T^2/h^2)\sum_i |a_i|^2
                     \ge K^{-\epsilon}\sum_i|a_i|^2
\]
对固定充分大的 \(D\) 和最终的 \(K\) 成立。行和上端用
\(j_i=d^*(\text{非负面表})\)，该表总质量为 \(T^2\)，而各 \(dH_j\) 支撑不交且逐点 \(O(h^{-2})\)。将 \(d\) 移给 \(H_j\) 即得。

## 2　非线性目标的条件变化率

在原盒给定墙的整个切片内作线性分解
\[
                    A=A^\perp+\sum_{j=1}^q H_j y_j/\sqrt\beta ,
                          \qquad y_j\in\mathfrak g .
\]
\(A^\perp\in{\cal H}\) 是这些方向及所有颜色的正交补。给定 \(A^\perp\)，允许的 \(y\) 形成有界凸域。按 [DIRECTION (317)](DIRECTION.md)，在此域上 \(Z=(Z_i)_{i\le q}\) 的微分满足
\[
        D_y Z=T^0\otimes I_g+E(y),\qquad
          \max_{i,j}\|E_{ij}\|
              \le C K w d_2 H_1H_2/h
              \le C K^{5/2} w\sqrt{\log K}\,d_2 .                  \tag{326}
\]
原式 (317) 对每个 \(X=H_j v\) 均成立。因为 \(H_1H_2\le C K^2 T\) 且 \(T/h\le C\sqrt{\log K/K}\)，得到末项。于是
\[
     \|E\|_{2\to2}+\|E\|_{\infty\to\infty}
       \le C q K^{5/2} w\sqrt{\log K}\,d_2
       \le C K^{\,2+5/2+17/48-8}(\log K)^{5/2}
                                  =o(K^{-2}).
\]
这里的无穷范数按每个中心的 Lie 向量取模后取最大。由 (325)，对任意两点 \(y,y'\)，沿凸域中直段积分，
\[
 \begin{split}
   \langle Z(y)-Z(y'),\,y-y'\rangle
                 &\ge \tfrac12 K^{-\epsilon}\|y-y'\|_2^2,\\
      \max_i|Z_i(y)-Z_i(y')|
                 &\le C(\log K)\max_i|y_i-y_i'|.
 \end{split}                                                       \tag{327}
\]
故映射单射，Jacobian 的绝对值至少 \((K^{-\epsilon}/2)^{gq}\)。这些估计只依方向上的变化率，即使 \(Z(0)\) 很大、或零点根本不在条件凸域中也成立。

## 3　密度上端与远离原点的球壳

对可行外壳先限制并归一到整个原切片，再给定 \(A^\perp\)。条件密度相对 \(dy\) 正比于 \(e^{-\Phi_\omega(A(y))}\)，因为线性分解的行列式为常量。由 (311)、(324) 及不同 \(dH_j\) 支撑不交，
\[
         c I_{gq}\le \nabla_y^2\Phi_\omega(A(y))
                                            \le C I_{gq}.           \tag{328}
\]
质量为零的切片纤维可略去。令 \(\bar y\) 为该纤维的条件均值。它属于凸域，因每条边在严格开球内且可取期望。由 [ENTROPY (265)](../bulk-loop61/ENTROPY.md) 对线性坐标使用 [NOISE (319)](NOISE.md) 的推导，
\[
   \Pr\left(\max_j |y_j-\bar y_j|>K^\nu
                        \ \middle|\ {\cal W}, {\cal C}, A^\perp\right)
                              \le C q e^{-c K^{2\nu}} .             \tag{329}
\]
\({\cal C}\) 仅指该盒进入整个凸切片。条件均值可由有界有限维积分在各纤维上求得，因而可测。即使某一纤维被边界压窄，也保留 (329)。

若一点有裕度，则所有 \(gq\) 个实坐标都能同时变化至多一而不越切片，因为单边最多看到一个 \(H_j\)，且
\(C_G/(h\sqrt\beta)<a/2\)。用 (328) 的上端在各自的整单位立方体上积分，起点线性项因对称性可由 Jensen 下界为一，得归一的 \(y\) 密度在所有有裕度的点至多 \(C^{gq}\)。按 (327) 换元，限制到有裕度点的**未再归一**子概率，其 \(Z\) 密度至多
\((C K^\epsilon)^{gq}\)。若同时有
\(\max_j|y_j-\bar y_j|\le K^\nu\)，则每个 \(Z_i\) 落在中心 \(Z_i(\bar y)\)、半径 \(R_K=C K^\nu\log K\) 的球中。中心模长完全不需要上端。

对任意 \(z\in\mathbb R,\ R_K\ge1,\ 0<\eta\le1\)，厚度 \(2\eta\) 的球壳
\(\{x\in\mathbb R^g:||x|-z|\le\eta\}\)
与任一半径 \(R_K\) 球之交的体积至多
\(C_g\eta R_K^{g-1}\)。若球心距原点在 \(2R_K\) 以内，直接对半径积分。否则取球心方向为第一坐标，在整球内模长沿此方向的导数至少 \(1/3\)，逐线积分。故不论给出的实数 \(z_1,\ldots,z_q\) 多大，在给定 \({\cal W}\) 后，
\[
 \Pr\left\{
 \begin{array}{c}
  \text{该盒有裕度},\quad\max_j|y_j-\bar y_j|\le K^\nu,\\
                \max_i\big||Z_i|-z_i\big|\le K^{-1/32}
 \end{array}\ \middle|\ {\cal W}\right\}
 \le\left[C K^{g\epsilon-1/32}
                     (K^\nu\log K)^{g-1}\right]^q
 \le K^{-c q}.                                                      \tag{330}
\]
最后用了 \(g\epsilon+(g-1)\nu<1/32\)。此上端先在给定正交补的纤维内成立，再按归一切片积分、乘回切片质量。无可行壳时事件定义为失败。不需要声明指定外墙本身典型。

## 4　联合读数与同边缘乘积对照

将 (330) 中的 \(z_i\) 换成 [NOISE (318)](NOISE.md) 的实际输出轨道读数 \(\widehat z_i(W)\)，称该盒通过。它只读本盒、已给定墙及 \([W]\)。按 (311)、(329)、(318)，在真实联合律中每盒通过概率至少
\[
             1-Ce^{-c\ell^2}
                     -Cq(e^{-c K^{2\nu}}+e^{-c K^{1/16}})=1-o(1).
\]
对全部盒只用期望线性性，至少一半通过的事件 \({\cal A}\) 在联合律中概率趋一。在 \(\mathbb P_0\) 下给定 \({\cal W},[W]\)，原盒内填写仍各自条件独立，所有观测模值已经固定。故由 (330)
\[
       \mathbb P_0({\cal A})
          \le 2^M K^{-c q M/2}
          \le \exp[-c' n_2^4(\log K)^3/K^2].
\]
把相对熵投到这一事件及其补事件即可得 (322)。给定原格轨道后输出轨道的条件律不因原格代表变化，由两个真实核的规范等变性，所以 (322) 左边两项相等。

证明没有对 \(V\) 的边缘宣称高斯或 Wilson 条件律，也没有将局部噪声条件限制改写成一条全格修改后的历史。它给出的证据是当前可读小尺度的密度。后续是否由固定物理层的读数保留，以及这些方向在物理时间下的衰减率，仍未得到。
