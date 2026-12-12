# 相对加权界，维数不进入二次坐标项

采用 [FRAME](FRAME.md)、[ELECTRIC](ELECTRIC.md) 的 \(V,\mathcal R,r,s_0,\tau,E,W_o\)。本页用 (S14) 和 (S26) 的平方完成，不依赖 [窄核 (S22)](NARROW.md) 的尺寸假设。令 \(H_\tau\) 是 \(E\) 上的自由卷积，\(w(y)=\mathcal R(\|y\|_2^2+V\tau^2)\)。存在只依群与表示的 \(c,C>0\)，使得
\[
             V\mathcal R\lambda^2\le c,\qquad
             \beta\ge C V^2\mathcal R                              \tag{S33}
\]
时，对每个支撑于 \(D_\lambda\) 的 \(f\in L^2(E)\) 有
\[
 \boxed{\quad
 \iint |f(y)|\,|k_\beta(y,y')-h_\tau(y'-y)|\,|f(y')|\;dy\,dy'
       \le C_G\langle \sqrt w\,|f|, H_\tau\sqrt w\,|f|\rangle .
 \quad}                                                            \tag{S34}
\]
特别对任一支撑于该球的有界实乘子 \(B\)，
\[
 \boxed{\quad
 \big\|w^{-1/2} B(\mathcal K_\beta-H_\tau)B w^{-1/2}\big\|
                  \le C_G\|B H_\tau B\| .
 \quad}                                                            \tag{S35}
\]
(S35) 由 (S34) 取 \(f=B w^{-1/2}g\) 并用自伴性。若 \(B\) 同时共轭不变，可以只取物理空间的范数，由 [NARROW §3](NARROW.md) 的正首态论证。取 \(4\le L_i\le\beta^{1/100}\)、\(\lambda=R_*=\beta^{-1/4}\) 时，(S35) 给未加权的相对误差 \(C_G\mathcal R(R_*^2+V/\beta)\le C_G L\beta^{-1/2}\)。对于比整张球更靠近原点的输入，(S34) 还保留实际坐标的二阶矩。

## 1　横向度量的交替双线性上端

令 \(u=(y+y')/2,\ \delta=y'-y,\ A=\mathcal A_{u,o},\ L_o=(D_o^*D_o)^{1/2}\)。以 \(T_z:W_o\to\mathfrak g\) 表顶点 \(z\) 处的取值，\(T_o=0\)。定义实双线性算子
\[
 \begin{split}
    H(u,\delta)&=([u_e,\delta_e])_e,\\
    {\cal B}(u)\delta
      &=\left(H(u,\delta),
          \ \sum_{e=(x,z)}(T_zL_o^{-1})^*[u_e,\delta_e]\right).
 \end{split}
\]
由 (S3)，\(\|T_zL_o^{-1}\|\le\sqrt{\mathcal R}\)。将输入先允许为任意边表、再限制到 \(E\)，故
\[
 \|{\cal B}(u)\|_{\rm HS}^2\le C_G\mathcal R\|u\|_2^2,\qquad
    {\cal B}(u)\delta={\cal B}(y)\delta={\cal B}(y')\delta .          \tag{S36}
\]
最后一式用 \({\cal B}(\delta)\delta=0\)。记 \(g_u\) 为 (S8) 的横向度量。下式在整张 \(D_{2\rho}\) 图内成立，
\[
       0\le\|\delta\|_2^2-\langle\delta,g_u\delta\rangle
                         \le C_G\|{\cal B}(u)\delta\|^2 .            \tag{S37}
\]
确实，\(\|(J_u-I)\delta\|\le C_G\|H(u,\delta)\|\)，且
\(\|\delta\|^2-\|J_u\delta\|^2\le C_G\|H(u,\delta)\|^2\)，由对正交轨道 \(t\mapsto e^{t\operatorname{ad}u_e}\delta_e\) 的方差估计。设 \(\widetilde A=A L_o^{-1}\)，(S7) 给其奇异值在 \([1/2,2]\)，所以
\[
 \|P_{\operatorname{im}A}J_u\delta\|
 \le C\|\widetilde A^*J_u\delta\|
 \le C\|\widetilde A^*\delta\|+C_G\|H(u,\delta)\|.
\]
由于 \(\delta\perp\operatorname{im}D_o\)，有
\[
  \widetilde A^*\delta=
      \sum_{e=(x,z)}(T_z L_o^{-1})^*
                              (I-e^{-\operatorname{ad}u_e})\delta_e .
\]
线性项正是 \({\cal B}\) 的第二项。其余量的范数至多
\(C_G\sqrt{\mathcal R}\sum_e|u_e||[u_e,\delta_e]|
  \le C_G\|H(u,\delta)\|\)，因为 \(\sqrt{\mathcal R}\|u\|\) 有界。将两份亏损相加得到 (S37)。

## 2　逐点展开，规变尾用一棵树

以下取固定小 \(\eta>0\)，令 \(R=\eta/\sqrt{V\mathcal R}\)，并在 (S33) 选 \(c\) 使 \(\lambda\le c_1 R\)，\(c_1>0\) 另取充分小。根规变截断为
\[
                     g=e^\phi,\quad \phi_o=0,\quad
                               \|D_o\phi\|\le R .
\]
由 (S3) 和小对数的 Lipschitz 性，补集上 \(\|Dg\|\ge c_G R\)。按 (S5)，真电价
\(\mathscr E=\tfrac12\|e^y-g\cdot e^{y'}\|^2\) 至少为 \(c_G\|Dg\|^2\)。补集的顶点积分至多
\[
   e^{-c_G R^2/\tau^2}
       \int_{g_o=I} e^{-c_G\|Dg\|^2/\tau^2}\prod_{x\ne o}dg_x
              \le e^{-c_G R^2/\tau^2}(C_G\tau^d)^{V-1}.
\]
最后只留一棵生成树，逐叶积分，每步使用 (S13)。用 (S7)、(S11)、(S13) 和 \(J_o(0)\le C_G^V\)，在 \(k_\beta\) 中除以 \(h_\tau(\delta)\) 后，补集至多贡献
\[
     \exp(C_G V-c_G R^2/\tau^2+2\lambda^2/\tau^2)
          \le e^{-c'_G R^2/\tau^2}\le C_G V\mathcal R\tau^2 .       \tag{S38}
\]
先取 \(c_1\) 小，再取 (S33) 的 \(C\) 大。树积分抵消了 \(V-1\) 个规变的缩放体积，所以此处不需额外的 \(\log\beta\)。

写
\[
 Q=\tfrac12\|J_u\delta+A\phi\|^2,\qquad
 j(\phi)=\prod_{x\ne o}|\det J_{\phi_x}|.
\]
在截断内 \(0\le j\le1,\ 1-j\le C_G\sum_x|\phi_x|^2\)。用 [NARROW (S25)](NARROW.md) 的局部证明，\(\max_e(a'_e)^2\le C_G\eta^2/V\)，\(\sum_e(b'_e)^2\le C_G Q\)。由 (S14)，固定 \(\eta\) 足够小后，令 \(l=1-1/(4V)\)，有
\[
  \left|j(\phi)e^{-\mathscr E/\tau^2}-e^{-Q/\tau^2}\right|
   \le C_G\left(\sum_x|\phi_x|^2+
         \tau^{-2}\sum_e(a'_e)^2(b'_e)^2\right)e^{-l Q/\tau^2}.     \tag{S39}
\]
此处用一次指数积分差，仍保留逐边四阶余项。

对 \(e^{-l Q/\tau^2}d\phi\) 在整个 \(W_o\) 上按 (S26) 完成平方，均值 \(\phi_* =-(A^*A)^{-1} A^*J_u\delta\)，协方差 \(\tau^2(A^*A)^{-1}/l\)。由 (S7)、(S36)–(S37)，
\[
 \|D_o\phi_*\|^2\le4\|P_{\operatorname{im}A}J_u\delta\|^2
                  \le C_G\mathcal R\|u\|^2\|\delta\|^2
                  \le C_G\|\delta\|^2/V .
\]
同时 \(\|D_o\phi_*\|\le2\|\delta\|\le4\lambda\)，故按 (S26) 后的 Gaussian 尾估计，删去 \(\|D_o\phi\|> R\) 的占比至多 \(2^{s_0/2}e^{-c R^2/\tau^2}\le C_G V\mathcal R\tau^2\)，\(l=1\) 时也一样。以下 \(E_l\) 表完成平方后的概率期望。每个 \(\phi_x\) 和 \((D_o\phi)_e\) 的中心化标准差分别至多 \(C_G\sqrt{\mathcal R}\tau\) 和 \(C_G\tau\)。用均值上端、(S3) 和 \(\|u\|\sqrt{\mathcal R}\le C_G\)，得到
\[
 \begin{split}
 E_l\sum_x|\phi_x|^2
    &\le C_G\mathcal R(V\tau^2+\|\delta\|^2),\\
 E_l(a'_e)^2(b'_e)^2
    &\le C_G\mathcal R\big(|\delta_e|^2+\tau^2+\|\delta\|^2/V\big)^2,\\
 E_l\sum_e(a'_e)^2(b'_e)^2
    &\le C_G\mathcal R\left(\sum_e|\delta_e|^4+V\tau^4\right).
 \end{split}                                                       \tag{S40}
\]
第二行是两个四阶矩作 Cauchy，末行使用 \(\|\delta\|^4\le3V\sum_e|\delta_e|^4\)。

令 \(s=\tau(1+1/V)\)。由 (S37)，再取小 (S33) 的 \(c\)，有 \(l g_u\succeq(1+1/V)^{-2} I\)。换宽度带来的常数 \((s/\tau)^r l^{-s_0/2}\) 一致有界。将 \(e^{-Q/\tau^2}\) 的完整积分还原到 (S11) 时，得到
\[
 h_\tau(\delta)\,
 \left(\frac{j_G(2\pi\tau^2)^{d/2}}{z_\beta}\right)^M
 \frac{\sqrt{J_o(y)J_o(y')}}{b_o(u)}
 \exp\!\left(\frac{\|\delta\|^2-\langle\delta,g_u\delta\rangle}{2\tau^2}\right).
\]
两个标量比值的乘积偏离 1 至多 \(C_G(w(y)+w(y'))\)。最后的指数取积分差，用 (S37) 和较宽的 \(h_s\) 控制。把 \(l\) 版本的完整积分只用于 (S39)–(S40) 的误差，连同 (S38) 和删去的 Gaussian 尾，得到
\[
 \begin{split}
 |k_\beta(y,y')-h_\tau(\delta)|
 \ \le C_G h_s(\delta)
  \left[
    w(y)+w(y')+\frac{\mathcal R}{\tau^2}\sum_e|\delta_e|^4
                 +\frac{\|{\cal B}(y)\delta\|^2}{\tau^2}
  \right] .                                                       \tag{S41}
 \end{split}
\]
两端在 \(D_\lambda\)，\(w\) 均按真实坐标计算。此处取 \(s/\tau=1+1/V\) 只为对误差积分。

## 3　向量核的 Fourier 序

令 \(F=|f|\)。由 (S36)，逐点有
\(\|{\cal B}(y)\delta\|^2=\langle{\cal B}(y)\delta,{\cal B}(y')\delta\rangle\)。
把 \({\cal B}(y)F(y)\) 当作有限维矩阵值函数，每行作用的卷积是
\[
        \tau^{-2} h_s(\delta)\,\delta\delta^* .
\]
其 Fourier 矩阵为
\[
 \frac{s^2}{\tau^2} e^{-s^2|p|^2/2}(I-s^2 pp^*)
                     \preceq \frac{s^2}{\tau^2}e^{-\tau^2|p|^2/2}I .
\]
因而 (S41) 最后一项乘 \(F(y)F(y')\) 的积分至多
\[
   C\sum_{i,j}\langle {\cal B}_{ij}F,H_\tau{\cal B}_{ij}F\rangle
       \le C_G\langle\sqrt w F,H_\tau\sqrt w F\rangle .
\]
末步在两端核上用 Hilbert–Schmidt 内积的 Cauchy 及 (S36)。这一步利用的是反对称性给出的两端同一矩阵作用。单独用 \(\|\delta\|^2/\tau^2\) 作点态上端会多付一个 \(V\)。

其余项先用
\[
 \|y\|^2+\|y'\|^2=2\langle y,y'\rangle+\|\delta\|^2,\qquad
   \|\delta\|^2\le C\left(V\tau^2+\tau^{-2}\sum_e|\delta_e|^4\right).
\]
第一项用 \(|\langle y,y'\rangle|\le\|y\|\|y'\|\)，再用 \(H_s\preceq H_\tau\)。对每条边，令 \(\Pi_e\) 是 \(E\) 内投到该边评价映射的伴随像的正交投影。秩至多 \(d\)，且 \(|\delta_e|\le\|\Pi_e\delta\|\)。于是
\[
      \tau^{-4}|\delta_e|^4 h_s(\delta)\le C_G h_{\Sigma_e}(\delta),
          \qquad \Sigma_e=s^2(I+\Pi_e).
\]
这里 \(h_{\Sigma_e}\) 表协方差矩阵 \(\Sigma_e\) 的 Gaussian 密度，单边方向增宽的归一代价至多 \(2^{d/2}\)。由 \(\Sigma_e\succeq\tau^2 I\)，其卷积同样在 Fourier 序下不超过 \(H_\tau\)。求和后至多 \(C_G V\mathcal R\tau^2\langle F,H_\tau F\rangle\)，被 (S34) 右端控制。所有型估计先在球内有界函数上作，再由 \(L^2\) 连续性推广，证毕。
