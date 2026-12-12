# 高频实积分与低频尾的共同估计

沿用 [LOW (1)–(4)](LOW.md) 与 [TAIL (5)–(8)](TAIL.md)。设
\[
   \mathcal Z_x=\int_{\Omega}e^{F(x+\eta')}\,d\gamma_H(\eta'),
       \quad d\mu_x=1_\Omega e^{F(x+\eta')}\,d\gamma_H(\eta')/\mathcal Z_x .
\]
记
\(B_\beta=N\{\tau^2 c_{a,b,l}+\tau^4 c_G^{(2)}\}\)，
其中 \(c_{a,b,l}=E Q/N\) 用全空间 Gaussian，\(c_G^{(2)}\) 见 [第 69 轮 (14)](../spatial-third69/THIRD.md)。则
\[
 \begin{split}
   \log\mathcal Z_x&=B_\beta+o(1+|x|^2),
                        \qquad |x|\le m^{11/20},\\
 \int_{|x|\le m^{11/20}}\mathcal Z_x\,d\gamma_L(x)
                            &=e^{B_\beta}(1+o(1)).
 \end{split}                                                       \tag{9}
\]
第一式对所有允许的 \(x\) 一致。有限维低频保留同一个 Gaussian，不将其归一换成未加权体积。此处 \(L\) 不含共同中心化子的常值方向。

## 1　熵界

令 \(\widehat\gamma_H=\psi^2\gamma_H/E_H\psi^2\)，\(\nu_x=(T_x)_\#\widehat\gamma_H\)。
在 \(\tau\|D_Hu\|<1/2\) 上 \(T_x\) 单射且逆导数至多 2，因其原像约束是凸的。由 (5) 可逐 \(x\) 用[原对数 Sobolev 不等式 (11)](../spatial-pressure68/TRIAL.md)。在试分布下
\[
 \begin{split}
 D_{\rm KL}(\nu_x\Vert\mu_x)
   &=\log\mathcal Z_x-E_{\widehat\gamma_H}\mathcal F_x
                       +D_{\rm KL}(\widehat\gamma_H\Vert\gamma_H),\\
 0\le D_{\rm KL}(\nu_x\Vert\mu_x)
   &\le C E_{\widehat\gamma_H}|\nabla_H\mathcal F_x|^2
                           +C E_{\gamma_H}|\nabla\psi|^2
    \le C'+o(1+|x|^2).
 \end{split}                                                       \tag{10}
\]
\(\psi\) 的过渡费用为超多项式小量。可另截掉标准变量的大球尾，因原积分域在每个有限格有界，在可逆域上 \(T_x(0)=0\) 且逆 Lipschitz。第一式最后的熵至多 \(-\log E_H\psi^2=o(1)\)。由 (7) 得 \(|\log\mathcal Z_x-B_\beta|\le C''+o(1+|x|^2)\)。特别在 \(|x|\to\infty\) 时，第一式所需精度已经得到。

## 2　有界低频下恢复整个有限常数

令 \(|x|\le T\) 固定，先取 \(N\tau^4\to v_0\) 的子列。(4)、(7) 给 \(\mathcal F_x-b_*\) 在大概率可逆域下的分布极限
\[
    \mathcal N\left(v_0(c_J+c_B),\,v_0\sigma_G^2\right).
\]
为识别其指数积分，说明[第 69 轮 (1)–(6)](../spatial-third69/CONTIGUITY.md)的条件版。由 (7)、(10) 与 [INPUT](../pressure-ghost70/INPUT.md)，可取 \(\widehat\gamma_H\) 概率至少 \(1/2\) 的集合 \(\mathcal G\)，使
\[
 |\mathcal F_x-b_*|,\quad|\nabla_H\mathcal F_x|,\quad
   \tau\|M_\eta\|,\quad \tau^2|u|,\quad \tau|\nabla_H F(x+T_x\eta)|
\]
均由固定常数控制。这里
\(\langle h,M_\eta k\rangle=\langle\eta,D_H^2u[h,k]\rangle\)。
它是全 Gaussian 矩阵的高频限制，方差算子受 [OUTPUT (3)](../spatial-pressure68/OUTPUT.md) 的 \(C\operatorname{diag}\kappa^{-2}\) 控制，故六阶迹法给
\(E\|M_\eta\|^6\le C N m^2\)。最后一项由链式法则、\(E_H|\nabla_H P(x+\eta)|^2\le C_T N\)、(2) 及 (6) 控制。对有界 \(x\) 的固定次数多项式矩，只需全 Gaussian 矩乘固定评价常数。

由二元相对熵 \(\mu_x(T_x\mathcal G)\ge c_T>0\)。到该像的距离在 \(\mu_x\) 下有 Gaussian 上尾，常数对有界 \(x\) 一致。固定 \(r\) 后，\(\mathcal G\) 的 \(3r\) 邻域仍有 \(\tau\|D_Hu\|<1/2\)，且 \(T_x\) 的像在 \(\Omega\) 中。前者用 \(D^2v\) 的一致双线性上端，后者用 (6) 的余量 \(M\tau N^{1/8}/2\) 与 \(\|\tau R\|_{2\to8}\le C\tau\)。每个距离 \(T_x\mathcal G\) 小于 \(r\) 的点可由收缩迭代逆回该原像域。

在每个这样的 \(3r\) 球上 \(\|\nabla_H^2\mathcal F_x\|\le C_T\)。合成 \(F\) 部分用 (5) 及 \(\tau|\nabla_H F|\)，Gaussian 归一部分用 \(D_H T_x, \tau M_\eta,\tau^2 |u|\)，Jacobian 部分由 \(C\tau^2 m^2\) 控制。各量在球上只增大有界值，因 \(r\) 先固定再取格极限。故 \(|\mathcal F_x-b_*|\le C_T(1+r^2)\) 在真积分中除了相对量 \(O_T(e^{-c r^2})\) 外成立，其中可逆域外也计作例外。先截断再令 \(r\to\infty\) 得
\[
 \log\mathcal Z_x-b_*\longrightarrow
                     v_0(c_J+c_B+\sigma_G^2/2).
\]
更明确地，设 \(\mathcal U\) 为可逆原像域与 \(T_x^{-1}\Omega\) 的交，令
\[
 R_x(\eta)=1_{\mathcal U}
           \exp(\mathcal F_x(\eta)-B_\beta).
\]
则给有界 \(x\)，\(R_x\) 一致可积、质量趋一，且
\(\mu_x\{T_x\mathcal U\}\to1\)。统一性也可逐列证明，允许 \(x\) 在有界球内随格改变。

以上得到 (9) 的第一行。原低频维数始终有共同上端，故由
\(\mathcal Z_x/e^{B_\beta}\le C e^{|x|^2/4}\)
及先截球再放大，得到第二行。该支配也允许乘任意固定次的 \(|x|\)。

## 3　对观测量的后果

以 \(\gamma_L\otimes\gamma_H\) 为原试输入，给 \(R_x\) 加上低频截断，记为 \(R_m\)。则
\[
 R_m\ \Rightarrow\ {\cal R}
       =\exp\big(\sqrt{v_0}\sigma_G Z-v_0\sigma_G^2/2\big),
 \quad Z\sim N(0,1),\quad E R_m\to1.                              \tag{11}
\]
由上段有界 \(x\) 一致性和低频 Gaussian 尾成立。因非负且极限期望也是一，\(R_m\) 一致可积。对任意定义在真实截面上的 \(D_m\)，若其在合并后的真实概率中有某个 \(s>p\) 的共同矩上端，且在全试输入下相应读数 \(D_m^{\rm tr}\) 的 \(pq\) 矩有界，\(q>1\)，则
\[
 \limsup \|D_m\|_{L^p({\rm true})}
   \le \exp\!\left(\frac{v_0\sigma_G^2}{2p(q-1)}\right)
                   \limsup\|D_m^{\rm tr}\|_{L^{pq}}.              \tag{12}
\]
事实上先截断 \(D_m\) 后取 \((R_m,D_m^{\rm tr})\) 的任一弱极限，再由一致可积性和真概率像外质量趋零去截断。对极限律用 Hölder，指数分别为 \(q/(q-1),q\)。对试输入读数用下半连续性，便有 (12)。不需要给有限格的 \(R_m\) 任何高于一次的矩。若 \(v_0\) 随长宽比增长，选 \(q\ge1+v_0\) 即可避免指数损失。这里的真实概率仅指该图内已对 \(x,\eta'\) 积分的归一条件律。常值 \(b\) 与图的权重还须单独计入。
