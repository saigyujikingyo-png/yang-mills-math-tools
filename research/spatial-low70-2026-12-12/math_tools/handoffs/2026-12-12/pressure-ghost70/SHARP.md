# 两条低频腿给出的绝对误差

只用 [INPUT (F7)](INPUT.md) 的主方案 \(w(\xi)=v(\xi)-v(x)\)。沿用 [CONDITIONAL (F12)](CONDITIONAL.md) 的域、\(p\)、常数和上确界约定。对简化列和真实列均有更强的
\[
 \boxed{\quad
 \left\|\sup_{\substack{|x|\le\epsilon_B/\tau\\\eta\in\mathcal U_x}}
       \frac{|B_J(x+\eta)-N\tau^4 c_J|
              +|\nabla_\xi B_J(x+\eta)|}{1+|x|}
                  \right\|_{L^p_{\gamma_H}}
                      \le C_{a,K,M,B,p}\tau\log(2m).
 \quad}                                                            \tag{F18}
\]
特别当 \(|x|\le m^\alpha,\ 0\le\alpha<1\)，**未除任何低频权重**的值和全梯度误差都是 \(O_{L^p}(m^{\alpha-1}\log(2m))\)。例如覆盖若给 \(|x|\le m^{11/20}\)，上端为 \(O_{L^p}(m^{-9/20}\log(2m))\)。对所有 \(\tau|x|\to0\) 的序列仍可用 (F12)。本页只改进给定低频下的体积误差，不改变三次作用的补偿项。

沿用 [CONDITIONAL §1](CONDITIONAL.md) 的事件 \(\mathcal D\)。在该事件上先对整个 \(|x|\le\epsilon_B/\tau\) 球估计简化列。所有 \(O_p(\cdot)\) 都在球上取上确界后再取高频 \(L^p\)，允许任意固定 \(p\ge2\)。记 \(J_2,J_3\) 为 [CHAOS (G6)](../pressure-ghost69/CHAOS.md) 的齐次式，\(J_3(a,d,e)\) 表其对称三线性极化。仍写 \(\mathfrak B=j_b''(0)|_E\)。

## 1　从边四次范数到第四 Schatten 范数

在 \(\|u\|_\infty\) 属于固定小球、\(\|L(u)\|\le1/4\) 且 \(\|u\|_4\le C_{a,K,M}\) 时，
\[
 \begin{split}
    |J_3(a,d,e)|&\le C_a\|a\|_2\|d\|_4\|e\|_4,\\
    \mathcal R(u)&=j_b(u)-J_2(u)-J_3(u),\\
    |\mathcal R''(u)[d,e]|&\le C_{a,K,M}
                         \ell\,\|u\|_4^2\|d\|_4\|e\|_4 ,
         \qquad \ell=\log(2m).
 \end{split}                                                       \tag{F19}
\]
对前三份迹与逐边 Haar 项，用 [CHAOS §1](../pressure-ghost69/CHAOS.md) 固定一个根的绝对系数和。三次式用二、四、四次 Hölder，两次微分后的四次起 Taylor 余项用四个四次 Hölder。局部参数只涉及至多三处边，允许重复位置。

对余下的全部真实迹，先证
\[
 \begin{split}
    \|L(u)\|_{\mathfrak S_4}&\le C_a\ell^{1/4}\|u\|_4,\qquad
    \|L'(u)[d]\|_{\mathfrak S_4}\le C_a\ell^{1/4}\|d\|_4,\\
    \|L''(u)[d,e]\|_{\mathfrak S_4}
                     &\le C_a\ell^{1/4}\|d\|_4\|e\|_4 .
 \end{split}                                                       \tag{F20}
\]
\(L=\Lambda H U\Lambda^{-1}\) 的左因子 \(\Lambda H\) 有界。对 \(U\) 或它的一、二阶微分记为 \(D\)，其每一边行只取两个端点，系数模由 \(C_a w_e\) 控制，三种 \(w\) 分别是 \(|u|,|d|,|d||e|\)。因而 \(D^*D\preceq C_a V\)，其中 \(V\) 是每个顶点相邻边的 \(w_e^2\) 之和形成的对角乘子，在 \(W\) 上作压缩。取正矩阵特征值的单调性并用 [SQUARE (2)](../pressure-ghost68/SQUARE.md) 的 \(\Lambda^{-2}\) 核，
\[
 \begin{split}
 \|D\Lambda^{-1}\|_{\mathfrak S_4}^4
   &\le C_a\operatorname{Tr}(\Lambda^{-1}V\Lambda^{-1})^2\\
   &\le C_a\sum_{z,z'}V_z V_{z'}(1+\operatorname{dist}(z,z'))^{-4}
          \le C'_a\ell\|w\|_4^4 .
 \end{split}
\]
末步用四维核的绝对行和与 \(2V_zV_{z'}\le V_z^2+V_{z'}^2\)。三种情形即得 (F20)，其中 \(\||d||e|\|_4\le\|d\|_4\|e\|_4\)。

将 \(k\ge4\) 的循环迹微分两次。若出现两份 \(L'\)，取它们及两份 \(L\) 的第四 Schatten 范数，其余取算子范数。若出现一份 \(L''\)，配三份 \(L\) 同理，多出的一份 \(\|u\|_4\) 有界。剩下的级数由 \(\sum_{k\ge4} k\,4^{4-k}\) 控制。得到 (F19)。此处即使大四次球中的 \(\|u\|_4\) 依赖 \(K_+\)，收敛比依然来自 (F2)。沿径向积分，另有
\[
           \|j_b'(u)-\mathfrak B u\|_2\le C_{a,K,M}\ell .          \tag{F21}
\]
因为 \(s u\) 保持 \(\|L(su)\|\le 1/2\)，(F19) 相应只改变常数，且 \(\|d\|_4\le\|d\|_2\)。

## 2　纯低频三次式的额外一阶差

令 \(d,e,f\) 为 \(E_L\) 里的单位向量，\(l_d=\tau R d\)。有
\[
                 |J_3(l_d,l_e,l_f)|\le C_{a,K,B}\tau^3\ell .       \tag{F22}
\]
若只用 (F19) 首行会得到 \(C\tau^2\)。对 \(|x|\le m^{11/20}\)，这个较粗上端也足以使最后的 \(\tau^2 |x|^3\to0\)。(F22) 使 (F18) 延伸到更大的球。

确实有限频数和归一化给
\[
   \|l_d\|_\infty\le C_{a,B}\tau/m,\qquad
   \max_i\|(I-T_i)l_d\|_\infty\le C_{a,B}\tau/m^2 .
\]
在 [CHAOS (G6)](../pressure-ghost69/CHAOS.md) 的两个三次迹中，以一处位置为根，绝对系数按循环的各段分别有 \(C_a h_3(z)\) 的因子，\(h_j(z)=(1+\operatorname{dist}(z,0))^{-j}\)。根距大于 \(J\ge1\) 的总权至多 \(C_a/J\)。两段时用 \(h_6\) 的尾，三段时取一条长于 \(J/3\) 的段，其余两份卷积不超过 \(C_a h_2\)，再用 \(h_5\) 的尾。这些估计在普通无限格上也成立。

在根距小于最短周期八分之一的部分取共同提升。将三份低频边都换成根处相同方向的值，把 \(H_b\) 换成普通无限格零背景的 \(H_\infty\)，局部系数中取 \(b=0\)。在根距为 \(J\) 至 \(2J\) 的壳内，变化上端为原绝对权重上端乘
\[
                   C_{a,B}(\tau/m)^3(1+J)/m .
\]
边值变化由上面的差界，核变化由 [FOURIER (13)](../variance62/FOURIER.md) 的 \(C_a h_2/m\)，局部系数变化由 \(|b|\le C_a/m\)。有限图和无限格余尾均为 \(O_a(1/m)\) 的权重。按二进壳求和并计 \(N\) 个根，总误差至多
\[
                 C_{a,B} N (\tau/m)^3\ell/m
                                              \le C'_{a,B}\tau^3\ell.
\]

余下每根的常值三次系数为零。对零背景及任一常值四元组 \(Y_i\)，普通频率 \(p\) 上
\[
  H_\infty U_1(Y)=-\frac{\mathrm i}{\kappa_p^2}
                         \sum_i\sin(p_i)\operatorname{ad}Y_i,\qquad
  H_\infty U_2(Y)=\frac1{12\kappa_p^2}
                         \sum_i|1-e^{\mathrm i p_i}|^2
                                    (\operatorname{ad}Y_i)^2 .
\]
第一式奇，第二式偶。两份循环的次数三积分均由奇性消失，原点至多 \(\kappa_p^{-3}\) 可积。等价地可先在普通有限周期格去掉零频，逐对反号恰消，利用上述核尾与 (13) 在周期趋大时恢复无限格根值。对 \(Y\) 极化即证 (F22)，无须低频边两两交换。

## 3　一次、两次低频微分

主方案在 \(x\) 上仿射，
\[
       u_x=u_0+l_x+r_x,\qquad
       r_d=\tau^2 R A(\eta)d\in E_H\quad(d\in E_L).
\]
此处 \(r_d\) 是高频边响应，和 [FP (F5)](FP.md) 的列修正 \(r(y)\) 分开。对单位低频 \(d\)，一致有
\[
    \|l_d\|_2\le C_{a,K},\quad
    \|l_d\|_4+\|r_d\|_4\le C_{a,K}\tau,\qquad
                    \|r_d\|_2=O_p(\tau\sqrt\ell).                  \tag{F23}
\]
中间式由 \(\tau\|A(\eta)\|\le D_K\)，末式由 [INPUT (F8)](INPUT.md) 的 \(S(\eta)\) 界。任一单位全方向 \(e\) 有 \(\|D_\xi u_x e\|_2\le C_{a,K}\)。我们证明简化列满足
\[
   \|\nabla_\xi^2 B_J P_L\|=O_p(\tau\ell),\qquad
   \|P_L\nabla_\xi^2 B_J P_L\|=O_p(\tau^2\ell).                     \tag{F24}
\]

先看 [CONDITIONAL (F17)](CONDITIONAL.md) 第一行的 \(\mathfrak B\) 部分。任一 \(D_\xi u_x e-\tau R e\) 在 \(E_H\)，而 \(\mathfrak B\) 保持频率，故与 \(l_d\) 的交叉项为零。剩下的 \(\mathfrak B[r_d,D_\xi u_x e]\) 为 \(O_p(\tau\sqrt\ell)\)。若 \(e\) 也在低频，只剩 \(\mathfrak B[r_d,r_e]=O_p(\tau^2\ell)\)。\(\mathcal R''\) 部分由 (F19)、(F23) 直接给 (F24) 相应上端。

三次部分对一根低腿用 (F19) 首行，\(u_x,l_d+r_d,D_\xi u_x e\) 分别取四、四、二次范数，得 \(O_p(\tau)\)。双低腿时，带有任一 \(r_d\) 或 \(r_e\) 的项用它的二次范数，另两项取四次，得 \(O_p(\tau^2\sqrt\ell)\)。剩下 \(J_3(u_x,l_d,l_e)\) 按 \(u_x\) 分开。\(l_x\) 用 (F22) 得 \(C\tau^3|x|\ell\le C\tau^2\ell\)，\(r_x\) 的二次范数为 \(O_p(\tau |x|\sqrt\ell)\)。对 \(u_0=\tau R\eta+\tau^2 Rv(\eta)\)，后项二次范数为 \(O_p(1)\)。前项因扭转平移不变，只有 \(\kappa\le2B/m\) 才能在另两腿均低时贡献。此投影的 \(\tau R\eta\) 二次范数为 \(O_p(1)\)，由有限块数和 \(\tau\|R\|\le C_{a,K}\)。再用 \(\|l_d\|_4\|l_e\|_4\le C\tau^2\) 即得双低上端。

最后 (F17) 第二行在双低方向为零。一般方向只须
\[
             \tau^2 |P_H R^*j_b'(u_x)|=O_p(\tau\ell).
\]
由 (F21)，扣去 \(\mathfrak B u_x\) 的代价至多 \(C\tau^2 m\ell\)。\(l_x\) 经过 \(P_H R^*\mathfrak B\) 为零，\(\tau^2 Rv(\eta)+r_x\) 的二次范数为 \(O_p(1+\sqrt\ell)\)，另用 \(\tau^3|R^*\mathfrak B R\eta|=O_p(\tau\sqrt\ell)\)。由此证明 (F24)。

沿 \(s x\) 积分。一次微分与 [CONDITIONAL (F14)](CONDITIONAL.md) 给
\(|\nabla_\xi B_J|=O_p(\tau\ell(1+|x|))\)。标量用双低微分得
\[
   |B_J-N\tau^4c_J|
       =O_p(\tau\ell(1+|x|)+\tau^2\ell |x|^2)
       =O_p(\tau\ell(1+|x|)).
\]
真实常值列直接按 (F5) 在终点加 \(O_{a,K,M}(\tau)\) 的零、一阶误差。去掉辅助事件用 [CONDITIONAL §3](CONDITIONAL.md) 的指数尾与多项式上端，即证 (F18)。
