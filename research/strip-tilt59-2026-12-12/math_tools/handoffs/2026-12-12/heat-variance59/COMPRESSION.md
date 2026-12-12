# 将真实热预测交给局部词的信息估计

[折叠估计 FOLD (7)](../innovations59/FOLD.md) 要求辅助数据与**整张原场**的互信息。热观测的逐边框架可含很大的互信息。下面给出两种不同的联合律，均保留真实 Wilson 原场边缘。第一种对真实平滑物理块精确成立，第二种适用于任意规范不变原读数。最后给弱标记的无几何版本。

## 1　真实物理块，无误差地回到原局部词

取 [MARKER](MARKER.md) 的同一切口路径。独立均匀抽 \(j\in\{0,\ldots,b-1\}\)，按原场 \(\Omega\) 生成真实中介 \(G_j\)，记 \(J=(j,[G_j])\)，方括号表示共同框架的轨道。给定 \(J\)，独立于先前一切变量再抽 \(\Omega^*\sim\operatorname{Law}(\Omega\mid J)\)。若 \(Y\) 是给定 \(\Omega\) 后与抽中介的过程独立的任意数据，则
\[
 \boxed{\quad
   \Omega^*\sim\mu,\qquad I(\Omega^*;Y)\le I(J;Y),\qquad
       E[U(\Omega^*)\mid Y]=E[F_U(\Omega)\mid Y].
       \quad}                                                       \tag{57}
\]
这里 \(U\) 是任一规范不变、支撑在初始内臂中的有界原词，
\(F_U=b^{-1}\sum_j h_j^U\) 恰为该源的真实平滑块。所有空间平移及允许的源共用同一个 \(\Omega^*,J,Y\)。

证明。局部作用给 \(E[U\mid G_j]=E[f_j\mid G_j]=H_j^U\)，因为给定初始至第 \(j\) 道的末片后，外臂与更早的原场条件独立。共同框架不变的版本也给 \(E[U\mid [G_j]]=H_j^U\)。于是
\(E[U(\Omega^*)\mid\Omega,Y]=b^{-1}\sum_j E_{\xi_j}H_j^U=F_U(\Omega)\)。
再取条件期望得末式。其余两式由再抽样及条件独立直接得到。若改用任意确定的非负位置权且其和为一，同式对相应加权平均成立。固定一个中介时也成立。

取 \(Y=Y_t\) 为整格热观测。由 [MARKER (44)](MARKER.md) 的单位置高斯信息界，
\(I(J;\Omega)\le C_G L^3\log(1+C_G\beta)\)。因此 [JOINT (24)](JOINT.md) 给
\[
        I(\Omega^*;Y_t)\le C_{G,\alpha}
              [A(t)L^3\log(1+C_G\beta)+B(t)].                     \tag{58}
\]
\(A(t)=C(1+r)^4\lambda^2,\ B(t)=CN\lambda^2(\beta^{-2}r^{-2}+e^{-2\sigma t})\)，\(r=\lfloor\beta^\alpha\rfloor,\ 0<\alpha<1/3,\ \lambda=e^{-2ct},\ N=L^4\)。这里和下文 \(r\) 均表示壳尺度。(58) 在 UNIFORM 的大热时间范围成立。第一项没有出现 \(b\) 倍的信息量，原因是一次只抽一个位置。

在 FOLD 的几何与符号下，\(M\) 个原词满足该文的支架和 \(|U_i|\le1\) 条件。将其式 (7) 直接用于 \((\Omega^*,Y_t)\)，得
\[
 \frac1M\sum_i E|E[F_{U_i}\mid Y_t]|^2
    \le q_K+
       \sqrt{\frac8p\left[
           \frac{I(J;Y_t)+2 S(R/4)}{n}
               +(1-r_0/N_0)\Gamma+(4r_0/N_0) S(R/4)\right]}.       \tag{59}
\]
\(N_0,r_0\) 在这里只表示该文的轴向格长和剩余空段。\(q_K\) 仍是原局部词的真实反射二点函数。无需对非局部的 \(F_{U_i}\) 检查局部支架。若 \(S(R/4)=o(R^2),\ \Gamma=o(R)\)，且在相应极限中 (58) 的上端为 \(o(R^2)\)，则对 FOLD 第 4 节所用差分词，左端趋零。前两个条件是单独的物理热迹要求。本节只负责信息项。对一般 \(Y\)，同一式仍可直接保留 \(I(J;Y)\)，不用任何热噪声假设。

## 2　任意原读数的副本压缩

令 \(q=\Omega\sim\mu\)，以 [ORBIT (18)](../grid-innovation/ORBIT.md) 的轨道热核 \(p_q(y)\) 生成 \(Y\)，边缘记为 \(\nu\)。这可先独立积分所选图的顶点框架，故保留与所有规范不变读数的联合律。给定 \(Y\)，包括原场在内依次记为 \(q_0,q_1,\ldots\) 的场条件独立同分布，均按真实后验抽取。令 \(Z_m=(q_1,\ldots,q_m)\)。任意平方可积的原读数 \(U\) 有
\[
  E\operatorname{Var}(U(q_0)\mid Z_m)
          \le(1+1/m)E\operatorname{Var}(U\mid Y).
                                                                    \tag{60}
\]
用 \(m^{-1}\sum_{i=1}^m U(q_i)\) 估计 \(U(q_0)\)，给定同一 \(Y\) 计算均方误差即得。因此按中心二范数记 \(V_U\)，有
\(E|E[U-EU\mid Y]|^2\le E|E[U(q_0)-EU\mid Z_m]|^2+V_U/m\)。
\(m=1\) 还有 \(E[U(q_0)\overline{U(q_1)}]=E|E[U\mid Y]|^2\)。后验复制只用一次同一个 \(Y\)，没有另抽独立观测。

以下在 \(t\ge t_0(G)\)、\(m\lambda\le c_0(G)\) 下给出估计。选原图任意 \(N\) 个顶点，几何要求同 WILSON。写 \(K=(1+r)^4\)，\(r=\lfloor\beta^\alpha\rfloor,\ 0<\alpha<1/3\)。则
\[
 \boxed{\quad
   I(q_0;Z_m)\le C_{G,\alpha}N\left[
       m\lambda^2\big(\beta^{-2}r^{-2}+K\lambda^2\big)
               +m^2\lambda^3+\lambda^2e^{-2\sigma t}\right].
       \quad}                                                       \tag{61}
\]
本式只需 [SHELL (107)](../bulk-soft59/SHELL.md) 的原律平均矩，无须 [UNIFORM](UNIFORM.md) 的逐输出点版本。若只用 [WILSON (21)](../grid-innovation/WILSON.md)，把 \(\beta^{-2}r^{-2}\) 换成 \(\beta^{-2-1/80}(\log\beta)^{3/2}\) 并改 \(r=\lfloor\beta^{1/200}\rfloor\) 即可。

## 3　证明共同分母的相对熵界

先给一般式。令 \(Q_k\) 是 \(k\) 份后验场的联合律，
\(D_k=D_{\rm KL}(Q_k\Vert\mu^{\otimes k})\)。任取严格正的参考条件密度 \(\widehat p_q\) 和参考输出密度 \(\rho\)，记
\[
     R_k(q_1,\ldots,q_k)=\int\frac{\prod_i\widehat p_{q_i}(y)}
                                            {\rho(y)^{k-1}}\,dy .
\]
在各量有限时，
\[
      D_k+(k-1)D_{\rm KL}(\nu\Vert\rho)
        \le E_{Q_k}\log R_k+
                             k E_\mu D_{\rm KL}(p_q\Vert\widehat p_q).
                                                                    \tag{62}
\]
确实真实 \(k\) 份联合场和 \(Y\) 相对于 \(\mu^{\otimes k}dy\) 的密度为 \(\prod_i p_{q_i}(y)/\nu(y)^{k-1}\)。在给定各场后，将其 \(y\) 条件密度与 \(\prod_i\widehat p_{q_i}(y)/(\rho^{k-1}R_k)\) 比较。相对熵非负，平均后正好给 (62)。每一对 \(q_i,Y\) 的边缘仍是原联合律。这个步骤只用对数交叉积分的期望，不需要给真实分母设置点态下界。

此处取 ORBIT 的 \(\widehat p_q\) 和以各面特征标的真实均值构造的 \(\rho=\widehat p_{\bar a}\)。由 ORBIT 第 3 节，\(\widehat p_q\) 的加权 Ricci 下界至少 \(\kappa_G/2\)。因而
\[
          D_{\rm KL}(p_q\Vert\widehat p_q)
                     \le C_G N\lambda^2 e^{-2\sigma t}.
\]
为核对常数的体积依赖，在固定参考律 \(\widehat p_q\) 下取生成元
\(L=\Delta+\nabla\log\widehat p_q\cdot\nabla\)，令 \(u_s=e^{sL}(p_q/\widehat p_q)\)。对熵求导得负 Fisher 信息
\(-J_s=-\int|\nabla\log u_s|^2u_s\widehat p_q\)，对 \(J_s\) 求导并用加权 Bochner 得
\[
 J_s'=-2\int \big[\|\operatorname{Hess}\log u_s\|^2+
     (\operatorname{Ric}-\operatorname{Hess}\log\widehat p_q)
         (\nabla\log u_s,\nabla\log u_s)\big]\,u_s\widehat p_q
        \le-\kappa_G J_s .
\]
紧连通有限格上 \(u_s\to1\)，也可由该文 Poincaré 及正上下界得熵趋零。积分给相对熵至多 \(J_0/\kappa_G\)，再用 (18) 的逐边对数导数界。对均匀 Haar 参考，同理直接由 \(\|\nabla\log p_q\|^2\le C_G N\lambda^2\) 得
\[
       I(q;Y)\le E_\mu D_{\rm KL}(p_q\Vert{\rm Haar})
                                         \le C_G N\lambda^2 .        \tag{63}
\]

令 \(d(q)=a(q)-\bar a\) 为所有被测面的中心特征标表，实内积采用共轭配对。由 ORBIT (19) 的同一复参数证明，在 \(k\lambda\le 2c_0\) 时
\[
         \log R_k=\lambda^2\sum_{i<j}\langle d(q_i),d(q_j)\rangle
                                        +O_G(N k^3\lambda^3).
\]
确实只需对 \(a_\Sigma=\sum_i a(q_i)-(k-1)\bar a\) 的系数先除以 \(k\)，小参数取 \(k\lambda\)，然后扣除各自的归一化对数。常数项和一阶项消失，二阶对角项逐项消去。每一对的平均交叉项均为 \(E\|E[d\mid Y]\|^2\)。在原律下按 [POSTERIOR 第 3 节](POSTERIOR.md) 的彩色盒分解 \(d=b+v\)，\(b\) 是原盒外条件均值。由 SHELL 及有界条件中心项的指数矩，
\[
     E\|b\|^2\le C N\beta^{-2}r^{-2},\qquad
          E_\mu e^{u\cdot v}\le e^{C K |u|^2/2}.
\]
该指数矩直接在原律上成立，无须给定任何热输出。相对熵变分和 (63) 给
\(E\|E[v\mid Y]\|^2\le C K I(q;Y)\le C K N\lambda^2\)。合并到 (62) 得
\[
   D_k\le C N\left[k^2\lambda^2(\beta^{-2}r^{-2}+K\lambda^2)
                 +k^3\lambda^3+k\lambda^2e^{-2\sigma t}\right].
\]
由交换性 \(D_{k+1}-D_k=I(q_0;Z_k)\)，随 \(k\) 单调不减，故
\(I(q_0;Z_m)\le(D_{2m}-D_m)/m\le D_{2m}/m\)，完成 (61)。

## 4　可交给局部词估计的尺度

在 \(N=L^4,\ N\lambda^2=b_R\beta^{2+2\alpha}\) 处，对每个固定的 \(R,m\) 先细化，(61) 的上端至多为 \(C_{G,\alpha}m b_R+o_R(1)\)。若 \(b_R=o(R^2)\)，可在扩盒时令 \(m=m_R\to\infty\) 足够慢，使 \(m_R b_R=o(R^2)\)。对 FOLD 中的原局部词直接取数据 \(Z_m\)，由 (60) 在其式 (7) 右端只多 \(1/m\)。对物理块还可把第 1 节的再抽样接在 \(q_0\) 上，则 \(I(\Omega^*;Z_m)\le I(q_0;Z_m)\)。在物理块场景，(57)–(58) 已能直接用原观测，不必损失 \(1/m\)。

若 \(\alpha\) 严格小于 \(1/3\)，还可在同一大噪声窗口通过选更大的固定壳指数直接得到 UNIFORM 的收缩，因而这些接法没有宣称改进实际临界热时间。式 (62) 则可用于不具逐点后验估计的别种观测，包括下一节的弱标记。

## 5　弱标记本身的恢复平方

在任意原律上取 \(M\) 个实读数 \(|U_i|\le1\)。给定原场独立发 \(M\) 个符号，条件偏置 \(\sqrt s\,U_i,\ 0\le s\le1/2\)。令 \(Y\) 为整组符号，
\(P(Y)=M^{-1}\sum_i E|E[U_i\mid Y]|^2\)。在 (62) 用真实条件核和均匀符号参考。两副本交叉积分为
\(\prod_i(1+sU_i(q_1)U_i(q_2))\)，故
\[
       I(q_0;q_1)+D_{\rm KL}(\nu\Vert{\rm unif})
                                      \le s M P(Y).                  \tag{64}
\]
多副本时一坐标的交叉积分对数为
\[
        \tfrac12\sum_{j=1}^k\log(1-x_j^2)+
              \log\cosh\left(\sum_{j=1}^k\operatorname{artanh}x_j\right),
        \qquad x_j=\sqrt s\,U_i(q_j).
\]
用 \(\log\cosh z\le z^2/2,\ |\operatorname{artanh}x-x|\le C |x|^3\)，逐项上端为 \(\sum_{j<l}x_jx_l+C k^2s^2\)。取 \(k=2m\) 得
\[
            I(q_0;Z_m)\le C m s M [P(Y)+s].
\]
若用加性标准高斯标记 \(Y_i=\sqrt s U_i+\xi_i\)，则交叉积分对数精确为 \(s\sum_{j<l}\sum_i U_i(q_j)U_i(q_l)\)，给
\(I(q_0;Z_m)\le(2m-1)s M P(Y)\)。
这些上端都按实际恢复平方支付。若 \(sMP(Y)\) 仍超过允许预算，单靠上述压缩不能断言没有统计恢复。
