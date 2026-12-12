# 真实 Wilson 后验在大热噪声下的方向与整表上界

固定 [WILSON (20)–(21)](../grid-innovation/WILSON.md) 的四维各向同性原周期、单李群及忠实表示。观测图有 \(N\) 个顶点，最大度至多八，简单四圈是原基本面，无更短圈。每个被观测原边各自走时间 \(t\) 的群热核，生成元 \(\Delta/2\)。这里 \(t\) 只表示附加噪声时间。所有 \(F\) 是有界的规范不变原场读数，可以含图外的原场。标量先取实值，复值可按两个实分量相加。

本页用到 [ORBIT (18)](../grid-innovation/ORBIT.md) 的逐边对数导数与真实原面估计 (21)。不需要全图近似试验的总变差，也不需要比较两个全图密度的最小值。

## 1　局部费用和共同费用

记 \(q\) 为完整原场，\(\nu_t\) 为观测 \(Y\) 的真实输出密度，\(m_t(Y)=E[F\mid Y]\)。取
\[
 \begin{gathered}
 r=\lfloor\beta^{1/200}\rfloor,\quad K=(1+r)^4,\quad
 \delta=1/80,\quad v_\beta=\beta^{-2-\delta}(\log\beta)^{3/2},
 \qquad v_{\beta,4}=\beta^{-4-\delta}(\log\beta)^{7/2},\\
 \lambda=e^{-2ct},\qquad
 \epsilon_t=\min(1,K^2e^{-ct})+e^{-2\sigma t},\\
 A_0(t)=C_G K\lambda^2,\qquad
 A_1(t)=C_G N\lambda^2(v_\beta+\epsilon_t),\qquad
 A_2(t)=C_G N^2\lambda^4(v_{\beta,4}+\epsilon_t^2).
 \end{gathered}                                                       \tag{1}
\]
\(c,\sigma\) 沿用 ORBIT。各 \(C_G\) 可以取足够大的固定常数。对 \(t\ge t_0(G)\)，存在一个仅依赖输出点的正半定矩阵 \(R_t(Y)\)，作用于观测图各边的切空间，满足
\[
 \begin{split}
      E\operatorname{tr} R_t&\le A_1(t),\qquad
      E(\operatorname{tr} R_t)^2\le A_2(t),\\
      \operatorname{Hess}\log\nu_t
           &\preceq (C_G\lambda+A_0(t))I+R_t .                       \tag{2}
 \end{split}
\]
令 \(\mathbf F\) 是任意 \(k\) 维原读数表，\(C_t(Y)=\operatorname{Cov}(\mathbf F\mid Y)\)，\(D_t\) 的各列为 \(\nabla m_t^{F_j}\)，令 \(W_t=D_t C_t^{\dagger/2}\)。同一个 \(R_t\) 对所有表同时有
\[
 \begin{split}
       W_t W_t^*&\preceq A_0(t) I+R_t,\\
       E\operatorname{tr}(C_t^\dagger D_t^*D_t)&\le k A_0(t)+A_1(t).
                                                                       \tag{3}
 \end{split}
\]
这是对**逐输出点的后验协方差**归一后的整表界，允许奇异矩阵。它不是按原信号的确定 Gram 或按输出平均后的协方差归一。共同的远壳费用 \(A_1\) 不乘表维数。

标量 \(|F|\le M\) 给特别简单的上端。若 \(EF=0\)，记 \(w(t)=E|m_t|^2,\ I(t)=E|\nabla m_t|^2\)，则
\[
       I(t)\le M^2(A_0(t)+A_1(t)),\qquad
       w(t)\le {M^2\over4c}(A_0(t)+A_1(t)).                          \tag{4}
\]
第二式由 \(-w'=I,\ w(\infty)=0\) 和 \(A_j(t+s)\le e^{-4cs}A_j(t)\) 对 \(j=0,1\) 得到。对 \(L^\varepsilon\le N\le L^4\)，固定 \(\eta<\delta\) 且 \(Ne^{-4ct}\le\beta^{2+\eta}\)，有
\[
            w(t)+I(t)
            \le C_G M^2\beta^{\eta-\delta}(\log\beta)^{3/2}
                         + M^2 o_R(\beta^{-A})                       \tag{5}
\]
对任意固定 \(A>0\) 成立。因为其余各项都带一个 \(N\) 的严格负幂。这同时给出 (20) 的定量版本及同点的真实梯度估计。

## 2　同一后验的两种写法

原独立边热核的乘积密度记为 \(K_t(q,y)\)。在观测图各顶点先独立积分规范框架得到
\(p_q(y)=\int K_t(q^g,y)\,dg\)，即 ORBIT 的精确轨道密度。任一固定 \(y\)，对任何关于 \(q\) 规范不变的函数 \(B(q,y)\)，有
\[
       E_\mu[B(q,y) K_t(q,y)]=E_\mu[B(q,y)p_q(y)] .
\]
将顶点框架扩展到全原格，换元即可。原场读数、面特征标、\(p_q\) 及其关于 \(y\) 的导数都可放在这里。于是若
\[
                  Z(q,y)=\nabla_y\log p_q(y),
\]
则在真实后验 \(P_y(dq)=\mu(dq)K_t(q,y)/\nu_t(y)\) 中有
\[
 \begin{split}
       D_t(y)&=\operatorname{Cov}_{P_y}(Z,\mathbf F),\\
       \operatorname{Hess}\log\nu_t(y)
           &=E_{P_y}[\operatorname{Hess}\log p_q(y)]
                          +\operatorname{Cov}_{P_y}(Z).
 \end{split}                                                         \tag{6}
\]
证明先在轨道核联合律下微分，再对每个条件矩用上述等式换回。后文彩色盒的独立性使用乘积热核 \(K_t\) 的后验。轨道积分后的 \(p_q\) 对原边一般不再局部相乘。

令
\[
       d_{p,\pi}(q)=\chi_\pi(q_p)-E_\mu\chi_\pi(q_p),\qquad
       b_{p,\pi}(q)=E_\mu[d_{p,\pi}\mid\mathcal E_p],
\]
其中 \(\mathcal E_p\) 与 WILSON (21) 相同，半宽 \(r\) 的四维盒只留两端均在盒内的动态边。对共轭配对的特征标表用实内积。记
\(B(y)d=\nabla_y T_d(y)\)，其中 \(T_d\) 是 ORBIT 第 4 节的线性表达式。固定一条边只涉及有界多个面，每面只用四条边，每个首谱层的特征标及导数有统一上端，所以 \(\|B(y)\|_{\rm op}\le C_G\)。由 (18) 的逐边式，
\[
             Z=z_0(y)+\lambda B(y)d(q)+E_t(q,y),\qquad
             \|E_t(q,y)\|^2\le C_G N\lambda^2 e^{-2\sigma t}.       \tag{7}
\]
这里 \(z_0\) 取平均面特征标的确定项，条件协方差自动消去。

还需要 \(\|\operatorname{Hess}\log p_q\|_{\rm op}\le C_G\lambda\)，这个断言可以直接在 ORBIT 第 2 节的删点归纳中证明。固定一条边 \(e\) 的单位切向量，给全图每边任一 \(|h_f|\le1\) 的切向量。对每边热核 \(k_f\)，将它换成 \(k_f+z\,\partial_{h_f} k_f\)，\(|z|\le1\)。对被求导的 \(e\) 边，求导因子换成相应的一阶导加 \(z\) 倍协变二阶导。所有新增因子在任一端顶点框架上均值为零，一阶与二阶导的模均为 \(O_G(e^{-ct/2})\)，由相同的固定时间热平滑得到。故复数活动度的删点归纳仍收敛，对同一边的一阶对数导所得解析分式在 \(|z|\le1\) 均为 \(O_G(\lambda)\)。其零点的一阶系数正是 \(e\) 行的混合 Hessian 对给定 \(h\) 的值。用 Cauchy 估计并对各边方向独立取符号，得每行的块绝对和 \(O_G(\lambda)\)，单边维数固定。由 Hessian 对称性得算子界。此处只对轨道核使用统一界，观测边缘的 Hessian 还含 (6) 第二项。

## 3　给定输出后的彩色盒

在真实后验 \(P_y\) 中定义
\[
   \widetilde b_{p,\pi}=E_{P_y}[d_{p,\pi}\mid\mathcal E_p],
       \qquad v=d-\widetilde b .
\]
对固定外部，盒内权在原 Wilson 条件律上只增加盒内观测边的单边热核。每边 \(k_t=1+O_G(e^{-ct/2})\)，盒内边数至多 \(C K\)，故加权前后条件均值逐坐标差至多
\[
             |\widetilde b_{p,\pi}-b_{p,\pi}|
               \le C_G\min(1,K e^{-ct/2}).                         \tag{8}
\]
这是单盒比较，全部外部和 \(y\) 都可固定。给定 \(y\) 后 \(\widetilde b\) 无须是单独关于 \(q\) 的规范不变函数。

对每个 \(y\) 及任何确定实向量 \(u\)，有
\[
               E_{P_y}\exp(\langle u,v\rangle)
                         \le\exp(C_G K |u|^2/2).                     \tag{9}
\]
把面分成至多 \(C K\) 种颜色，同色盒距至少四格，有限表示组作为一个坐标块。给同色所有盒共同的外部再条件化。真实 Wilson 原作用按盒相乘，新增单边热核不改变这点。每盒条件均值只读紧邻外壳和盒内观测边，故仍然是 \(\widetilde b\) 的对应分量。盒内中心化读数有界且条件独立，对每盒取有界变量的指数矩界，合并后再对颜色使用 Hölder，得 (9)。特别是 \(E_{P_y}v=0,\ \operatorname{Cov}_{P_y}v\preceq C_G K I\)。

于是 (7) 可写成
\[
      Z=z_0+\lambda B v+\xi,\qquad
        \xi=\lambda B\widetilde b+E_t .
\]
取 \(R_t(y)=2E_{P_y}[\xi\xi^*]\)。按矩阵平方和上界，
\[
        \operatorname{Cov}_{P_y}Z\preceq A_0(t)I+R_t(y),\qquad
       \operatorname{tr} R_t(y)
          \le C_G\lambda^2\big(E_{P_y}\|b\|^2+N\epsilon_t\big).        \tag{10}
\]
回到联合律积分，\(E E_{P_Y}\|b\|^2=E_\mu\|b\|^2\le C_G N v_\beta\)，直接使用真实原格的 (21)。二次矩亦有
\(E_\mu\|b\|^4\le C_G N^2 v_{\beta,4}\)。事实上 \(\beta|b_{p,\pi}|\) 有共同指数尾，由单位附近 \(|\chi_\pi-\dim\pi|\lesssim s\)、忠实性、[TUBES (1)](../coherent-tube/TUBES.md) 和条件 Jensen 得到。将 \(\beta |b|\) 在 \(C\log\beta\) 截断后由 (21) 得四次矩，尾端任意幂小，坐标间再用 Cauchy 即可。按条件 Jensen 代回 (10)，完成 (2) 的迹估计。

最后，(6) 的联合条件协方差矩阵正半定，故
\(D_t C_t^\dagger D_t^*\preceq\operatorname{Cov}_{P_y}Z\)。这对奇异 \(C_t\) 也成立，因为零条件方差方向与所有变量条件协方差为零。在 \(W_t\) 的列空间取迹，维数至多 \(k\)，所以统一标量部分只付 \(k A_0\)，正半定余项只付 \(\operatorname{tr} R_t\)。这证明 (3)，标量乘回条件方差即得 (4)。

## 4　方向性曲率和总变化

记
\[
     H_*(y)=\big(\operatorname{Hess}\log\nu_t(y)
                         -(C_G\lambda+A_0(t))I\big)_+ .
\]
按 (2)，取正谱子空间的迹得到 \(E\operatorname{tr}H_*\le A_1(t)\)。这一步不需要正部在矩阵序下有单调性。再用 (3) 及 \(H_*\) 的正性逐点得
\[
         E\operatorname{tr}(W_t^* H_* W_t)
                   \le A_0(t)A_1(t)+A_2(t).                         \tag{11}
\]
右侧与表维数无关。特别对标量，
\[
       I(t)\,[H_F(t)]_+
          \le (C_G\lambda+A_0(t)) I(t)
                    +M^2[A_0(t)A_1(t)+A_2(t)] .                    \tag{12}
\]
这是加权方向的真实后验曲率上界。它没有在小 \(I(t)\) 上强行求比。

在 \(Ne^{-4cT}\le\beta^{2+\eta},\ \eta<1/160\) 时，
\(A_2(T)\le C_G\beta^{2\eta-1/80}(\log\beta)^{7/2}+o_R(1)\)。结合 (5)、(12)，对固定 \(M\)，
\[
   \int_T^\infty I[H_F]_+\,dt=o_R(1),\qquad
   \int_T^\infty I U_F\,dt+\int_T^\infty |I'|\,dt=o_R(1).            \tag{13}
\]
后两项直接由 \(I'=I(H_F-U_F)\)、\(U_F\ge0\) 和 \(I(T)=o_R(1)\) 导出。若只取 \(\eta<1/80\)，(5) 仍成立，(13) 的二次矩证明不覆盖全部范围。第 1–4 节只处理大噪声侧。对半衰期早于此范围的真实低能读数，(12) 仍可能很大。

