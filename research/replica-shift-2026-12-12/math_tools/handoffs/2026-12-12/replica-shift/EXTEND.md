# 任意次数的热延拓

用 [FLOW (31)](FLOW.md) 的方差参数 \(s\ge t=\beta^{-1}\)，固定合法信息 \(L\)，以下均在其条件律中计算。\(Z_s=S+B_s\)，\(B_s\) 独立标准布朗，\(\nu_s\) 是 \(Z_s\) 的平滑正密度。目标 \(U\) 不使用 \(t\) 之后新增噪声。记 \(P_h=e^{h\Delta/2}\)，\(A=\partial_s+\Delta/2\)。对任意向量场 \(V_t=V\) 和 \(V_s\) 的延拓，要求末端与目标的配对趋零。根据热流微分与 Cauchy，
\[
 |E U\cdot V(Z_t)|^2\le
 \underbrace{\left[\int_t^\infty s^{-2} E|E[U|Z_s]|^2 ds\right]}_{\text{同缝可用信息}}
 \underbrace{\left[\int_t^\infty s^2 E|AV_s(Z_s)|^2 ds\right]}_{C(V_\cdot)} .
                                                                   \tag{38}
\]
对不同缝先用有符号总配对再 Cauchy 即可，不能对每缝反复使用全部互信息。若只在有限时段用延拓，可令终值为零。

## 1　核对主控的分部积分

设 \(W_s=sV_s\)，\(L_s=\Delta+\nabla\log\nu_s\cdot\nabla\)。对光滑场，先假设无穷处的 \(\|W_s\|^2/s,\|\nabla W_s\|^2\) 都趋零。用
\(\partial_s E|W_s|^2=2E W_s\cdot A W_s+E|\nabla W_s|^2\) 得
\(C=\|W_t\|^2/t+\int(\|A W_s\|^2+\|\nabla W_s\|^2/s)\,ds\)。
把 \(A W_s=(A-L_s)W_s+L_sW_s\) 代入，利用带权 Bochner 公式
\(\|L_s W_s\|^2=\|\nabla^2 W_s\|^2-E\langle\nabla W_s,\nabla^2\log\nu_s\,\nabla W_s\rangle\)，以及
\(\nabla^2\log\nu_s=-I/s+\operatorname{Cov}(S|Z_s)/s^2\)，得
\[
 \begin{split}
 C={}&tE|V|^2+t^2 E|\nabla V|^2+\int_t^\infty E|(A-L_s)W_s|^2ds\\
 &+\int_t^\infty E\,{\rm tr}[\nabla V_s\,\operatorname{Cov}(S|Z_s)\nabla V_s^\top]ds .
 \end{split}                                                       \tag{39}
\]
确认只有一次协方差。无穷处条件对紧时间延拓显然。主控的选择 \(W_s=E[tV(Z_t)|Z_s]\) 解 \((A-L_s)W_s=0\)，先对光滑有界场和有界 \(S\) 使用。此时 \(\|W_s\|\le t\|V\|\)，后验导数为与 \(Z_t\) 的条件协方差除 \(s-t\)，故两项端费消失。可用平方形式闭包处理有限费用极限。

若每组输出只用一组输入坐标，延拓可用各自真实边缘的条件均值。在每组的边缘中若 \(\operatorname{Cov}(S|Z_s)\preceq\kappa I\) 对 \(s\ge t\) 成立，则
\[
       C\le(t+\kappa)E|V|^2+t^2 E|\nabla V|^2.                       \tag{40}
\]
这里用了 \(\partial_s\|W_s\|^2=-\|\nabla W_s\|^2\)，以及 \(s\ge t\)。例如只读 \(k\) 条单位边可取 \(\kappa=4k\)。下一页给只需四次矩的不同上端。

## 2　最优代价

记 \(\Pi_s u=E[u(Z_t)|Z_s]\)，\(\Pi_s^*v=P_{s-t}v\)，以及
\[
 K=\int_t^\infty s^{-2}\Pi_s^*\Pi_s\,ds .
\]
在 \(L^2(\nu_t)\) 中，\(0<K\preceq I/t\)，核为零来自 \(s\downarrow t\) 的强连续性，可先对有界连续函数证明。令 \(g_s=-s A V_s\)，末项取 \(P_{s-t}V_s\to0\) 于 \(L^2(\nu_t)\)，则
\(V=\mathcal T g=\int_t^\infty s^{-1}\Pi_s^*g_s\,ds\)，\(\mathcal T\mathcal T^*=K\)。反向对 \(g\) 取
\(V_s=\int_s^\infty r^{-1}P_{r-s}g_r\,dr\)，热流合成及 Cauchy 保证尾项趋零，给出弱意义的全部实现。因此在这一闭合延拓类中
\[
          \inf C=\|K^{-1/2}V\|^2
              =\sup_u\{2\langle u,V\rangle-\langle u,Ku\rangle\}.    \tag{41}
\]
超出定义域时为 \(+\infty\)。若 \(V=Ku\)，最小解满足 \(s^2 AV_s=-\Pi_s u\)。一般只能用谱截断逼近，不假设 \(K^{-1}V\in L^2\)。给定 \(S\) 为常数时，\(K\) 在第 \(n\) 阶 Hermite 上为 \(1/[t(n+1)]\)，还原 (36)。
