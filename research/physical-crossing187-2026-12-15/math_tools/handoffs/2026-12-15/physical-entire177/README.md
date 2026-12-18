# 第 177 轮狄拉克　保和双场的条件留存、整条路线与反向障碍

2026-12-17。限 [原式 (29)](../physical-stride168/INPUT.md) 的固定两份。沿 [TD1–3](../physical-twins176/LOCAL.md)，真核从原乘积律启动，直到末步都不再抽伙伴。下文用 DE 编号。

* **不限制 \(R_c=1+Xc^2\)**。由 CT31、53 等的交区判据，DE3–10 直接给 \(\Gamma_n\) 下端。在同一总作用值上截去低质量端点，再只数报告相近的有序号对。允许用全体交区原边。保序减对调的符号进入每一行，保留了同一总作用层中各号的不等权重。
* **整张路线表**。DE11–35 把 TD131、147、158、181–190 的充分条件改成在**一个指定时刻**检查单份辅助扩散表的去向。只要求给定精度后每行、每列各留有界项能收住全表。不要求任何 \(c\) 衰减，也不要求 \(m_A=O(v_0)\)。证明不预设实际保和路径已有去向图。为防止整色一步跳过所有中间号，在每次真实投影的前后之间构造连续曲线，仅在证明中使用。低谱上的 Wilson 双负方向证书消去曲线在小六钉及背面上的额外费用。
* **反向的具体失败**。DE37 在真实 Wilson 双场上构造一对整场端点事件。它们在独立扩散的改号路线上合计有至少 \(1/16-o(1)\) 的概率，在真核上概率严格为零。故 TD147 不能倒过来，即使只比较首末两次观察且只取改号。只看硬号的情形另给三个有限对照。DE38–51 说明去向稠密时 TD190 可失败，去向稀疏时硬号固定下降也可失败。
* **保和的额外代价**。DE52–63 在原真核上给作用层电阻上端。给定分开的窄作用带，过隙只在两份同时离带时支付。即使中心完全等间距、差值高度重复，估计中仍出现离带质量的平方。DE64–74 的连续反查保留精确中央单对三球条件律与全函数一步比较，单份首达为 \(D^2/\delta\) 阶，真核降半为 \(D^3/\delta^2\) 阶。该例外部离散，未具 Wilson 微分结构。
* **端点精度**。DE75–79 回到原场。即使知道总作用及两份绝大多数原边，仍有 \(\sqrt V\) 的单份涨落。DE7 优化过的静态端点下端可用宽 \(o(\sqrt{V/\log X})\) 的总作用分箱复现，允许邻域度数无界。

没有证明原史的单份去向一定满足 DE11，没有得到无条件的 \(\inf (1-\Gamma_{m_A})>0\)，未推出四维质量间隙。

## 一　同史与三个量

[CT1、2](../physical-contact176/INPUT.md) 的普通 S1 无界支，在空间 \(u_n(4,8,32)\) 上读
\[
 X=K_n(1)^2/K_n(2)\to\infty,\quad
 X[K_n(1)K_n(3)/K_n(2)^2-1]=O(1),\quad
 \ell=\log X,\qquad v_0=XL^2\ell .                                    \tag{DE1}
\]
工作方盒四边 \(La_{\rm lat}=16u_n,\ 8\mid L,\ L\ge X^4\)。原提取保持指定支撑相、全 Gauss 迹、第一根一份、通量与平移动量标记、重数和共同四体积减法。先固定有限物理前缀、几何与所需精度，在同史充分晚参考外盒内取相容充分细格，随后扩外盒，最后增长物理层。沿用 \(\beta\to\infty,\ \beta=O(\log L)\)。物理传递 \(T^{\rm phys}_t\) 归零首根，令工作方盒一周为一，\(c=\log(\operatorname{Tr}T^{\rm phys}_1/\operatorname{Tr}T^{\rm phys}_2)\)。

基本 \(SU(2)\) 取单位三球和正边概率 Haar，逆向取逆，实部半迹，正向面各一次。原律 \(d\rho\propto e^{-Y}dU\)，\(Y=\beta\sum_p(1-\operatorname{Re}P_p)\)，\(D=\beta^{-1/2}d,\ H=D_\rho^*D,\ P_v=e^{-vH}\)。\(v\) 是辅助扩散时间。真空间两片硬号 \(A=a_0(U_{-L/8},U_{L/8})\)，\(I_j={\bf1}_{A=j}\)，\(M=X+O(1),\ 3/(4M)\le p_j=\rho I_j\le 5/(4M)\)。记 \(w_{jk}(v)=\langle I_j,P_v I_k\rangle\)，\(m_A\) 是 \(\sum_{j\ne k}w_{jk}(m_A)\ge1/4\) 的首个整数，[前轮输入](../physical-twins176/README.md) 给 \(m_A\gtrsim v_0\)。

双份 \(x=(U,Z)\)，\(\mu=\rho^2,\ {\cal H}=H\otimes1+1\otimes H,\ S_+(x)=Y(U)+Y(Z)\)。\(D\) 也指乘积微分。角向回文 \(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\)，中央色 \(C\) 预定。实际次数 \(n\) 只计
\[
 T=(K\otimes K)P_{\diamond,C}(K\otimes K),\qquad
 \Gamma_n={1\over\binom M2}\sum_{j<l}\langle b_{jl},T^n b_{jl}\rangle,
 \quad b_{jl}={I_j\otimes I_l-I_l\otimes I_j\over\sqrt{2p_jp_l}} .
                                                                         \tag{DE2}
\]
每根同名对各给自己的六钉内积之和重抽，非共面的同色对条件独立。每次投影各自保持 \(S_+\)。因此在给 \(S_+\) 后这些核仍是条件期望，\(T\) 仍正半定、自伴、保概率且与交换 \(\tau(U,Z)=(Z,U)\) 对易。以下对层内的断言均指总和律几乎处处。没有用一色单一总和替换各对约束。

## 二　直接在总作用层上读原号留存

### 1　从共同报告到真核

对任意平方可积 Hilbert 值读数 \(f\) 有
\[
 \langle f,(1-T^n)f\rangle
 \le C\langle f,(1-e^{-n{\cal H}})f\rangle,\qquad n\ge1.                \tag{DE3}
\]
取 \(g=(1+n{\cal H})^{-1}f\)。左侧至多 \(2\|f-g\|^2+2n\langle g,(1-T)g\rangle\)。把一轮拆成固定次数的条件投影，用平稳性和平方三角。[TD36](../physical-twins176/CONTACT.md) 的整色完整热浴界逐份使用，条件于另一份即可处理任意非乘积 \(g\)，得到 \(C(\|f-g\|^2+n\|Dg\|^2)\)。再用 \(x/(1+x)\le1-e^{-x}\)。这个比较不需对 \(T,{\cal H}\) 同时对角化。

设 \(a=(j,l)=A^{(2)}(x)\)，\(p_a=p_jp_l\)，记真首末有序号对为 \(a,b=(k,r)\)。令 \(\mu_j^C\) 是交区报告在 \(A=j\) 下的原条件律。用同一支配测度下的平方根密度作为向量，距离 \(d(j,k)=h(\mu_j^C,\mu_k^C)\)，\(h^2=2-2{\rm Aff}\)。这里报告的上标 \(C\) 与中央色无关。置 \(d_2(a,b)=\max(d(j,k),d(l,r))\)。由 DE3 分别取两份的向量，
\[
 E_T d_2(a,b)^2
 \le C\sum_{j,k} w_{jk}(n)\,d(j,k)^2=o(1),\qquad 1\le n\le C_0 v_0.
                                                                         \tag{DE4}
\]
最后一步按下表的任一行，CT31 的总变差版本可再用 \(h^2\le2\,{\rm TV}\) 及 Cauchy。对每个固定 \(C_0\) 一致。可取固定多份报告距离的最大值。报告在时间半宽 \(w\) 带和 \(k_0\) 张半宽 \(w\) 横壁之交内，\(D_*=\log(\lfloor L/64\rfloor/\max(1,w))\)。各项 \(\alpha,\eta>0\) 固定，\(\gg\) 指比值趋无穷。

| 同史可用的项 | 共同报告 | 每一对另择报告取上确界 |
|---|---|---|
| [CT31](../physical-contact176/PAIR.md)，\(c=O(X^{-\alpha})\) | \(D_*\gg k_0\ell\) | \(D_*\gg k_0 X\ell^2\) |
| [CT53、54](../physical-contact176/MAJORITY.md)，只用固定正长热迹 | \(D_*\ge k_0 X^\eta\) | \(D_*\ge k_0 X^{1+\eta}\) |
| [CT61](../physical-contact176/VARIABLE.md)，另有 B1、B12 的短时输入 | \(\log(D_*/k_0)\gg\ell^{6/7}\) | \(\log(D_*/(k_0 X))\gg\ell^{6/7}\) |

右列不能把非 Hilbert 的上确界直接代进 DE3。按 CT54 先对任意固定 \(\theta>0\) 选 \(O_\theta(X\ell)\) 份合读，所求距离至多合读距离加 \(\theta\) 和两端平移校验误差。把时间中心先搬齐只用两端同一平衡边缘 \(p_j\) 下的校验。按左列给合读付费，第二行用更小正指数。最后送 \(\theta\downarrow0\)。同理可用 CT55 的余维三、四预算。这里只约束端号条件律，不要求保和轨迹在交区逐根不动。

### 2　可按总作用和端号同时截断

设 \(\nu\) 是 \(S_+\) 的平衡律，\(\nu_j=Y_*(I_j\rho)\) 不归一。以下全部量只需平衡数据与 DE4 的误差。记
\[
 q_s(a)=\Pr_\mu(A^{(2)}=a\mid S_+=s)
        ={d(\nu_j*\nu_l)\over d\nu}(s),\quad \int q_s(a)d\nu(s)=p_a .
                                                                         \tag{DE5}
\]
令 \(D_s\) 为事先选定、关于 \(\tau\) 对称的保留号对集合，允许随 \(s\) 可测变化。置
\[
 \eta_D=\int q_s(D_s^c)d\nu(s),\qquad
 N_s(a)=\{b\in D_s:d_2(a,b)\le\delta\},\quad
 B_s=\{a\in D_s:d_2(a,\tau a)>2\delta\}.
                                                                         \tag{DE6}
\]
\(\delta>0\) 可随层变。记 \(N=M(M-1)\)，约定零分子时整项为零，则
\[
 \boxed{\quad
 \Gamma_n\ \ge\
 \int \sum_{a\in B_s}{q_s(a)^2\over Np_a\,q_s(N_s(a))}\,d\nu(s)
           -C\left(\eta_D+{\Pr}_T\{d_2(a,b)>\delta\}\right) .
 \quad}                                                                  \tag{DE7}
\]
第一项每行至多 \(q_s(a)/(Np_a)\)。按两端小误差控制时可以让 \(\delta\) 充分慢地趋零。亦可把 \(S_+\) 换成其任意可测分箱。每箱中必须重新计算 DE5。若将每个号的作用限在 \(J_j\)，取 \(a=(j,l)\) 入 \(D_s\) 当 \(s\in J_j+J_l\)，则 \(\eta_D\le2\sum_j\nu_j(J_j^c)\)。也可直接按 \(q_s\) 的大小截断。

**证明。** 给 \(s\)，写 \(\pi_s(a,b)\) 为真核首末表，是半正定矩阵，行和为 \(q_s(a)\)。交换 \(a\) 的两个分量也记 \(\tau a\)。精确地
\[
 \Gamma_n=\int\sum_{j\ne l}
            {\pi_s(a,a)-\pi_s(a,\tau a)\over Np_a}\,d\nu(s).            \tag{DE8}
\]
每行分子非负，等于 \(e_a-e_{\tau a}\) 的二次型的一半。对 \(a\in B_s\)，\(N_s(a)\) 与 \(\tau N_s(a)\) 不交。令 \(e=\sum_{b\notin N_s(a)}\pi_s(a,b)\)。上述差向量与
\({\bf1}_{N_s(a)}-{\bf1}_{\tau N_s(a)}\) 在 \(\pi_s\) 下配对至少为 \(2(q_s(a)-2e)\)。第二个向量的平方型至多 \(2q_s(N_s(a))\)。Cauchy 给
\[
 \pi_s(a,a)-\pi_s(a,\tau a)
   \ge {[q_s(a)-2e]_+^2\over q_s(N_s(a))}
   \ge {q_s(a)^2\over q_s(N_s(a))}-4e .                                 \tag{DE9}
\]
用 \(\sup_{j\ne l}1/(Np_a)\le C\)，累加 \(e\) 只须付末端截断一次及距离过大一次，得 DE7。没有把对调漏算成保序。

若 \(\eta_D+{\Pr}_T\{d_2(a,b)>\delta\}=o(1)\)，则有两个易读版本。

1. 若以 \(q_s\,d\nu\) 计几乎全部 \(a\) 在 \(B_s\) 且 \(q_s(N_s(a))=(1+o(1))q_s(a)\) 依概率成立，便有 \(\Gamma_n\to1\)。这里用 \(\int\sum_{j\ne l}q_s(a)/(Np_a)\,d\nu=1\) 及系数有界。
2. 若 \(q_s(B_s)\) 的平均至少 \(\kappa>0\)，且每层邻域表在 \(D_s\) 上度数含自身至多 \(d\)，则
\[
                 \Gamma_n\ge c_*\kappa^2/d-o(1).                        \tag{DE10}
\]
用 \(\sum_{a\in B_s}q_s(N_s(a))\le d\) 后在行和 \(s\) 上一起作 Cauchy。一个静态例子是号分成许多大类，报告只读类，总作用确定无序号对。若两份撞类概率趋零，类确定方向，DE7 第一种结论适用，即使各类内有任意多候选。例子只说明合读能改善的条件，不声称原史满足这种分离。

## 三　只查一个时刻能否列得出去向

令 \(m\) 为要比较的整数时长，要求 \(\beta^2/m\to0\)，特别可取 \(m=m_A\)，不加上端。设 \(A_*\) 是单份任意有限报告，报告数可增长，\(w^*_{jk}\) 用 \(A_*\) 的真实单份扩散表。对称关系 \({\cal R}\) 的行数上端指每行允许的**项数**，含自身。假定
\[
 \boxed{\quad
 \lim_{d\to\infty}\limsup
 \min_{{\cal R}={\cal R}^{\top}\supseteq{\rm diag},\
                   \max_j|{\cal R}(j)|\le d}
                  \sum_{(j,k)\notin{\cal R}} w^*_{jk}(m)=0 .
 \quad}                                                                  \tag{DE11}
\]
每层先按指定精度取表。若 \(A_*=A\)，等价于
\(\lim_{\eta\downarrow0}\limsup\sum_{Mw_{jk}(m)<\eta}w_{jk}(m)=0\)。一向只需按 \(w_{jk}\ge\eta/M\) 留项，另一向从已知有界列表上再丢至多 \(d\eta\)。条件熵 \(H(A_*(U_m)\mid A_*(U_0))\) 有界也是 DE11 的充分条件。对每行留条件概率至少 \(e^{-K}\) 的项，再与反向取交、补自身，漏量由两倍熵除以 \(K\) 支付。若 \(m\le C_0v_0,\ R_c=O(1)\)，[PC61](../physical-count175/WALK.md) 已给原号的 DE11。其余历史不预设这点。固定个值的报告自动满足。

**定理。** 给两份取同一 \(A_*\)，双份号记为 \(a\)。沿 [TD146](../physical-twins176/ROUTES.md)，固定 \(q\)，任选整数 \(0=n_0<\dots<n_q\le m\)，记 \(t_i=n_i-n_{i-1}\)。每一条号路线 \(\mathbf a\) 每个时刻可各选事件 \(E_{\mathbf a,i}\subset\{A_*^{(2)}=a_i\}\)，读当时两份全部原场。记 \(p_{\mathbf a}\) 为真 \(T\) 路径上这些事件的联合概率，\(w_{\mathbf a}\) 为以 \(e^{-t_i{\cal H}}\) 连续传递的同一联合概率。若 DE11 成立，对每个 \(\epsilon>0\) 有有限 \(B_{\epsilon,q}\)，充分晚时
\[
 \boxed{\quad
 \sum_{\mathbf a}\sup_{(E_{\mathbf a,i})}
       [p_{\mathbf a}(E)-B_{\epsilon,q}w_{\mathbf a}(E)]_+\le\epsilon .
 \quad}                                                                  \tag{DE12}
\]
单份内部所有时刻共用一条路径，参考的两份相互独立。仅取 \(A_*=A,q=1,n_1=m\) 且用硬号时 \(w_{\mathbf a}=w_{jk}(m)w_{lr}(m)\)。DE12 也可用于任意双场联合有限报告，只要将 DE11 直接放在双场的 \(e^{-m{\cal H}}\) 表上；对上述有序号对，单份的 DE11 取两份关系的直积即足。

以下给出证明。难处在于 DE11 只管参考的两个确定时刻，真保和核每次批更新可跳过连续的中间值，而且没有防止所有号同时失去确认的输入。

### 1　补上每个投影跳过的中间值

用 \(\mathcal B\) 表示一次同色批，包含一份或两份原场的活动根。\(P_i\) 表示实际条件投影，\(x_-,x_+\) 为批前后状态。从 \(\mu\) 出发，给本批外部后，两端各有完整单根条件律的乘积边缘。再取一份本批的独立完整条件样本 \(x_\circ\)，外部仍相同。每条 \((x_-,x_\circ)\)、\((x_\circ,x_+)\) 在给外部后是两份独立的批样本。新样本仅补曲线，**不进入后继更新**。

先证单球插值的导数界。给外部，六钉向量长 \(r_e\)，置 \(a=\beta r_e,\ A_0=1+a\)。在六钉方向取极轴，为零时任取。将标准三维高斯的径向 \(R\) 按分位数单调换到球面极角 \(\theta\)，保持方向。两个径向密度分别为
\[
 g(R)=c_3 R^2e^{-R^2/2},\qquad
 p_a(\theta)=Z_a^{-1}\sin^2\theta\,e^{-a(1-\cos\theta)},\quad
 Z_a\asymp A_0^{-3/2} .                                                 \tag{DE13}
\]
径向映射记 \(\Phi_a\)，两个伸缩比为 \(\theta'(R)=g(R)/p_a(\theta)\)、\(\sin\theta/R\)。有绝对常数使
\[
 \|d\Phi_a\|^2\le
 \begin{cases}
 C/A_0,&0\le\theta\le\pi/2,\\
 C A_0,&\pi/2<\theta<\pi .
 \end{cases}                                                            \tag{DE14}
\]
为核实一致性，写 \(z=\sqrt{A_0}\theta\)。用 \(1-\cos\theta\asymp\theta^2\) 和 \(0\le\sin\theta\le\theta\)，积分上端及 \([0,1/\sqrt{A_0}]\) 的下端给 DE13。\(z\le1\) 时下累积量 \(\asymp z^3\)，上尾在 \([1,3/2]\) 的缩放区间有固定正下端，故 \(R\asymp z\)，两比均 \(\le C/\sqrt{A_0}\)。

若 \(1\le z,\ \theta\le\pi/2\)，球上尾在 \([\theta,5\theta/4]\) 的积分至少 \(c e^{-Cz^2}\)，全尾至多 \(C e^{-cz^2}\)。与高斯径向尾比较得 \(R\asymp z\)（有界 \(z\ge1\) 用下累积量正下端）。且
\[
 {\int_\theta^\pi p_a(u)\,du\over p_a(\theta)}
 \le C\int_0^\infty (1+s/\theta)^2
                  e^{-c A_0(\theta s+s^2)}\,ds\le {C\over A_0\theta}.
                                                                         \tag{DE15}
\]
确因 \(0\le s\le\pi-\theta\) 时
\(2\sin(\theta+s/2)\sin(s/2)\ge c(\theta+s)s\)，把 \(a\) 换成 \(A_0\) 至多添固定倍。换 \(v=A_0\theta s\) 得末式。高斯的密度除尾至多 \(C(1+R)\)，用 \([R,R+1/(1+R)]\) 即可，故 DE14 第一行成立。若 \(\theta>\pi/2,\ u=\pi-\theta\)，球尾至少 \(c e^{-2a}u^3\)，尾除密度至多 \(C u\)。故 \(R\ge c\) 且 \(R^2\le C(A_0+\log_+(1/u))\)，得到第二行。

在每半条曲线上用独立的两个标准高斯列 \(G_0,G_1\) 的旋转
\[
 \Phi\big(G_0\cos t+G_1\sin t\big),\quad 0\le t\le\pi/2,\qquad
 \Phi=\prod_{e\in\mathcal B}\Phi_{a_e}.
                                                                         \tag{DE16}
\]
实际两端由分位变换的几乎处处逆像给 \(G_0,G_1\)。每个确定 \(t\) 的场有原边缘，旋转的导数列给当前高斯后仍为独立标准高斯。置
\[
 z_e=\sum_{p\ni e}\operatorname{Re}P_p=r_e\cos\theta_e,\qquad
 {\cal B}_\beta(f)=\beta^2 E_\mu\sum_e
              {\bf1}_{z_e<6/5}|D_e f|^2 .
\]
\(z_e\ge6/5\) 时 \(a_e\ge6\beta/5\) 且在前半球。由 DE14、\(r_e\le6\)，对任意连续有界权 \(\psi\)、分段 \(C^1\) Lipschitz 读数 \(f\) 有
\[
 E\left(\int_{\text{一批两弧}}|\psi\,df|\right)^2
       \le C E_\mu\psi^2|Df|^2+C\|\psi\|_\infty^2{\cal B}_\beta(f).
                                                                         \tag{DE17}
\]
先按弧长参数 \(t\) 用 Cauchy，再条件于当前场算速度平方，真正出现的是各活动根的梯度平方加权和，没有活动根数乘子。这里和下文对有限个弱截断组合可在截断水平集上用零导数约定，或用绝对连续链式法则和 Fubini。曲线中间不要求逐对保和，甚至不要求保持总和。只有整批的两个真实端点才能使用该守恒律。

**小六钉和背面的费用。** 对 \(u=(1+s{\cal H})^{-1}e,\ s>0\)，有
\[
 {\cal B}_\beta(u)\le C\beta^2
       \big[e^{-c_0\sqrt\beta}\|Du\|^2+s^{-2}\|e\|^2\big] .             \tag{DE18}
\]
取 [PF13、19](../physical-force163/README.md) 的固定小低带 \(0\le{\cal H}\le\tau\)。第一份的梯度在该份一形式的同一低带，因为另一份的谱非负。固定第二份后由 PF19 的十九边双负方向证书和 PF13 第二式给指数项，第二份同证。高带上用 \(x/(1+sx)^2\le1/(\tau s^2)\)。先取低高带再用平方三角，未对条件外部直接声称 PF 小量。特别当 \(s=m,\ \sum\|e\|^2\le C\) 时
\[
 m\sum{\cal B}_\beta(u)
      \le C\beta^2(e^{-c_0\sqrt\beta}+1/m)=o(1).                         \tag{DE19}
\]
此处用到了 Wilson 的局部几何。以一根最坏六钉的缩放 Poincaré 常数支付会损失本式。

### 2　曲线积分怎样在实际路径上相加

按固定批次把 \(T^m\) 展成 \(O(m)\) 个投影。每批用新的独立中间样本补弧。路径记 \(x(t)\)，原批端点不变，\(t\) 在这里仅为曲线参数。对每批的反向变号积分 \(J_i=\int\psi\,df\)，有
\[
 E\max_{a\le b}\left|\sum_{a<i\le b}J_i\right|^2
        \le C\sum_i E |J_i|^2 .                                        \tag{DE20}
\]
固定批，条件于 \(P_i\) 的不变资料，两个端点独立同律，交换它们使两弧反向，故 \(E[J_i\mid\text{不变资料}]=0\)。写 \(a_i(x_-)=E[J_i\mid x_-]\)，有 \(P_i a_i=0\)。则 \(J_i-a_i(x_-)\) 是正向鞅差，\(a_i(x_-)\) 是反向鞅差，因为反向在 \(x_+\) 的条件均值为 \(P_i a_i(x_+)\)。新中间样本随各批分别采入，不提前使用。两列的平方和均不超过右边，Doob 二阶界和区间拆成两前缀给 DE20。这里不要求权在整批内恒定。

对 \(\psi=1\) 将端点和弧内的最大变幅分别用 DE20 和 DE17，得到
\[
 E\sup_t |f(x(t))|^2\le C\{\|f\|^2+m\|Df\|^2+m{\cal B}_\beta(f)\}.       \tag{DE21}
\]
这里起点、整段和末点属于**同一个**连续补法。若只在整批端点观察，不必补弧，按 TD36、37 可直接去掉最后一项。这一点将处理极短的标记时距。

### 3　从一个参考表恢复补弧全程的去向图

把双份号整体视作一个有限号 \(a\)，指示为 \(i_a\)。写
\[
 R=(1+m{\cal H})^{-1},\qquad u_a=R i_a,\quad
 W_{ab}(v)=\langle i_a,e^{-v{\cal H}}i_b\rangle .
\]
\(u_a\) 为非负连续函数，和为一。各有限格上由椭圆正则可取 \(C^1\) 版本，亦可先用短热平滑再求极限。下文不要求逐行正下端。

**所有有限倍和两张预解式表。** 给 DE11 一张表 \({\cal R}\)，漏量 \(\eta\)。在 \(0\le v\le2m\)，从同一平衡中点分别向外取三个独立分支，前两条各长 \(v/2\)，第三条长 \(m-v/2\)。前两端的表为 \(W(v)\)，其各自与第三端的表都是 \(W(m)\)。故
\[
  \sum_{(a,b)\notin{\cal R}^2} W_{ab}(v)\le 2\eta,\qquad 0\le v\le 2m .
                                                                         \tag{DE22}
\]
上标为关系复合。再按真参考路径的固定多个分段取并，得到任意固定倍数的时长均可用一张有界表。用 \(R=\int_0^\infty e^{-t} e^{-mt{\cal H}}dt\) 及 \(R^2\) 的权 \(te^{-t}\)，先截去公共尾，再用上述有限倍。因而每个指定精度下都有对称有界列表 \({\cal R}\)，同时控制
\[
                 \langle i_a,u_b\rangle,\qquad \langle u_a,u_b\rangle.
                                                                         \tag{DE23}
\]
不要求 DE22 的两个号转移自动成链。

**始终有一个大分量。** 对 \(0<\theta<1\)，取
\[
 F_\theta=\sum_a\min(u_a,\theta),\qquad
             0\le F_\theta\le1,\qquad
 \lim_{\theta\downarrow0}\limsup E F_\theta=0 .                          \tag{DE24}
\]
确实在当前号 \(a\) 上把 \(b\) 分成 DE23 第一张表的列表内外，得 \(E F_\theta\le d\theta+\eta\)。先定 \(\eta,d\)，后送 \(\theta\) 至零。还需以下能量事实。非负弱上解 \((1+m{\cal H})g\ge0\) 做有限和或取小后仍是上解。取小可将测试函数 \(\phi\ge0\) 乘 \(\chi(g-h)\) 及 \(1-\chi(g-h)\) 分别用于 \(g,h\)，其中 \(\chi\) 从一递减至零、变化带收缩到零。交叉项 \(m\phi\chi'|D(g-h)|^2\le0\)，去掉后取限即可。若 \(0\le g\le1\)，用 \(1-g\) 测试得
\[
                  \|g\|^2+m\|Dg\|^2\le E g.                            \tag{DE25}
\]
对 \(F_\theta\) 正可如此。其导数等于 \(-\sum_{u_a>\theta}Du_a\)，项数至多 \(1/\theta\)。因此 \({\cal B}_\beta(F_\theta)\le\theta^{-1}\sum_a{\cal B}_\beta(u_a)\)。由 DE19、21、24、25，先取小的固定 \(\theta\)，再取充分晚的层，则除去任意小例外，补弧全程均有某个 \(u_a>\theta\)。否则某点 \(F_\theta=1\)。并且
\[
 E\#\{a:\sup_t u_a(x(t))>\theta\}\le C/\theta^2 .                         \tag{DE26}
\]
用 DE21 对每个分量求和，DE25 的均值合计一。

**同时大必在同一张图内。** 给 DE23 的一张表，令
\[
 v_a=\sum_{b\notin{\cal R}(a)}u_b=1-\sum_{b\in{\cal R}(a)}u_b,\qquad
 G_a=\min(u_a,v_a).
\]
\(G_a\) 仍是 DE25 的上解。任意 \(0<\sigma<1\) 有
\[
 \sum_a E G_a\le E F_\sigma+
                  \sigma^{-1}\sum_{(a,b)\notin{\cal R}}\langle u_a,u_b\rangle ,
 \qquad
 \sum_a{\cal B}_\beta(G_a)
       \le (1+d^2)\sum_a{\cal B}_\beta(u_a).                             \tag{DE27}
\]
第一式在 \(u_a\le\sigma\) 用 \(u_a\)，否则用 \(u_a v_a/\sigma\)。第二式在微分 \(v_a\) 时用列表内表达式和行、列度数。先定上面的 \(\theta\)，另选充分小的固定 \(\sigma\)，再定漏量足够小的 DE23 列表。由 DE19、21，沿全程有任一列表外两项同时过 \(\theta\) 的概率可任意小。这里固定的 \(d\) 可以很大，只在趋零项中付 \(d^2\)。

在每个指定观察时刻，当前真号 \(a\) 与过 \(\theta\) 分量的下标 \(b\) 不在同一关系内的概率至多 DE23 第一张表漏量除以 \(\theta\)。对固定 \(q+1\) 个时刻取并。由 DE26 再取常数 \(D_0\) 限制全程出现过的大分量个数。这些开集 \(\{t:u_a(x(t))>\theta\}\) 覆盖一个连通区间，交图连通。于是除了合计任意小的 \(\epsilon_0\) 例外，沿整段每个过阈分量及全部观察号均在起号 \(a_0\) 的
\[
 {\cal L}(a_0)={\cal R}^{D_0+2}(a_0),\quad
 \psi_{a_0}=\min\left(1,\theta^{-1}\sum_{b\in{\cal L}(a_0)}u_b\right),
 \quad
 \sum_{a_0}\left(\|\psi_{a_0}\|^2+
                       m\|D\psi_{a_0}\|^2\right)\le C_* .               \tag{DE28}
\]
静态平方用 \(\sum u_b=1\)，导数用行列度数及 DE25。沿好路 \(\psi_{a_0}=1\)，包括**全部补弧**。每个起号或每个指定中间号只可能出现在有界多条好路线内。\(C_*\) 可依赖 \(q,\epsilon_0\) 和 DE11 的列表宽度，以下仍用此符号表示这类常数。已选参数与后面的短预解式、对数截断无关。

### 4　逐段有权对数试验

给 DE28 列表中的每条候选路线选定各时刻事件，写 \(e_i={\bf1}_{E_{\mathbf a,i}}\)，\(\psi=\psi_{a_0}\)。取 \(0<\lambda<1\)，按 [TD149](../physical-twins176/ROUTES.md) 定义
\[
 v_0'=1,\qquad v_i'=(1+\lambda t_i{\cal H})^{-1}(e_{i-1}v_{i-1}'),\qquad
 F_i=\log(v_i'+b),\quad 0<b<1 .                                        \tag{DE29}
\]
这里 \(v_i'\) 是场函数。对每条路线有 \(0\le v_i'\le1\)。用 \(\psi^2/(v_i'+b)\) 作测试，按 TD135 及 DE28 求和，
\[
 \sum_{\mathbf a} E{e_{i-1}v_{i-1}'\psi^2\over v_i'+b}
       +\tfrac12\lambda t_i\sum_{\mathbf a}E\psi^2 |D F_i|^2\le C_* .      \tag{DE30}
\]
每个时刻的源指示平方积分求和也至多 \(C_*\)。把 \(G_{\mathbf a}\) 记为好路且该号路线发生的事件。对每一段，
\[
 \sum_{\mathbf a}E{\bf1}_{G_{\mathbf a}}
          |F_i(x_{n_i})-F_i(x_{n_{i-1}})|^2
            \le C_*/\lambda+o_{\lambda,b}(1).                           \tag{DE31}
\]
此处 \(x_n\) 是实际第 \(n\) 轮的整步端点。

* 若 \(t_i\ge\sqrt m\)，使用 DE17、20 于 \(\int\psi\,dF_i\)。只在好路上把该积分化为端点差，二阶矩用全体路径上端。首项由 DE30。坏边项用 \(|DF_i|\le b^{-1}|Dv_i'|\) 和 DE18，求和至多
\[
 C_* b^{-2}\beta^2
 \left(e^{-c_0\sqrt\beta}/\lambda+1/(\lambda^2 t_i)\right).
\]
在 \(m=m_A\) 上这趋零。对仅假定 \(\beta^2/m\to0\) 的一般 \(m\)，本段分界统一改为 \(t_i\ge\beta\sqrt m\)，下一项用相反范围。该分界同样可用于 \(m_A\)。
* 短段直接把 \(\psi F_i\) 放入 TD36、37 的整批增量估计，不补曲线。两端好路上等于所求差，导数落在 \(\psi\) 的项至多 \(C_* (1+|\log b|)^2 t_i/m=o_b(1)\)，另项用 DE30。

这是先固定 \(b,\lambda\) 再取层限的估计。不可把 \(b\) 先送至零消去坏边项。

### 5　收回原来每一段的时长

为保留参数次序列出最后几步。取 \(R_0=1/(4q\lambda)>1,\ b\le e^{-2qR_0}/2\)。若上一段末点 \(v_{i-1}'+b\ge e^{-2(i-1)R_0}\)，且本段源指示为一，则源值 \(e_{i-1}v_{i-1}'\ge e^{-2(i-1)R_0}/2\)。在好路上用 DE30 排掉本段起点 \(v_i'+b<e^{-(2i-1)R_0}\)，再用 DE31 排掉本段对数变幅大于 \(R_0\)。归纳后末点 \(v_q'\ge e^{-2qR_0}/2\)。因此任意候选路线子集 \(\mathcal A\) 满足
\[
 \sum_{\mathcal A}p_{\mathbf a}(E)
 \le\epsilon_0+C_*q\left(e^{-R_0}+{1\over\lambda R_0^2}\right)
       +o_{\lambda,b}(1)+2e^{2qR_0}\sum_{\mathcal A}E e_qv_q' .          \tag{DE32}
\]
\(E e_qv_q'\) 按自伴性就是将各段时间改为 \(\lambda t_i r_i\)，再按独立指数密度 \(e^{-r_i}dr_i\) 平均的参考联合概率。所有路线用**同一组** \(r_i\)，故每组时间的表总量至多一。任一 \(r_i>1/\lambda\) 的尾在右边只付 \(2q e^{-1/(2\lambda)}\)。先定 \(\epsilon_0\) 和图，再定小的 \(\lambda\) 与 \(b\)，最后舍去足够短的 \(r_i<\alpha/\lambda\)，\(\alpha>0\) 固定足小。因此若任一批路线的真实质量超过预定 \(\epsilon\)，计入列表外漏量后，在某组 \(\alpha t_i\le s_i\le t_i\) 上其列表内参考质量至少为固定 \(\eta>0\)。

此处可完全不用最小行质量。固定其他段，待替换一段的各项可写成 \(\langle f_0,e^{-s_i{\cal H}}g_0\rangle\)，两端非负函数分别不超过该两处号指示。按 DE28 各端的平方范数求和至多 \(C_*\)。令
\(f=e^{-s_i{\cal H}/2}f_0,\ g=e^{-s_i{\cal H}/2}g_0,\ h=\min(f,g)\)。直接在路线直和上作 Cauchy，若当前总量 \(\ge\eta\)，则
\[
 \sum\|h\|^2\ge\eta^2/C_*,\qquad
 \sum\|Dh\|^2\le C_*/s_i .                                              \tag{DE33}
\]
第一式用 \(fg=h\max(f,g)\)，第二式用谱演算。全部换到 \(t_i\) 后，由保正性、再对直和中的 \(h\) 用谱 Jensen，总量至少为
\[
 \sum\langle h,e^{-(t_i-s_i){\cal H}}h\rangle
            \ge(\eta^2/C_*)\exp[-C_*^2/(\alpha\eta^2)]>0 .              \tag{DE34}
\]
固定 \(q\) 次后得到统一下端 \(\eta_*>0\)。取 \(B_{\epsilon,q}\ge1/\eta_*\)，只保留 \(p_{\mathbf a}>B_{\epsilon,q}w_{\mathbf a}\) 的项。若其真实总量超过 \(\epsilon\)，上面所得下端会使总量严格超过一。逐路线逼近上确界即得 DE12，全部参数先后独立于选出的事件。

## 四　作用、端点截断与反向障碍

### 1　保和带来的必要条件

若 DE11 对原号成立，TD147 在 [TD156–166](../physical-twins176/RESONANCE.md)、[TD181–190](../physical-twins176/WINDOWS.md) 中的**路线概率比较**可换成 DE12。涉及 PC61 物理图、TD46 三份测度或 TD165 能量下端处仍分别核查各自前提。具体地，在单份参考扩散的 \((j,k)=(A(U_0),A(U_m))\) 上，若
\[
     {Y(U_m)-Y(U_0)-D_{jk}\over b}\ \xrightarrow{\Pr}\ 0,
 \qquad
 \lim_{s\downarrow0}\limsup\sup_x
    \sum_{j\ne k} w_{jk}(m)
      {\bf1}_{D_{jk}/b\in[x,x+s]}=0,\qquad b>0 ,
\]
则
\[
          \text{DE11 对原号成立}\quad\Longrightarrow\quad
                              1-\Gamma_m\longrightarrow0 .             \tag{DE35}
\]
这里 \(b,D\) 都可随层改变。对固定 \(s>0\)，在每条路线把 \(Y(U_0)\) 和 \(Y(U_m)-D_{jk}\) 分入宽 \(sb/8\) 的小格。每格独立取公平位，要求第一处格为一、第二处格及左右邻格为零。差大于 \(sb/2\) 时命中至少 \(1/16\)，差不超过 \(sb/8\) 时不命中。给定位表后是逐路线的矩形。用 DE12 再平均，真实偏差大于 \(sb/2\) 的概率趋零。另一份同证。真 \(S_+\) 不变，故真实四号满足 \(|D_{jk}+D_{lr}|\le sb\) 除去 \(o(1)\)。再用 DE12 的硬表版，固定参考第二侧 \((l,r)\)，第一侧改号且满足此式的质量至多上式长 \(2s\) 的集中量。先固定 DE12 精度取层限，再送 \(s\downarrow0\)，最后送精度至零。两侧改号概率都趋零，用 DE8 即得。有限格的判别绝不需要估计每个 \(D_{jk}\) 的逐项最小概率。

**任意 \(R_c\)、任意去向数时的截断。** 在 DE12 中取常号。给任意固定 \(q\) 和预定各时刻、任意实 Hilbert 值整场读数 \(f_i\)（可换维度），令 \(Z_*=\sum_{i=0}^q f_i(x_{n_i})\)。可将每项先同除一个预定正尺度。则
\[
 \Pr_T\{\mathcal E,\ \|Z_*\|\ge1\}
       \le\epsilon+C_{\epsilon,q,l}\,
               E_{\rm ref}\,{\bf1}_{\mathcal E}\min(1,\|Z_*\|^2) .       \tag{DE36}
\]
这里 \(\mathcal E\) 可为预先指定的 \(l\) 个**不等**条件的交，每个比较任意两时刻的两个有限读数，包括原号。每个不等条件可各用一张公平位表，要求两端分别为零、一；不等时命中 \(1/4\)，相等时不命中。对线性和用 [TD186](../physical-twins176/WINDOWS.md) 的标准高斯投影模 \(2\pi\) 和固定弧宽。若范数至少一则以固定正概率命中，命中概率始终至多 \(6\min(1,\|Z_*\|^2)\)。投影只需在任意有限维截面上做，一般可分值域取极限时也可直接用 \(1-e^{-\|Z_*\|^2/2}\) 及固定弧阈值的连续近似。每组固定的位、投影和弧把测试写成固定数目的矩形，DE12 的精度先相应缩小。DE36 不允许 \(f_i\) 任意读取其他时刻的号。若 \(D_{jk}=a_k-a_j\)，DE35 的第一步可以只用 DE36，最后的集中量比较仍须注意 DE11。

### 2　真实 Wilson 的带端点事件反向不成立

在每个有限格，\(S_+\) 有无原子的分布。给定其余原边后，一根边的作用依赖一只线性内积。六钉向量非零时分布连续，六钉为零是非恒等解析等式的零测集。令 \(F\) 为总和的分布函数，取 \(\sigma_i\in\{-1,1\}\) 为 \(F(S_+)\) 的第 \(i\) 个二进位的符号。它们在 \(L^2(\mu)\) 正交归一，因而弱趋零。对固定 \(m\ge1\)，\(e^{-m{\cal H}}\) 在有限格上紧（紧流形上的椭圆热算子）。乘任意固定号指示后仍弱趋零。故对每个有限格，令 \(i\to\infty\)，在参考律下
\[
 \begin{split}
 &\Pr_{\rm ref}\{A(U_0)\ne A(U_m),\
             \sigma_i(x_0)=1,\ \sigma_i(x_m)=-1\}\\
 &\hspace{15mm}\longrightarrow
       \tfrac14\Pr_{\rm ref}\{A(U_0)\ne A(U_m)\} .
 \end{split}                                                            \tag{DE37}
\]
展开两个符号指示，按第一侧首末号逐项应用弱收敛与紧性即可。先在**各个有限格**取 \(m=m_A\)，选一位使误差低于 \(1/X\)，再按原层序增长。参考概率至少 \(1/16-1/X\)，真实概率恒零。每条改号路线只需一只矩形，两端分别指定一个颜色。故即使 DE11 成立，仍不可能对 TD147 的全部端点检验给反向一致绝对连续性。这一点没有否定不加端点标记的硬号下端。

### 3　有真实保和条件投影的两个有限模型

以下模型是对**推理所用输入**的反查。它们既不模拟 Wilson 场，也不把辅助核当作物理热传递。两者均取单份状态 \((J,R)\)，联合律 \(M^{-1}B(J,R)\)，其中 \(B\) 对称双随机。\(K\) 给 \(J\) 重抽 \(R\)，\(P\) 给 \(R\) 重抽 \(J\)，作用 \(Y=Y(J)\)，**可见号 \(A=R\)**。单份正生成元 \(H=(1-K)+(1-P)\)，真实两份
\[
               T=(K\otimes K)P_\diamond(K\otimes K),                    \tag{DE38}
\]
中央投影给两只 \(R\) 和 \(Y(J_1)+Y(J_2)\) 后联合重抽 \((J_1,J_2)\)。这是非空的条件重抽机制，中央步不直接动可见号。每次 \(K\) 保持本份作用。若需写成 Gibbs 形式，可取底测度权正比于 \(e^{Y(J)}B(J,R)\)，本模型没有指定 Haar。

两例都满足 \(1-T\) 由 \({\cal H}\) 一致上控。对任一可见函数 \(f(R)\)，令 \(Jf=f(R_1)-f(R_2)\)（左边的 \(J\) 指差算子）。因 \(T\preceq K\otimes K\)，有
\[
       2\langle f,Hf\rangle\le\langle Jf,(1-T)Jf\rangle
                         \le C\langle f,Hf\rangle .                      \tag{DE39}
\]
下端用 \(Pf=f\)，上端用 \(P_\diamond\succeq P\otimes P\) 和三步平方三角。这只核可见子空间。若均值零向量 \(f\) 满足 \(Bf=\lambda f\)，则 \(f(R)\pm f(J)\) 是 \(H\) 的 \(1\mp\lambda\) 方向。故可见自相关除以方差为
\[
 c_\lambda(t)=\tfrac12(1+\lambda)e^{-(1-\lambda)t}
                   +\tfrac12(1-\lambda)e^{-(1+\lambda)t}.               \tag{DE40}
\]
取 \(M\to\infty,\ \delta\downarrow0,\ \delta=O(1/M)\)。两例 \(p_A(1)=O(\delta)\)，可把时标取得任意长。

**去向稠密，DE35 的预测和不集中条件同时成立。** 取 \(B=(1-\delta)I+\delta\Pi\)，\(\Pi\) 为均匀投影，\(Y(J)=J,\ J\in\{1,\dots,M\}\)。单份可见转移为 \(c_{1-\delta}(t)I+(1-c_{1-\delta}(t))\Pi\)，故 \(m_A\delta\to\log(4/3)\)。取 \(b=1,\ D_{jk}=k-j\)，首末任一 \(R\ne J\) 的概率至多 \(2\delta\)。每一非零差值的转移质量至多 \(1/M\)，DE35 两个前提满足，DE11 失败。

看真核在两只 \(J\) 固定和 \(d\) 上的转移矩阵 \(Q_d\)，共有 \(n_d\) 个有序位置。每轮第一步重抽两只 \(R\)，故对隐藏位置确为同一 \(Q_d\) 迭代。由 \((j,l)\) 去 \((k,d-k)\)，\(k\ne j\)，可先抽到 \(R=(k,l)\)，概率 \(a b'\)，其中 \(a=1-\delta+\delta/M,\ b'=\delta/M\)。给此 \(R,d\) 后有两项权为 \(a b'\)，其余 \(n_d-2\) 项各为 \(b'^2\)。因此对 \(\delta\le1/4\)
\[
 (Q_d)_{jk}\ge a b'\,{a b'\over 2a b'+(n_d-2)b'^2}
              \ge {\delta\over4M},\qquad
             Q_d\ \ge_{\rm entry}\ {n_d\delta\over4M}\Pi_d .            \tag{DE41}
\]
对角用先抽原 \(R=(j,l)\)，保留概率至少 \(a^2/(a^2+(n_d-1)b'^2)\)。\(\Pi_d\) 是层内均匀投影。\(Q_d\) 双随机，扣掉上述均匀部分、归一后仍双随机。故 \(n_d\ge M/2\) 的各层在 \(m=m_A\) 有
\[
 \Pr\{\text{隐藏有序位置改变}\mid d\}
       \ge [1-(1-\delta/8)^m]\,(1-1/n_d).
                                                                         \tag{DE42}
\]
这些层合计质量有正下端。两端四只 \(R\) 各自与 \(J\) 失配的总概率至多 \(4\delta\)。因此真实可见号对以固定正量改变，且其两个差之和为零，除去 \(o(1)\)。同号起点仅 \(1/M\)，DE8 给 \(\liminf(1-\Gamma_{m_A})>0\)。参考独立两份在第一侧改号且两个差之和为零时质量至多 \(1/M\)。这同时反驳仅靠 DE38、39 和精确保和就删除 DE11 的猜想。

**每行两项足够，但硬号反向仍可失败。** 取 \(M\) 偶数，号为 \((g,i)\)，\(1\le g\le M/2,\ i=0,1\)。\(\Pi_2\) 为每组内均匀投影，令
\[
 B=(1-\delta^2)[(1-\delta)I+\delta\Pi_2]+\delta^2\Pi,\qquad
                          Y(g,i)=g i .                                  \tag{DE43}
\]
所有转移权严格正。组内零均值、组间零均值两块的本征值分别为 \((1-\delta^2)(1-\delta),1-\delta^2\)，可见回返概率为
\(1/M+\tfrac12 c_{(1-\delta^2)(1-\delta)}(t)+(\tfrac12-1/M)c_{1-\delta^2}(t)\)。
故 \(m_A\delta\to\log 2\)，首末跨组概率至多 \(1-c_{1-\delta^2}(m_A)=o(1)\)，DE11 成立。

在实际各批端点 \(\Pr\{g(J)\ne g(R)\}\le\delta^2\)，全程两份取并至多 \(2(3m_A+1)\delta^2=o(1)\)。无此例外时组别全程不变，因为每个投影至少留 \(R,J\) 之一不动。初始两组不同的概率 \(1-2/M\)，此时两个隐藏位的作用和有 \(0,g_1,g_2,g_1+g_2\) 四个不同值，保和使隐藏位也不能变。两端 \(R\ne J\) 的总误差 \(O(\delta)\)，故实际改号概率趋零，\(\Gamma_{m_A}\to1\)。这给出硬号反向在这组抽象输入下的反例。模型未具备 [DK28](../physical-dirac170/STEP.md) 对**全部单份函数**的比较、PF19 或 [TD9](../physical-twins176/LOCAL.md) 的微分下端，故不作原史反例。

### 4　即使每个单份函数的一步比较都成立

先补充稠密例。设 \(f=g(J)+h\) 已去均值，\(g=Kf\)。则
\[
 \langle Jf,(1-T)Jf\rangle
     =2\|h\|^2+\langle Jg,(1-T)Jg\rangle,\quad
 \langle f,Hf\rangle\le3\|h\|^2+4\delta\|g\|^2 .                         \tag{DE44}
\]
后一式用 \(\|(1-P)g\|^2=(1-(1-\delta)^2)\|g\|^2\)。在 \(n_d\ge M/4\) 的层上 \(Jg\) 层内均值为零，DE41 给其损失至少为层内平方量乘 \(\delta/16\)。对第二只 \(J\) 在 \([\lceil M/4\rceil,\lfloor3M/4\rfloor]\) 时，任一第一只 \(J\) 都在这批层上。故层内平方量合计至少 \(c\|g\|^2\)。稠密例的 DE39 因而可换成所有单份函数的常数双侧比较。

**第三个模型还保留中央单对的全函数比较，且能精确分开两个时标。** 这次令 \(M=2N,\ 0<\delta\le1/4,\ \delta=O(1/M)\)。单份取独立两组变量。
\[
 \begin{array}{ll}
 R\in\{0,1,2,3\},&
   w=( (1-\delta)/2,\ \delta/2,\ \delta/2,\ (1-\delta)/2),\\
 J=R+b,& b\in\{0,1\}\ \text{独立公平},\\
 g,h\in\{1,\ldots,N\},&
  \Pr(g=i,h=j)=B_g(i,j)/N,\quad B_g=(1-\delta^2)I+\delta^2\Pi_N .
 \end{array}                                                            \tag{DE45}
\]
单份 \(Y=J,\ A=(g,{\bf1}_{R\ge2})\) 均匀分成 \(M\) 号。\(K\) 给 \(J,h\) 重抽 \(R,g\)，\(P\) 给 \(R,g\) 重抽 \(J,h\)。双份仍 DE38，中央 \(P_\diamond\) 给两份 \(R,g\) 和 \(J_1+J_2\) 后重抽其余变量，等价于在两公平位上给位和重抽，同时各自独立按 \(g\) 重抽 \(h\)。

对任意 \(f\)，取 \(\Delta=E[f\mid R,g,b=1]-E[f\mid R,g,b=0]\)，
\(V=E\operatorname{Var}(f\mid R,g,b)\)。条件于位和为 1 的两个等权选择，给
\[
 \begin{split}
 \|(1-P)f\|^2 &= V+\tfrac14 E\Delta^2,\\
 \|(1-P_\diamond)Jf\|^2
     &=2V+\tfrac18 E(\Delta+\Delta')^2\\
     &=2V+\tfrac14(E\Delta^2+(E\Delta)^2)
       \ \in\ [\,\|(1-P)f\|^2,\ 2\|(1-P)f\|^2\,].
 \end{split}                                                            \tag{DE46}
\]
\(\Delta'\) 是独立同律的一份。加号来自反对称读数在第二份上反向走位。真实一步损失正好是
\(2\|(1-K)f\|^2+\|(1-P_\diamond)J(Kf)\|^2\)，再用
\(\|(1-P)f\|^2\le2\|(1-P)Kf\|^2+2\|(1-K)f\|^2\) 即得对全部单份函数的一步双侧比较。

**单份辅助首达。** 在 \(R\) 上先看 \(PKP\)。关于 \(r\mapsto3-r\) 反号的列写成 \((a,b,-b,-a)\)。按 \(J\) 的两个可能值求条件均值，所得二维矩阵和两根为
\[
 \begin{pmatrix}1-\delta/2&\delta/2\\ (1-\delta)/2&\delta/2\end{pmatrix},
 \qquad \lambda_\pm=(1\pm\sqrt{1-\delta})/2 .                             \tag{DE47}
\]
若 \(Pf=f,\ PKP f=\lambda f,\ \lambda>0\)，取 \(z=Kf/\sqrt\lambda\)，则 \(f\pm z\) 是 \(H\) 的 \(1\mp\sqrt\lambda\) 方向。故相关函数为 DE40 的 \(c_{\sqrt\lambda}\)。半区符号 \((1,1,-1,-1)\) 在 \(PKP\) 上的均值根 \(1-\delta/2\)，慢根权
\(\alpha=(1-\delta/2-\lambda_-)/(\lambda_+-\lambda_-)\to1\)。
因此
\[
 1-\sqrt{\lambda_+}\sim\delta/8,\qquad
 p_A(t/\delta)\to(1-e^{-t/8})/2,\qquad
 m_A\delta\to 8\log2,\quad p_A(1)=O(\delta).                             \tag{DE48}
\]
组号 \(g\) 在给定时段 \(v\) 的改号率至多 \(C(1+v)\delta^2\)，由 DE40 取 \(1-\delta^2\) 即得。它不影响 DE48，且 DE11 在 \(m_A\) 每行只留本组两项即成立。

**两份的实际首达。** 若任一端有 \(J=2\)，先按平衡边缘付 \(O(\delta)\)。其余端点 \(J\le1\) 判左，\(J\ge3\) 判右。要由左到右，总和 \(d=J_1+J_2\) 必在 \(3,4,5\) 中。每次中央步第一份至多跨一格。在 \(d=3,4,5\) 时分别必跨第一份的 \(r\to r+1\) 中的 \(r=1,1,2\)。中央投影此时两只 \(R\) 必为 \(r,d-r-1\)，同在 \(\{1,2\}\)。反向和交换两份同理。每个确定中央时刻这两只外部均在中间层的概率为 \(\delta^2\)，因为在真正的平衡双场上读。组号改动也只付 \(O((n+1)\delta^2)\)。由 DE8
\[
           1-\Gamma_n\le C(\delta+n\delta^2).                           \tag{DE49}
\]
还可查清固定空间。在 \(K\otimes K\) 像上，给 \(d\)，两只 \(h\) 各按 \(B_g^2\) 走，位置 \(J_1\) 在可行整数区间上只走相邻格或不动。设 \(\pi_i=\Pr(J=i)\)。以未归一 \(\pi_i\pi_{d-i}\) 为权，\(i\to i+1\) 的平衡流量为
\[
              {w_i w_{d-i-1}\over8}\ge\delta^2/32 .                     \tag{DE50}
\]
需先抽两只指定 \(R\)，公平位为 \(0,1\)，再交换，代价 \(1/4\) 乘 \(1/2\)。给 \(d\) 归一后下端仍在。区间至多五点，用每两点差沿至多四条相邻边望远镜再 Cauchy，方差至多四倍无权边差平方和。故非单点的谱隙至少 \(\delta^2/128\)。每一份 \(h\) 核的非平凡根均为 \((1-\delta^2)^2\)，位置核与组核是张量积。\(T\) 在 \(K\otimes K\) 像外为零，各层只有常数固定，反对称函数在每层均值零，故
\[
        \Gamma_n\le (1-\delta^2/128)^n,\qquad
        \min\{n:\Gamma_n\le1/2\}\asymp \delta^{-2}\asymp m_A^2 .         \tag{DE51}
\]
于是 DE46、DE11 和没有反对称固定方向合用，仍不能推出 \(m_A\) 次已有固定下降。这个反查保留了两份原样配对、非平凡中央投影及辅助时长的定义。它只有一对离散活动变量，不具 Wilson 十九边几何或 TD9 的切向速度比较。

## 五　真实中央色的作用层电阻与离带概率平方

这是另一条直接适用于 (29) 的上端。没有 DE11、\(c\)、改号差值不集中或低谱假设。等间距中心、任意多完全相等的改号差值都容许。两个重要特征是同一个伙伴保留全程，以及每次中央投影恰给各对的和。下文 \(V=L^4\)，用 \(p(y)\) 表示单份原 \(Y\) 的 Lebesgue 密度，由 DE37 的单边条件律可得。

### 1　任意硬号读数的静态变分上端

给单份或双份的任意 Hilbert 值读数 \(W(x)\)。选可测向量 \(F_s(y)\)，在每个固定总作用值 \(s\) 上关于第一份作用 \(y\) 局部绝对连续。取
\[
 \begin{split}
 \Phi(x)&=F_{S_+}(Y(U)),\qquad w_s(y)=p(y)p(s-y),\\
 a_s(y)&=w_s(y)E_\mu\left[\sum_{e\in C}t_e^2
                  \,\middle|\,Y(U)=y,\ Y(Z)=s-y\right] ,
 \quad t_e=z_e+z'_e,\quad z_e=\beta(r_e-s_e\cdot U_e).
 \end{split}                                                            \tag{DE52}
\]
\(s_e\) 是第一份六钉合向量，\(r_e=|s_e|\)，撇号来自另一份。本节的 \(z_e\) 是非负剩余作用，与 DE17 前的六面半迹和分开记。零密度处 \(a_s=0\)。只要右边有限，任意整数 \(n\ge1\) 均有
\[
 \boxed{\quad \langle W,(1-T^n)W\rangle
 \le 2 E_\mu\|W-\Phi\|^2
        +2n\iint a_s(y)\,|\partial_y F_s(y)|^2\,dy\,ds .\quad}           \tag{DE53}
\]
特别取 \(W=(b_{jl})_{j<l}/\sqrt{\binom M2}\)，左侧**正是** \(1-\Gamma_n\)。此时 \(|W|\le C\)，投影到该球中不会增加右侧。第一项可用平衡条件均值及条件方差作正交分解。这里能任意逐层拟合，有序端点对调时符号相反。取一份读数 \(W=e_{B(A(U))}\)，各 \(e_i\) 为正交单位向量，则左侧为真首末的 \(B\) 改号率。

**证明。** 两端的 \(K\otimes K\) 都固定 \(\Phi\)。故一步能量恰为给中央色外部及每对 \(t_e\) 后的条件方差之平均。给这些量，\(y\) 为外部固定项加 \(\sum_e z_e\)，各对独立。写 \(a=\beta r_e,\ a'=\beta r'_e,\ t=t_e\)，非退化对的 \(z_e\) 条件密度正比于
\[
   \sqrt{z(2a-z)(t-z)(2a'-t+z)},\qquad
        \max(0,t-2a')<z<\min(2a,t).                                    \tag{DE54}
\]
两边的指数因子相乘等于常数 \(e^{-t}\)，密度对数凹，区间长不超过 \(t\)。退化对无此变量的方差费用。

任取长不超过 \(t\) 的区间上的单峰概率密度 \(q\)，众数 \(z_*\)。用 \(f(z_*)\) 作参照。在 \(z<z_*\) 侧由 Cauchy 和 \(q(z)\le q(u)\) 得
\[
  q(z)|f(z)-f(z_*)|^2
   \le t\int_z^{z_*}q(u)|f'(u)|^2\,du,\qquad
                  \operatorname{Var}_q f\le t^2 E_q |f'|^2 .            \tag{DE55}
\]
后一式将两侧各积分后相加。对条件乘积律逐坐标用方差张量化即可。这一步也可依次揭示每个 \(z_e\) 取条件期望增量，再用 Jensen。最后用 \(0\le1-T^n\le1\) 和 \(1-T^n\le n(1-T)\) 的谱序得 DE53。

若 \(|F|\le1\)，右端第二项另可换成
\[
  C n V\iint w_s(y)|\partial_y F_s(y)|^2\,dy\,ds
                          + C n e^{-c_* V/\beta^4}.                     \tag{DE56}
\]
[TD173–175](../physical-twins176/MAX.md) 给任一定批 \(\sum_e t_e^2>C V\) 的概率至多 \(Ce^{-c_* V/\beta^4}\)。所弃事件是**条件域可读**的，直接用方差上端一，不付导数费用。也可保留 DE53 原权，不付指数尾。

### 2　相邻作用带与反射的伙伴作用带

令 \(B\) 是硬号的任意合并，给第 \(i\) 类指定中心 \(a_i\)，递增，\(h_i=a_{i+1}-a_i\ge d>0\)。令
\[
 {\cal C}=\bigcup_i[a_i-r,a_i+r],\qquad 0\le r\le d/16,\qquad
 \epsilon=\Pr_\rho\{|Y-a_{B(A)}|>r\},\qquad
 \eta=\Pr_\rho\{Y\notin{\cal C}\}\le\epsilon .                           \tag{DE57}
\]
对任意非负静态权 \(u_s(y)\)，在各间隙取串联电阻
\[
   {\cal R}_i(s;u)=\int_{a_i+r}^{a_{i+1}-r}{dy\over u_s(y)},\qquad
   {\cal I}(u)=\int ds\,\sum_i {1\over{\cal R}_i(s;u)} .                 \tag{DE58}
\]
约定 \(1/0=\infty,\ 1/\infty=0\)。下面两个上端可取最小。记 \(\Delta_T B\) 为第一份首末不同类。
\[
 \begin{split}
 \Pr_T(\Delta_T B)
   &\le 4\epsilon+4n{\cal I}(a),\\
 \Pr_T(\Delta_T B)&\le 4\epsilon+C n V{\cal I}(w)+C n e^{-c_* V/\beta^4}
      \quad\text{（另一个上端）},\\
 {\cal I}(w)&\le 4\eta^2/d^2,\qquad
 {\cal I}(a)\le {16\eta\over d^2}\,
             E_\rho\!\left[{\bf1}_{Y\notin{\cal C}}\sum_{e\in C}z_e^2\right].
 \end{split}                                                            \tag{DE59}
\]
第二行是对同一个概率的独立上端。若 \(B\) 为原号，DE8 给
\[
 \boxed{\quad 1-\Gamma_n\le C\left(\epsilon+
                 {nV\over d^2}\eta^2+n e^{-c_* V/\beta^4}\right).\quad}  \tag{DE60}
\]
具体地，每行的损失为 \(q_s(a)-\pi_s(a,a)+\pi_s(a,\tau a)\)，至多该行改动质量的两倍，再对两份取并。也可用 DE59 第一行，完全没有时长上端。离带和错带只在两个端点付一次。若 \(\eta>0\)，由 TD175 及 \(\sum z_e^2\le C V\beta^2\) 可在末项期望取 \(C V \min(\beta^2\eta,\eta+\beta^2 e^{-c_*V/\beta^4})\)。

**证明。** 让 \(F_s=e_i\) 于第 \(i\) 带，最左、最右向外常延。相邻两带之间沿线段以速度正比于 \(\min(N,1/u_s)\) 走完，取 \(N\to\infty\)。代价至多
\(2/\int_{\rm gap}\min(N,1/u_s)\)，因为 \(u_s\min(N,1/u_s)^2\le\min(N,1/u_s)\) 且 \(|e_{i+1}-e_i|^2=2\)。在每个有限格仅对有界总作用范围积分即可。分母的倒数由 Cauchy 控制在
\((\int_{\rm gap}u_s+|{\rm gap}|/N)/|{\rm gap}|^2\)，可支配送限。极限代价也由加权 Cauchy 得到匹配下端。对 DE53、56 分别作此选择，端点拟合平方至多 \(2\epsilon\)。

关键在于每个区间 \(I_i=[a_i,a_{i+1}]\) 中可保留
\[
 E_{s,i}=I_i\setminus({\cal C}\cup(s-{\cal C})),\qquad
 |E_{s,i}|\ge h_i-2r(h_i/d+3)\ge h_i/2 .                                \tag{DE61}
\]
本份两端共删 \(2r\)，伙伴反射中心仍以 \(d\) 分隔，至多 \(h_i/d+2\) 个窄带会相交。只在 \(E_{s,i}\) 上匀速插值也行。因此 \({\cal R}_i^{-1}\le 4 h_i^{-2}\int_{E_{s,i}}u_s\)。对 \(w_s\) 求和后变量换成 \(y,s-y\)，平衡两份独立，余下的正是**同时离带**的质量上端 \(\eta^2\)。对 \(a_s\) 再用 \(t_e^2\le2(z_e^2+z_e'^2)\)，得 DE59。若只给各时刻的总和边缘、或每轮重新配对，就不能把同一 \(F_s\) 沿 \(T^n\) 使用。

### 3　交区合读与两个不同的必要下端

DE6 中可将 \(d(j,k)\) 扩充为
\(\max(d(j,k),{\bf1}_{B(j)\ne B(k)})\)。当 \(0<\delta<1\) 时，DE7 的原误差再加两倍 DE59 的改号上端即可。允许用固定多个不同的 \(B\) 或各自不同的一维分隔，分别累加误差。即使 DE4 只在 \(n=O(v_0)\) 可用，DE53–61 仍直接在 \(n=m_A\) 可用。仅用作用类时可以删去交区距离。

为分清一个离带因子与两个的差异，在单份辅助扩散上作不依赖 \(s\) 的普通线性插值。在 \(Y\le A_0 V\) 上，\(|DY|^2\le C Y\le C A_0 V\)，由每根六面平方三角与 \(|\operatorname{Im}P|^2\le2(1-\operatorname{Re}P)\)。将变量换成 \(\min(Y,A_0V)\)，高端按 [SH34 在 TD178 的用法](../physical-twins176/MAX.md) 仅在端点付 \(Ce^{-c_*V}\)。单份谱序给
\[
  \Pr_{\rm ref}(\Delta B)
      \le C\{\epsilon+e^{-c_*V}+m V\eta/d^2\}.                           \tag{DE62}
\]
所以 \(B=A,\ \epsilon=o(1)\) 时，单份首达只由这一步给 \(m_AV\eta/d^2\gtrsim1\)。若还要求真核在 \(m_A\) 次已有固定下降，DE60 给更强的
\[
                         m_AV\eta^2/d^2\gtrsim1 .                       \tag{DE63}
\]
这里用 [RT83–95](../physical-return171/SMOOTH.md) 的同史 \(m_A\le \exp(C\sqrt\beta L^3)\) 消去 DE60 的尾。该上端若不引用，仍可直接用 DE59 的 \({\cal I}(a)\) 版本。没有证明原号有窄带中心，也没有证明 DE63 足以保证下降。DE45–51 的有限例显示，单份稀有中间层与双份同时进入的两个时标确可分开。


## 六　连续三球反查，两个时标都能给出匹配的上下端

这里把 DE59 多出来的一个离带因子与逐层截断分别检验。模型没有额外的慢组号，全部硬号都沿同一实作用轴排列。它保留中央单对的倾斜 \(S^3\) 条件律、同一两份、所有单份函数的 DK28 型比较、DE11 和无反对称固定方向。结果为
\[
 \boxed{\qquad m_A\asymp D^2/\delta,\quad
       1-\Gamma_{m_A}=O(\delta),\quad
       \min\{n:\Gamma_n\le1/2\}\asymp D^3/\delta^2 .\qquad}              \tag{DE64}
\]
这里的 \(D\) 是相邻中心间距。本节 \(H\) 是两条件投影的损失之和，外部离散，不是格上微分算子。DE64 反查从上述输入倒推硬号固定下降，不能转写成 Wilson 反例。

### 1　单份和真实保和投影

取 \(4\mid M\to\infty,\ a\to\infty,\ D=2J+1\ge64a,\ 0<\delta\le1/M\)。在 \(0,\dots,MD-1\) 中设中心 \(r_k=J+kD,\ 0\le k<M\)。外部 \(R\) 与球面变量 \(U\) 独立，取
\[
 \begin{split}
 &\Pr(R=r_k)=(1-\delta)/M,\qquad
   \Pr(R=r_k+j)={\delta\over M(D-1)},\quad 0<|j|\le J,\\
 &d\Pr(U)\propto e^{a u_0}\,d{\rm Haar}_{S^3},\qquad
   b=a(1-u_0),\quad q_a(b)=c_a e^{-b}\sqrt{b(2a-b)}\,{\bf1}_{0<b<2a},\\
 &Y=R+b,\qquad A=k\quad\text{当}\quad |R-r_k|\le J .
 \end{split}                                                            \tag{DE65}
\]
\(K\) 给本份 \(Y\) 重抽，\(P\) 给本份 \(R\) 重抽，\(H=2-K-P\)。DE38 的 \(P_\diamond\) 给两只 \(R\) 和 \(b+b'\) 后重抽球面变量。DE54 原样成立。由 [DK29–31](../physical-dirac170/STEP.md) 对此处固定 \(a\ge4\) 直接得到 DE46 的常数双侧版，外部只须两份独立同律。DE46 后的平方三角也原样成立。

若 \(Tf=f\)，则 \(f\) 同时在 \(K\otimes K\) 与 \(P_\diamond\) 的像内。给 \(S_+=s\)，第一份 \(y\) 的可能区间为 \((0,MD-1+2a)\cap(s-MD+1-2a,s)\)。它被开区间
\((r,r+2a)\cap(s-p-2a,s-p)\) 覆盖，其中 \(r,p\) 取两只外部的整数值。各非空开区间上密度正，\(f\) 在其上几乎处处常数。覆盖的并连通，故各常数相同。每层只有常数固定，无法用永久不动的反对称方向解释 DE64。

### 2　单份时标

令 \(G(y)\) 在各 \([r_k,r_k+2a]\) 上等于 \(k\)，间隙线性，两端向外常延。它被 \(K\) 固定，斜率上端 \(2/D\)。外部为中心时给 \(R\) 的方差为零，其余时由 \(E b^2\le C\) 得
\[
 E|A-G(Y)|^2\le C\delta,\qquad
 \langle G,HG\rangle\le C\delta/D^2,\qquad
 E_{\rm ref}|A_t-A_0|^2\le C(\delta+t\delta/D^2).                        \tag{DE66}
\]
第一式用偏离中心也只差至多一个号，第三式用单份谱序。这给 \(m_A\gtrsim D^2/\delta,\ p_A(1)=O(1/M)\)。

反向，若 \(F=PF\)，写 \(w_r=\Pr(R=r)\)。在 \(y\in[r+5/4,r+7/4]\) 上，来自 \(r,r+1\) 的两个密度贡献都至少 \(c\delta/(MD)\)，因为 \(q_a\) 在 \([1/4,7/4]\) 一致有正下端。对给 \(y\) 的同一最优均值用平方三角，这些区间两两不交，得到
\[
 \|(1-K)F\|^2\ge {c\delta\over MD}
                 \sum_{r=0}^{MD-2}|F(r+1)-F(r)|^2 .                     \tag{DE67}
\]
把每四个连续号合成一块，取块条件均值投影 \(\Pi\)。每块质量 \(4/M\)，至多 \(4D\) 个位置。块内任两值差平方至多 \(4D\) 倍块内相邻差平方和。由 DE67 先对 \(F=Pf\) 使用，再加 \(\|(1-P)f\|^2\) 并用平方三角，得
\[
 \|(1-\Pi)f\|^2\le C(D^2/\delta)\langle f,Hf\rangle,\qquad
 \langle h,e^{-tH}h\rangle\le \tfrac12+C\sqrt{D^2/(\delta t)},
            \quad h=e_A .                                              \tag{DE68}
\]
后一式取 \(f=e^{-tH}h\)，用 \(\|\Pi h\|=1/2,\ \|f\|\le1,\ \langle f,Hf\rangle\le C/t\)。这给 \(m_A\lesssim D^2/\delta\)。DE66 还给首达表的 DE11，只需保留 \(|k-j|\le B\) 并送 \(B\to\infty\)。

### 3　总作用截断多省一个 \(D\)

按 DE57 取中心 \(r_k+a\)，带半宽 \(2a\)，则 \(\epsilon,\eta\le\delta\)，且离带必有 \(R\) 偏离中心。由独立性 \(E b^2{\bf1}_{\rm 离带}\le C\delta\)。DE59 直接给
\[
                      1-\Gamma_n\le C(\delta+n\delta^2/D^2).            \tag{DE69}
\]
在 \(n=m_A\) 处足够，但还未找到降半所需的下端。

固定 \(B>1\)，只在 \(s\in 2J+D\mathbb Z+[0,B]\) 上用 DE61 的插值，其余层令 \(F_s=0\)。两只外部均为中心且 \(b+b'\le B\) 时必在保留层，静态错配至多 \(C(\delta+e^{-B/2})\)。在导数非零处需两只外部均偏离中心。这时两个偏移模 \(D\) 独立且在非零余类上均匀。给 \(b,b'\) 及第一个偏移，第二个偏移满足层限制的概率至多 \((B+2)/(D-1)\)。对 \(t^2=(b+b')^2\) 积分，DE53 于是给
\[
          1-\Gamma_n\le C\{\delta+e^{-B/2}
                         +n(B+2)\delta^2/D^3\}.                         \tag{DE70}
\]
先取大常数 \(B\)，再取小常数倍的 \(D^3/\delta^2\)，得到降半时刻下端。

### 4　用同一只中央条件均值跨一步

为证匹配上端，令 \(v=e_{(A,A')},\ f=T^n v,\ n\ge1\)。则 \(f=F(y,y')\)，\(\|f\|\le1\)，逐点 \(|f|\le1\)，且 \(\langle f,(1-T)f\rangle\le C/n\)。写
\[
 E_{r,p}=E_{b,b'}\left|F(r+b,p+b')-
         E[F(r+b,p+b')\mid b+b']\right|^2,\qquad
 \sum_{r,p} w_r w_p E_{r,p}=\langle f,(1-T)f\rangle .                    \tag{DE71}
\]
在 \(b,b'\le B\)，取 \(a>B+1\)，有 \(q_a(x)\le C q_a(x+1)\) 对 \(0<x\le B\) 成立。故
\[
 E_{b,b'}{\bf1}_{b,b'\le B}
   |F(r+b,p+1+b')-F(r+1+b,p+b')|^2\le C E_{r,p}.                       \tag{DE72}
\]
两项分别在第二只和第一只变量上加一。相减前扣除同一 \((r,p)\) 下、给 \(b+b'+1\) 的条件均值，再分别换元即得。这一步既没有除以给定层的小概率，也没有用不同伙伴。

固定整数 \(j>0\)，从 \((r_k,r_l)\) 走到 \((r_{k+j},r_{l-j})\)，只计下标有效的 \(k,l\)。DE72 依次用
\((r,p)=(r_k+i,r_l-i-1),\ 0\le i<jD\)。每条路径长 \(jD\)，给 \(r,p\) 时重数至多 \(j\)，因 \(i\bmod D\) 已定。记 \(F_{kl}=F(r_k+b,r_l+b')\)，由望远镜、Cauchy 及 \(w_r\ge\delta/(MD)\)，有
\[
 {1\over M^2}\sum_{k,l\ {\rm 有效}}
 E{\bf1}_{b,b'\le B}|F_{kl}-F_{k+j,l-j}|^2
       \le C j^2{D^3\over\delta^2}\langle f,(1-T)f\rangle .             \tag{DE73}
\]
固定 \(J_0\) 并限制 \(k+J_0\le M,\ l\ge J_0-1\)。在 \(\langle v,f\rangle\) 中舍去其余端点、偏离中心和 \(\max(b,b')>B\) 任一发生的情形。将 \(F_{kl}\) 换成 \(J_0\) 个平移 \(0\le j<J_0\) 的平均，按 DE73 控制误差。换下标后每个新位置至多配到 \(J_0\) 个不同的 \(e_{(k,l)}\)，正交故平均向量范数至多 \(1/\sqrt{J_0}\)。于是
\[
 \Gamma_n\le {M\over M-1}\langle v,T^n v\rangle
 \le {M\over M-1}\left[
 J_0^{-1/2}+C\left(\delta+e^{-B/2}+{J_0\over M}
                    +J_0\sqrt{D^3/(\delta^2 n)}\right)\right].          \tag{DE74}
\]
第一个不等式直接丢弃 DE8 的负票并补入同号对角。取 \(J_0=16\)，再取 \(B\) 大、\(n\) 为 \(D^3/\delta^2\) 的充分大常数倍，得 DE64。这里 \(B,J_0\) 只用于证明，核没有任何端点筛选。

因此连中央单对的精确球面倾斜律也未堵住反向缺口。例中保留 \(K\) 给作用的重抽，却没有原角向七批的邻接约束、PF19 或 TD9。连续作用轴上的降半时长多出一个间距因子，来自同一总作用层中可用的中间位置比例。单份首达和双份无反对称固定方向都看不到这个比例。


## 七　原号仍看不见的时间边涨落

回到真实 Wilson 场，\(V=L^4\)。下面检查 DE57 的精度限制，并量化 DE7 按总作用分箱的损失。只用原平衡场。

### 1　知道总作用和两只硬号也有余量

每份选同一批 \(\mathcal B\) 的时间边，空间三个起点坐标均取偶数，时间起点任取。这 \(V/8\) 根不共面，外部 \(O\) 已含两张硬号空间片。给 \(O\)，本批独立，\(Y\) 由固定项加 DE52 的 \(z_e\) 组成。除去概率 \(Ce^{-c_* V}\) 至少一半根有 \(r_e\ge 3\)。否则这些根每根的六面缺损和至少三，按不共面相加使 \(Y\ge3\beta V/16\)，用 SH34。这里外部事件的上端在原无条件律取。

每个好根的条件密度 \(q_{\beta r_e}\) 在 \([1,3]\) 有统一正下端。各自独立拆出固定小质量 \(\lambda>0\) 的 \({\rm Unif}[1,3]\) 成分。除去另一个 \(Ce^{-c_* V}\) 例外，成功者至少 \(k=\lfloor c_0 V\rfloor\) 根，\(c_0>0\) 充分小。按预定次序取前 \(k\) 根，把每只均匀量写成一加独立公平位再加 \([0,1]\) 均匀量。将所有公平位及一只均匀量留下，其余资料全给出。在这份扩大概率空间上
\[
       Y=\xi+N+u,\qquad N\sim{\rm Bin}(k,1/2),\quad
                    u\sim{\rm Unif}[0,1],                               \tag{DE75}
\]
两者独立且独立于已给资料，\(\xi\) 已知。两份分别作同样的分解。它不改变给 \(O\) 的原条件律，亦不插入 (29)。

给 \(S_+\) 后再揭示两只 \(u\)，两只 \(N,N'\) 的和 \(b\) 已定。除去概率 \(Ce^{-c_* V}\)，\(k/2\le b\le3k/2\)。给此和，第一只 \(N=i\) 的质量 \(p_i\) 满足
\[
 p_i={\binom k i\binom k{b-i}\over\binom{2k}b},\qquad
 {p_{i+1}\over p_i}={(k-i)(b-i)\over(i+1)(k-b+i+1)},\qquad
 {\rm Var}(N\mid b)={b(2k-b)\over4(2k-1)} .                            \tag{DE76}
\]
方差可按无放回抽取的两个指示量计算。关于 \(b/2\) 对称且单峰，峰值 \(\asymp1/\sqrt k\)。下端用方差与 Chebyshev。上端用中心左右 \(\sqrt k\) 点的相邻比。一般在任一固定 \(C\sqrt k\) 距离内，各向外比至少 \(1-C'/\sqrt k\)，故该段每点均有 \(c_C/\sqrt k\) 下端。

于是给任意可测 \(g=g(S_+,O,O')\) 及 \(r\ge0\)，均有
\[
 \Pr_\mu\{|Y(U)-g|\le r\}\le C(1+r)/\sqrt V+Ce^{-c_*V},\qquad
 \limsup\sup_g\Pr_\mu\{|Y(U)-g|\le B\sqrt V\}<1
                    \quad (B<\infty\ \text{固定}).                     \tag{DE77}
\]
第二式取足够宽的固定倍中心段，在任意待测区间之外仍有 \(\sqrt k\) 个点可用。故 DE57 若 \(\epsilon\to0\)，必有 \(r/\sqrt V\to\infty\)。这个限制即使允许用伙伴的全部外部和精确总作用来选中心也成立。对单独的号不作一致的稀有条件断言。

### 2　同时对全部端号截断控制分箱误差

记 \(f_a(s)ds=\mu(A^{(2)}=a,S_+\in ds)\)，下文用 \(a\) 作有序号对。将实轴分成宽 \(h\) 的区间，\(\bar f_a\) 为各箱内的平均。DE75 给每个成功成分一份平移过的二项阶梯密度，总变差作为函数至多两倍峰值 \(O(1/\sqrt V)\)。只需第一份成功，把第二份整体并入平移即可。平移 \(t\) 的 \(L^1\) 损失至多 \(|t|\) 乘这个变差，故
\[
                  \sum_a \|f_a-\bar f_a\|_1
                     \le C h/\sqrt V+Ce^{-c_*V}.                        \tag{DE78}
\]
号读数在外部已给出。这里对全部号同时控制，没有逐号乘 \(M^2\)。

更强地，在 DE7 固定距离与 \(\delta\)，把右边除距离误差外按 \(D_s\) 逐层取最好值。**当 \(h=o(\sqrt{V/\ell})\)，只用每箱一张截断表、按箱内总质量重算 DE7，最好值的变化为 \(o(1)\)**。无邻域度数条件。为证，写每层待优化量为
\[
  F_D(z)=\sum_{a\in B_D}{z_a^2\over Np_a\sum_{b\in N_D(a)}z_b}
                              -C_1\sum_{a\notin D}z_a .                 \tag{DE79}
\]
\(D\) 取任意交换对称子集，\(C_1\) 取 DE7 截断误差的固定常数。按齐次性，精确值为 \(\int \max_D F_D(f(s))ds\)，分箱值只须换成 \(\bar f\)，箱内最大者自动可取同一张表。

逐项有两种稳定性。若两向量逐坐标互差至多倍数 \(1+\zeta\)，正项互差至多倍数 \((1+\zeta)^3\)，绝对误差受 \(C\zeta\) 乘总质量控制（\(0\le\zeta\le1\)）。另有粗 \(L^1\) Lipschitz 常数 \(C M^2\)，因为每项 \(x^2/y\) 在 \(0\le x\le y\) 的两个偏导界为二和一，延至原点仍成立。两条界对取最大也成立。

在 DE75 阶梯密度中把 \(|N-k/2|>C_2\sqrt{k\ell}\) 和失败情形的密度记入 \(g_a\)，取 \(C_2\) 固定充分大。合计 \(L^1\) 质量 \(O(M^{-10})\)。从任一其余阶梯出发移动至同箱任一点，相邻二项质量比 \((k-i)/(i+1)\) 给出总倍率上端
\(\exp(C(h+1)\sqrt{\ell/V})=1+\zeta,\ \zeta=o(1)\)。即使落到刚被截掉的邻阶，也用对方**全**密度支付。对平移分布平均后有
\[
 f_a\le(1+\zeta)\bar f_a+g_a,\qquad
 \bar f_a\le(1+\zeta)f_a+\bar g_a .
\]
将左、右两向量分别截到对方原值的 \(1+\zeta\) 倍，损失按粗界积分为 \(O(M^{-8})\)。剩下两向量互差至多该倍数，按第一条界积分即得。若邻域度数一致有界，粗界本身为常数，DE78 已允许 \(h=o(\sqrt V)\)。这只保证静态下端中按总作用的分箱，未对带两端号的未知真实转移表作任何平滑假设。


## 八　物理对照和独立复算

沿[三种物理反查与紫外检验](../physical-twins176/CONTROLS.md)、[自由双片](../physical-noether168/CHECKS.md) 和[热边界](../physical-current174/EARLY.md)。本稿的 \(Y\) 始终是含裸系数的格作用，以下物理厚度另写 \(Y_{\rm th}\)。

* **紧 \(U(1)\) 与自由横模**。圆群共面混合块的绝对值是 \(|\cos\theta_p|\)，在 \(\pi/2\) 为零。整个方向的边同加一角保持所有面，却会改变绕圈量。DE18 的基本三球双负方向证书不能照搬。对去纵向与谐和的 Maxwell 一份或三色独立横模，记 \(n=Y_{\rm th}/a_{\rm lat}\)，\(N=x/a_{\rm lat}\)，\(d=4\sin^2(\pi/N)\)，\(d_j=4\sin^2(\pi j/n)\)。辅助二次根为 \(2d\)，物理单粒子满足 \(Y_{\rm th}E=2n\operatorname{arsinh}\sin(\pi/N)\)，总动量零的反动量对为其两倍。间距 \(n/4\) 的两片对线性零模可见方差比例为 \((2/d)/\sum_{j=0}^{n-1}(1+\cos(\pi j/2))/(d+d_j)\)，记为 \(r\)，中心二次式为 \(r^2\)。方盒先加细，\(2n^2d\to8\pi^2\)，两只物理读数趋 \(2\pi,4\pi\)，均低于 32，取 \(j=0,\pm1\) 得 \(r\le2/3\)。各有限形状先加细再固定 \(Y_{\rm th}\) 令 \(x\to\infty\)，前者按横纵比倒数平方、后两者按一次倒数趋零，\(1-r^2=O((Y_{\rm th}/x)^2)\)。固定 \(x\) 先延柱再放宽，\(E=2\pi/x\) 仍消失。三色只改自由重数。
* **共形候选**。两味伴随 Dirac 的形式两圈因子 \(2-40z\) 在 \(1/20\) 为零，不能据此判相。等比热迹有限而激发能随盒长倒数下降，与严格对数凸相容，\(1+3e^{-t/2}\) 直接可验。物质改变单根条件律与局部 Hessian。热边界 \(\mathcal N=4\) 的换轴仍需搬运反周期自旋结构，不能换成周期超迹。
* **三维 Ising 型热临界**。固定临界厚度 \(Z_c=1/T_c\) 后放大其他三轴，\(Z_c/u_n\to0\)。固定裸 \(N_\tau\) 先加细则 \(N_\tau a_{\rm lat}\to0\)。两种次序均不等于此处四轴同比的同史条件。DE53 的一维作用投影不能把热临界慢化识别成四维粒子。
* **紫外**。实正弦、余弦成对平方去均值同时消去低模和 \(k=\pi/2\) 的对角量。后者总动量虽可为零，辅助二次根 \(8\sin^2(k/2)=4\)，物理能量为格距倒数阶。沿 \(\beta=O(\log L)\)，裸 \(1/\beta\gg L^{-2}\)，单边 Haar 的 \(3/\beta\) 也不是点规不变物理态。DE75 的时间边余量属于原平衡测度。整批轮数 \(n\)、补弧参数和辅助扩散时长 \(v\) 都没有改写物理能量窗，亦未补上[原式 (58)](../physical-stride168/INPUT.md)。

### 复算命令

在本目录运行

~~~sh
python3 -IB -Werror check.py --lean
~~~

[check.py](check.py) 仅使用标准库、NumPy 和已有 elan 的 Lean 4.32.0。直接读 Mathlib 缓存，不拉取依赖，不写证明对象。所有矩阵与求积确定性产生。有限格只核局部公式，未启动 Wilson 生产链。

| 范围 | 有限检查 |
|---|---|
| DE2–10 | \(8^4\) 格非交换四元数场的 24,576 张面和 12 次局部成对改动。540 个总作用层截断。漏掉对调扣票的反查值 0.625。 |
| DE13–34 | 729 个径向分位数，90 个不对易投影区间，54 个三分支耦合、36 个阈值、162 次时长替换、54 个带权对数试验。 |
| DE35–51 | 9,747 个精确格比较、18 个圆上热核对照。第三例直接组成 1,024 个双份状态，用完整二次型核 DE46。另按 90 个总和层压缩，\(N=1024\) 时首达 22,577 次，降半 2,805,916 次。 |
| DE52–63 | 14,100 个有理数加权窄带比较，80 个由两个保和单对组成的条件乘积律。 |
| DE64–74 | 在连续密度下按整数间隔逐段求积构造 \(PKP\)，最大矩阵阶数 1,540。三例单份首达换算的 \(m_A\delta/D^2\) 为 0.334907、0.360356、0.311377。36 组球面位移、3,343,968 次中间位置计数。降半的阶由 DE70–74 证明，没有把降半时间从这些求积值外推。 |
| DE75–79 | 16,506 个超几何相邻质量比及其均值、方差和对称性。49,152 个可交换端点截断选择。 |
| 物理对照 | 30 个 Maxwell 形状及紧圆、共形、热临界与高低频双模。 |


[Audit.lean](Audit.lean) 包含 110 个有限实标量与有限和命题，逐条检查公理名单仅含 \(\texttt{propext}\)、\(\texttt{Quot.sound}\)、\(\texttt{Classical.choice}\) 的子集。覆盖留存符号、预解式、弧上正反分解、路线截断、两位条件方差、作用带电阻、三球平移和总作用分箱的代数。没有形式化弱微分闭包、连续解的存在性、Wilson 谱输入或物理极限。

2026-12-17 复算通过。数值等式检查最大缩放残差约 \(1.44\,10^{-10}\)，来自径向分位数导数。Maxwell 有限格到极限的相对差另计，约 \(1.96\,10^{-7}\)。这些检验不代替解析证明，也不说明原史满足 DE11 或 DE57。
