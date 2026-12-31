# 沿横轴错开八分之一周的两套壁，给定两张原片后直接验谱

2026-12-17，EW47–55。沿 [EW31–33](WINDOWS.md) 及 [EW37–46](HOLES.md)。下面把 EW45 的横壁检验改成**不用任何硬号的条件谱**，室重抽检验改成一个不需猜阈值的平方差。二者均在同一个普通原方盒上。

## 1　两个可直接定义的量

取第一根空间轴 \(x\)。把四条 \(x=L/8,3L/8,5L/8,7L/8\) 的横壁各加宽至两侧 \(w\) 格，得 \(W_0\)，并沿 \(x\) 移 \(L/8\) 得 \(W_1\)。各自在时间方向绕满。\(W_0\) 上可同时读出换轴的 \(A,A'\)。两套墙的联合交区须满足 EW29，故 \(k=8\) 即足。也可用 \(w=0\)。取
\[
 T=(U_{-4b},U_{4b}),\quad
 C=(W_0\cup W_1)\cap D,\quad \Lambda=(T,C),\qquad
 R_i=W_i\setminus(E\cup C)\quad(i=0,1).
 \tag{EW47}
\]
集合按原边算，\(E,D\) 见 EW37。\(R_0,R_1\) 在 \(x\) 方向有固定正比例的净距。给 \(\Lambda\) 后，用原律在两个 \(R_i\) 上取条件期望算子的最大非常数奇异值
\[
 \sigma(\Lambda)=\sup
 E_\rho[f(R_0)g(R_1)\mid\Lambda],
 \qquad E_\rho[f\mid\Lambda]=E_\rho[g\mid\Lambda]=0,\quad
 E_\rho[f^2\mid\Lambda]=E_\rho[g^2\mid\Lambda]=1 .
 \tag{EW48}
\]
约束内函数逐条件记录选择，若一方无非常数方向，取零。有限格正密度给有界的条件密度比和紧算子。可数稠密函数族逐点中心化、归一化后取上确界，给出可测版本。可只给两张端片而从 \(\Lambda\) 及 EW47 的差集中同时去掉 \(C\)，下文在 EW38 取空报告即可。不能在已给 \(C\) 时将已知部分再作为非常数方向计入。

在原场读
\[
        Z=\psi_{B^{\rm in}}(V),\qquad
 \mathcal J=\tfrac12\sum_{a} E_\rho (Z-Z^{(a)})^2 .
 \tag{EW49}
\]
\(B^{\rm in}\) 两胞不一致时置 \(Z=0\)。任何未定义的零质量后验也填零。这里不筛号。\(a\) 遍历 \(E,W_0\) 切出的四只室，\(Z^{(a)}\) 保留所有室外边，只对一室按原作用给外场重抽。\(B^{\rm in}\) 保持不变。因 \(E_j\psi_j=q_j\) 且 \(\Pr(B^{\rm in}\ne B)\le K/X\)，
\(E_\rho Z^2\le E_\rho Z\le K/X\)，所以 \(\mathcal J\le K/X\)。

**必要条件。** 若 \(m_A\le C_0 XL^2\ell\)，则对每个 \(0<\eta<1\) 同时有
\[
 \boxed{\qquad
        \frac{X}{\eta}\mathcal J + K\,\rho\{\sigma(\Lambda)>1-\eta\}
                          \ \ge\ c>0 .
 \qquad}\tag{EW50}
\]
常数可依赖 \(C_0\)，与 \(L,X,\eta\) 无关。例如若 \(\mathcal J=o(1/X)\)，则必有某个 \(\eta_X\downarrow0\) 使这份**未按号筛选的原格条件谱**在固定正概率上超过 \(1-\eta_X\)。反之，任何固定 \(\eta>0\) 上该概率为 \(o(1)\)，就要求 \(\mathcal J\gtrsim1/X\)。若同时违背两者，\(m_A/(XL^2\ell)\to\infty\)。EW48 不用 \(A\)，EW49 仍需原来的两片函数。

## 2　回到无条件原场

先把 EW38 的 \(F_{c'}\) 换成
\[
 \{e:E_{Q_j}[\psi_j(V)\mid E=e,C=c']>K_1/X\}.
\]
因为 \(0\le\psi_j\le1\)，EW37 与 EW6 仍给 \(E_{Q_j}\psi_j\le K/X\)，EW42、43 原样使用。因而同时有
\[
 Q_j\{\psi_j(V)\ge c_1,\ E_{Q_j}[\psi_j(V)\mid E,C]\le K_1/X\}
                                                \ge c/X
                      \qquad(j\in S).
 \tag{EW51}
\]
给 \(E\) 后 \(B^{\rm in}\) 已知。令 \(t=E_\rho(Z\mid E,C)\)，\(U=\operatorname{Var}_\rho(Z\mid E,C)\)。对 \(j\in S\) 的 \(B^{\rm in}=j\) 事件用 EW51，再用 \(\sum_{j\in S}\rho(B^{\rm in}=j)\ge c>0\)，得
\[
 U_*={\bf1}_{t\le K_1/X}\, U\le K_1/X,\qquad
                      E_\rho U_*\ge c/X .
 \tag{EW52}
\]
第一式用 \(Z^2\le Z\)，第二式在 EW51 的事件上 \((Z-t)^2\ge c_1^2/4\)。保留这个逐点截断很重要。只给 \(E_\rho U\gtrsim1/X\)，慢谱可以全在概率 \(O(1/X)\) 的条件记录上。

在给 \(E,C\) 的同一条件空间看 \(R_0,R_1\)。由原面分解，给 \(E\) 时室外部分的条件律只通过两张端片 \(T\) 依赖 \(E\)，再给 \(C\) 仍成立。因此两去均值投影之夹角由 EW48 的 \(\sigma(\Lambda)\) 控制。这一步只对墙的算子用两张端片。试量 \(Z\) 可继续依赖 \(E\) 内的 \(B^{\rm in}\)。用 EW36 证明中的投影不等式，
\[
 \begin{split}
 E_\rho[(1-\sigma(\Lambda))U_*]
 &\le \sum_{i=0,1} E_\rho\operatorname{Var}(Z\mid E,C,R_i)\\
 &\le \sum_{i=0,1} E_\rho\operatorname{Var}(Z\mid E,W_i)
 \ \le\ 2\mathcal J .
 \end{split}\tag{EW53}
\]
最后用 EW46 对实值 \(Z\) 的版本。两套室的重抽均方和相同，原因是 \(a^\sharp\) 和 \(B^{\rm in}\) 对空间平移不变，\(\psi_j(V)\) 可取平移不变版本。可直接用有限空间群平均其条件期望证明。于是 EW52 给
\(2\mathcal J\ge\eta[c/X-(K_1/X)\rho\{\sigma>1-\eta\}]\)，即 EW50。这里全程只对给原外场的平衡重抽，未把 \(\mathcal J\) 当作辅助连续时间的更新强度。

## 3　同一条外部记录上的逐层检验

仍假设 EW31 且 \(\mathcal J=o(1/X)\)。上述正概率的条件记录还必须通过 [CY1–6](../physical-cylinder148/README.md) 的原截面试验。保留 \(T,C\) 固定。对未给边的顶点取高度
\[
 h(x)=\min\{n,\ (d_x(x,W_0)-w)_+\},\qquad n=L/8-2w-1 .
 \tag{EW54}
\]
此处 \(d_x(x,W_0)\) 专指第一空间坐标到 \(W_0\) 四张**中心面**的最小整数环距。每条边用两端高度的较小者。\(R_0\) 在第零层，\(R_1\) 在第 \(n\) 层。可在给 \(T\) 后直接积掉 \(E\) 的未给内边。其余每面至多遇相邻两层，跨面低层含最低顶点的两邻边。先按整面切成连续两段，再代入已给边的值。只有一侧依赖未给边时把权留给该层。故在每一层间可按真实 DLR 条件积分插入一次高斯桥。

给 \(\Lambda\)，令 \(\lambda_l(\theta;\Lambda)\) 为第 \(l\) 层间、桥时 \(\theta\) 的真实边缘 \(\nu\) 上
\(-\nu^{-1}\operatorname{div}(\nu\nabla)\) 的首个非常数根。原格协方差为 \(\theta(1-\theta)/\beta\)，根本身不含前乘 \(\beta^{-1}\)。按 CY5 在 \(j=1\) 的结论，
\[
 \boxed{\qquad
 \frac1\beta\sum_{l=1}^n\int_0^1\lambda_l(\theta;\Lambda)\,d\theta
       \le -\log\sigma(\Lambda)^2\le -2\log(1-\eta_X)
       \quad\text{在 }\{\sigma>1-\eta_X\}.
 \qquad}\tag{EW55}
\]
若某层完全断开，端点独立，该记录不在右端事件中。由于 \(n\asymp L\)，在固定正概率的同一批条件记录上，除去 \(o(L)\) 层，其余每层的根积分都是 \(o(\beta/L)\)。例如用门槛 \(\sqrt{\eta_X}\beta/L\) 即可。桥时只在这份条件边缘内使用，不作物理热长或辅助扩散时长解释。这给 EW50 的横壁项一个原作用上的后续否证方向，未取得该条件根的相反下界。
