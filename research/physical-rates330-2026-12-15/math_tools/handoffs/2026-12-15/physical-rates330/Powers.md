# 固定层上每一份按压强指数归一后的极限

2026-12-31。只用 [Finite](Finite.md) 的普通实表正支至该页第 4 节。保留未扣平台的 \(F(t,s)\)、\(J,M,\mu\)，先固定整张表才送 \(s\to\infty\)。本页不预用 [Shift](Shift.md)。所有常数及起效长度允许依赖这张表，逐阶结论还可依赖该阶。

## 1　结论

对每个固定正整数 \(k\) 定义
\[
       U_k(s)=\frac{e^{k\mu s}}{k!}\sum_{i\le J}(-d_i(s))^k .
\]
则有有限极限
\[
 \boxed{\quad U_k(s)\longrightarrow u_k\ge0,\qquad
          -e^{\mu s}d_i(s)\longrightarrow z_i\in\mathbb R
                    \quad(1\le i\le J).\quad}                       \tag{1}
\]
其中 \(z_1\ge\cdots\ge z_J\)，\(k!u_k=\sum z_i^k\)。特别
\[
             e^{\mu s}B(s)\to z_1\ge0,\qquad B(s)\le C e^{-\mu s}.
                                                                         \tag{2}
\]
这包括 \(\mu=M\) 且任意 \(J\) 的端点，消去了 Finite §4 的多项式。若 \(z_1=0\)，由 Finite (6) 全部 \(z_i=0\)。此时 (1) 本身不判定 \(-d_i(s)/B(s)\) 的全程极限。

还有一个逐阶的二择一。每个 \(k\) 有 \(c_k>0\)，或者 \(U_k(s)=O(e^{-c_k s})\)，或者存在 \(0\le\lambda_k<c_k\) 使
\[
 U_k(s)>0\text{ 于晚端},\qquad
 \log U_k(s)=-\lambda_k s+o(s),\qquad e^{\lambda_k s}U_k(s)
                   \text{ 有有限非负极限},\qquad
 \frac{U_k(s+h)}{U_k(s)}\to e^{-\lambda_k h}.                         \tag{3}
\]
最后一式在每个有界实 \(h\) 段上一致。每个正偶数 \(k\) 一定属于第二支且 \(\lambda_k=0\)。第 5 节由此独立恢复 Shift (17) 和各子列奇次幂和的非负性。

## 2　把一个固定阶从热迹中取出来

记 \(Q_t(y)=\sum_{i>J}e^{-y d_i(t)}\)。已有
\[
 D_y=\max_{i\le J}|d_i(y)|\le C B(y)\le C y^4 e^{-\mu y},
 \qquad \log B(y)=-\mu y+o(y).
\]
由 Finite (5) 前的两向交换，当 \(t\ge2y\)、\(y\) 充分大时
\[
              Q_t(y)=\sum_{i\le J}(e^{-t d_i(y)}-1)+O(e^{-ct}).
                                                                         \tag{4}
\]
只需 \(F(y,y)\le C\)、\(d_{J+1}(y)\ge M/2\) 和上述首簇上端。以下始终固定 \(k\) 并写
\[
 \eta=\frac{\mu}{1000(k+1)^2},\quad
 Y=e^{(\mu-\eta)s},\quad r_j=e^{-j\eta s},\quad t_j=Yr_j,
 \quad c_j=\left(r_j\prod_{0\le l<k,\ l\ne j}(r_j-r_l)\right)^{-1},
                  \qquad 0\le j<k .
\]
次数至多 \(k-1\) 的 Lagrange 插值比较最高次系数，给
\[
 \sum_j c_j r_j^a=\mathbf1_{a=k}\quad(1\le a\le k),\qquad c_0>0,
 \qquad |c_j|\le C_k e^{(jk-j(j+1)/2)\eta s}.                       \tag{5}
\]
最后一式在乘积中将各差下控为较大节点的一半。

取 \(A=e^{k\mu}\)，对 \(0\le j<k\) 在 \([0,A]\) 上定义正测度
\[
 \tau_{s,j}= e^{k\eta s}\sum_{i>J} e^{-s d_i(t_j)}
                          \delta_{\exp(k\mu-d_i(t_j))},\qquad
 \sigma_s=\sum_j c_j\tau_{s,j}.
\]
因 \(d_i(t_j)\ge M/2\) 于晚端成立，所列支撑有效。令 \(N=\lfloor e^{\mu s/3}\rfloor\)。对全部实 \(0\le h\le N\) 有
\[
             m_s(h)=\int x^h\,d\sigma_s(x)
                       =U_k(s+h)+O(e^{-\eta s/2}).                 \tag{6}
\]
确实左边为 \(e^{k\mu(s+h)}Y^{-k}\sum_j c_j Q_{t_j}(s+h)\)。所有 \(t_j\ge2(s+h)\)，(4) 的误差即使乘 \(e^{k\mu h}\) 仍小于任意固定指数。因 \(t_jD_{s+h}\le C(s+h)^4e^{-\eta s-\mu h}\)，可展开到 \(k\) 次，(5) 正好留下 \(U_k(s+h)\)。余项上端为
\[
 C(s+h)^{4(k+1)}e^{-\eta s-\mu h}\sum_j |c_j|r_j^{k+1}
                         \le C' s^{4(k+1)}e^{-\eta s}.
\]
故 \(|m_s(h)|\le C(s+h)^{4k}\)。另一方面 \(Q_{t_j}(s)\le C\) 由 (4) 直接得到。因此
\[
 \|\sigma_s\|_{\rm TV}\le C\exp\!\left(\tfrac12 k(k+1)\eta s\right)
                                              \le e^{\mu s/100}     \tag{7}
\]
于晚端成立。这里必须区分有号矩上端与总变差上端。

## 3　去掉目标能量下方的有号贡献

取 \(a=e^{\mu/16}>1\)。对任一支撑于 \([a,A+1]\) 的实 Lipschitz 函数 \(f\)，若上确界和 Lipschitz 常数均有固定上端，则
\[
                    \left|\int f\,d\sigma_s\right|
                                  \le C e^{-\mu s/25}.             \tag{8}
\]
这只断言光滑或 Lipschitz 检验的抵消。总变差在这段内可以很大。

写
\[
 C_s(z)=\int\frac{d\sigma_s(x)}{z-x},\qquad
 P_s(z)=\sum_{n=0}^N m_s(n) z^{-n-1},\qquad \rho=e^{-\mu s/8}.
\]
在矩形
\[
 l=(1+a)/2\le\Re z\le b'=A+2,\qquad \rho/2\le\Im z\le T=2(A+1)
\]
内，\(|P_s|+|P_s'|\le C s^{4k}\)，由 (6) 和 \(l>1\) 后的几何级数即得。由 (7)，\(|C_s|\le 2 e^{\mu s/100}/\rho\)。在顶边上 \(|z|\ge2(A+1)\)，有限几何级数余项给
\[
                 |C_s-P_s|\le C e^{\mu s/100}2^{-N}.
\]
在其余边用 \(e^{C s}\) 粗界。取 \(D=b'-l\)，以下调和函数在两侧及底边为零，在顶边取值于 \([0,1]\)，
\[
 p(x+iy)=\sin\frac{\pi(x-l)}D\,
          \frac{\sinh(\pi(y-\rho/2)/D)}
               {\sinh(\pi(T-\rho/2)/D)} .
\]
对 \(\log|C_s-P_s|\) 用最大值原理得上端 \(Cs-cNp(z)\)。故在 \(x\in[a,A+1]\) 上，\(|C_s(x+i\rho)-P_s(x+i\rho)|\le e^{Cs-c'N\rho}\)。\(P_s\) 在相应实轴上取实值，结合导数界便有
\[
           |\Im C_s(x+i\rho)|\le C s^{4k}\rho+e^{Cs-c'N\rho}.
\]
负虚部除以 \(\pi\) 是 \(\sigma_s\) 与 \(K_\rho(x)=\rho/(\pi(x^2+\rho^2))\) 的卷积。在 \(|x|\le\sqrt\rho\) 和外部分开，得 \(\|K_\rho*f-f\|_\infty\le C\sqrt\rho\)。交换有限测度与积分，由 (7) 有
\[
 \left|\int f\,d\sigma_s\right|\le
 C\left(e^{\mu s/100}\sqrt\rho+s^{4k}\rho+e^{Cs-c'N\rho}\right).
\]
由于 \(1/16-1/100>1/25\)，即得 (8)。这是把 [Energy §5](Energy.md) 中有符号矩的支撑判据改成有限个矩及显式误差，未对变化的测度预用极限支撑。

## 4　目标附近只留下正的一张表

取固定 Lipschitz 函数 \(0\le\chi\le1\)，在 \([0,a]\) 为一，在 \([a^2,A]\) 为零。于 \([0,A]\) 取 \(f=(1-\chi)x^h\)，在右端线性延到 \(A+1\) 处为零，在其余处补零。\(0\le h\le2\) 时上端和 Lipschitz 常数统一。由 (8)，对 (6) 的这些 \(h\) 可以插入 \(\chi\)。

还要消去 \(j\ge1\)。置
\[
                  w_j=s-\frac{(j+1)\eta s-4\log s}{\mu}.
\]
晚端有 \(s/2\le w_j\le s\) 且 \(t_j B(w_j)\le C\)。由换轴，
\[
 F(w_j,t_j)=F(t_j,w_j)
               \le F(w_j,w_j)e^{(t_j-w_j)B(w_j)}\le C .
\]
在 \(x\le a^2\) 时对应能量 \(d_i(t_j)\ge k\mu-\mu/8\)。故对 \(j\ge1\)
\[
 \begin{aligned}
 |c_j|\tau_{s,j}([0,a^2])
   &\le C |c_j|e^{k\eta s}e^{-(s-w_j)(k\mu-\mu/8)}\\
   &\le C s^{4k}\exp\!\left[
          \left(-\tfrac{j(j+1)}2+\tfrac{j+1}{8}\right)\eta s\right]
     \le C s^{4k} e^{-3\eta s/4}.
 \end{aligned}
\]
与 (6)、(8) 合并，得到对全部实 \(0\le h\le2\) 的同一正测度近似
\[
 \boxed{\qquad
       U_k(s+h)=\int x^h\,d\pi_s(x)+O(e^{-\eta s/2}),\qquad
       \pi_s=c_0\chi\tau_{s,0}\ge0 .
       \qquad}                                                    \tag{9}
\]
这里的 \(c_0\) 是 (5) 的第零项。消去低次幂时引入的负系数，都已在这两段分别处理。

## 5　凸性与有序根

取 \(c_k=\eta/4\)，令 \(V_k(s)=U_k(s)+e^{-c_k s}\)。(9) 在 \(h=0\) 给 \(V_k(s)\ge\tfrac12 e^{-c_k s}\) 于晚端。在 (9) 的正测度上再加 \(e^{-c_k s}\delta_{e^{-c_k}}\)。其 \(h\) 次矩的对数在 \([0,2]\) 凸，并与 \(\log V_k(s+h)\) 一致相差 \(O(e^{-c_k s})\)。又 \(\log V_k(s)=O(s)\)，且上侧至多 \(O(\log s)\)。由 Finite (7) 及其单位段割线论证，存在 \(0\le\lambda_k\le c_k\) 使
\[
 \log V_k(s)=-\lambda_k s+o(s),\qquad
 e^{\lambda_k s} V_k(s)\text{ 有有限非负极限},\qquad
 V_k(s+h)/V_k(s)\to e^{-\lambda_k h}
\]
在有界 \(h\) 段局部一致。若 \(\lambda_k=c_k\) 则 \(U_k=O(e^{-c_k s})\)。否则所加指数相对可略，得到 (3)。因此每个 \(U_k\) 均有有限非负极限。偶数 \(k\) 时 \(U_k\ge(e^{\mu s}B(s))^k/k!=e^{o(s)}\) 的下端强制 \(\lambda_k=0\)。

二次和有界给各 \(e^{\mu s}d_i(s)\) 有界。前 \(J\) 个极限幂和确定极限首一多项式，任意收敛子列的有序实根均相同，证明 (1)–(2)。若 \(z_1>0\)，[Shift (26)](Shift.md) 的极限就对整个实长轴成立，系数为 \(k!u_k/z_1^k\)。

**独立恢复固定平移。** 设 \(b_s^*=e^{\mu s} B(s)>0\)。对每个固定 \(k\) 及有界 \(h\) 段，
\[
             U_k(s+h)-U_k(s)=o((b_s^*)^k).
\]
对指数衰减的情形用 \(\log b_s^*=o(s)\)，其余用 (3) 的 \(\lambda_k=0\) 及 Finite (6) 给的 \(|U_k(s)|\le C_k(b_s^*)^k\)。二次式使两组
\[
           -\frac{d_i(s)}{B(s)},\qquad
           -\frac{e^{\mu h}d_i(s+h)}{B(s)}
\]
同时有界，前 \(J\) 阶幂和相差 \(o(1)\)，由同一有序根论证得 Shift (17)，包括重根和移动的有界实步长。另由 (9) 得 \(U_k(s)\ge-Ce^{-\eta s/2}\)，除以 \((b_s^*)^k\) 即知所有归一子列的奇数阶幂和非负。由此亦可沿 Shift §§2–3 推出导数、匹配测度和计重结论。

整个证明只在一张固定实表上使用 (4)。尤其 \(N\) 随 \(s\) 增大是固定表上的实热时选择，不能将 (7)–(9) 直接用于逐层移动的短边。\(z_1=0\) 在 [Model (16)](Model.md) 的全部指定参数下都会发生。

## 6　每一阶的计数门槛何时取到最低值

定义 \(N_t(E)=\#\{i>J:d_i(t)\le E\}\)，令 \(T_k^-\) 和 \(T_k^+\) 分别为
\[
 \inf\left\{E>0:\liminf_{t\to\infty}
         \frac{\log(1+N_t(E))}{\log t}\ge k\right\},\qquad
 \inf\left\{E>0:\limsup_{t\to\infty}
         \frac{\log(1+N_t(E))}{\log t}\ge k\right\}.
\]
有 \(T_k^+\le T_k^-\)。用第 5 节的 \(c_k=\mu/(4000(k+1)^2)\)，结论为
\[
 \boxed{\begin{aligned}
 U_k(s)=O(e^{-c_k s}) &\quad\Longrightarrow\quad T_k^+\ge k\mu+c_k,\\
 \text{式 (3) 成立} &\quad\Longrightarrow\quad
             T_k^+=T_k^-=k\mu+\lambda_k .
 \end{aligned}}                                                      \tag{10}
\]
第二行在 \(k\mu+\lambda_k\) 的某个趋零开窗中有 \(t^{k+o(1)}\) 份。因此，对每个正整数 \(k\)，两种门槛中任一种等于 \(k\mu\)，当且仅当 \(U_k\) 没有任何严格正指数的衰减上端。这包括 \(U_k\to0\) 但只有次指数衰减的情况。正偶数恒满足，奇数可有两种情形，参见 [Odd](Odd.md)。

**证明。** 令 \(t=Y=e^{(\mu-\eta)s}\)。这覆盖全部充分大的实 \(t\)。式 (9) 的正测度为
\[
      \pi_s=c_0 e^{k\eta s}\sum_{i>J}e^{-s d_i(t)}
                 \chi(x_i)\delta_{x_i},\qquad x_i=e^{k\mu-d_i(t)},
                         \qquad c_0\longrightarrow1 .
\]
在 \(d_i(t)\ge E_0=k\mu-\mu/16\) 时 \(\chi(x_i)=1\)。其下的全部份数由第 4 节 \(F(w_0,t)\le C\) 上控，
\[
                     N_t(E_0)\le C e^{w_0 E_0}
                                   =t^{k-1/16+o(1)}.
\]
若 (10) 第一行的前件成立，置 \(\lambda=c_k\)，否则置 \(\lambda=\lambda_k\)。由 (9)，\(\|\pi_s\|\le e^{-\lambda s+o(s)}\)。于 \(E_0< E< k\mu+\lambda\)，
\[
 N_t(E)-N_t(E_0)\le c_0^{-1}e^{s E-k\eta s}\|\pi_s\|
               \le t^{k+(E-k\mu-\lambda)/(\mu-\eta)+o(1)} .
\]
这给两行的共同下端。

若 (3) 成立，则 \(\|\pi_s\|=U_k(s)(1+o(1))>0\)。在 (9) 取 \(h=1,2\)，除以总质量，用 (3) 即知归一测度的前两阶矩分别趋 \(e^{-\lambda_k}, e^{-2\lambda_k}\)。故关于 \(e^{-\lambda_k}\) 的二阶中心矩趋零。对任意固定 \(0<\delta<\mu/16\)，\(|d_i(t)-(k\mu+\lambda_k)|<\delta\) 中的质量占比趋一，因为 \(x_i\) 在窗外距该正数有固定下端。分段取 \(\delta(t)\downarrow0\) 保持至少一半。窗内 \(\chi=1\)，每份在 \(\pi_s\) 上的权是
\[
                      t^{-k}e^{-\lambda_k s+o(s)} .
\]
总质量为 \(e^{-\lambda_k s+o(s)}\)，故有 \(t^{k+o(1)}\) 份。任意 \(E>k\mu+\lambda_k\) 最终包含该窗，证明 (10) 第二行。第一行只给严格分离，不把小常数 \(c_k\) 当成实际分离量。\(T_k^-\) 总有有限上端，奇数时用下一正偶数即可。
