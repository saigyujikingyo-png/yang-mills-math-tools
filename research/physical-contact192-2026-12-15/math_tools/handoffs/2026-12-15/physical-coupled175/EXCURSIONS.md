# 在真实往返的进入和退出时读号

JX94–103。把 [JX10](BRIDGE.md) 写成**单条真实随机路径上若干次大回退的有向读数**。这样可以把 [JX93](SCALAR.md) 强制的高频外出和真正影响末端预测的外出分开。仍用原平稳律，辅助时长 \(v=m_A\) 或 [JX82](SCALAR.md) 所用的任一 \(v\)。第一部分是有限格恒等式。

## 1　一次只保留每段的入口和出口

端点真号为 \(A_0',A_v'\)，\(h_t=e_{A_t'}\)。令 \(\mathcal F_t\) 为到时刻 \(t\) 的真路径信息，定义
\[
 \xi_l=u_l(U_v)(h_v-h_0),\qquad
 M_{l,t}=E[\xi_l\mid\mathcal F_t]
       =(P_{v-t}H_{A_0',l})(U_t),\qquad 0\le t\le v .
 \tag{JX94}
\]
这是对末端落在该窗及其号的预测鞅。初号始终用真初号。只对初端 \(u_l(U_0)=1\) 的窗进行下面的读数。

独立均匀取 \(\varphi\in[0,\sigma)\)。采样时刻 \(t_i=s+\varphi+i\sigma\) 从 \(i=0\) 走到 \(t_i\le v-s\) 的最后一项，另为最后一项保留 \(t_{i+1}=t_i+\sigma\)。对 Borel 集 \(E\subset[0,\infty)\) 记
\[
 B_{l,i}=\mathbf1_\Omega(U_{t_i})
        \mathbf1_{\{|r(U_{t_i})-l|\in E\}},\quad
 N_l(E)=\sum_i B_{l,i}(M_{l,t_{i+1}}-M_{l,t_i})
       =\sum_{[a,d)} (M_{l,t_d}-M_{l,t_a}) .
 \tag{JX95}
\]
和遍历 \(B_{l,i}=1\) 的所有极大连续整数段。最后一个出口按上面补留的短步取。对 \(E=[b,\infty)\)，这是在所选相位上连续停在远处的各段。相邻采样间可以多次穿越，未假设为一次连续越界。\(B_{l,i}\) 在第 \(i\) 次增量开始前已经可读。

有三种完全相等的观测，
\[
 \boxed{\begin{split}
 \frac{\nu_v(E)}{\sigma}
 &=E_{\varphi,\rho}\sum_l u_l(U_0)
                  \sum_{[a,d)} |M_{l,t_d}-M_{l,t_a}|^2\\
 &=E_{\varphi,\rho}\sum_l u_l(U_0)|N_l(E)|^2\\
 &=E_{\varphi,\rho}\sum_l u_l(U_0)u_l(U_v)
                  \langle h_v-h_0,N_l(E)\rangle .
 \end{split}}
 \tag{JX96}
\]
末行只在真实同窗且真失配的路径上取非零值。给定一条路径后，末行的每次 \(M\) 可另从该入口或出口按原扩散独立延伸到 \(v\)，读一次 \(u_l(h-h_0)\) 无偏代入。选段完全由原路径决定。条件概率的精确值、无偏的单次代入要区分，以下阈值事件用精确值。

**证明。** 按 \(t\) 给定当前场，初号为 \(j\) 且初端同窗的概率是 \(\alpha_{j,l,t}\)，其后已知初号的短步条件方差是 \(\operatorname{Var}^{\sigma}_{U_t}(P_{v-t-\sigma}H_{j,l})\)。于是 JX10 换 \(t\mapsto v-t\)，再用 \(\int_s^{v-s}f=\sigma E_\varphi\sum_i f(t_i)\)，得
\[
 \frac{\nu_v(E)}{\sigma}
  =E_{\varphi,\rho}\sum_l u_l(U_0)\sum_i
          B_{l,i}|M_{l,t_{i+1}}-M_{l,t_i}|^2 .
 \tag{JX97}
\]
相位先揭示，乘子可预测。不同增量正交，故得 JX96 第二行。即使只保留同一连续段的交叉项，较早的第 \(i\) 项和较晚的第 \(j\) 项所乘仍然只是 \(B_{l,i}\cdots B_{l,j}\)，在 \(t_j\) 已知，故也全部为零，得首行。将每个增量与终值 \(\xi_l\) 配对，先条件到增量末时再减起时的值，得末行。没有把随机挑选的两端当作一对独立场。

由于全时刻的增量平方期望至多为终值平方期望，还得到比 JX11 更直接的上端
\[
 0\le\nu_v(E)\le 2\sigma E_{\varphi,\rho}
      \sum_l u_l(U_0)u_l(U_v)\mathbf1_{\{A_0'\ne A_v'\}}
                  \mathbf1_{\{\exists i:\ B_{l,i}=1\}}
       \le 2\sigma S_D(v).
 \tag{JX98}
\]
第二项从 JX96 末行按 Cauchy 再用第二行，相除即可。它和 JX11 的时长上端可以择小。

## 2　外出时，真实末端的预测必须向哪个方向变化

取 \(E=[b,\infty)\)，\(b>D_0\)。在初、末端同窗且真失配时，
\[
 R_l(b)=\langle h_v-h_0,N_l(E)\rangle
 =\sum_{[a,d)}
  \big[\,p^{\ne}_{l,t_d}+p^{\rm hit}_{l,t_d}
                    -p^{\ne}_{l,t_a}-p^{\rm hit}_{l,t_a}\,\big].
 \tag{JX99}
\]
\(p^{\ne}_{l,t}=\Pr_{U_t}\{u_l(U_{v-t})=1,\ A_{v-t}'\ne A_0'\}\)，
\(p^{\rm hit}_{l,t}=\Pr_{U_t}\{u_l(U_{v-t})=1,\ A_{v-t}'=A_v'\}\)。
两只目标号在右边作参数使用。第二个目标事后取为原路径真实的末号，并非预知未来的选段规则。等式因 \(\langle e_k-e_j,e_i-e_j\rangle=\mathbf1_{i\ne j}+\mathbf1_{i=k}\) 于 \(k\ne j\)。入口和出口之间只记两种概率之和的净变化，不累加同一段内的高频起落。

令 \(a_b=\nu_v([b,\infty))/\sigma>0,\ S=S_D(v)\)。则
\[
 \boxed{\qquad
 \Pr_{\varphi,\rho}
 \left\{A'_0\ne A'_v,\ \exists l:\ u_l(U_0)u_l(U_v)=1,\
                 R_l(b)>\frac{a_b}{2S}\right\}
       \ \ge\ \frac{a_b}{8 n_D}.
 \qquad}
 \tag{JX100}
\]
由 JX98 有 \(S>0\)。在 JX96 末行扣掉所有 \(R_l\le a_b/(2S)\) 的项，留下的期望至少 \(a_b/2\)。按 Cauchy 及 JX96 第二行，留下的期望至多 \(\sqrt{2a_b}\) 乘达到条件的窗数期望的平方根。每条路径至多 \(n_D\) 只，故得结论。相位是独立的采样随机数，可保留，也可用存在一个相位的路径事件取上盖。

## 3　在相同 \(m_A\) 次上的必要条件

在 [JX61](FREQUENCIES.md) 的端点前提下，取下列任一反设。
\[
 \begin{array}{ll}
 {\rm (a)}&(1+L^2\beta^{-3/2})(1-\Gamma_{m_A})\to0,\\
 {\rm (b)}&1-\Gamma_{m_A}\to0,\qquad
                 \sup_L\mathcal P_{A,\epsilon}<\infty
                    \quad\text{对某固定 }\epsilon>0 .
 \end{array}
 \tag{JX101}
\]
对 (a) 用 JX83，(b) 用 JX30。取对应固定的 \(A,s\)。于是对每个 \(B>A\) 存在逐格 \(b_L\to\infty\)，使在 \(v=m_A\)
\[
 \boxed{\quad
 e^{B b_L^2}\Pr_{\varphi,\rho}
 \left\{
 \begin{array}{l}
 A'_0\ne A'_v,\ \exists l:\ u_l(U_0)u_l(U_v)=1,\\
 R_l(b_L)> e^{-B b_L^2}
 \end{array}
 \right\}\longrightarrow\infty .
 \quad}
 \tag{JX102}
\]
由 JX64 有 \(e^{B b_L^2}a_{b_L}\to\infty\)，而 \(S\le n_D\)，故 JX100 直接给出。JX101(a) 无须任何空间量，适用于每个固定的允许 \(P\)。JX101(b) 用同一只 \(P\) 的空间量。对 \(P=1\) 全部事件只需真实总作用、真号和条件概率，\(b_L\) 是相对 \(Y/\sqrt M\) 的距离。对阈值 \(e^{-B b_L^2}\) 没有声称存在不随格变的小样本估计。

在 JX102 的事件上，路径至少有一次距中心 \(b_L\) 或更远的采样。故对任意预定 \(k\) 及
\[
  D_0<c_1<\cdots<c_k<b_L
 \tag{JX103}
\]
有按此顺序向外、再逆序向内穿过这 \(k\) 层的真实时刻。这里仅用 \(U_t\) 和 \(r\) 连续。未声称同一层有 \(k\) 次往返。至少一段有正的预测增量，允许其他段相抵。和 [JX93](SCALAR.md) 相比，JX102 增加了**对正确末号和换号的有向概率变化**。它没有把单纯的长时外出误判为小损失。
