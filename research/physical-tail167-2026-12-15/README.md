# 第 167 轮　公共标签梯度的二阶空间差与高频代价

2026-12-17，式号 TA。沿用 [RI1–2、RI27](math_tools/handoffs/2026-12-15/physical-rings166/README.md)、[RD2、RD9–10、RD40c、RD45](math_tools/handoffs/2026-12-15/physical-rings166/DISTANCE.md)。本轮同时给出两个方向的结果。对完整、未经空间截断的热梯度，将空间二阶差平方压到 \(O(1/\beta)\)。对固定正频区再用微分后的方程和原力证明一项必须支付的 \(1/\beta\) 下界。空间频率取四维伴随拉普拉斯的谱。它和物理能量是不同的量。

## 1　输入、范数和结论

基本表示 \(SU(2)\)，原四维各向同性单面 Wilson 律，全部周期格长 \(L\)，\(\log L\asymp\beta\)。单位球度量，正边乘积概率 Haar，\(v_e U_e\) 速度，\(P_p\) 为有向面上的群元乘积，实部为半迹，\(k_p=1-\operatorname{Re}P_p\)，\(S=\sum_p k_p\)，面各取一次，\(\rho=e^{-\beta S}dU/Z\)。在右平移标架记
\[
 T_i v(x)=\operatorname{Ad}_{U_{x,i}}v(x+i),\quad
 D_i=T_i-I,\quad A=A_U=\sum_i D_i^*D_i,\quad
 \delta b=\sum_i D_i^*b_i .
\]
这里 \(x+i\) 指向正 \(i\) 走一格。格点算子逐个作用于出边方向。\(D^2 b\) 收全部有序二阶差。配置导数用乘积 Levi-Civita 联络 \(\nabla\)，令
\[
 \mathcal D=\beta^{-1/2}d,\quad H_0=\mathcal D_\rho^*\mathcal D,\quad
 H_1=\mathscr L+B+2/\beta,\quad \mathscr L=\beta^{-1}\nabla_\rho^*\nabla,\quad B=\nabla^2 S .
\]
\(H_1\) 是相应的一形式热算子。所有范数同时收原律、空间位置和各实列。取点规不变实向量函数 \(f\)，按 RI2 假设
\[
 \sup |f|^2\le e^{C_*\beta},\qquad
 \|\mathcal D f\|^2\le C,\qquad
 \|(I-E_\rho[\cdot\mid U_{D_l(x)^c}])f\|^2
             \le C l^6/L^4,\quad 1\le l\le L/16.             \tag{TA1}
\]
\(D_l(x)\) 是两端均在最大环距闭盒内的正边集。取足够小的固定 \(c_t>0\)，任一固定整数 \(k\ge0\)，
\[
 T=c_t\beta^{3/2}/\log\beta,\quad s\in[T/2,3T/2],\quad
 b=T^k H_1^k\mathcal D e^{-sH_0}f,\qquad H=\nabla b .
\]
则 \(b\) 为精确梯度，\(\delta b=0,\ H^\top=H\)。令 \(m_e\) 为距根边 \(e\) 固定多格内 \(|1-P_p|\) 的最大值，可预定任意固定邻域。\(D H\) 和 \(m H\) 作用在输出边一侧，输入边指标原样保留。有
\[
 \boxed{\quad
 \beta\big(\|m b\|^2+\|A b\|^2+\|\mathscr L b\|^2+\|D^2 b\|^2\big)
       +\|D H\|^2+\|\sqrt m H\|^2+\beta^{-1}\|\nabla H\|^2\le C_k .
 \quad}                                                         \tag{TA2}
\]
上界允许在每个根、列乃至每个标量分量上先取 \(s\) 的上确界。事实上只要分别证明定时的 \(k,k+1\) 两行，再用 \(T\partial_s b^{[k]}_s=-b^{[k+1]}_s\) 和一维区间 Sobolev 即可。选时在求导以后进行。

应用为 [CF2](math_tools/handoffs/2026-12-15/physical-clock160/README.md) 的 \(f=\sqrt{X} L(\sqrt{w_j})_{j\ge1}\)，普通 S1 的无界支，\(X=K_n(1)^2/K_n(2)\to\infty,\ u=2^n u_0\)，原迹空间 \(u(4,8,32)\)，工作圆 \(La=16u\)。保留[同一原历史](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)的指定支撑相、共同减法、全部动量标记和重数以及真整数格步。先固定有限个物理布局、层、精度，取充分晚外盒和各自充分细相容格，最后增长物理层。\(T\) 是额外的扩散时间。

## 2　曲率平方只付一份 \(1/\beta\)

RD45 及谱乘子给
\[
 \|b\|\le C_k,\quad \|H_1 b\|\le C_k/T,\quad
 \|Db\|^2\le C_k/\sqrt\beta,\quad \|H\|^2\le C_k\sqrt\beta .
 \tag{TA3}
\]
设 \(E_l(x)=\sum_{z\in Q_l(x),i<j}k_{ij}(z)\)，按面基点计。取
\(l_0=\lfloor c_0\beta^{1/4}\rfloor,\ l_1=\lfloor\beta^{1/6}\rfloor\)。
各档分别预分格为边长在 \(l_i/8\) 到 \(l_i/4\) 的不交盒，以盒内一预定点 \(z\) 为中心。某一档的盒若 \(E_{32l_i}(z)>\alpha\) 称为高作用盒，若 RD9 的 \(\tau_{z,l_i}\ge s_{l_i}\) 称读数失败，其中阈值按 RD9–10 固定。两者都不发生的称为好盒。用 \({\cal E}_i\) 记该档非好盒的并。对任意固定倍数的邻域扩张、任意较小固定正作用阈值和读数阈值减半，均可预先减小 \(c_0,c_t\) 使
\[
 \|\mathbf1_{{\cal E}_0} b\|^2\le C_k\log\beta/\beta,\qquad
 \|\mathbf1_{{\cal E}_1} b\|^2\le C_k/\beta .                      \tag{TA4}
\]
高作用部分用 RD2、40c，右端分别是 \(C_k(l_i^2/T+1/\beta)\)。读数失败用 RD9，在 \([0,1]\) 一形式谱带内按相对偏移求和，只付 \(O(l_i^4)e^{-c\beta/l_i^2}\)。带外按 \(\|b_0\|\) 和热乘子付 \(O_k(e^{-cT})\)。

在每档好盒及有界格步邻域，RD10 与小作用下的 \(|1-P|\le C|\operatorname{Im}P|\) 给
\[
 \|m\|_{\ell^4}\le C/l_i,\qquad \|m\|_{\ell^2}\le C\sqrt\alpha .
 \tag{TA5}
\]
第二式直接用作用，不依赖读数。这里的 \(\ell^p\) 只取格点计数。对任意输出场 \(u\)，盒内离散四维 Sobolev 与 \(||u(x+i)|-|u(x)||\le|D_i u(x)|\) 给
\[
 \||u|\|_{\ell^4}^2\le C(\|Du\|_{\ell^2}^2+l_i^{-2}\|u\|_{\ell^2}^2).
 \tag{TA6}
\]
可只计内边，或将盒扩几格并用有界重叠。向量值先取各其余指标的二范数。故在第零档好盒，\(\sum m^2|b|^2\) 积分后至多
\(C l_0^{-2}(\|Db\|^2+l_0^{-2}\|b\|^2)\le C_k/\beta\)。在第零档坏而第一档好处，单用 \(\|m\|_\infty\le C/l_1\) 与 TA4 的第一式，得 \(o(\beta^{-1})\)。第一档坏处用 \(m\le2\) 和 TA4 的第二式。由此
\[
                            \|m b\|^2\le C_k/\beta .              \tag{TA7}
\]
两档的格点划分无需嵌套。这个拆分避免了在大盒坏集上直接按 \(m\le2\) 产生的对数。

## 3　保留两个导数的混合平方

[WT12](math_tools/handoffs/2026-12-15/physical-weights166/README.md) 用于原梯度给
\[
 B b=A b+\mathcal R b,\qquad
 \|\mathcal R b\|\le C\|m b\|,\qquad
 \|(\mathscr L+A)b\|^2\le C_k/\beta .                            \tag{TA8}
\]
这里全场采用 \(|1-P|\)，无需把大角的 \(|1-\operatorname{Re}P|\) 代成 \(|\operatorname{Im}P|\)。逐场在一面的小树规中对平坦值用光滑性即得，或用 [BA57](math_tools/handoffs/2026-12-15/physical-balance165/README.md) 证明中的有界带宽展开。需要防止 TA8 左边两项相消。

将 \(D\) 看成从一形式到一组平凡向量丛的矩形矩阵，输入用配置联络，输出用平标架。令 \(\xi\) 遍历配置单位坐标，\(E_\xi=\nabla_\xi D\)，则
\[
 \sum_\xi |E_\xi u|^2\le C|u|^2,\qquad
 \sum_\xi |E_\xi^* v|^2\le C|v|^2 .
\]
实为右架平凡化后的 \((\partial_\xi D)u+D[\xi,u]/2\)，微分搬运只动一根边，前后均为有限交叠。由乘法法则
\[
 \begin{split}
 \beta\operatorname{Re}\langle\mathscr L b,A b\rangle
  &=\|D H\|^2+
    \operatorname{Re}\sum_\xi\{\langle H_\xi,E_\xi^* D b\rangle
                             +\langle D H_\xi,E_\xi b\rangle\}\\
  &\ge \tfrac12\|D H\|^2-C\bigl(\|H\|\|D b\|+\|b\|^2\bigr)
   \ge \tfrac12\|D H\|^2-C_k .                                   \tag{TA9}
 \end{split}
\]
用了 TA3 的两个互补幂。若直接对 \(A\) 求导后取逐点绝对值，会损失 \(\beta^{1/4}\)。展开 TA8 的平方得到
\[
               \beta(\|A b\|^2+\|\mathscr L b\|^2)+\|D H\|^2
                          \le C_k .                              \tag{TA10}
\]

再把两个空间差拆开。因 \(D_i\) 正规，先将左端中的 \(D_j\) 换到 \(D_i\) 后，再换过 \(D_i^*\)，得
\[
 \|D^2 b\|^2-\|A b\|^2
  =\sum_{ij}\operatorname{Re}
  \big\{\langle D_iD_j b,[D_i,D_j]b\rangle+
                 \langle D_j b,[D_i^*,D_j]D_i b\rangle\big\}.
 \tag{TA11}
\]
同向对易，其余交换子各由单面两条路相减，故右端上界为
\(C\|D^2 b\|\|m b\|+C\|\sqrt m D b\|^2\)，可扩大固定邻域。在第一档坏盒由 \(|D_i b(x)|\le|b(x+i)|+|b(x)|\) 和 TA4 支付 \(C_k/\beta\)。第零档坏而第一档好处付 \(C_k\log\beta/(\beta l_1)\)。第零档好盒由 TA5–6 的 \(2,4,4\) 配对至多付
\(C\sqrt\alpha(\|D^2 b\|^2+l_0^{-2}\|D b\|^2)\)。
先固定充分小的 \(\alpha\)，首项可吸收，第二项为 \(O_k(\beta^{-1})\)。由 TA7、10–11 即得 \(\beta\|D^2 b\|^2\le C_k\)。

## 4　完整配置 Hessian 的两端

对 \({\cal E}_i\) 做逐根光滑上包 \(\chi_i\)，在该事件等于一。高作用部分给 \(E_{32l_i}\) 套从 \(\alpha/2\) 到 \(\alpha\) 的坡，\(\sum_\xi|\partial_\xi E|^2\le CE\)。读数部分给 \(\tau\) 套从 \(s_{l_i}/2\) 到 \(s_{l_i}\) 的坡，由 RD6–8 配置导数至多 \(C l_i\)，只在读数半阈坏时出现。两坡取 \(1-(1-\chi')(1-\chi'')\)。故
\[
 \|\chi_i b\|^2\le C_k(l_i^2/T+1/\beta),\qquad
 \|(d\chi_i)b\|^2\le C_k
\]
由 TA4 和读数的指数尾得到。分部一次，不作空间导数，
\[
 \|\chi_i H\|^2\le 2\beta\|\mathscr L b\|\|\chi_i b\|
                  +4\|(d\chi_i)b\|^2
          \le \begin{cases}C_k\sqrt{\log\beta}& i=0,\\C_k&i=1.\end{cases}
 \tag{TA12}
\]
于是 \(\|\sqrt m H\|^2\le C_k\)。确实第一档坏用 TA12，第一档好且第零档坏另乘 \(C/l_1\)，第零档好支付 \(C\sqrt\alpha(\|D H\|^2+l_0^{-2}\|H\|^2)\)。输入端由对称性同样成立。此外，对任何固定偏移集 \(\mathcal F\)，
\[
 \sum_{y-x\in{\cal F}} E_\rho |H_{x,y}|^2\le C_{k,\mathcal F}.
 \tag{TA13}
\]
固定输入 \(y\)，在整个环上对 \(x\) 用 TA6 带 \(L^{-2}\) 的版本，再对 \(y\) 求和。左侧色向、列、方向均已求和。用半径 \(l\) 的偏移集时右端可取 \(C_k(1+l)^2\)。

对精确梯度 \(b\) 用 [BA16–17](math_tools/handoffs/2026-12-15/physical-balance165/README.md) 的交换公式和点规微分。令 \(Z_S=dS\)，\(d_0=-D\) 从顶点到边。得
\[
 \begin{gathered}
 \mathscr L H+BH+HB+\mathcal B(b)=E_b,\quad
 \mathcal B(b)z=(\nabla_z B)b,\\
 \|E_b\|\le C\bigl(\sqrt\beta/T+\beta^{-1}\|H\|
                         +\||Z_S|_{\rm edge} b\|\bigr)\le C_k/\sqrt\beta,\\
 (H d_0 z)_i(x)=-\tfrac12[b_i(x),z(x)+T_i z(x)] .
 \end{gathered}                                                  \tag{TA14}
\]
双指标热项使用两端联络。第一误差来自 \(\nabla H_1 b\)，用 \(\|B\|\le24\) 和一形式热乘子。第二误差为积三球的平行曲率项。末项仅取同边力，逐点被 \(C m_e\) 控制。由第三行有 \(\|\delta H\|^2\le C\|b\|^2\)。于是
\[
 |\langle H,BH\rangle|\le
   \|D H\|^2+\|\delta H\|^2+C\|\sqrt m H\|^2\le C_k .
\]
右乘 \(B\) 同理。\(\mathcal B(b)\) 在有界偏移外为零且范数至多 \(C\|b\|\)，TA13 给 \(|\langle\mathcal B(b),H\rangle|\le C_k\)。以 \(H\) 测 TA14 即得 \(\beta^{-1}\|\nabla H\|^2\le C_k\)，完成 TA2。

## 5　高频一阶响应可以直接求出

设 \(\varphi\) 是 \([0,16]\) 上任意预定实连续函数。以下积分均取 \(\theta\in[-\pi,\pi]^4\) 的归一化 Lebesgue 测度 \(d\bar\theta\)。写
\[
 s_i=2\sin(\theta_i/2),\quad a_i=\cos(\theta_i/2),\quad
 r=\sum_i s_i^2,\quad K=r I-ss^\top .
\]
本节 \(s_i\) 为 Fourier 坐标，和时间 \(s\) 分开。则有
\[
 \boxed{\quad
 \beta\|\varphi(A)A b\|^2\ \ge\ c(\varphi)\|b\|^2-o(1),\qquad
 c(\varphi)=8\int\varphi(r)^2
       \left(1+\frac r8+\frac{2\sin^2\theta_1}{r}\right)d\bar\theta .
 \quad}                                                       \tag{TA15}
\]
特别 \(c(1)=16+16\int\sin^2\theta_1/r\,d\bar\theta>16\)。
对任意非空开区间 \(I\subset(0,16)\)，用支撑在 \(I\) 内的连续函数可得
\[
 \beta\|\mathbf1_I(A)b\|^2
      \ge 8\|b\|^2\int_{r\in I}
        \left(1+\frac r8+\frac{2\sin^2\theta_1}{r}\right)
                  \frac{d\bar\theta}{r^2}-o(1)                  \tag{TA16}
\]
当 \(\inf I>0\)。余项按固定区间理解。对应上界为 \(C_k/(\inf I)^2\)。TA16 仅在 \(\|b\|^2\) 留下正下端时给非零的主项。下面只需要局部有界的矩阵配对，不把全部 \(H\) 当作范数有界的矩阵。

### 5.1　只解乘过 \(r\) 的方程

沿用 [BA18–21](math_tools/handoffs/2026-12-15/physical-balance165/README.md) 的试验约定。每根 \(x\) 和每列取 \(v_j=b_j(x)\)，置
\[
 B_j=\operatorname{ad}_{v_j},\quad t_j=-\mathrm i a_j B_j,\quad
 w=s^\top t,\quad \dot K=2w I-st^\top-ts^\top .
\]
\(B_j\) 为三阶反对称色块，\(B\) 无方向下标时仍指作用 Hessian。
对由 \(B_j\) 线性组合成的矩阵值乘子 \(V,W\)，用
\[
 [V,W]_b=E_\rho\sum_{x,\text{列}}
     \int\operatorname{Re}\operatorname{tr}(V^*W)\,d\bar\theta .
\]
把边坐标放在格心 \(x+\hat j/2\)，转回起点坐标时左乘输出 \(e^{\mathrm i\theta_j/2}\)，右乘输入 \(e^{-\mathrm i\theta_i/2}\)。转回后若为三角多项式，各 Fourier 系数在输出根取值，输入沿任一预定有限路伴随搬至该根，记所得矩阵为 \(T_W(b)\)。用实核，亦可复化后取实部。

下文以 \(C\leadsto V\) 表示对每个固定有限测试有
\(\langle C,T_W(b)\rangle=[V,W]_b+o(1)\)，且 \(C\) 在任意固定偏移带内的总二范数有界。固定邻域可取平坦值。证明时先在该邻域沿一棵树置一，余边与一的距离至多有限个邻面弦长的和。搬过来的 \(b\) 用 \(Db\) 换为当地 \(v\)。将这个替换放在测试一侧，误差二范数按 TA3、7 是 \(o(1)\)，再乘 TA13 的有界带内二范数。特别，两个有限矩阵的内积可取相应符号内积。矩阵 \(C\) 的两侧均可乘固定光滑局部协变算子，在测试中按各自平坦符号取积。上述规则没有对 \(H\) 直接施加逐场平坦替换。

以固定 \(T_W(b)\) 测 TA14。由 TA2，
\[
 |\langle\mathscr L H,T_W(b)\rangle|
 \le C_W\beta^{-1}\|\nabla H\|(\|H\|+\|b\|)=O_k(\beta^{-1/4}).
\]
\(B\) 的平坦符号为 \(K\)，\(\mathcal B(b)\leadsto\dot K\) 由 BA18–19。该微分是常方向上的三阶微分，沿面位移产生的反对称项在 \(d_\theta^*M+M^*d_\theta\) 中相消，\(d_\theta z=\mathrm i s\wedge z\)。于是 \(BH+HB\leadsto-\dot K\)。又 \(d_0\) 符号为 \(-\mathrm i s\)，TA14 最后一行给
\[
 H d_0d_0^*\leadsto t s^\top,\qquad d_0d_0^*H\leadsto s t^\top .
\]
在这些配对内 \(B+d_0d_0^*\) 可换为 \(A\)，又 \(AH\) 与 \(HA\) 对应左右同一标量 \(r\)，误差为 \(o(1)\)。相加得到
\[
          AH\leadsto \tfrac12(-\dot K+st^\top+ts^\top)
                        =st^\top+ts^\top-w I .                 \tag{TA17}
\]
这里不需要除以 \(r\)，也无需假设 \(H\) 有全空间弱极限。

### 5.2　求导必须保留起点标架

设 \(W_b=A b\)。沿配置速度 \(z\) 求导。\(D_i^*\) 的导数乘 \(D_i b\) 在总二范数中为 \(o(1)\)。输出联络项同样由 TA10 消失。对 \(D_i b_j\)，右架普通导数为
\[
 D_i(H z)_j-\tfrac12 D_i[b_j,z_j]+[z_i,T_i b_j].
\]
末两项取平坦系数、转为以 \(x+(\hat i+\hat j)/2\) 为输出中心的乘子，得
\(-\mathrm i s_i B_j z_j/2-e^{-\mathrm i\theta_j/2} B_j z_i\)。乘 \(D_i^*\) 的符号 \(-\mathrm i s_i\) 并对 \(i\) 求和。借 TA17 有
\[
 \begin{split}
 (\nabla W_b)&\leadsto\mathcal V,\qquad
 \boxed{\ \mathcal V=s t^\top-w I-\tfrac12\operatorname{diag}(B_j)K,\quad
                 \mathcal V s=0 .\ }                            \tag{TA18}
 \end{split}
\]
即 \( \mathrm i e^{-\mathrm i\theta_j/2}B_j=-t_j+s_j B_j/2\)，恰消掉 TA17 的 \(ts^\top\)。若只取中点平均而省去联络或起点相位，末项会误变。此式还给出全范数 \(\|\nabla W_b\|\le C_k\)，因为 \(\|AH\|\le4\|D H\|\)，其余各项按 TA3、10 有界。

### 5.3　以原力测试

令 \(g=\sqrt\beta Z_S\)，\(Z_S\) 仍为未归一化作用的梯度。对固定有限测试有
\[
 \langle T_U(b)g,T_V(b)g\rangle=[U,VK]_b+o(1),\qquad
 \langle\sqrt\beta A b,T_U(b)g\rangle=[\mathcal V,U]_b+o(1).
 \tag{TA19}
\]
第一式把一份 \(\beta Z_S\) 沿右不变单位向量分部，微分另一份 \(Z_S\) 给 \(B\) 和同边联络修正。测试微分和联络修正合计至多
\(C_{U,V}(\|H\|+\|b\|)\|m b\|=O_k(\beta^{-1/4})\)，取够大的固定邻域。每一项只涉及有限路近邻，故将未微分的 \(b\) 与力留在同一平方内合法。第二式同样分部，落在测试上的费用至多
\(C_U\|A b\|(\|H\|+\|b\|)=O_k(\beta^{-1/4})\)，主项由 TA18。没有将力的协方差与 \(b\) 的 Gram 先行独立化。

对多项式 \(\varphi\)，将 \(\varphi(A)\) 移至测试一侧。此处还可直接以乘积 \(\varphi(A)T_U(b)\) 在 TA19 中分部，测试导数仍有同一估计，平坦符号为 \(\varphi(r)U\)。故
\[
 \beta\|\varphi(A)A b\|^2
 \ge 2[\varphi(r)\mathcal V,U]_b-[U,UK]_b-o(1).
\]
取 \(G_N(r)=16^{-1}\sum_{j=0}^{N-1}(1-r/16)^j\)，\(U=G_N(r)\varphi(r)\mathcal V\)。转到起点后它是有限路乘子，也可直接从 TA17–18 的局部表达看出。先固定 \(N\)，最后送 \(N\to\infty\)。由 \(\mathcal V K=r\mathcal V\) 和 \(0\le rG_N\le1\)，得到下端
\([\,\varphi\mathcal V,\varphi\mathcal V/r\,]_b-o(1)\)。被积式由常数乘 \(\sum|v_i|^2\) 所控。TA10 提供连续函数的一致多项式逼近。

两部分一纯虚一实，其平方无交叉。直接取色块 Frobenius 范数得
\[
 \frac{\|\mathcal V\|_{\rm HS}^2}{r}
  =\sum_i a_i^2\|B_i\|_{\rm HS}^2+
     2\|w\|_{\rm HS}^2/r+\tfrac14\sum_i(r-s_i^2)\|B_i\|_{\rm HS}^2 .
 \tag{TA20}
\]
\(w\) 中异向项关于一坐标奇，积分为零。用 \(\|B_i\|_{\rm HS}^2=8|v_i|^2\) 和置换对称性即得 TA15。TA16 以支撑在开区间内的连续 \(\varphi\) 从下逼近 \(\mathbf1_I/r\)。这两个推论的次序均为先选固定测试，再取原格极限。

## 6　合并读法、限度与复算

* [TI2、6、14](math_tools/handoffs/2026-12-15/physical-tail167/IDENTITY.md) 给高频等式。对同一原表按 [IR4](math_tools/handoffs/2026-12-15/physical-inner167/README.md) 选定的辅助时刻先平均标量再求梯度，TA16 的每个固定正频带都能取等。对单一时刻保留大曲率集的显式差额。若在 CF33 最后平台之前先作 [IR53、71–76](math_tools/handoffs/2026-12-15/physical-inner167/README.md) 的条件重抽，IR53 也可消去单一时刻的这项差额。IR79 在另一辅助时长上延长了失配检验。
* [TC1、2、14、18、21](math_tools/handoffs/2026-12-15/physical-tail167/CORRECTOR.md) 是另一条独立应用，从 TA2、TA14 直接出发。令 \(C=B+d_0d_0^*\)。在完整原梯度上有
\[
 \beta\|C^2 b\|^2=288\|b\|^2+o(1),\qquad
 \beta\|C(C^2 b-V(b)Z_S)\|^2=O_k(\beta^{-1/2}).
\]
\(V\) 只读固定邻域，对 \(b\) 线性。有限格上以这个校正的转置作速度矩阵并补一份小的全秩动量，即得 TC21 的必要运行长度。首末原标签匹配率若降至 \(X^{-\tau}\)，同一可逆整步重复 \(k'\) 次，在所给的小步范围内必须有 \(k't_{\rm run}^2\ge c_\tau\beta^{3/2}XL^2\log X\)。付的是预定局部运动的费用，不能将这个下端反作混合上端。它也没有给低温全迹任何实测值。
* [SE56–58](math_tools/handoffs/2026-12-15/physical-sector167/README.md) 继续检验全零标记堆积，用三次换轴的条件将真近零根的二阶质量送至墙读数。该稿中的 \(X\) 为一条物理边长。有限张墙能绕满两条边，仍须是该稿指定的分离几何。不得任意增厚为整片。[RP54–62](math_tools/handoffs/2026-12-15/physical-replica167/README.md) 用同一短窗内相差四格步的两只热圆，提出无预置热秩的打乱时长试验。该条件路线只看原热周期，和 TC21 的辅助运行长度分开。[RP67、80–82](math_tools/handoffs/2026-12-15/physical-replica167/README.md) 另给只用普通短圆加半移和回返试验的乘积判据，含首项等号。

**物理对照。** 在紧 \(U(1)\) 中 \(\operatorname{ad}_v\) 恒为零，三份独立 Maxwell 仍为零，TA20 的正系数、TC14 的 288 均不随颜色数搬过去。任意先验配上三维叉积也无法替代原场的逐点微分 Gauss 和第三阶导数。即使在基本 \(SU(2)\) 本身，这些局部结果也未排除无质量相。自由纵向模 \(E=2\pi/x\) 在方盒 \(x=Y\) 给 \(YE=2\pi\)，在固定 \(Y,Z\) 后让 \(x\to\infty\) 则趋零。这里不作两极限互换。Banks–Zaks 与带热边界的 \(\mathcal N=4\) 模型有额外物质作用，TC3、7 只核原纯规范权；仅有非零色括号并不足以排除共形饱和。固定 \(Z=1/T_c\) 的三维 Ising 解禁闭临界盒也没有一致衰减假设。本轮没有把任意固定 \(Z\) 上的有限周长结论外推为所有横截面正隙。尚缺同史实际热表的充分上端或原运动的相反动力学界。

**离线复算。** 在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -I -B check.py`。只用 Python 和 NumPy，固定种子，不读生产场，不联网。随机四元数四维格上按真面作用分别算右架导数和周期差，检查点规变化、TA11、TC1、5、8。在 \(4^4\) 平坦格上用实空间三阶导数反核 Fourier 相位。320 组一般频率另设漏起点相位、漏三阶张量两个失败对照。Laurent 多项式的常系数给 TC14 的 288，80 项随机游走积分包围 \(17.1725267\le c(1)\le17.1735539\)。另以 180 组不对易对角修正、三阶局部乘积复核 TC19–20。校准与符号反例只检验有限代数。各项极限、原律估计和物理量词由正文给出。
