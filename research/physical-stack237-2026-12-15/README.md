# 第 237 轮　固定同一张时间片，比较所有窄带

2026-12-27。主稿 STK。[输入、复算与分工](math_tools/handoffs/2026-12-15/physical-stack237/INPUT.md) · [带内自由场](math_tools/handoffs/2026-12-15/physical-bandfree237/README.md) · [带内路径](math_tools/handoffs/2026-12-15/physical-bandpath237/README.md) · [相交的多尺度带](math_tools/handoffs/2026-12-15/physical-overlap237/README.md)

给一个原场加上 [RIB29](math_tools/handoffs/2026-12-15/physical-ribbon236/README.md) 前的墙标记，在标记发生时取一张完整时间片的边缘。对这个真密度开平方，得到下文的 \(f\)。它与试验的带宽、选址、份数和辅助时间都无关。若 [RIB §1](math_tools/handoffs/2026-12-15/physical-ribbon236/README.md) 的物理合取成立，有两项同时必要的条件。

* \(k\langle f,(I-S)f\rangle\) 有界，\(S\) 是普通单格时间传递，除过首根。
* 把 \(f\) 放在一条长 \(s\) 格的原时间段两端，中间插入给定两壁和残行的交换谱分数 \(z\in[0,1]\)。对任意预定的小正宽 \(s/k\to l\)，整段相对单位振幅的损失最多为 \(C l\)。同一个 \(C\) 适用于任意这样的有限表。

可以把未测出的 \(f\) 去掉，得一条普通自伴算子的顶谱判据。也可以把边界间的整张联合表留下，直接支付互信息和最小预测误差。关键是 [RIB34](math_tools/handoffs/2026-12-15/physical-ribbon236/README.md) 给出了对公共资料的单侧**测度**支配。将它取交后再归一，可保留两壁及中间所有分点，不必假定标记下的场仍具有 Markov 性。反向仍须证明原作用下的一个损失下界。

## 1　同一原圆上的三个对象

用 [RIB1、14、22–34](math_tools/handoffs/2026-12-15/physical-ribbon236/README.md) 的设定。基本表示 \(SU(2)\)，正键概率 Haar，权 \(\exp[-\beta\sum_p(1-\Re U_p)]\)，正面各一次，实部为半迹。普通圆 \((t,x,y,z)=(4,4,8,32)k\)，所有时间键、点规、Gauss 投影和全迹保留。\(P\) 为其概率律。整片 \(X_j\) 包含 \(t=j\) 的三向空间键，底为乘积 Haar \(dx\)。一步传递 \(S\) 取两端各半磁面，\(S^i\) 积掉全部内片及连接时间键，\(Z_i=\operatorname{Tr} S^i\)。已按顶根归一，\(S\) 保正、正半定，\(\|S\|=1\)。内段任意有界非负插入按同一段测度积分。以下所有开平方取非负根。

物理合取沿普通 S1 的同一裸史、原提取、指定支撑相及四体积扣除。空间 \((4,8,32)u_j\)，单位热长的谱概率为 \(p_i\)，有 \(X=(\sum p_i^2)^{-1}=O(1)\) 及 \(X\sum_i p_i(Xp_i-1)^2=O(1)\)，另有 \(u_j^4P(\infty,u_j,u_j,u_j)\) 正峰、全部相应首分量内 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 固定开窗信号消失。记 \(k=u_jd_N,\ u_j=2^j u_0\)，\(\beta\to\infty,\ \beta=O(\log k)\)。先固定全部物理比例、菜单、阈值、正余量和相容取整，再迟外盒、各盒内充分细格，再增 \(j\)，辅助长管最后。\(o_{\rm v}(1)\) 指星上限后才送标记截断 \(\epsilon\downarrow0\)。用 [BU3–4](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 及 \(t,x\) 对换，在此提取每个固定正比例的 \(Z_{\lfloor bk\rfloor}\) 有有限上端。

取 \(x=0\) 墙，\(H\) 是 [RIB29 上方](math_tools/handoffs/2026-12-15/physical-ribbon236/README.md) 由整个首簇投影的对角与单位热长对角之比给出的可见并事件，逐格严格对 \(t\) 平移不变。在相应提取
\[
 p=P(H)\to_{\rm v} p_* = p_{\rm vis}(4)>0,\qquad
 f(x)^2\,dx=P(X_j\in dx\mid H),\quad \|f\|_2=1 .                 \tag{STK1}
\]
沿充分迟的格取 \(p>0\)。此 \(X_j\) 与谱数 \(X\) 用下标区分。\(f\) 对点规不变，因墙上的两个对角对点规不变。逐格还有
\[
              p\, f(x)^2\le S^{4k}(x,x)/Z_{4k}.                 \tag{STK2}
\]
这是普通真圆上的条件边缘。后文既不用一个独立的有利端点分布，也不用第 117 轮的抽象正矩阵代替实际短段。

### 1.1　插入核的支撑

在 \(t=t_i\) 的 \(0\le x\le2k\) 行取 [RIB11](math_tools/handoffs/2026-12-15/physical-ribbon236/README.md) 的口 \(G_i\)，含 \(a_i<x<b_i\) 的 \(y,z\) 键及 \(a_i\le x<b_i\) 的正 \(x\) 键，绕满 \(y,z\)。整行扣口为 \(R_i\)。取 \(d_i\) 为充分小的固定正比例，按起点 \(|t-t_i|\le d_i\) 归属私带，其内 \(R_i\) 例外公开。小框、两肩、中心、四列与半宽均守 RIB1、14、22 的比例和余量。各私带之间有固定正宽。把所有私带外正键记为 \(W\)，给 \(A=(W,(R_i)_i)\)。在每带 \(r_i\ge2\) 份独立真补场上用 RIB22–24、34 的算子。具体取 \(4h_i+2<d_i,\ h_i\asymp k,\ j_i=\lfloor h_i/2\rfloor\)，在 \(x=a_i-3h_i,b_i+3h_i\) 两侧各积掉半宽 \(j_i\) 的开段（含连接纵键），对两口间私键的循环换名取外部可读、沿轨道无权和为零的函数的正交投影 \(U_i\)。取
\[
 \mathcal L_i=(U_i+P_{i,0}+P_{i,1}+P_{i,2}+P_{i,3})/5,\quad
 \nu_i=\langle1,\ \mathbf1_{(1-\alpha_i/k^2,1)}(\mathcal L_i)1\rangle,\quad
 z_i=1-(1-\nu_i)^{1/r_i}.                                      \tag{STK3}
\]
\(P_{i,c}\) 是只动私键的整色热浴，四色表随带平移。可用 \(\mathcal L_i^{\lfloor c_i k^2\rfloor}\) 或 \(U_i\) 代替指示投影，\(\alpha_i,c_i>0\) 固定。允许在相同公共资料上按 RIB34 取有限菜单最小 \(z_i\)。私带外与私键共面的给定量，仅需在 \(t_i-d_i-1\) 层的下壁及其出发时间键、\(t_i+d_i+1\) 上壁和 \(R_i\) 中读。上壁出发的时间键没有私键共面。有限幂可测，谱读数可用连续函数再用多项式逼近。故整个 \(z_i\) 是一条长 \(s_i=2d_i+2\) 的时间段的有界非负插入。

令 \(T_i\) 为带 \(z_i\) 的上述段核，两端壁外可另留预设的空隙，计入 \(s_i\)。允许在表中夹普通空段 \(z_i=1\)。对任意实 \(v,w\)
\[
 0\le T_i(x,y)\le S^{s_i}(x,y),\qquad
 |\langle v,T_iw\rangle|\le\langle |v|,S^{s_i}|w|\rangle
                              \le\|v\|_2\|w\|_2 .                 \tag{STK4}
\]
比较在逐核意义。即使 \(T_i\ne T_i^*\) 也可用。两壁半磁各计一次，相邻段拼接恢复整层磁权。\(U_i,\mathcal L_i\) 的谱与 \(S\) 的谱属于不同空间。

取一串这种段，时间坐标为 \(n_0,\ldots,n_m\)，\(s_i=n_i-n_{i-1}\)，补弧 \(g=4k-\sum_i s_i\) 至少固定正比例。令 \(X_{\rm sk}=(X_{n_0},\dots,X_{n_m})\)，所有分点仅取公开整片。记 \(M=P(H,X_{\rm sk}\in\cdot)\)。用 STK3 所附的条件补场计算分数，然后在**普通**原圆上积分。
\[
 \begin{split}
 dQ(x_0,\ldots,x_m)&=\frac{S^g(x_m,x_0)}{Z_{4k}}
                    \prod_{i=1}^m T_i(x_{i-1},x_i)\prod_{i=0}^m dx_i,\\
 \eta=\int (dM-dQ)_+&\le E_P\big[P(H\mid A)-\prod_i z_i\big]_+
                         =o_{\rm v}(1).                        \tag{STK5}
 \end{split}
\]
第一行是 \(P\prod_i z_i\) 的分点推前，未归一。第二行用分点属于 \(A\) 和 RIB34，只须带数固定。全为空段时逐格有 \(\eta=0\)，分点数可以随格增长。若以另一个局部权替代某个 \(z_i\)，给该段的真实资料平均后不小于 \(z_i\) 也足够，须按段独立增广。只给普通无条件均值不能这样换。

## 2　先截共同质量，再分解熵

下列计算逐有限格成立。只需 STK1 的等边缘及 STK5 两行，\(\eta<p\)。设
\[
 b=p-\eta,\quad R=(M\wedge Q)/b,\quad
 R_i(dx)=f_i(x)^2dx,\quad D(x)=\sqrt{S^g(x,x)},\quad
 \omega(dx)=D(x)^2dx/Z_g.                                     \tag{STK6}
\]
此节 \(R_i\) 表第 \(i\) 个分点边缘，和残行无关。取交相对共同底逐点做。\(M/p=(b/p)R+(\eta/p)R'\)，由此
\[
 \|R_i-f^2dx\|_{\rm TV}\le\eta/p,\qquad
 \|f_i-f\|_2\le\sqrt{2\eta/p},\qquad
 0<S^g(y,x)\le D(y)D(x).                                       \tag{STK7}
\]
TV 用半一范。最后一项用正半定核的 Cauchy，不要求 \(g\) 偶。紧格正连续传递给严格正的对角。记相邻两点联合为 \(R_{i-1,i}\)，令
\[
 \begin{split}
 J_i(dx\,dy)&= f_{i-1}(x)T_i(x,y)f_i(y)\,dx\,dy,\quad
 w_i=J_i(1),\quad \widehat J_i=J_i/w_i,\\
 \mathcal C(R)&=\sum_{i=2}^m I_R(X_{n_i}:X_{n_0},\ldots,X_{n_{i-2}}\mid X_{n_{i-1}}),\\
 L(R)&=E_R\log\frac{D(X_{n_0})D(X_{n_m})}
                              {S^g(X_{n_m},X_{n_0})}.
 \end{split}                                                    \tag{STK8}
\]
从 \(R\le Q/b\) 得 \(0<w_i\le1\)。用 \(D_{\rm KL}\) 表两概率间的 KL。则
\[
 \boxed{\begin{split}
 &\sum_{i=1}^m\big[-\log w_i+
           D_{\rm KL}(R_{i-1,i}\Vert\widehat J_i)\big]
     +\mathcal C(R)+L(R)\\
 &\quad+\tfrac12D_{\rm KL}(R_0\Vert\omega)
         +\tfrac12D_{\rm KL}(R_m\Vert\omega)
     +E_R\log\frac{dQ}{b\,dR}
       =\log\frac{Z_g}{b Z_{4k}} .
 \end{split}}                                                  \tag{STK9}
\]
每项非负，包括最后一项。若 \(Q\) 在 \(R\) 外有质量，仅在 \(R\) 的支撑上取导数。没有用缩小概率集来直接比较 KL。

**证明。** 记密度 \(\rho_i=f_i^2,\ \rho_{i-1,i}\)。从第一点出发按真实相邻条件律生成的链密度是
\[
 \overline\rho=\frac{\prod_i\rho_{i-1,i}}
                       {\prod_{i=1}^{m-1}\rho_i}.
\]
\(E_R\log(dR/\overline\rho)=\mathcal C(R)\)。将
\(\sum_i\log[\rho_{i-1,i}/(f_{i-1}T_i f_i)]\)
相加，中间点的两个半对数合成一个全对数，余下 \(-\log(f_0f_m)\)。再加两端半 KL、\(\mathcal C\) 和 \(L\)，得
\(E_R\log(dR/dQ)+\log(Z_g/Z_{4k})\)。最后用 \(dQ\ge b\,dR\)。对每个固定格所有边缘密度有界，\(\int \rho|\log\rho|\) 有限，片间的 \(-\log T_i\) 在 \(R\) 下由 \(R\le Q/b\) 和 \(t|\log t|\) 在有界区间有界可积。式子允许插入在部分点上为零。若两侧端点边缘相同也不能删掉相邻项中的两份半密度。

### 2.1　保留相邻表的版本

不必计算交测度。记
\[
 P_i^H=P((X_{n_{i-1}},X_{n_i})\in\cdot\mid H),\qquad
 J_i^f(dx\,dy)=f(x)T_i(x,y)f(y)dx\,dy,\quad
 w_i^f=J_i^f(1).
\]
取固定的有限段表，含固定数目的普通空段。令
\[
 B_g=\log\frac{Z_g}{p Z_{4k}} .
\]
则
\[
 \begin{split}
 \sum_i-\log w_i^f&\le B_g+o_{\rm v}(1),\\
 \sum_i\left[-\log w_i^f+
           2\|P_i^H-J_i^f/w_i^f\|_{\rm TV}^2\right]
          &\le B_g+o_{\rm v}(1).                               \tag{STK10}
 \end{split}
\]
证明先用 STK9 得 \(w_i\ge b Z_{4k}/Z_g\)，有统一正下端。由 STK4、7，插入核逐项非负，\(J_i\) 与 \(J_i^f\) 的一范数差至多 \(2\sqrt{2\eta/p}\)。归一后用 Pinsker 即得。更一般可把式中第二项换成
\[
      E_{P_i^H}V_i-\log E_{J_i^f/w_i^f}\exp V_i                 \tag{STK11}
\]
对任意逐格一致有界的两端实函数，同时保留左边的对数项。可另保留 STK9 中其余项在 **\(R\)** 下的值。有限上限不能把 \(R\) 下未截的 KL 直接换成 \(P(\cdot\mid H)\) 下的 KL。

## 3　共同的低能时间片

先取 \(g=2k\) 以及 \(2k\) 个相邻原格空段。没有取交损失。STK9 逐格给
\[
 \begin{split}
 B&=\log[Z_{2k}/(pZ_{4k})],\\
 k\langle f,(I-S)f\rangle
     &\le -k\log\langle f,Sf\rangle\le B/2,\\
 \|\mathbf1_{\{k(I-S)>D_0\}}f\|^2&\le B/(2D_0)
                   \qquad (D_0>0).
 \end{split}                                                   \tag{STK12}
\]
特别是实际时间能量 \(E=-k\log\lambda(S)\) 超过固定 \(D_0\) 的质量至多 \(B/[2k(1-\exp(-D_0/k))]\)，零根算无穷。不能据此声称无截断的 \(E\) 均值有界。把 \(g/k\) 换成任意 \(0<c<4\) 还可用 \(B_g k/(4k-g)\) 替代 \(B/2\)。定 \(D_0\) 后先细格，按 \(-k\log S\le D_0\) 保留的方向维数至多 \(e^{D_0} Z_k\)。

### 3.1　同一个 \(f\) 给每一条带

设一种带的最短测量段长 \(s=2d+2\)，\(s/k\to l\in(0,1)\)，其余余量正。对任意固定 \(m\) 满足 \(ml<4\)，用 \(m\) 次相同插入，中间加预定的正宽间隔，总占长小于 \(4k\)，余长 \(g\)。则由 STK10、STK4
\[
  -\log\langle f,T f\rangle\le B_g/m+o_{\rm v}(1),\qquad
     1-\langle f,T f\rangle\le 1-e^{-B_g/m}+o_{\rm v}(1).       \tag{STK13}
\]
段以同样的颜色配置随原格平移，应用 STK1。无需 \(T\) 正半定。取 \(m=\lceil 2/l\rceil-1\)，则 \(m\ge2,\ 2m/(m+1)\le ml<2\)。总内间隔取小于 \((2-ml)k/2\)，充分细格 \(g\ge2k\)。因 \(ml\ge4/3,\ Z_g\le Z_{2k}\)，有
\[
 \begin{split}
 \frac{k}{s}\langle f,(I-T)f\rangle
  &\le \tfrac34 B+o_{\rm v}(1),\\
 \frac{k}{s}\int f(x)(S^s-T)(x,y) f(y)\,dx\,dy
  &\le \tfrac34 B+o_{\rm v}(1).                                      \tag{STK14}
 \end{split}
\]
\(B\) 只用一只短迹比及标记概率，所有宽度共用。第一行左边是普通段自身的损失与第二行之和。分数是振幅的乘子。按两端有 \(f\) 的真时间段归一后，中间 \(1-z\) 的均值还要除以 \(\langle f,S^s f\rangle\)，它至少为 \(\exp[-s B/(2k)]\)，由 STK12 和谱 Jensen 得。任意有限菜单**同时**用 STK1 这一张片。先逐个固定小 \(l>0\)，再在结论中取 \(l\downarrow0\)。式中没有逐裸格对趋零带宽的一致余量。

### 3.2　带内所有路径都可支付

记给 \(x,y\) 后普通段真桥为 \(B_{xy}\)，\(\zeta=E_{B_{xy}}z\)。以 \(B^z_{xy}=z B_{xy}/\zeta\) 表给两端的加权桥。在 \(J_i^f/w_i^f\) 下\(\zeta=0\) 的桥不出现，在对应零集取任意约定。更强地，把 STK5 的分点加上每段中形成 \(z_i\) 的**全部公开资料** \(Y_i\)，相接截面只给一次。\(Q\) 在内段的条件部分恰为 \(B^z_{xy}\) 向 \(Y_i\) 的推前。STK9 的计算多出非负的条件 KL。确切地，将取交后的概率改记 \(R^+\)，\(R\) 为其分点边缘，\(b\) 为新取交质量，在 STK9 左再加
\[
 E_R D_{\rm KL}\!\left(R^+(dY\mid X_{\rm sk})\ \middle\Vert\
             \bigotimes_i (B^z_{x_{i-1},x_i})^{Y_i}\right),      \tag{STK15}
\]
最后的对数比也改为全资料上的比。由先以合并的边缘取乘积、再用条件 Jensen，STK10–11 因此对含 \(Y_i\) 的段表也成立。尤其以 \(z_i=1\) 取全空段时可以把整个原场时间路径作 \(Y_i\)，且不需取交。用非平凡分数时不能擅加未报的私变量。若要在两端与 \(Y_i\) 后再按普通真条件补私场，需给两律同补，未必复原给 \(H\) 的私场。

### 3.3　只用零动量、中心偶的物理空间

可以使试函数严格空间平移不变。令 \(h_x\) 是在第 \(x\) 张纵墙读同一个 \(H\) 的事件乘子。其在距离 \(j\) 的乘积概率是
\(\operatorname{Tr}(h_0 S_x^j h_0 S_x^{4k-j})/Z^x_{4k}\)，\(S_x\) 表沿 \(x\) 的单步传递。展开后每对谱项系数为模平方，关于 \(2k\) 对称并在那里取最小，零根在端点按零次幂一处理。由 [EA6](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 和 RIB29 的全并替代
\[
 \sup_j P(h_j\ne h_0)\le P(h_{2k}\ne h_0)=o_{\rm v}(1).
                                                                    \tag{STK16}
\]
在 \(y,z\) 两向已经严格平移不变。取长度 \(4k\) 的 \(x\) 平移群 \(\mathcal T\)，定义
\[
 F=\sqrt{|\mathcal T|^{-1}\sum_{a\in\mathcal T}(f\circ a)^2},
 \qquad \|F-f\|_2^2\le p^{-1}\sup_j P(h_j\ne h_0).                \tag{STK17}
\]
估计用密度的一范数。\(F\) 仍满足 STK2。对 \(S\) 用向量 Cauchy 逐点得 \(\langle F,SF\rangle\ge\langle f,Sf\rangle\)，因为 \(S\) 核非负且与平移对易。故 **STK12** 的单格能量仍逐格成立。在全部固定比例段上 STK13–14 中 \(f\) 同时换成 \(F\) 的误差为 \(o_{\rm v}(1)\)。这里没有把 STK17 的无速度误差乘以 \(k\)。

\(x\) 向中心薄片可选在任意固定的纵键层，\(H\) 只读横键，原律也不变。\(y,z\) 向中心薄片在 \(x\) 墙上与 \(S_x\) 对易，因 \(D^2\) 取完整首簇且分母也是传递对角，标记不变。由此 \(F\) 在点规、全空间平移及三向中心群的不变子空间 \(\mathcal H_0\) 中。它不要求各个谱方向都为正。将 \(\mathcal H_0\) 的正交投影记作 \(P_0\)，用群平均定义。

## 4　去掉标记，把反向问题交给实矩阵

在同一菜单选带 \(i=1,\ldots,n\)。各带给普通测量段两侧再各留 \(b_i\) 格空隙，\(b_i/k\to \delta_i>0\)，总长度 \(s_i\) 满足 \(s_i/k\to l_i\in(0,1)\)。空隙算入 \(s_i\)，因而 STK13–14 对含空隙的插入直接可用。记**未加空隙**的插入为 \(T_i^{\rm in}\)，定义
\[
 A_i=P_0 S^{b_i}\frac{T_i^{\rm in}+(T_i^{\rm in})^*}2 S^{b_i}P_0,
 \qquad c_i=k/s_i.                                               \tag{STK18}
\]
在 \(\mathcal H_0\) 上 \(A_i\) 是自伴收缩，允许有负特征值。两空隙使得可以用正宽的普通物理谱截断。取
\[
 \begin{split}
 \Pi_D &= P_0\mathbf1_{[e^{-D/k},1]}(S),\qquad
       1\le\operatorname{rank}\Pi_D\le e^D Z_k,\\
 \|A_i-\Pi_D A_i\Pi_D\|&\le 2e^{-Db_i/k}.                       \tag{STK19}
 \end{split}
\]
第一式含严格正核的唯一正顶根。第二式在左或右去一次尾，用剩下各因子的范数不超过一。每格 \(D>0\) 可任取，应用时可在有限菜单后固定。无余隙的核未得算子范数小尾，§4.3 另给试向量版本。

取 \(a_i\ge0,\ \sum_i a_i=1\)，\(a_i\) 此处是比较权，不再指口端。定义
\[
 \begin{split}
 G_D(a)&=\left.\sum_i a_i c_i(\Pi_D-\Pi_D A_i\Pi_D)
                            \right|_{\operatorname{ran}\Pi_D},\\
 L_D(a)&=\min\{\lambda_{\min}(G_D(a)),\ \sum_i a_i c_i\}
                  -2\sum_i a_i c_i e^{-Db_i/k} .
 \end{split}                                                     \tag{STK20}
\]
那么物理合取要求
\[
 \boxed{\ \limsup_* \left[\sup_{a} L_D(a)
                    - \tfrac34\log\frac{Z_{2k}}{r}\right]\le0.\ }       \tag{STK21}
\]
\(r\) 是 [BU3](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 在本次提取上的首簇根数，不是副本数。不识别 \(r\) 时可用 \(1\) 给较弱界。确实，对任意单位 \(F\in\mathcal H_0\) 用 STK19 替换各插入，再在 \(\Pi_D\) 内外分开，\(\sum_i a_ic_i\langle F,(I-A_i)F\rangle\ge L_D(a)\)。取 STK17 那一个 \(F\) 用 STK14，误差受有限表最大误差控制，允逐格取最有利的 \(a\)。更具体地，在 \(H^c\) 上 [RIB29 前](math_tools/handoffs/2026-12-15/physical-ribbon236/README.md) 的首簇对角至多为 \(\epsilon\rho\)，且 \(\int\rho=1\)。故逐格 \(pZ_{4k}\ge\sum_{j\le r}\lambda_j(S_x)^{4k}-\epsilon\ge r-o_{\rm v}(1)\)，这里用 BU3 及 \(x,t\) 相等而换轴同谱。送标记限后 STK21 两边都不含 \(H\)。在只有 \(p_*\) 时，可保留 \((3/4)\log(Z_{2k}/(p_* Z_{4k}))\)。若用每带最大可放的带数与实际 \(g\)，可按 STK13 逐项保留不同上端。

### 4.1　另一条只查普通整圆的检验

不用截断，也不用识别空间扇区。定义 \(C=\sum_i a_i c_i,\ q_i=a_ic_i/C\)，用 STK18 去掉 \(P_0\) 后的核记作 \(\mathscr A_i\)，令 \(\mathscr A=\sum_i q_i\mathscr A_i\)。必要条件是
\[
 \lambda_{\max}(\mathscr A)\ge
    1-\frac{3B/4+o_{\rm v}(1)}{C}.
\]
任选正整数 \(N\)，取 \(2N\) 个独立索引 \(I_j\sim q\)，各自独立公平选正走或反走。按顺序拼一只周长 \(W=\sum_j s_{I_j}\) 的**普通**时间圆，空间仍为原空间。每个插入按抽到的方向只读本段，反向要连时间键取逆及切口一同反射。则
\[
 \boxed{\ E_{I,\pm}\big[Z_W\,E_{P_W}\prod_{j=1}^{2N} z_{I_j}^{\pm}\big]
         =\operatorname{Tr}(\mathscr A^{2N})
      \ \ge\ \left[1-\frac{3B/4+o_{\rm v}(1)}C\right]_+^{2N}. \ }    \tag{STK22}
\]
对每个词分别按真实周长付全迹。相邻两段无余量时也可拼，因这一步只乘已形成的核。它未在新圆调用 STK5，未要求新圆有可见标记。普通真实时间乘积下若能把式左严格压低到右侧以下，即可排该合取。取掉标记时仍可用 \(\log(Z_{2k}/r)\) 替代 \(B\) 加 \(o_{\rm v}(1)\)。

固定菜单、偶幂先定。各 \(s_i/k\to l_i\)，若 \(q_i\) 固定，\(\bar l=\sum q_i l_i\)，则 \(1/C\to\bar l\)。例如同宽段 \(\bar l\downarrow0,\ 2N\bar l\to T\)，每个菜单先取完整极限，\(B\) 的同史上限不超过 \(B_*\)，便得
\[
                  \liminf E_{I,\pm}\big[Z_W E_{P_W}
                       \prod z_{I_j}^{\pm}\big]\ge e^{-3 T B_*/4}. \tag{STK23}
\]
可令 \(T>4\)，没有长圆上指数不变的免费结论。不同长度混拼时这里的 \(T\) 只表示平均长度，按词的 \(Z_W\) 仍在期望内。原时间核沿 \(t\) 真实走过 \(W\) 格；单带内部用的辅助热浴次数与 \(W\) 没有换算关系。

### 4.2　有限反查怎样包误差

在两份、固定倍数幂版本，取 [BPT5](math_tools/handoffs/2026-12-15/physical-bandpath237/README.md) 的每批 \(N_0\) 条独立路径，令
\(\widetilde z_i=1-E[Y_i\mid A]\)。则
\[
 0\le\widetilde z_i-z_i\le\sqrt{2/N_0},\qquad
 \|\widetilde{\mathscr A}_i-\mathscr A_i\|\le\sqrt{2/N_0}.         \tag{STK24}
\]
第一项逐边界成立，第二项用 STK4。故 STK20 的最小值至多变动 \(C\sqrt{2/N_0}\)。若用 STK22，逐词替代只会升高左边，误差至多 \(Z_W\min(1,2N\sqrt{2/N_0})\)。同一原路径上对各次出现独立重置增广，内层可直接用 \(1-Y_i\) 的乘积。仅算到单批命中并不能估计整个物理核的算子误差。

若在 \(\Pi_D\) 中用已证误差的实矩阵 \(\widehat A_i\) 替代 \(\Pi_D A_i\Pi_D\)，算子范数误差为 \(e_i\)，STK20 末项再扣 \(\sum_i a_i c_i e_i\)。一个能逐有理数核验的充分违反条件是，给 \(B\) 的一个真上端 \(B^+\)，找到一组固定菜单、\(a_i,D\) 和有正余量的 \(b>3B^+/4\)，满足
\[
 \sum_i a_i c_i(I-\widehat A_i)\succeq
      (b+\mathcal E) I,\qquad C\ge b+\mathcal E,\qquad
 \mathcal E=\sum_i a_i c_i(e_i+2e^{-Db_i/k}).                   \tag{STK25}
\]
需在同史提取强制这种违反。可用区间算术和有理平方分解核最后一步。尚欠真实谱压缩、系数及其误差。若不知道矩阵坐标，还可对未限扇区的混合核以 STK22 反查。仅在固定裸格满足一个数值阈值不够。

### 4.3　不放额外空隙的有限矩阵

STK20 里的最小值有一个冗余项。取普通正顶根，它属于 \(\Pi_D\)，对每个 \(A_i\) 的二次型非负，故 \(\lambda_{\min}(G_D)\le C\)。原矩阵仍必须是精确的，扰动矩阵继续保留两项较小者更稳妥。

允许 \(b_i=0\)。令 \(B_0=[\log(Z_{2k}/r)]_+,\quad q_D=\min(1,\sqrt{B_0/[2k(1-e^{-D/k})]})\)。由 STK12、17
\[
         \|(1-\Pi_D)F\|\le q_D+o_{\rm v}(1).                    \tag{STK26}
\]
在 STK20 的第二行和 STK25 的 \(\mathcal E\) 中，\(2e^{-Db_i/k}\) 可换为 \(2q_D e^{-Db_i/k}\)，因两次去尾各有一端遇到这个向量。也可用下式避免一阶截断损失。若 \(q_D<1\) 有固定余量，则
\[
 \sqrt{\lambda_{\min}(G_D)}\sqrt{1-q_D^2}
 \le \sqrt{3B_0/4}+\sqrt{2C}\,q_D+o_*(1).                        \tag{STK27}
\]
将 \(\mathcal G=\sum_i a_i c_i(I-A_i)\) 限于 \(\mathcal H_0\)，有 \(0\le\mathcal G\le 2C I\)。在 \(\mathcal G^{1/2}\Pi_D F\) 上用三角不等式即可。左、右都不含标记，故在末步送去标记误差。给定有限菜单后取 \(D\) 大可使两种修正都小。减薄菜单时 \(C\) 可能上升，且 \(e^D Z_k\) 可能很大。

### 4.4　判据的边界

1. 同一小带宽上的多种检验可在 STK3 **先**取最小分数，只许共用同一 \(A\)。异宽则可在 STK20 的实矩阵里按任意凸权组合。一般不能把每个 \(A_i\) 的最大特征值单列，又声称有一个共同单位方向。例 \(A_1=\operatorname{diag}(1,0), A_2=\operatorname{diag}(0,1)\)，最大根各为一，均权和只有一半。用对角不动的普通传递、按所见状态插入可实现，亦可作正逼近。
2. [BFR1、18](math_tools/handoffs/2026-12-15/physical-bandfree237/README.md) 给实标量与三色非紧 Maxwell 的两端对照。先固定一条允许的正宽，取小到足够的固定 \(\alpha\)，该带的硬谱质量恒为零，不能通过 RIB31。若固定 \(\alpha\) 后不断缩带，特定自由场反而会得到几乎全满的数值。没有将这项符号判别拓展到紧致 \(U(1)\)。自由纵模在方盒 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y\) 后沿 \(x\to\infty\) 趋零。
3. STK9 和 STK22 只用一般正核及标记输入，不能单独区别伴随 Banks–Zaks 候选、热边界 \(\mathcal N=4\) 共形例，也不在固定物理厚度 \(Z_c=1/T_c\) 的三维 Ising 解禁闭点建立同样的输入。这里增长的是指定比例的所有物理边。若要从反向下端排除本支，还须用原四维等方纯 Wilson 的作用和真同史误差。未推出全相质量间隙。
