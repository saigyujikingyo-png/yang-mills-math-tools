# 移动的真实截面、原场预测与截断配对

2026-12-17，EX45–58。结论用在 [PRESS.md](PRESS.md)。四维基本 \(SU(2)\) 单面 Wilson，四边同长 \(L\)，\(8\mid L\)，\({\cal D}=\beta^{-1/2}d\)，正边概率 Haar，单位三球右架 \(v_e U_e\)，\(\rho\propto e^{-\beta S}\)。采用 [共同输入 (54)–(60)](../physical-stride168/INPUT.md)、[CF1](../physical-clock160/README.md) 平移多数版及 [原提取](../../2026-12-12/physical-rg83/INPUT.md)。设 \(Z_*=XL^2,\ E_i=Z_*H_i\)。先定有限物理前缀和误差，在同史充分晚外盒内取各自充分细的相容裸格，最后沿普通 S1 无界支增大物理层。这里 \(X\to\infty,\ \log L\asymp\beta,\ \log X\le\beta\)。全部辅助变量在这一只原格上用。下文的 \(C\) 可依赖固定的窗端及所选余量。

## 1　两端号和可同时使用的列

记 \(a=L/8,\ A=A(U_{-a},U_a),\ A'=A(U_{3a},U_{5a})\)，这里 \(U_t\) 只读该时间的全部空间边。记 \(p_j=\Pr(A=j),\ I_j=\mathbf1_{A=j},\ I'_j=\mathbf1_{A'=j},\ {\mathsf A}_j=I_j/\sqrt{p_j}\)。从头只用原号，给定一个固定的 \(K_0>1\) 取
\[
 d_j=E_\rho(I_j-I'_j)^2,\qquad
 {\cal J}=\{j: X d_j/p_j\le K_0\},\qquad
 |{\cal J}^c|\le C M/K_0.                                      \tag{EX45}
\]
因为 \(\sum d_j=2\Pr(A\ne A')\le C/X,\ p_j\ge3/(4M)\)。没有按位置或阈值再筛。单位列 \(y\) 支撑于 \({\cal J}\) 时
\(\|({\mathsf A}-{\mathsf A}')y\|^2\le2K_0/X\)，因为差逐场至多两项。

这里有两类标量试探。对后验向量 \(p=(p_1,\ldots,p_M)\) 临时用字母 \(v\)，\(p_j\) 始终是普通边缘。取实 \(y\) 如上，\(\phi_j(x)=\int_0^x h_j(t)\,dt\)。记 \(\Phi_y(v)=\sum_{j\in{\cal J}} y_j\phi_j(v_j)/\sqrt{p_j}\)。

* 允许任意有界 Borel 导数代表 \(h_j\)，只需
  \(\sum_{j\in{\cal J}}|h_j(v_j)|^2\le B^2\)
  对所有概率向量 \(v\) 成立，\(B\) 固定。特别地，各列可独立在 \((1/2,1]\) 上取模不超过一的权，也可在全段取模不超过 \(\sqrt t\) 的权。
* 另允许全部 \(h_j=1\)。这是线性预测，下面在取平方以前合并为标量 \({\mathsf A}y\)。

第一类在概率单纯形上有
\[
 |\Phi_y(v)-\Phi_y(v')|^2
 \le B^2\sum_{j\in{\cal J}}\frac{|y_j|^2}{p_j}|v_j-v'_j|^2,\qquad
 |\nabla\Phi_y(v)|^2
 \le B^2\sum_{j\in{\cal J}}\frac{|y_j|^2}{p_j}|\nabla v_j|^2 .    \tag{EX46}
\]
沿两点间线段积分并用 Cauchy 即得。下式只用于光滑后验 \(v\)，链式法则按弱导数。实值光滑函数在零测值集的原像上梯度几乎处处为零，可在梯度非零的坐标图内作变量代换证明，故导数代表不改变积分。两类均有 \(\|\Phi_y\|_\infty\le C\sqrt X\)。

## 2　切开真实作用且让切口可比较

把含源的边集 \(D\) 称作内侧，另一端所读边都在外侧。只考虑每个跨界面被切成一段内弧、一段外弧的切口。固定每张面的循环方向，\(x_p\) 为内弧乘积，\(y_p\) 为外弧乘积的逆。两者都是同起点、同终点的路径积。沿 [CY4、6](../physical-cylinder148/README.md)，给原场后对每个跨面插独立四维标准高斯 \(N_p\)，
\[
 Z_p=(1-\theta)x_p+\theta y_p+\sqrt{\theta(1-\theta)/\beta}\,N_p,
 \qquad 0<\theta<1,\qquad
 \pi_j=\Pr(A=j\mid Z).                                         \tag{EX47}
\]
这里 \(Z\) 收全部跨面。由 \(|x_p-y_p|^2/2=1-\operatorname{Re}P_p\)，联合密度将跨面精确分解为两个实高斯核。给 \(Z\) 后两侧条件独立，故 \(\pi_j=E[I_j\mid Z,U_{D^c}]\)；等式使用的全是原权。

**可比性。** 对内侧 \(D\subset D'\)，在同一个 \(\theta\) 上可以耦合两份插入，使
\[
 E[\pi_j(D)\mid Z(D'),U_{(D')^c}]=\pi_j(D'),\qquad
 E|\pi_j(D)-\pi_j(D')|^2=m_j(D')-m_j(D),\quad
 m_j(D)=E|I_j-\pi_j(D)|^2.                                    \tag{EX48}
\]
事实上，仍跨界的每一面上，内弧只在左、右端延长，故
\(x'_p=l_p x_p r_p,\ y'_p=l_p y_p r_p\)。两乘因子只读 \(D'\setminus D\)。置 \(Z'_p=l_p Z_p r_p\)，左右乘在 \(\mathbb R^4\) 正交。新跨面的旧边全部在 \(D^c\)，另抽独立高斯即可。于是第二份给定的数据可由第一份及独立噪声生成。条件期望塔式给两式。这个做法不需要对任意两张不同界面假设独立。对任一线性源替换 \(I_j\) 同样成立。

令 \(m(D)=\sum_{j\in{\cal J}}(|y_j|^2/p_j)m_j(D)\)，在线性版改用单个源 \({\mathsf A}y\) 的均方预测误差。它对嵌套界面单增且在所有合法切口上至多 \(2K_0/X\)，因为可用另一端的同号作预测。由 EX46–48，若 \(G_D=E_N\Phi_y(\pi(D))\)，则
\[
 \begin{split}
 \|G_D-{\mathsf A}\operatorname{diag}(\phi_j(1))y\|^2&\le C/X,\\
 \|G_D-G_{D'}\|^2&\le C[m(D')-m(D)]\quad(D\subset D').
 \end{split}                                                   \tag{EX49}
\]
\(G_D\) 只读跨面原边。在证明第二行时先给 \(U\) 再对耦合噪声用 Jensen。

## 3　从分层的导数平方回到两张完整空间片

给每条正边一个整数层号，同一面各边至多相差一，跨面内外弧连续。令 \(D_k\) 是所有层号不大于 \(k\) 的边，\(Y_k\) 是第 \(k\) 层的全部边。所用区间及两端稍加宽后仍把 \(A,A'\) 严格隔开。对固定层号表，沿 \(k\) 递增，各层是 Markov 链，EX47 放在 \(k\) 与 \(k+1\) 之间。记 \(\pi^k_j=E[I_j\mid Y_k]\)。则任意有界非负 Borel \(g\) 及连续整数段 \(k_0\le k\le k_1\) 满足
\[
 \sum_k\int_0^1 \beta^{-1} E\,g(\pi_j)|\nabla_Z\pi_j|^2\,d\theta
 \ \le\ 2\int_0^1 g(t)\, E[(\pi^{k_0}_j-t)_+-
                                      (\pi^{k_1+1}_j-t)_+]\,dt .\tag{EX50}
\]
取凸函数 \(H(v)=\int_0^1g(t)(v-t)_+dt\)。当 \(g\) 连续时，对 CY6 的高斯乘积 \(\varrho_\theta=u_\theta v_{1-\theta}\) 和预测 \(\pi_j=u_{\theta,j}/u_\theta\) 有
\[
 -2\beta\,\partial_\theta\int \varrho_\theta H(\pi_j)
       =\int \varrho_\theta H''(\pi_j)|\nabla_Z\pi_j|^2 .
\]
由两侧热方程，链式微分后分部，含 \(H'\nabla u_\theta\) 的项相消。固定内闭区间上中心有界、分母正、商的导数按条件矩控制，分部合法。左端起始值至多 \(E H(\pi^k_j)\)，末端不小于 \(E H(\pi^{k+1}_j)\)，直接用两端条件独立和 Jensen 即可，无须端点处有密度。积分、求和，再用有限测度比较延至 Borel \(g\)。线性预测只用二次函数，右端为相应两端预测的平方范数差。

**平切的真实读数。** 时间到零的环距记 \(b(t)=|t|_{\rm tor}\)。令
\[
 P_{k,j}=E_\rho[I_j\mid U_{-k},U_k].
\]
平切时空间边层号 \(b(t)\)，时间边层号取两端 \(b\) 的较小者。这份 \(Y_k\) 还含向外的时间键，但给 \(\pm k\) 的空间边后，内场与包括这些时间键在内的外场条件独立，故 \(\pi^k_j=P_{k,j}\)。给 \(U_{\pm k}\) 的两份完整空间片就可复算，不包含人为的分界噪声。

以下取任意固定的闭区间 \([\alpha,\gamma]\Subset(1/8,3/8)\)，\(\ell=\gamma-\alpha>0\)。对 \(k_0=\lceil\alpha L\rceil,\ k_1=\lfloor\gamma L\rfloor,\ n=k_1-k_0+1\)，取
\[
 i=k_0-2,\quad o=k_1+2+\lceil C_*R\rceil,\quad
 R=\lceil\beta^{2/3}\rceil .
\]
这里 \(C_*\) 固定且足以覆盖下节的高度。也可以先给定 \(i,o\) 为所要的精确片位，再把 \(k_0,k_1\) 向内移同样的格步。允许 \(i=a,\ o=3a\)，此时用内缩版。均有 \(n/L\to\ell\)。记
\[
 \begin{split}
 D_j(t)&={2X\over p_j}E_\rho[(P_{i,j}-t)_+-(P_{o,j}-t)_+],\\
 \Delta&= X\,{\mathsf A}^*(\Pi_{\pm i}-\Pi_{\pm o}){\mathsf A}.
 \end{split}                                                   \tag{EX51}
\]
\(\Pi_{\pm i}\) 是只给上述两张空间片的条件期望。由分层塔式，\(D_j(t)\ge0,\ \Delta\succeq0\)，
\[
  \int_0^1 D_j(t)\,dt=\Delta_{jj}
    ={X\over p_j}E_\rho(P_{i,j}-P_{o,j})^2\le X d_j/p_j,\qquad
    \Delta|_{\cal J}\preceq 2K_0 I .
\]
这里仅指在原源上的压缩，不声称两个条件期望在全空间上有序。

下一节中，所有层号只作 \(0\) 到 \(C_*R\) 之间的向下偏移。所以平切内墙、第一层、最后一层、平切外墙仍按序隔离源和目标。更明确地，内墙之后的读数只用半径至少 \(i\) 的边，给真正内墙后与 \(A\) 条件独立。最外读数在最后一层的外侧，给该层后与 \(A\) 条件独立。于是 EX50 右端可放大为 EX51 两份平切的差。

## 4　只在证明里起伏的切口

取三个尺度
\[
 {\cal R}=\{1,Hq,100R\},\quad
 q=2^{\lfloor\log_2(c_q\beta^{1/4})\rfloor},\quad
 \Lambda=1+\log(2+\beta).
\]
常数 \(H,c_q\) 按下节的小盒外壁选择。对每个 \(r\in{\cal R}\)，将三维空间圆按边长在 \(m_r\) 和 \(2m_r\) 之间的方格段分块，\(m_r=\lceil 10^7\Lambda r\rceil\)。每块 \(C\) 用 \(\psi_C\) 在距块 \(3r+4\) 以内为一，随后用 \(m_r\) 宽线性降至零，距离取最大环距。三维块包括各自的尺度标记。取独立均匀 \(y_C\in[0,1]\)，再取独立均匀 \(\tau\in[0,1)\)。这里的 \(y_C\) 是几何变量，与试探系数 \(y\) 分开。
\[
 B(x)=\sum_{r,C}32r\,y_C\psi_C(x),\qquad
 h(x)=\lfloor\tau+B(x)\rfloor .
\]
每个点和相邻点的每档相关块总数有绝对上端，可取 \(8^3\)。故 \(0\le h\le C_*R\)，最大格距一以内的 \(B\) 变化至多 \(C/\Lambda<1\)。给定 \(B\)，相邻顶点整数高度改变的概率至多 \(C/\Lambda\)，这一步用同一份均匀小数部分。给正空间边 \((t,x;l)\) 和正时间边 \((t,x;0)\) 的层号分别取
\[
 b(t)-\max\{h(x),h(x+l)\},\qquad
 \min\{b(t),b(t+1)\}-h(x).                                     \tag{EX52}
\]
空间面四角的高度只取相邻两整数。较高顶点的两条邻边都在低层，故跨面两段连续。时间面两空间边分别在相邻两层，两时间边各在其中一层，故仍连续。每张面只会在一步跨界。这些事实允许在每一确定 \(h\) 上使用 EX47、50。

下文 \(E_*\) 在 \(k_0,\ldots,k_1\) 均匀，另对所有几何、\(\theta\in(0,1)\) 均匀和相应高斯作平均，保留原场 \(U\)。需要连同原场取期望时写 \(E\)。设
\[
 F_y(U)=E_*\Phi_y(\pi),\qquad
 H_y=\sqrt{XL/\beta}\,\nabla_Z\Phi_y(\pi).
\]
由 EX46、49–51，\(\|F_y-{\mathsf A}\operatorname{diag}(\phi_j(1))y\|^2\le C/X\)，且
\[
 \begin{split}
 E|H_y|^2 &\le {L\over n}
   \sum_{j\in{\cal J}}{|y_j|^2}\int_0^1 D_j(v) h_j(v)^2\,dv
       &&\text{若各导数仅在 }(1/2,1]\text{ 非零},\\
 E|H_y|^2 &\le {L\over n}
   \sum_{j\in{\cal J}}{|y_j|^2}\int_0^1 D_j(v) g_j(v)^2\,dv
       &&\text{若 } h_j(v)=\sqrt v\,g_j(v),\\
 E|H_y|^2 &\le {L\over n}\langle y,\Delta y\rangle
       &&\text{线性版}.
 \end{split}                                                   \tag{EX53}
\]
第一行只因同时最多一个导数项，不收交叉。第二行先按 \(\sum_j\pi_j=1\) 对和式作 Cauchy。单列单独试探也能在全段用第一行。EX46 的一般版给 \(E|H_y|^2\le C_B\)。固定 \(\theta\) 在内闭段可直接对原场求导。每面两条路径微分的范数由四条边的范数和上控，每边入六面，且只在有界多层参与，所以
\[
 \|{\cal D} F_y\|^2\le {C\over n\beta}\, E|\nabla_Z\Phi_y|^2
                      \le C/Z_* .
\]
第一步先按每根边可参与的层数用 Cauchy，再求和。把 \(\theta\) 两端截去后在型域取限，EX53 的积分有限足够。这里没有在一张指定的桥上把导数当作已获上端。

### 4.1　所有中心的局部方差

\(D_r(z)\) 收两端都在半径 \(r\) 四维最大环距盒内的正边，\(P_d\) 给 \(d^c\) 后取真条件均值，\(Q_d=1-P_d\)。则
\[
 \boxed{\quad
 \sum_z \|Q_{D_r(z)} F_y\|^2\le C\Lambda^3 r^6/Z_*
                         \qquad(r\in{\cal R}).\quad}              \tag{EX54}
\]
证明固定 \(r,\theta\)，合并 \(s=k+\tau\) 为长 \(n\) 的连续区间。用 \(D(s)\) 表示内侧。依 EX52，空间边入内等价于
\(b(t)\le\lfloor s+\max(B(x),B(x+l))\rfloor\)，时间边类似。故 \(m(D(s))\) 对 \(s\) 和每个 \(y_C\) 单增。记 \(\Delta_C m\) 为把该块高度变量置一与置零的差，其他变量不变。关键估计是
\[
           \sum_{C\text{ 属 }r} E_{s,y_C\ {\rm 全部}}\Delta_C m
                  \le C r/(nX).                                 \tag{EX55}
\]
这里和下文的几何期望含所有尺度的独立变量。为证明，取 \(0<\varepsilon<1/2\)，在该档所有变量的 \([0,1-\varepsilon]\) 上按未归一 Lebesgue 测度积分，同时增加它们 \(\varepsilon\)。由重叠上端，所得 \(m\) 的增量不超过 \(s\) 增加 \(C r\varepsilon\) 的增量。沿 \(s\) 积分并除 \(n\varepsilon\)，用 \(0\le m\le 2K_0/X\) 即得右端。另一方面，把同时增加写成按块逐次增加。每项先对本块变量积分，留下两端宽 \(\varepsilon\) 的差。固定有限格先令 \(\varepsilon\downarrow0\)，几乎每个 \(s\) 处所有相关整数层号在这些端点局部不变，故得到左端。这里未交换块数极限和差商极限。

固定四维中心 \(z=(t,x)\)。若 \(D_r(z)\) 没碰任何跨面边，则 \(Q_{D_r(z)}G_{D(s)}=0\)。对固定高度变量，能碰的 \(s\) 总长度至多 \(Cr\)，按 \(b\) 和 \(B\) 的格差即可。若碰到，将 \(x\) 所在的 \(r\) 档块 \(C\) 的变量向较远的端点移动，至少移动 \(1/2\)。在该中心相关的所有跨面上高度同时移至少 \(16r-1\)，移动后不再触及该盒。两切口嵌套，故按 EX49
\[
           \|Q_{D_r(z)}G_{D(s)}\|^2\le C\Delta_C m.
\]
每块在给定切口下至多有 \(C(\Lambda r)^3 r\) 个能碰的中心。于是先用碰到的时长作 Cauchy，再求和和应用 EX55，得
\[
 \sum_z\|Q_{D_r(z)}F_y\|^2
   \le C(r/n)(\Lambda r)^3r\sum_C E\,\Delta_Cm
   \le C\Lambda^3r^6/(Xn^2).
\]
\(\theta\) 始终可按 Jensen 积掉。此处不能只用平直切口的整层方差，再对该层每只空间盒重复计费。随机变量只用于证明，有界的高度不改变 EX51 中的真实两片。

## 5　不改变原场的截断配对

令 \(u\) 为 \(E_1\le b\) 内的平移不变精确一形式，\(b\) 是固定上端。这里 \(\chi\) 始终用 [SU9–15、20a](../physical-screen165/README.md) 的原共同档、双套锚和全平移平均。另构造一个可选的更严乘子 \(\chi^\circ\)。两者都满足
\[
 \boxed{\quad
 \sqrt{Z_*}\,|\langle (1-\zeta)u,{\cal D} F_y\rangle|
       \le C\Lambda^{3/2} \beta^{-1/4}\|u\|,
                      \qquad \zeta=\chi,\ \chi^\circ .\quad}      \tag{EX56}
\]
同一结论适用于具有 EX54、\(\|F_y\|_\infty\le C\sqrt X\) 的任意型域试量。没有要求 \(u\) 自己避开所有坏根。

**更严乘子。** 取固定 \(a_*>0\) 小于原两套作用阈值的四分之一。按 SU9–13 的同一规则在小尺度 \(q\) 作一套网，作用阈值 \(a_*\)，力阈值换成 \(s_\beta/4,\ s_\beta=\log\beta/\sqrt\beta\)，大尺度取 \(R\)，最后取全平移平均。此时任一根 \(\chi^\circ_e>0\) 意味着
\[
 \chi_e=1,\qquad
 E_q(z)=\sum_{p:\ d(x_p,z)\le q}(1-\Re P_p)\le 2a_*
       \quad (d(x_e,z)\le R/2).
                                                               \tag{EX57}
\]
确有一套布局活跃。距 \(z\) 最近的锚在 \(q+O(1)\) 以内，权为一的内半径 \(3q\) 覆盖该盒。此锚和 \(R/2\) 内的每根力都在活跃布局的强制区。由于旧档 \(R_\chi\le\beta^{29/48}=o(R)\)，旧锚半径 \(O(\beta^{3/16})=o(q)\)，原 \(\chi\) 的全部布局在此根都无扣减。加固定格步、改用几何中点均有余量。\(a_*\) 任意预定后再确定 \(H,c_q\)。不在 \(\chi^\circ\) 上直接引用原半径的距离矩。

**散度估计同时核导数。** 以间距在 \(R\) 到 \(2R\) 的四维网点构造非负单位分解 \(\sum_D\psi_D(e)=1\)，以距相应网点 \(4R\) 到 \(6R\) 的线性下降函数除以其和即可。令 \(D\) 是该点的 \(100R\) 盒，网格一起作均匀平移，期望记 \(E_{\rm grid}\)。置 \(v_D=\psi_D(1-\zeta)u\)，用 [SV7](../physical-survival164/README.md) 得
\[
 \sum_D\|{\cal D}^*_\rho v_D\|^2
 \le \sum_D\mathfrak h(v_D)
 \le C\big(b/Z_*+\beta^{-1}+R_\chi^{-2}+R^{-2}\big)\|u\|^2
 \le C\beta^{-1}\|u\|^2 .                                      \tag{EX58}
\]
第一项用 \(\|H_1u\|\le b\|u\|/Z_*\) 与有界重叠。空间差按 \(R^{-1}+R_\chi^{-1}\) 支付，\(R_\chi\gg\sqrt\beta\)。配置导数一项是
\(\beta^{-1}\sum_D E\sum_e\psi_D(e)^2 |d\zeta_e|^2 |u_e|^2\)。
原表按 SU12、20a 付。新表在作用过渡处用 \(|d A_z|^2\le C A_z\)，由每边六面及 \(|d_g k_p|^2\le2k_p\) 得到。锚的导数有界重叠，平方台阶的乘积微分用 \(\sum_i d_i\prod_{j\ne i}(1-d_j)^2\le1\)，这里 \(d_i\) 指单个截取因子。因此两表均有
\[
 |d\zeta_e|^2\le C[1+\beta\,{\bf1}_{\exists g:\ d(e,g)\le 10R,\
                                  |d_g S|\ge s_\beta/4}].
\]
由 [PF13](../physical-force163/README.md) 在谱带 \([0,1]\) 给 \(O(R^4 e^{-c\log^2\beta})\|u\|^2\) 的力事件平方质量。这已经支付乘子微分，没有将 \(d(\zeta u)\) 当零。

**小盒付大盒。** \({\cal D}^*_\rho v_D\) 给 \(D^c\) 后均值零，且只在某根 \(\psi_D(e)>0,\ \zeta_e<1\) 的事件 \({\cal B}_D\) 上非零，按弱导数的水平集性质。于是配对可减掉 \(P_DF_y\)。按 [IR59](../physical-inner167/README.md) 的同一条件方差分拆，若 \(d\subset D,\ P_d{\bf1}_{\cal E}\le \varepsilon\)，则
\[
 E_\rho{\bf1}_{\cal E}|Q_D F_y|^2
  \le 2\|Q_d F_y\|^2+2\varepsilon\|Q_D F_y\|^2 .
\]
事件 \({\cal B}_D\) 由下列各项覆盖。

1. 在网点 \(30R\) 内有一根力大于等于 \(s_\beta/4\)。逐根给本边以外的场，六钉长度 \(t\le6\)。边律相对于概率 Haar 的权为 \(\exp[-\beta t(1-\cos\theta')]\)，力为 \(t\sin\theta'\)。事件上 \(t(1-\cos\theta')\ge s_\beta^2/192\)。取半径 \(\beta^{-1/2}\) 球帽给分母下界 \(c\beta^{-3/2}\)，故可取 \(d\) 为该单根、\(\varepsilon=e^{-c\log^2\beta}\)。此处用原律条件上端，与 PF13 的根律读数分开。
2. 有一只作用锚触发。另取随网格一起平移的 \(q\) 分离网，覆盖 \(30R\) 内的锚。若网心 \(z\) 距该锚至多 \(q\)，则 \(E_{8q}(z)\ge a_*\)，其中已覆盖新旧布局的全部支撑。用 [RD20–24](../physical-rings166/DISTANCE.md) 于二进尺度 \(4q\)，阈值用 \(a_*/2\)，得 \(d=D_{Hq}(z),\ \varepsilon=e^{-c\beta}\)，例外为全场某处 \(E_{2Hq}>K\)。这里 \(H\) 已吸收尺度四的因子，仍固定，\(d\subset D\)。先按 \(\log L/\beta,\log X/\beta\) 取固定 \(K\) 足够大，再取 \(H\)，最后缩小 \(c_q\)。RD20 使例外概率乘 \(L^4 X Z_*\) 后仍趋零，故用 \(\|F_y\|_\infty\) 即可支付全部大盒上的例外。

每个单根被有界多只大盒收费，单根的方差用起点半径一的盒。小网心在所有大盒内共至多 \(CL^4/q^4\) 个，均匀平移后故只付 \(Cq^{-4}\sum_z\|Q_{D_{Hq}(z)}F_y\|^2\)。同理大盒方差按 \(CR^{-4}\) 乘全部中心的和。每只大盒的事件数是 \(\beta\) 的固定多项式量级。代 EX54 给
\[
 E_{\rm grid}\sum_D E_\rho{\bf1}_{{\cal B}_D}|Q_D F_y|^2
            \le C\Lambda^3 q^2/Z_* .
\]
与 EX58 配对就得 EX56。这一步只需三种宽度，没有把有 \(O(1/X)\) 整表误差的任意试量当成自动满足 EX54。
